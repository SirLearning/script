#!/usr/bin/env python3
"""Parallel controller for the remaining v4 4DTv FastTree tasks.

Execution is opt-in.  Without ``--execute`` the command reads and reports the
stage state without creating a lock, writing a checkpoint, or starting a job.
``--verify-inputs`` is a narrower read-only mode that validates the real
gradient/full inputs and every already-completed tree without acquiring any
lock, changing state, or starting work.  Both stages hold a shared flock on the
original 30run lock, whose old drivers use an exclusive flock, and each stage
holds its own 47/48 lock exclusively, so the two stages may run together but no
old driver can overlap them.  Every task is executed by the pinned
``run_p0.execute_task`` in a separate child process.  That child writes an
isolated per-task state copy; this controller alone aggregates accepted task
entries into the stage checkpoint under an exclusive state lock.  The resource
gate is sampled inside each worker immediately before ``execute_task`` using one
global admission policy that reserves the entire 28-thread budget (4 gradient +
3 full workers at 4 threads each).  The old "no competing FastTree" assertions
are deliberately not used: siblings and the other stage's verified jobs must be
allowed to progress under that gate.
"""

from __future__ import annotations

import argparse
import contextlib
import copy
import fcntl
import hashlib
import importlib.util
import json
import os
import signal
import subprocess
import sys
import tempfile
import time
import types
from collections import Counter, deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

# Keep the controller's own verification / numpy work single-threaded.  The old
# p0 build_env still sets the FastTree child's OMP threads to its pinned 4.
for _thread_variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_thread_variable] = "1"

sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent
SCRIPT_PATH = SCRIPT_DIR / "parallel_4dtv.py"
BASE = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
OLD_RUN = BASE / "30run_v4_fasttree_p0"
GRADIENT_RUN = BASE / "47run_v4_fasttree_gradient"
FULL_RUN = BASE / "48run_v4_fasttree_full"
FIXED_INPUT_ROOT = BASE / "17run_v4_nj_4dtv_tree/work"
UNITS = {
    "gradient": "v4-fasttree-gradient-47-20261219.service",
    "full": "v4-fasttree-full-48-20261219.service",
}
OLD_SCRIPTS = {
    "gradient": "fasttree_4dtv_resume.py",
    "full": "fasttree_4dtv_full.py",
}
SGS = ("A", "B", "D")
THREADS_PER_TREE = 4
MAX_WORKERS_BY_STAGE = {"gradient": 4, "full": 3}
GLOBAL_RESERVED_THREADS = sum(MAX_WORKERS_BY_STAGE.values()) * THREADS_PER_TREE
GLOBAL_MIN_IDLE_FRACTION = 0.25
GLOBAL_MAX_PROJECTED_LOAD_PER_CPU = 0.75
GLOBAL_MIN_MEM_AVAILABLE_BYTES = 600 * 1024**3
GLOBAL_MAX_IQ_PROCESSES = 4
GLOBAL_MAX_IQ_THREADS = 72
GLOBAL_MIN_DISK_FREE_BYTES = 200 * 1024**3
GLOBAL_ADMISSION_SAMPLE_SECONDS = 20.0
GLOBAL_ADMISSION_IDLE_SAMPLES = 3
LOCK_SHARED = "shared"
LOCK_EXCLUSIVE = "exclusive"
CONTROLLER_STATE_KEY = "parallel_controller"
SERVICE_TIMEOUT_SECONDS = 15.0
WORKER_POLL_SECONDS = 0.25
AGGREGATE_LOCK_NAME = "parallel-state.lock"
RUNNING_STATES = {"active", "activating", "deactivating", "reloading"}
TERMINAL_STATES = {"inactive", "failed"}

EXIT_PRECONDITION = 2
EXIT_LOCK_BUSY = 3
EXIT_TASK_FAILED = 4
EXIT_STOPPED = 130
EXIT_ERROR = 1
_STOP_REQUESTED = False


class PreconditionError(RuntimeError):
    """A pre-run safety or provenance condition failed."""


class LockBusy(RuntimeError):
    """Another execution holds a required lock."""


class ParallelTaskFailed(RuntimeError):
    """At least one task failed; no completion record may be written."""


class ParallelStopped(RuntimeError):
    """A stop request arrived before all tasks were dispatched."""


def _load_old_helper(filename: str, name: str) -> types.ModuleType:
    path = SCRIPT_DIR / filename
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load existing helper: {path}")
    module = importlib.util.module_from_spec(spec)
    module.__file__ = str(path)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


RESUME = _load_old_helper("fasttree_4dtv_resume.py", "_parallel_4dtv_resume")
FULL = _load_old_helper("fasttree_4dtv_full.py", "_parallel_4dtv_full")


def _digest(path: Path) -> str:
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


SCRIPT_SHA256 = _digest(SCRIPT_PATH)


def _sha256_driver(driver: types.ModuleType) -> Any:
    function = getattr(driver, "sha256_file", None)
    if function is None:
        return _digest
    return function


@dataclass(frozen=True)
class Stage:
    """Pinned stage geometry and its original run paths."""

    name: str
    root: Path
    unit: str
    driver: types.ModuleType
    paths: Any
    tasks: tuple[Any, ...]
    helper: types.ModuleType
    timing: bool = False


@dataclass(frozen=True)
class ServiceProbe:
    unit: str
    load_state: str | None
    active_state: str | None
    sub_state: str | None
    result: str | None
    invocation_id: str | None
    main_pid: str | None
    error: str | None
    self_invocation: bool

    @property
    def running(self) -> bool:
        if self.error:
            return True
        state = (self.active_state or "").lower()
        if state in RUNNING_STATES:
            return not self.self_invocation
        if state in TERMINAL_STATES:
            return False
        return True


@dataclass
class WorkerHandle:
    """Controller-owned handle for one isolated task process."""

    task: Any
    process: Any
    state_path: Path
    log_path: Path


def _apply_global_gate_policy(driver: types.ModuleType) -> None:
    """Tighten the original worker gate to the shared 28-thread admission policy."""

    driver.MIN_IDLE_FRACTION = GLOBAL_MIN_IDLE_FRACTION
    driver.MAX_LOAD_PER_CPU = GLOBAL_MAX_PROJECTED_LOAD_PER_CPU
    driver.MIN_MEM_AVAILABLE_BYTES = GLOBAL_MIN_MEM_AVAILABLE_BYTES
    driver.MIN_DISK_FREE_BYTES = GLOBAL_MIN_DISK_FREE_BYTES
    driver.MAX_IQ_PROCESSES = GLOBAL_MAX_IQ_PROCESSES
    driver.MAX_IQ_THREADS = GLOBAL_MAX_IQ_THREADS
    driver.SAMPLE_SECONDS = GLOBAL_ADMISSION_SAMPLE_SECONDS
    driver.IDLE_SAMPLES = GLOBAL_ADMISSION_IDLE_SAMPLES


def _make_global_admission_sampler(driver: types.ModuleType):
    """Return the common gate sampler; it assumes the full 28-thread budget."""

    def sample(paths: Any) -> dict[str, Any]:
        sample = driver.sample_resources(paths, GLOBAL_ADMISSION_SAMPLE_SECONDS)
        slots = sample.get("cpu_slots")
        current_load = sample.get("load_per_cpu")
        reserved_load = None
        projected_load = None
        if (
            isinstance(slots, (int, float))
            and not isinstance(slots, bool)
            and slots > 0
        ):
            reserved_load = GLOBAL_RESERVED_THREADS / slots
            if isinstance(current_load, (int, float)) and not isinstance(
                current_load, bool
            ):
                projected_load = current_load + reserved_load
        idle = sample.get("cpu_idle_fraction")
        memory = sample.get("mem_available_bytes")
        disk = sample.get("disk_free_bytes")
        iq_count = sample.get("iq_count")
        iq_threads = sample.get("iq_threads_total")
        iq_known = not bool(sample.get("iq_threads_unknown", True))
        sample["admission_policy"] = "global-28-thread"
        sample["admission_reserved_threads"] = GLOBAL_RESERVED_THREADS
        sample["admission_reserved_load_per_cpu"] = reserved_load
        sample["projected_load_per_cpu"] = projected_load
        sample["cpu_ok"] = (
            isinstance(idle, (int, float))
            and not isinstance(idle, bool)
            and idle >= GLOBAL_MIN_IDLE_FRACTION
        )
        sample["load_ok"] = (
            isinstance(projected_load, (int, float))
            and not isinstance(projected_load, bool)
            and projected_load <= GLOBAL_MAX_PROJECTED_LOAD_PER_CPU
        )
        sample["iq_count_ok"] = (
            isinstance(iq_count, int)
            and not isinstance(iq_count, bool)
            and iq_count < GLOBAL_MAX_IQ_PROCESSES
        )
        sample["iq_threads_ok"] = (
            iq_known
            and isinstance(iq_threads, (int, float))
            and not isinstance(iq_threads, bool)
            and iq_threads <= GLOBAL_MAX_IQ_THREADS
        )
        sample["iq_ok"] = bool(sample["iq_count_ok"] and sample["iq_threads_ok"])
        sample["mem_ok"] = (
            isinstance(memory, (int, float))
            and not isinstance(memory, bool)
            and memory >= GLOBAL_MIN_MEM_AVAILABLE_BYTES
        )
        sample["disk_ok"] = (
            isinstance(disk, (int, float))
            and not isinstance(disk, bool)
            and disk >= GLOBAL_MIN_DISK_FREE_BYTES
        )
        sample["safe"] = bool(
            sample["cpu_ok"]
            and sample["load_ok"]
            and sample["iq_ok"]
            and sample["mem_ok"]
            and sample["disk_ok"]
        )
        return sample

    return sample


def expected_labels(stage: str) -> set[str]:
    if stage == "gradient":
        return {
            f"{sg}.{size}.r{rep}"
            for sg in SGS
            for size in (20000, 50000, 100000)
            for rep in (1, 2, 3)
        }
    if stage == "full":
        return {f"{sg}.full.r1" for sg in SGS}
    raise ValueError(f"unknown stage: {stage}")


def _check_expected_tasks(stage_name: str, tasks: Sequence[Any]) -> None:
    expected = expected_labels(stage_name)
    actual = {task.label for task in tasks}
    if actual != expected:
        raise PreconditionError(
            f"{stage_name} task labels differ from the old contract: "
            f"missing={sorted(expected - actual)} extra={sorted(actual - expected)}"
        )
    required_count = 27 if stage_name == "gradient" else 3
    if len(tasks) != required_count:
        raise PreconditionError(
            f"{stage_name} task count {len(tasks)} != {required_count}"
        )


def build_stage(stage_name: str) -> Stage:
    """Load pinned sources and build exactly the old 27 or 3 task geometry."""

    if stage_name == "gradient":
        driver = RESUME.load_pinned(
            OLD_RUN / "engine/run_p0.py", "_parallel_4dtv_gradient_driver"
        )
        paths = driver.Paths(GRADIENT_RUN, FIXED_INPUT_ROOT)
        original_plan = driver.build_plan(paths)
        gradient_plan = driver.Plan((), original_plan.gradient_rounds)
        tasks = []
        for original in gradient_plan.tasks:
            directory = OLD_RUN / "inputs" if original.sg == "A" else paths.inputs
            tasks.append(
                driver.Task(
                    original.label,
                    original.phase,
                    original.round_id,
                    original.sg,
                    original.size,
                    original.rep,
                    directory / f"{original.label}.fa",
                )
            )
        _check_expected_tasks(stage_name, tasks)
        if int(getattr(driver, "THREADS", 0)) != THREADS_PER_TREE:
            raise PreconditionError(
                f"gradient driver no longer pins {THREADS_PER_TREE} threads per tree"
            )
        return Stage(
            name=stage_name,
            root=GRADIENT_RUN,
            unit=UNITS[stage_name],
            driver=driver,
            paths=paths,
            tasks=tuple(tasks),
            helper=RESUME,
        )

    if stage_name == "full":
        driver = FULL.load_pinned(
            OLD_RUN / "engine/run_p0.py", "_parallel_4dtv_full_driver"
        )
        paths = driver.Paths(FULL_RUN, FIXED_INPUT_ROOT)
        tasks = tuple(
            driver.Task(
                f"{sg}.full.r1",
                "gradient",
                f"full.{sg}",
                sg,
                "full",
                1,
                paths.inputs / f"{sg}.full.fa",
            )
            for sg in SGS
        )
        _check_expected_tasks(stage_name, tasks)
        if int(getattr(driver, "THREADS", 0)) != THREADS_PER_TREE:
            raise PreconditionError(
                f"full driver no longer pins {THREADS_PER_TREE} threads per tree"
            )
        return Stage(
            name=stage_name,
            root=FULL_RUN,
            unit=UNITS[stage_name],
            driver=driver,
            paths=paths,
            tasks=tasks,
            helper=FULL,
            timing=True,
        )

    raise ValueError(f"unknown stage: {stage_name}")


def _stage_root_is_real(stage: Stage) -> None:
    root = stage.root
    if root.is_symlink() or root.resolve() != root or not root.is_dir():
        raise PreconditionError(f"{stage.name} root is not the verified real directory")


def _stage_lock_specs(stage: Stage) -> tuple[tuple[Path, str], ...]:
    """Both new stages share the original 30run lock; the old drivers hold it EX.

    The 47/48 lock remains exclusively owned by its own stage.  Acquiring in the
    same order (shared 30run, then exclusive stage) avoids lock-order inversion.
    """

    return (
        (OLD_RUN / "engine/state/run.lock", LOCK_SHARED),
        (stage.root / "engine/state/run.lock", LOCK_EXCLUSIVE),
    )


def _stage_lock_paths(stage: Stage) -> tuple[Path, ...]:
    return tuple(path for path, _mode in _stage_lock_specs(stage))


def _acquire_existing_lock(path: Path, mode: str = LOCK_EXCLUSIVE) -> int:
    if mode not in (LOCK_SHARED, LOCK_EXCLUSIVE):
        raise ValueError(f"unsupported lock mode: {mode}")
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise PreconditionError(f"required lock is missing or a symlink: {path}")
    descriptor = os.open(
        path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_CLOEXEC", 0)
    )
    try:
        opened = os.fstat(descriptor)
        current = path.stat()
        if (opened.st_dev, opened.st_ino) != (current.st_dev, current.st_ino):
            raise PreconditionError(f"lock changed while opening: {path}")
        if opened.st_uid != os.getuid():
            raise PreconditionError(f"foreign-owned lock requires review: {path}")
        flag = fcntl.LOCK_SH if mode == LOCK_SHARED else fcntl.LOCK_EX
        fcntl.flock(descriptor, flag | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        os.close(descriptor)
        raise LockBusy(f"required {mode} lock is held: {path}") from exc
    except BaseException:
        os.close(descriptor)
        raise
    return descriptor


def _acquire_stage_locks(stage: Stage) -> tuple[int, ...]:
    descriptors: list[int] = []
    try:
        for path, mode in _stage_lock_specs(stage):
            descriptors.append(_acquire_existing_lock(path, mode))
    except BaseException:
        for descriptor in reversed(descriptors):
            os.close(descriptor)
        raise
    return tuple(descriptors)


def _aggregate_lock_path(stage: Stage) -> Path:
    return stage.paths.state_dir / AGGREGATE_LOCK_NAME


@contextlib.contextmanager
def _aggregate_lock(stage: Stage):
    path = _aggregate_lock_path(stage)
    if path.is_symlink():
        raise PreconditionError(f"state aggregation lock is a symlink: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor = os.open(
        path,
        os.O_CREAT | os.O_RDWR | getattr(os, "O_NOFOLLOW", 0)
        | getattr(os, "O_CLOEXEC", 0),
        0o600,
    )
    try:
        opened = os.fstat(descriptor)
        if opened.st_uid != os.getuid():
            raise PreconditionError(f"foreign-owned lock requires review: {path}")
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise LockBusy(f"state aggregation lock is held: {path}") from exc
        yield
    finally:
        os.close(descriptor)


def _check_sources(stage: Stage) -> None:
    mapping = RESUME.SOURCE_HASHES if stage.name == "gradient" else FULL.PINNED
    for path, expected in mapping.items():
        if _digest(path) != expected:
            raise PreconditionError(f"pinned source hash changed: {path}")


def _service_probe(stage: Stage) -> ServiceProbe:
    """Read the old unit's exit/status fields; a same-name replacement is self."""

    own_invocation = os.environ.get("INVOCATION_ID")
    command = [
        "systemctl",
        "--user",
        "show",
        stage.unit,
        "-p",
        "LoadState",
        "-p",
        "ActiveState",
        "-p",
        "SubState",
        "-p",
        "Result",
        "-p",
        "InvocationID",
        "-p",
        "MainPID",
    ]
    try:
        result = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=SERVICE_TIMEOUT_SECONDS,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return ServiceProbe(stage.unit, None, None, None, None, None, None, str(exc), False)
    if result.returncode != 0:
        detail = (result.stderr or result.stdout).strip()
        return ServiceProbe(
            stage.unit,
            None,
            None,
            None,
            None,
            None,
            None,
            f"systemctl exit {result.returncode}: {detail}",
            False,
        )
    properties: dict[str, str] = {}
    for line in result.stdout.splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            properties[key] = value
    invocation_id = properties.get("InvocationID") or None
    main_pid = properties.get("MainPID") or None
    self_invocation = bool(
        (own_invocation and invocation_id == own_invocation)
        or (main_pid and main_pid == str(os.getpid()))
    )
    return ServiceProbe(
        unit=stage.unit,
        load_state=properties.get("LoadState"),
        active_state=properties.get("ActiveState"),
        sub_state=properties.get("SubState"),
        result=properties.get("Result"),
        invocation_id=invocation_id,
        main_pid=main_pid,
        error=None,
        self_invocation=self_invocation,
    )


def _arg_matches_path(arg: str, path: Path) -> bool:
    if arg == str(path):
        return True
    if not arg.endswith(path.name):
        return False
    try:
        return Path(arg).resolve() == path.resolve()
    except (OSError, ValueError):
        return False


def _same_stage_processes(stage: Stage) -> list[tuple[int, str]]:
    """Find old drivers, old wrapper workers, or FastTree jobs for this stage."""

    old_script = SCRIPT_DIR / OLD_SCRIPTS[stage.name]
    root_text = str(stage.root)
    root_prefix = root_text + os.sep
    found: list[tuple[int, str]] = []
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit() or int(entry.name) == os.getpid():
            continue
        try:
            raw = (entry / "cmdline").read_bytes()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
        args = [os.fsdecode(part) for part in raw.split(b"\0") if part]
        if not args:
            continue
        try:
            comm = (entry / "comm").read_text(encoding="utf-8", errors="replace").strip()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            comm = ""
        if any(_arg_matches_path(arg, old_script) for arg in args[1:]):
            found.append((int(entry.name), "old_driver"))
            continue
        if any(_arg_matches_path(arg, SCRIPT_PATH) for arg in args[1:]):
            if "--_worker" in args and _worker_stage(args) == stage.name:
                found.append((int(entry.name), "parallel_worker"))
                continue
        is_fasttree = comm.lower().startswith("fasttree") or any(
            Path(arg).name.lower().startswith("fasttree") for arg in args
        )
        if is_fasttree and any(
            arg == root_text or arg.startswith(root_prefix) for arg in args
        ):
            found.append((int(entry.name), "fasttree"))
    return found


def _worker_stage(args: Sequence[str]) -> str | None:
    for index, arg in enumerate(args):
        if arg == "--stage" and index + 1 < len(args):
            return args[index + 1]
        if arg.startswith("--stage="):
            return arg.split("=", 1)[1]
    return None


def _verify_stage_idle(stage: Stage) -> None:
    probe = _service_probe(stage)
    if probe.error:
        raise PreconditionError(
            f"cannot verify old service state for {stage.unit}: {probe.error}"
        )
    if probe.running:
        raise PreconditionError(
            f"old {stage.name} service is still running: "
            f"state={probe.active_state}/{probe.sub_state} result={probe.result}"
        )
    processes = _same_stage_processes(stage)
    if processes:
        detail = ", ".join(f"{kind}:{pid}" for pid, kind in processes[:8])
        raise PreconditionError(
            f"same-stage work is still present ({detail}); nothing was started"
        )


def _lower_priority() -> None:
    try:
        os.nice(19)
    except OSError as exc:
        raise PreconditionError(f"cannot set nice 19: {exc}") from exc
    try:
        os.sched_setscheduler(0, os.SCHED_IDLE, os.sched_param(0))
    except (AttributeError, OSError) as exc:
        raise PreconditionError(f"cannot enter SCHED_IDLE: {exc}") from exc
    try:
        subprocess.run(
            ["ionice", "-c", "3", "-p", str(os.getpid())],
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        raise PreconditionError(f"cannot enter ionice idle: {exc}") from exc


def _install_signal_handlers() -> None:
    def handler(signum: int, _frame: Any) -> None:
        global _STOP_REQUESTED
        _STOP_REQUESTED = True

    signal.signal(signal.SIGINT, handler)
    signal.signal(signal.SIGTERM, handler)


def _state_errors(stage: Stage, state: Mapping[str, Any]) -> list[str]:
    errors: list[str] = []
    tasks = state.get("tasks")
    if not isinstance(tasks, dict):
        return ["state tasks is not an object"]
    expected = expected_labels(stage.name)
    if set(tasks) != expected:
        errors.append(
            f"task labels missing={sorted(expected - set(tasks))} "
            f"extra={sorted(set(tasks) - expected)}"
        )
    if state.get("failures"):
        errors.append(f"{len(state['failures'])} failure record(s)")
    if state.get("prepare", {}).get("status") != "done":
        errors.append(
            f"prepare status is {state.get('prepare', {}).get('status')!r}"
        )
    if state.get("schema") != stage.driver.STATE_SCHEMA:
        errors.append(f"state schema is {state.get('schema')!r}")
    for task in stage.tasks:
        entry = tasks.get(task.label)
        if not isinstance(entry, dict):
            continue
        status = entry.get("status")
        tree, marker = task.output_path(stage.paths), task.ok_path(stage.paths)
        if status == "pending":
            if tree.exists() or marker.exists():
                errors.append(f"{task.label}: pending with existing output")
            if stage.timing and (stage.paths.logs / f"{task.label}.time.txt").exists():
                errors.append(f"{task.label}: pending with existing timing file")
        elif status == "done":
            if not tree.is_file() or not marker.is_file():
                errors.append(f"{task.label}: done without tree and marker")
        elif status not in ("pending", "done"):
            errors.append(f"{task.label}: status={status!r}")
    completion = _completion_path(stage)
    if completion.exists():
        try:
            record = json.loads(completion.read_text())
        except Exception as exc:
            errors.append(f"unreadable completion record: {exc}")
            record = {}
        if record.get("status") != "trees_complete":
            errors.append("completion status is not trees_complete")
        if any(
            (tasks.get(task.label) or {}).get("status") != "done"
            for task in stage.tasks
        ):
            errors.append("completion exists while tasks are not all done")
    return errors


def _completion_path(stage: Stage) -> Path:
    filename = (
        "trees_complete.json"
        if stage.name == "gradient"
        else "full_trees_complete.json"
    )
    return stage.paths.state_dir / filename


def _controller_configuration(stage: Stage) -> dict[str, Any]:
    return {
        "schema": 1,
        "stage": stage.name,
        "unit": stage.unit,
        "controller_script": {
            "path": str(SCRIPT_PATH),
            "sha256": SCRIPT_SHA256,
        },
        "threads_per_tree": THREADS_PER_TREE,
        "max_workers_by_stage": dict(MAX_WORKERS_BY_STAGE),
        "stage_max_workers": MAX_WORKERS_BY_STAGE[stage.name],
        "global_reserved_threads": GLOBAL_RESERVED_THREADS,
        "locks": [
            {"path": str(path), "mode": mode}
            for path, mode in _stage_lock_specs(stage)
        ],
        "admission": {
            "policy": "global-28-thread",
            "sample_seconds": GLOBAL_ADMISSION_SAMPLE_SECONDS,
            "idle_samples": GLOBAL_ADMISSION_IDLE_SAMPLES,
            "min_idle_fraction": GLOBAL_MIN_IDLE_FRACTION,
            "max_projected_load_per_cpu": GLOBAL_MAX_PROJECTED_LOAD_PER_CPU,
            "reserved_threads": GLOBAL_RESERVED_THREADS,
            "projected_load_formula": (
                "load1/cpu_slots + reserved_threads/cpu_slots"
            ),
            "min_mem_available_bytes": GLOBAL_MIN_MEM_AVAILABLE_BYTES,
            "max_iq_processes": GLOBAL_MAX_IQ_PROCESSES,
            "max_iq_threads": GLOBAL_MAX_IQ_THREADS,
            "min_disk_free_bytes": GLOBAL_MIN_DISK_FREE_BYTES,
        },
        "completion": {
            "path": str(_completion_path(stage)),
            "mode": "exclusive",
            "verification": "complete hash set after publication",
        },
    }


def _record_controller_run(stage: Stage) -> None:
    """Append this execution's script digest and concurrency policy to state."""

    record = _controller_configuration(stage)
    record["recorded_at"] = stage.driver.utc_now()
    record["pid"] = os.getpid()
    record["invocation_id"] = os.environ.get("INVOCATION_ID")
    with _aggregate_lock(stage):
        current = stage.driver.load_state(stage.paths)
        if current is None:
            raise PreconditionError("stage checkpoint is missing for controller record")
        existing = current.get(CONTROLLER_STATE_KEY)
        if existing is None:
            payload: dict[str, Any] = {"schema": 1, "history": []}
        elif isinstance(existing, dict) and isinstance(existing.get("history"), list):
            payload = copy.deepcopy(existing)
        else:
            raise PreconditionError("existing parallel controller record is malformed")
        payload["history"].append(record)
        payload["last"] = copy.deepcopy(record)
        current[CONTROLLER_STATE_KEY] = payload
        stage.driver.save_state(stage.paths, current)


def _dry_run(stage_name: str) -> int:
    stage = build_stage(stage_name)
    print(f"stage={stage.name}")
    print(f"root={stage.root}")
    print(f"unit={stage.unit}")
    print("read_only=true")
    print("no_files_no_locks_no_signals_no_jobs=true")
    _check_sources(stage)
    print("source_hashes=ok")
    print(f"controller_script_sha256={SCRIPT_SHA256}")
    print(
        "max_workers="
        f"gradient={MAX_WORKERS_BY_STAGE['gradient']},"
        f"full={MAX_WORKERS_BY_STAGE['full']} "
        f"threads_per_tree={THREADS_PER_TREE} "
        f"global_reserved_threads={GLOBAL_RESERVED_THREADS}"
    )
    print(
        "admission="
        f"idle>={GLOBAL_MIN_IDLE_FRACTION} "
        f"projected_load<={GLOBAL_MAX_PROJECTED_LOAD_PER_CPU} "
        f"reserved_threads={GLOBAL_RESERVED_THREADS} "
        f"mem>={GLOBAL_MIN_MEM_AVAILABLE_BYTES} "
        f"iq_threads<={GLOBAL_MAX_IQ_THREADS} "
        f"iq_processes<{GLOBAL_MAX_IQ_PROCESSES} "
        f"disk>={GLOBAL_MIN_DISK_FREE_BYTES}"
    )

    state: Mapping[str, Any] | None = None
    state_error: str | None = None
    try:
        state = stage.driver.load_state(stage.paths)
    except Exception as exc:
        state_error = str(exc)
    if state is None:
        print("state=missing")
    else:
        counts = Counter(
            (entry or {}).get("status")
            for entry in state.get("tasks", {}).values()
            if isinstance(entry, dict)
        )
        statuses = ",".join(f"{key}={value}" for key, value in sorted(counts.items()))
        print(f"state=present tasks={len(state.get('tasks', {}))} {statuses}")
        pending = [
            task.label
            for task in stage.tasks
            if (state.get("tasks", {}).get(task.label) or {}).get("status")
            == "pending"
        ]
        print(f"pending={','.join(pending) if pending else 'none'}")
        errors = _state_errors(stage, state)
        print(f"state_issues={'; '.join(errors) if errors else 'none'}")
        print(f"prepare={state.get('prepare', {}).get('status')!r}")
        print(f"failures={len(state.get('failures', []))}")
    if state_error:
        print(f"state_error={state_error}")

    completion = _completion_path(stage)
    print(f"completion={'present' if completion.exists() else 'absent'}")
    probe = _service_probe(stage)
    if probe.error:
        print(f"old_service=unknown error={probe.error}")
    else:
        print(
            "old_service="
            f"load={probe.load_state} active={probe.active_state} "
            f"sub={probe.sub_state} result={probe.result} "
            f"self={str(probe.self_invocation).lower()}"
        )
    processes = _same_stage_processes(stage)
    kinds = Counter(kind for _, kind in processes)
    if processes:
        detail = ",".join(f"{kind}:{pid}" for pid, kind in processes[:8])
        print(f"same_stage_processes={len(processes)} [{detail}]")
    else:
        print("same_stage_processes=0")
    print(
        "lock_plan="
        + ";".join(f"{mode}:{path}" for path, mode in _stage_lock_specs(stage))
    )
    print("locks=not_probed_during_dry_run")
    print("execution_validation=deferred_until_execute")
    return 0


def _preflight_common(stage: Stage, state: Mapping[str, Any]) -> None:
    if state is None:
        raise PreconditionError("stage state is missing")
    if state.get("failures"):
        raise PreconditionError(
            f"existing failure requires review: {state['failures'][0].get('message')}"
        )
    if state.get("prepare", {}).get("status") != "done":
        raise PreconditionError(
            f"preparation is not complete: {state.get('prepare', {}).get('status')!r}"
        )
    tasks = state.get("tasks")
    if not isinstance(tasks, dict):
        raise PreconditionError("state tasks is not an object")
    if set(tasks) != expected_labels(stage.name):
        raise PreconditionError("state task labels differ from the old contract")
    _check_expected_tasks(stage.name, stage.tasks)
    RESUME.audit_tasks(
        stage.driver, stage.paths, stage.tasks, state, verify_hashes=True
    )
    for task in stage.tasks:
        entry = tasks[task.label]
        if entry.get("status") == "done":
            marker = json.loads(task.ok_path(stage.paths).read_text())
            if marker.get("input", {}).get("path") != str(task.input_path):
                raise PreconditionError(
                    f"{task.label}: marker input path differs from the old mapping"
                )
            if marker.get("output", {}).get("path") != str(
                task.output_path(stage.paths)
            ):
                raise PreconditionError(f"{task.label}: marker output path differs")
        elif stage.timing and (stage.paths.logs / f"{task.label}.time.txt").exists():
            raise PreconditionError(
                f"{task.label}: existing timing file requires review"
            )
    completion = _completion_path(stage)
    if completion.exists() and any(
        tasks[task.label].get("status") != "done" for task in stage.tasks
    ):
        raise PreconditionError("completion record exists while tasks are not all done")


def _preflight_gradient_inputs(stage: Stage) -> None:
    RESUME.assert_run_paths()
    RESUME.preflight()
    marker = stage.paths.inputs / "recovery-prepared.json"
    if marker.is_symlink() or not marker.is_file():
        raise PreconditionError("gradient preparation record is missing")
    record = json.loads(marker.read_text())
    prepare_source = OLD_RUN / "inputs/prepare.py"
    if record.get("source_sha256") != RESUME.SOURCE_HASHES[prepare_source]:
        raise PreconditionError("gradient preparation marker source hash differs")
    prep = RESUME.load_pinned(
        prepare_source, "_parallel_4dtv_gradient_prepare_verify"
    )
    for sg in ("B", "D"):
        try:
            expected = record["results"][sg]
        except KeyError as exc:
            raise PreconditionError(
                f"gradient preparation record lacks {sg}"
            ) from exc
        current = prep.load_inputs(sg)
        if prep.input_manifest(current) != expected["inputs"]:
            raise PreconditionError(f"preparation source changed: {sg}")
        plan_by_rep = {entry["rep"]: entry for entry in prep.make_plan(current)}
        outputs = {
            (item["size"], item["rep"]): item for item in expected["outputs"]
        }
        for rep in (1, 2, 3):
            sets = []
            for size in (20000, 50000, 100000):
                stem = stage.paths.inputs / f"{sg}.{size}.r{rep}"
                ids = RESUME.verify_sampled(
                    stem, size, rep, sg, current["sample_names"]
                )
                expected_ids = set(
                    prep.ids_for(
                        current, plan_by_rep[rep]["sizes"][size]["pool_pos"]
                    )
                )
                item = outputs[(size, rep)]
                if (
                    ids != expected_ids
                    or RESUME.sha256(Path(f"{stem}.fa")) != item["fasta_sha256"]
                    or RESUME.sha256(Path(f"{stem}.sites.txt"))
                    != item["sites_sha256"]
                ):
                    raise PreconditionError(
                        f"prepared output provenance mismatch: {stem}"
                    )
                sets.append(ids)
            if not sets[0] <= sets[1] <= sets[2]:
                raise PreconditionError(f"sampled alignments are not nested: {sg}/r{rep}")


def _validate_full_run_paths(stage: Stage) -> None:
    """Validate the full-site run tree without probing or acquiring any lock.

    This intentionally does not call ``FULL.check_run()``.  The preflight runs
    while this controller already holds the shared 30run lock; path validation
    must never open that inode and request an exclusive flock for itself.
    """

    run = stage.root
    if run.is_symlink() or run.resolve() != run or not run.is_dir():
        raise PreconditionError("full-site root is not the verified real directory")
    links: dict[tuple[int, int], tuple[int, int]] = {}
    for path in run.rglob("*"):
        if path.is_symlink():
            raise PreconditionError(f"symlink in full-site run: {path}")
        info = path.stat()
        if info.st_uid != os.getuid():
            raise PreconditionError(f"foreign-owned full-site run path: {path}")
        if path.is_file():
            key = (info.st_dev, info.st_ino)
            count, total = links.get(key, (0, info.st_nlink))
            links[key] = count + 1, total
    if any(count != total for count, total in links.values()):
        raise PreconditionError("hard link from full-site run to an external path")


def _preflight_full_inputs(stage: Stage) -> None:
    _validate_full_run_paths(stage)
    prep = FULL.load_pinned(
        OLD_RUN / "inputs/prepare.py", "_parallel_4dtv_full_prepare_verify"
    )
    numpy = prep.np
    for sg in SGS:
        inputs = prep.load_inputs(sg)
        target = stage.paths.inputs / f"{sg}.full"
        marker = Path(f"{target}.prepared.json")
        if marker.is_symlink() or not marker.is_file():
            raise PreconditionError(f"full input is not prepared: {target}")
        FULL.verify_prepared(prep, inputs, target)
    subset = FULL.verify_subset(
        stage.paths.inputs / "A.full", OLD_RUN / "inputs/A.20000.r1", numpy
    )
    subset_record = stage.paths.inputs / "A.subset_check.json"
    if subset_record.is_symlink() or not subset_record.is_file():
        raise PreconditionError("full subset check record is missing")
    if json.loads(subset_record.read_text()) != subset:
        raise PreconditionError("prior full subset comparison changed")
    if not Path("/usr/bin/time").is_file():
        raise PreconditionError("required /usr/bin/time is missing")
    _check_sources(stage)


def _preflight_inputs(stage: Stage) -> None:
    if stage.name == "gradient":
        _preflight_gradient_inputs(stage)
    elif stage.name == "full":
        _preflight_full_inputs(stage)
    else:
        raise PreconditionError(f"unknown stage: {stage.name}")


def _verify_existing_trees(
    stage: Stage, state: Mapping[str, Any]
) -> Counter[str]:
    """Verify every recorded completed tree without changing state or locking."""

    if state.get("schema") != stage.driver.STATE_SCHEMA:
        raise PreconditionError(f"state schema is {state.get('schema')!r}")
    if str(state.get("run_dir")) != str(stage.paths.run_dir):
        raise PreconditionError("state run directory differs")
    if state.get("failures"):
        raise PreconditionError(
            f"existing failure requires review: {state['failures'][0].get('message')}"
        )
    if state.get("prepare", {}).get("status") != "done":
        raise PreconditionError(
            f"preparation is not complete: {state.get('prepare', {}).get('status')!r}"
        )
    tasks = state.get("tasks")
    expected = expected_labels(stage.name)
    if not isinstance(tasks, dict) or set(tasks) != expected:
        raise PreconditionError("state task labels differ from the old contract")

    counts: Counter[str] = Counter()
    for task in stage.tasks:
        entry = tasks[task.label]
        if not isinstance(entry, dict):
            raise PreconditionError(f"{task.label}: state entry is not an object")
        status = entry.get("status")
        if status == "done":
            _verify_task_done(stage, task, entry)
        elif status == "pending":
            if (
                task.output_path(stage.paths).exists()
                or task.ok_path(stage.paths).exists()
            ):
                raise PreconditionError(f"{task.label}: pending with existing output")
            if stage.timing and (stage.paths.logs / f"{task.label}.time.txt").exists():
                raise PreconditionError(
                    f"{task.label}: pending with existing timing file"
                )
        elif status != "running":
            raise PreconditionError(
                f"{task.label}: unexpected state status {status!r}"
            )
        counts[status] += 1

    completion = _completion_path(stage)
    if completion.is_symlink():
        raise PreconditionError(f"completion manifest is a symlink: {completion}")
    if completion.exists():
        if counts["done"] != len(stage.tasks):
            raise PreconditionError(
                "completion record exists while tasks are not all done"
            )
        outcome = (
            _gradient_completion_outcome(stage)
            if stage.name == "gradient"
            else _full_completion_outcome(stage)
        )
        try:
            _verify_manifest_record(completion, outcome)
        except ParallelTaskFailed as exc:
            raise PreconditionError(str(exc)) from exc
    return counts


def _verify_inputs(stage_name: str) -> int:
    """Read-only pre-handover verification of inputs and completed trees."""

    stage = build_stage(stage_name)
    print("mode=verify-inputs")
    print(f"stage={stage.name}")
    print(f"root={stage.root}")
    print(f"unit={stage.unit}")
    print("read_only=true")
    print("no_files_no_locks_no_signals_no_jobs=true")
    _stage_root_is_real(stage)
    _check_sources(stage)
    print("source_hashes=ok")
    print(f"controller_script_sha256={SCRIPT_SHA256}")
    state = stage.driver.load_state(stage.paths)
    if state is None:
        raise PreconditionError("stage checkpoint is missing")
    counts = _verify_existing_trees(stage, state)
    print(
        "state_tasks="
        + ",".join(f"{status}={counts[status]}" for status in sorted(counts))
    )
    print(f"completed_trees_verified={counts['done']}")
    completion = _completion_path(stage)
    print(
        f"completion={'verified' if completion.exists() else 'absent'}"
    )
    _preflight_inputs(stage)
    print("inputs_ok=true")
    print("locks=not_probed_during_verify_inputs")
    print("verify_inputs=ok")
    return 0


def _resource_is_newer(candidate: Any, current: Any) -> bool:
    if not isinstance(candidate, dict):
        return False
    if not isinstance(current, dict):
        return True
    return str(candidate.get("timestamp") or "") >= str(
        current.get("timestamp") or ""
    )


def _merge_failure_records(merged: dict[str, Any], incoming: Sequence[Any]) -> None:
    failures = merged.setdefault("failures", [])
    known = {
        (item.get("kind"), item.get("key"))
        for item in failures
        if isinstance(item, dict)
    }
    for item in incoming:
        if not isinstance(item, dict):
            continue
        kind, key = item.get("kind"), item.get("key")
        if kind is None or key is None or (kind, key) in known:
            continue
        clone = copy.deepcopy(item)
        clone["id"] = f"{kind}:{key}:{len(failures) + 1}"
        failures.append(clone)
        known.add((kind, key))


def merge_target_state(
    current: Mapping[str, Any],
    label: str,
    entry: Mapping[str, Any],
    failures: Sequence[Mapping[str, Any]] = (),
    last_resource: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Merge one task snapshot without replacing unrelated checkpoint entries."""

    tasks = current.get("tasks")
    if not isinstance(tasks, dict) or label not in tasks:
        raise PreconditionError(f"checkpoint has no task entry for {label}")
    if tasks[label].get("status") == "done" and entry.get("status") != "done":
        raise PreconditionError(f"refusing to replace a done task: {label}")
    merged = copy.deepcopy(dict(current))
    merged["tasks"][label] = copy.deepcopy(dict(entry))
    if entry.get("status") == "done":
        merged["failures"] = [
            item
            for item in merged.get("failures", [])
            if not (
                isinstance(item, dict)
                and item.get("kind") == "task"
                and item.get("key") == label
            )
        ]
    else:
        _merge_failure_records(merged, failures)
    if last_resource is not None and _resource_is_newer(
        last_resource, merged.get("last_resource")
    ):
        merged["last_resource"] = copy.deepcopy(dict(last_resource))
    for other, original in tasks.items():
        if other != label and merged["tasks"][other] != original:
            raise RuntimeError(f"checkpoint merge touched unrelated task {other}")
    return merged


def _apply_worker_state(
    stage: Stage,
    task: Any,
    *,
    entry: Mapping[str, Any] | None,
    failures: Sequence[Mapping[str, Any]],
    last_resource: Mapping[str, Any] | None,
    ok: bool,
    message: str | None = None,
) -> dict[str, Any]:
    """Aggregate one accepted or failed worker result with the single writer lock."""

    with _aggregate_lock(stage):
        current = stage.driver.load_state(stage.paths)
        if current is None:
            raise PreconditionError("stage checkpoint disappeared")
        if task.label not in current.get("tasks", {}):
            raise PreconditionError(f"stage checkpoint lacks {task.label}")
        old_entry = current["tasks"][task.label]
        if entry is None:
            entry = copy.deepcopy(old_entry)
        if ok:
            if entry.get("status") != "done":
                raise PreconditionError(
                    f"{task.label}: worker reported success without a done state"
                )
            merged = merge_target_state(
                current,
                task.label,
                entry,
                failures=(),
                last_resource=last_resource,
            )
        else:
            sanitized = copy.deepcopy(dict(entry))
            if old_entry.get("status") == "done":
                # Preserve an already verified tree, but leave a blocking failure
                # for this run so no completion record can be written from it.
                merged = merge_target_state(
                    current,
                    task.label,
                    old_entry,
                    failures=(),
                    last_resource=last_resource,
                )
                reason = message or f"{task.label}: worker failed after completion"
                _merge_failure_records(
                    merged,
                    [
                        {
                            "kind": "parallel_worker",
                            "key": task.label,
                            "message": reason,
                        }
                    ],
                )
            else:
                sanitized["status"] = "failed"
                sanitized["failure"] = message or "parallel worker failed"
                incoming = [
                    item
                    for item in failures
                    if isinstance(item, dict)
                    and item.get("kind") == "task"
                    and item.get("key") == task.label
                ]
                merged = merge_target_state(
                    current,
                    task.label,
                    sanitized,
                    failures=incoming,
                    last_resource=last_resource,
                )
                if not any(
                    isinstance(item, dict)
                    and item.get("kind") == "task"
                    and item.get("key") == task.label
                    for item in merged.get("failures", [])
                ):
                    _merge_failure_records(
                        merged,
                        [
                            {
                                "kind": "task",
                                "key": task.label,
                                "message": message or "parallel worker failed",
                            }
                        ],
                    )
        stage.driver.save_state(stage.paths, merged)
        return merged


def _verify_task_done(
    stage: Stage,
    task: Any,
    entry: Mapping[str, Any],
    *,
    verify_hashes: bool = True,
) -> None:
    if entry.get("status") != "done":
        raise PreconditionError(f"{task.label}: private state is not done")
    tree, marker_path = task.output_path(stage.paths), task.ok_path(stage.paths)
    if not tree.is_file() or not marker_path.is_file():
        raise PreconditionError(f"{task.label}: tree or marker is missing")
    marker = json.loads(marker_path.read_text())
    digest = _sha256_driver(stage.driver)
    if (
        marker.get("label") != task.label
        or marker.get("exit_code") != 0
        or marker.get("input", {}).get("path") != str(task.input_path)
        or marker.get("output", {}).get("path") != str(tree)
    ):
        raise PreconditionError(f"{task.label}: completed provenance mismatch")
    if verify_hashes:
        if (
            marker.get("input", {}).get("sha256") != digest(task.input_path)
            or marker.get("output", {}).get("sha256") != digest(tree)
        ):
            raise PreconditionError(f"{task.label}: completed hash mismatch")
    attempt = entry.get("last_attempt")
    if not attempt:
        raise PreconditionError(f"{task.label}: missing attempt")
    temporary = stage.driver.attempt_paths(stage.paths, task.label, attempt)[
        "tmp_output"
    ]
    if temporary.exists():
        if verify_hashes:
            if digest(temporary) != digest(tree):
                raise PreconditionError(f"{task.label}: temporary output mismatch")
    if entry.get("output_sha256") is not None:
        if verify_hashes and entry["output_sha256"] != digest(tree):
            raise PreconditionError(f"{task.label}: state output hash differs")


def _load_private_state(stage: Stage, path: Path) -> dict[str, Any]:
    try:
        state = json.loads(Path(path).read_text())
    except Exception as exc:
        raise PreconditionError(f"worker state is unreadable: {exc}") from exc
    if not isinstance(state, dict):
        raise PreconditionError("worker state is not an object")
    if state.get("schema") != stage.driver.STATE_SCHEMA:
        raise PreconditionError("worker state schema differs")
    if str(state.get("run_dir")) != str(stage.paths.run_dir):
        raise PreconditionError("worker state run_dir differs")
    if not isinstance(state.get("tasks"), dict):
        raise PreconditionError("worker state lacks task entries")
    return state


def _write_private_state(driver: types.ModuleType, path: Path, state: Mapping[str, Any]) -> None:
    driver.atomic_write_json(path, state)


def _spawn_worker(
    stage: Stage, task: Any, state_path: Path, log_path: Path
) -> Any:
    environment = os.environ.copy()
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    environment["OMP_NUM_THREADS"] = "1"
    environment["OPENBLAS_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["NUMEXPR_NUM_THREADS"] = "1"
    command = [
        sys.executable,
        "-B",
        "-u",
        str(SCRIPT_PATH),
        "--_worker",
        "--stage",
        stage.name,
        "--task",
        task.label,
        "--state-file",
        str(state_path),
    ]
    with log_path.open("xb") as log:
        return subprocess.Popen(
            command,
            cwd=str(stage.root),
            env=environment,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=True,
            close_fds=True,
        )


def _launch_worker(
    stage: Stage,
    task: Any,
    snapshot: Mapping[str, Any],
    worker_dir: Path,
    sequence: int,
) -> WorkerHandle:
    state_path = worker_dir / f"worker-{sequence}.state.json"
    log_path = worker_dir / f"worker-{sequence}.log"
    if task.output_path(stage.paths).exists() or task.ok_path(stage.paths).exists():
        raise PreconditionError(f"{task.label}: output appeared before launch")
    if stage.timing and (stage.paths.logs / f"{task.label}.time.txt").exists():
        raise PreconditionError(f"{task.label}: timing file appeared before launch")
    _write_private_state(stage.driver, state_path, snapshot)
    process = _spawn_worker(stage, task, state_path, log_path)
    return WorkerHandle(task=task, process=process, state_path=state_path, log_path=log_path)


def _log_tail(path: Path, limit: int = 3000) -> str:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except Exception:
        return ""
    return text[-limit:]


def _collect_worker(stage: Stage, handle: WorkerHandle) -> bool:
    """Merge one exited worker's isolated state; return success."""

    task = handle.task
    exit_code = handle.process.returncode
    worker_state: dict[str, Any] | None = None
    state_error: str | None = None
    try:
        worker_state = _load_private_state(stage, handle.state_path)
    except Exception as exc:
        state_error = str(exc)

    entry = None
    failures: Sequence[Mapping[str, Any]] = ()
    last_resource = None
    if worker_state is not None:
        entry = worker_state.get("tasks", {}).get(task.label)
        failures = worker_state.get("failures", ())
        last_resource = worker_state.get("last_resource")

    done_verified = False
    if entry is not None:
        try:
            _verify_task_done(stage, task, entry)
            done_verified = True
        except Exception:
            done_verified = False

    if done_verified:
        _apply_worker_state(
            stage,
            task,
            entry=entry,
            failures=(),
            last_resource=last_resource,
            ok=True,
        )
        if exit_code != 0:
            _apply_worker_state(
                stage,
                task,
                entry=entry,
                failures=(),
                last_resource=last_resource,
                ok=False,
                message=f"{task.label}: worker exited {exit_code} after completion",
            )
            print(
                f"ERROR {task.label}: worker exited {exit_code} after completion",
                file=sys.stderr,
            )
            return False
        return True

    message = (
        f"{task.label}: worker exited {exit_code}"
        + (f"; {state_error}" if state_error else "")
        + (
            f"; state={entry.get('status')!r}"
            if isinstance(entry, dict)
            else "; no isolated state"
        )
    )
    _apply_worker_state(
        stage,
        task,
        entry=entry,
        failures=failures,
        last_resource=last_resource,
        ok=False,
        message=message,
    )
    tail = _log_tail(handle.log_path)
    if tail:
        print(tail, file=sys.stderr, end="" if tail.endswith("\n") else "\n")
    print(f"ERROR {message}", file=sys.stderr)
    return False


def _run_workers(stage: Stage, pending: Sequence[Any]) -> None:
    """Keep four gradient or three full isolated workers active at once."""

    queue = deque(pending)
    running: dict[str, WorkerHandle] = {}
    sequence = 0
    failure: str | None = None
    interrupted = False
    max_workers = MAX_WORKERS_BY_STAGE[stage.name]
    with tempfile.TemporaryDirectory(prefix=f"parallel_4dtv_{stage.name}_") as tmp:
        worker_dir = Path(tmp)
        while queue or running:
            while (
                queue
                and len(running) < max_workers
                and failure is None
                and not _STOP_REQUESTED
            ):
                task = queue.popleft()
                try:
                    snapshot = stage.driver.load_state(stage.paths)
                    if snapshot is None:
                        raise PreconditionError("stage checkpoint disappeared")
                    if snapshot.get("tasks", {}).get(task.label, {}).get("status") != "pending":
                        raise PreconditionError(
                            f"{task.label}: state is no longer pending"
                        )
                    if (
                        task.output_path(stage.paths).exists()
                        or task.ok_path(stage.paths).exists()
                    ):
                        raise PreconditionError(
                            f"{task.label}: output appeared before launch"
                        )
                    handle = _launch_worker(
                        stage, task, copy.deepcopy(snapshot), worker_dir, sequence
                    )
                except Exception as exc:
                    message = f"{task.label}: launch failed: {exc}"
                    try:
                        _apply_worker_state(
                            stage,
                            task,
                            entry=None,
                            failures=(),
                            last_resource=None,
                            ok=False,
                            message=message,
                        )
                    except Exception as apply_exc:
                        message += f"; failure state not recorded: {apply_exc}"
                    failure = message
                    print(f"ERROR {message}", file=sys.stderr)
                    queue.clear()
                    break
                sequence += 1
                running[task.label] = handle
            if _STOP_REQUESTED and failure is None:
                interrupted = True

            finished = [
                label
                for label, handle in running.items()
                if handle.process.poll() is not None
            ]
            for label in finished:
                handle = running.pop(label)
                try:
                    accepted = _collect_worker(stage, handle)
                except Exception as exc:
                    accepted = False
                    message = f"{label}: result collection failed: {exc}"
                    if failure is None:
                        failure = message
                    print(f"ERROR {message}", file=sys.stderr)
                if not accepted and failure is None:
                    failure = f"{label}: isolated worker failed"
            if not running:
                if failure is not None:
                    queue.clear()
                    break
                if interrupted and queue:
                    break
            if queue or running:
                time.sleep(WORKER_POLL_SECONDS)
    if failure is not None:
        raise ParallelTaskFailed(failure)
    if interrupted and queue:
        raise ParallelStopped("stop requested before all pending tasks were launched")


def _validate_all_done(stage: Stage, state: Mapping[str, Any]) -> None:
    if state.get("failures"):
        raise ParallelTaskFailed(
            f"completion blocked by failure: {state['failures'][0].get('message')}"
        )
    if state.get("prepare", {}).get("status") != "done":
        raise ParallelTaskFailed("completion blocked: preparation is not done")
    if set(state.get("tasks", {})) != expected_labels(stage.name):
        raise ParallelTaskFailed("completion blocked by task-label mismatch")
    if any(
        state["tasks"][task.label].get("status") != "done"
        for task in stage.tasks
    ):
        raise ParallelTaskFailed("completion blocked: not all tasks are done")
    RESUME.audit_tasks(
        stage.driver, stage.paths, stage.tasks, state, verify_hashes=True
    )
    for task in stage.tasks:
        marker = json.loads(task.ok_path(stage.paths).read_text())
        if marker.get("input", {}).get("path") != str(task.input_path):
            raise ParallelTaskFailed(f"{task.label}: completion input path mismatch")
        if marker.get("output", {}).get("path") != str(task.output_path(stage.paths)):
            raise ParallelTaskFailed(f"{task.label}: completion output path mismatch")


def _fsync_directory(path: Path) -> None:
    descriptor = os.open(
        path,
        os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_CLOEXEC", 0),
    )
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _gradient_completion_outcome(stage: Stage) -> dict[str, Any]:
    return {
        "schema": 1,
        "status": "trees_complete",
        "assessment": "pending",
        "tree_count": 27,
        "output_sha256": {
            task.label: _digest(task.output_path(stage.paths))
            for task in stage.tasks
        },
    }


def _full_completion_outcome(stage: Stage) -> dict[str, Any]:
    return {
        "status": "trees_complete",
        "assessment": "pending",
        "output_sha256": {
            task.label: _digest(task.output_path(stage.paths))
            for task in stage.tasks
        },
    }


def _verify_manifest_record(target: Path, expected: Mapping[str, Any]) -> None:
    if not target.is_file() or target.is_symlink():
        raise ParallelTaskFailed(f"completion manifest is missing or unsafe: {target}")
    try:
        actual = json.loads(target.read_text())
    except (OSError, ValueError) as exc:
        raise ParallelTaskFailed(f"completion manifest is unreadable: {target}") from exc
    if actual != expected:
        raise ParallelTaskFailed(f"completion manifest is incomplete: {target}")


def _link_manifest_exclusive(
    source: Path, target: Path, expected: Mapping[str, Any]
) -> bool:
    """Atomically publish a fully written JSON file without overwriting it."""

    if target.is_symlink():
        raise ParallelTaskFailed(f"completion manifest is a symlink: {target}")
    if target.exists():
        _verify_manifest_record(target, expected)
        return False
    if source.is_symlink() or not source.is_file():
        raise ParallelTaskFailed(
            f"temporary completion manifest is missing or unsafe: {source}"
        )
    try:
        os.link(source, target)
    except FileExistsError:
        _verify_manifest_record(target, expected)
        return False
    _fsync_directory(target.parent)
    _verify_manifest_record(target, expected)
    return True


def _write_full_completion(stage: Stage, state: Mapping[str, Any]) -> None:
    if state.get("failures"):
        raise ParallelTaskFailed("cannot record completion while failures exist")
    if len(stage.tasks) != 3 or any(
        state["tasks"][task.label].get("status") != "done" for task in stage.tasks
    ):
        raise ParallelTaskFailed(
            "cannot record completion without three completed full-site trees"
        )
    RESUME.audit_tasks(
        stage.driver, stage.paths, stage.tasks, state, verify_hashes=True
    )
    outcome = _full_completion_outcome(stage)
    target = _completion_path(stage)
    if target.is_symlink():
        raise ParallelTaskFailed(f"completion manifest is a symlink: {target}")
    if target.exists():
        _verify_manifest_record(target, outcome)
        return
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{target.name}.tmp-", dir=target.parent
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            descriptor = -1
            json.dump(outcome, handle, sort_keys=True, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        _link_manifest_exclusive(temporary, target, outcome)
    finally:
        if descriptor != -1:
            os.close(descriptor)
        try:
            temporary.unlink()
        except FileNotFoundError:
            pass
        _fsync_directory(target.parent)


def _write_gradient_completion(stage: Stage, state: Mapping[str, Any]) -> None:
    target = _completion_path(stage)
    with tempfile.TemporaryDirectory(
        prefix=".parallel-manifest-", dir=stage.paths.state_dir
    ) as temporary_directory:
        temporary_state_dir = Path(temporary_directory)
        temporary_paths = types.SimpleNamespace(
            state_dir=temporary_state_dir,
            trees=stage.paths.trees,
            tmp=stage.paths.tmp,
            logs=stage.paths.logs,
        )
        RESUME.write_trees_complete(
            stage.driver, temporary_paths, stage.tasks, state
        )
        temporary_manifest = temporary_state_dir / "trees_complete.json"
        outcome = _gradient_completion_outcome(stage)
        _verify_manifest_record(temporary_manifest, outcome)
        _link_manifest_exclusive(temporary_manifest, target, outcome)
    _fsync_directory(target.parent)


def _finalize(stage: Stage, state: Mapping[str, Any]) -> None:
    _check_sources(stage)
    with _aggregate_lock(stage):
        current = stage.driver.load_state(stage.paths)
        if current is None:
            raise PreconditionError("stage checkpoint is missing at completion")
        _validate_all_done(stage, current)
        if stage.name == "gradient":
            _write_gradient_completion(stage, current)
            outcome = _gradient_completion_outcome(stage)
        else:
            _write_full_completion(stage, current)
            outcome = _full_completion_outcome(stage)
        _verify_manifest_record(_completion_path(stage), outcome)


def execute(stage_name: str) -> int:
    global _STOP_REQUESTED
    _STOP_REQUESTED = False
    _lower_priority()
    _install_signal_handlers()
    stage = build_stage(stage_name)
    _verify_stage_idle(stage)
    descriptors = _acquire_stage_locks(stage)
    try:
        _verify_stage_idle(stage)
        _stage_root_is_real(stage)
        _check_sources(stage)
        state = stage.driver.load_state(stage.paths)
        if state is None:
            raise PreconditionError("stage checkpoint is missing")
        _preflight_common(stage, state)
        _preflight_inputs(stage)
        _record_controller_run(stage)
        pending = [
            task
            for task in stage.tasks
            if state["tasks"][task.label].get("status") == "pending"
        ]
        if not pending:
            _finalize(stage, state)
            print(f"COMPLETE {stage.name}: no pending tasks; completion record verified")
            return 0
        print(
            f"START {stage.name}: pending={len(pending)} service={stage.unit}",
            flush=True,
        )
        _run_workers(stage, pending)
        final_state = stage.driver.load_state(stage.paths)
        if final_state is None:
            raise ParallelTaskFailed("stage checkpoint disappeared")
        _finalize(stage, final_state)
        print(f"COMPLETE {stage.name}: exact tree set verified", flush=True)
        return 0
    finally:
        for descriptor in reversed(descriptors):
            os.close(descriptor)


def _worker_main(stage_name: str, task_label: str, state_path: Path) -> int:
    stage = build_stage(stage_name)
    state = _load_private_state(stage, state_path)
    if state.get("failures"):
        raise PreconditionError("worker snapshot contains failures")
    task = next((task for task in stage.tasks if task.label == task_label), None)
    if task is None:
        raise PreconditionError(f"worker task label is unknown: {task_label}")
    entry = stage.driver.ensure_task_state(state, task)
    if entry.get("status") != "pending":
        raise PreconditionError(f"worker task is not pending: {task_label}")
    if task.output_path(stage.paths).exists() or task.ok_path(stage.paths).exists():
        raise PreconditionError(f"worker task already has output: {task_label}")
    if stage.timing and (stage.paths.logs / f"{task.label}.time.txt").exists():
        raise PreconditionError(f"worker timing file already exists: {task_label}")
    logger = stage.driver.RunLogger(stage.paths)
    original_save = stage.driver.save_state

    def save_isolated(_paths: Any, isolated_state: dict[str, Any]) -> None:
        isolated_state["updated_at"] = stage.driver.utc_now()
        isolated_state["phase"] = stage.driver.compute_phase(isolated_state)
        isolated_state["run_dir"] = str(stage.paths.run_dir)
        stage.driver.atomic_write_json(state_path, isolated_state)

    stage.driver.save_state = save_isolated
    try:
        _apply_global_gate_policy(stage.driver)
        admission_sampler = _make_global_admission_sampler(stage.driver)
        stage.driver.gate(stage.paths, state, logger, sampler=admission_sampler)
        if stage.timing:
            timing = stage.paths.logs / f"{task.label}.time.txt"
            fasttree_argv = (
                "/usr/bin/time",
                "-v",
                "-o",
                str(timing),
                str(stage.driver.FASTTREE),
            )
            stage.driver.execute_task(
                stage.paths, task, state, logger, fasttree_argv=fasttree_argv
            )
        else:
            stage.driver.execute_task(stage.paths, task, state, logger)
    finally:
        stage.driver.save_state = original_save
    return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Parallel v4 4DTv FastTree controller; --execute is required for "
            "tasks, otherwise only read-only state is reported."
        ),
        allow_abbrev=False,
    )
    parser.add_argument("--stage", choices=("gradient", "full"), required=True)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--verify-inputs", action="store_true")
    parser.add_argument("--_worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--task", help=argparse.SUPPRESS)
    parser.add_argument("--state-file", type=Path, help=argparse.SUPPRESS)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    modes = (args.execute, args.dry_run, args.verify_inputs)
    if sum(modes) > 1:
        parser.error(
            "--execute, --dry-run and --verify-inputs are mutually exclusive"
        )
    if args._worker:
        if args.verify_inputs:
            parser.error("internal worker does not accept --verify-inputs")
        if args.task is None or args.state_file is None:
            parser.error("internal worker requires --task and --state-file")
        try:
            return _worker_main(args.stage, args.task, args.state_file)
        except ParallelTaskFailed as exc:
            print(f"ERROR {exc}", file=sys.stderr)
            return EXIT_TASK_FAILED
        except PreconditionError as exc:
            print(f"ERROR {exc}", file=sys.stderr)
            return EXIT_PRECONDITION
        except Exception as exc:
            print(f"ERROR {type(exc).__name__}: {exc}", file=sys.stderr)
            return EXIT_ERROR
    try:
        if args.verify_inputs:
            return _verify_inputs(args.stage)
        if args.execute:
            return execute(args.stage)
        return _dry_run(args.stage)
    except LockBusy as exc:
        print(f"ERROR {exc}", file=sys.stderr)
        return EXIT_LOCK_BUSY
    except PreconditionError as exc:
        print(f"ERROR {exc}", file=sys.stderr)
        return EXIT_PRECONDITION
    except ParallelTaskFailed as exc:
        print(f"ERROR {exc}", file=sys.stderr)
        return EXIT_TASK_FAILED
    except ParallelStopped as exc:
        print(f"ERROR {exc}", file=sys.stderr)
        return EXIT_STOPPED
    except KeyboardInterrupt:
        print("ERROR interrupted", file=sys.stderr)
        return EXIT_STOPPED
    except Exception as exc:
        print(f"ERROR {type(exc).__name__}: {exc}", file=sys.stderr)
        return EXIT_ERROR


if __name__ == "__main__":
    raise SystemExit(main())
