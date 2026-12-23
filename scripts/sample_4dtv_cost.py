#!/usr/bin/env python3
"""Read-only CPU/RSS sampler for live 4DTv FastTree and IQ-TREE3 jobs.

Only /proc/<pid>/stat, /proc/<pid>/status, and /proc/<pid>/cmdline are read.
The sampler never signals or otherwise changes a process, its arguments, or
its environment.  It selects only the invoking user's FastTreeMP processes
with -out under 47run/48run and iqtree3 processes with --prefix under 54run.
Sampling continues while either original 47/48 driver is alive, even through
idle task gates and after 54 finishes.  After both drivers and all targets are
gone, three consecutive empty samples are taken before stopping.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import os
from pathlib import Path
import re
import sys
import time

BASE = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
FASTTREE_ROOTS = {
    "47": BASE / "47run_v4_fasttree_gradient",
    "48": BASE / "48run_v4_fasttree_full",
}
IQTREE_ROOTS = {"54": BASE / "54run_v4_iqtree3_pilot"}
DRIVER_SCRIPTS = {
    "47": Path("/data/home/tusr1/git/script/scripts/fasttree_4dtv_resume.py"),
    "48": Path("/data/home/tusr1/git/script/scripts/fasttree_4dtv_full.py"),
}
INTERVAL_SECONDS = 60.0
MAX_SECONDS = 10 * 24 * 60 * 60
ALL_GONE_GRACE_SAMPLES = 3
CLK_TCK = os.sysconf("SC_CLK_TCK")
_ATTEMPT_SUFFIX = re.compile(r"\.\d{8}T\d{6}Z-\d+-[0-9a-fA-F]+$")

TSV_FIELDS = (
    "timestamp_utc", "run", "tree", "pid", "starttime_ticks", "threads",
    "utime_ticks", "stime_ticks", "cpu_ticks", "cpu_seconds",
    "delta_cpu_seconds", "vmhwm_kb", "status",
)
LOWER_BOUND_NOTE = (
    "# lower bound only: CPU seconds and VmHWM are read-time values; CPU used "
    "after the last successful read and peak RSS between samples are not "
    "captured; blank delta means first sample for this PID/starttime."
)


@dataclass(frozen=True)
class StatSample:
    pid: int
    comm: str
    state: str
    utime_ticks: int
    stime_ticks: int
    starttime_ticks: int


@dataclass(frozen=True)
class Target:
    pid: int
    starttime_ticks: int
    run: str
    tree: str


@dataclass(frozen=True)
class Driver:
    pid: int
    starttime_ticks: int
    run: str


def utc_timestamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def parse_stat(raw: str) -> StatSample:
    """Parse /proc/<pid>/stat, including command names with spaces/parentheses."""
    left = raw.find("(")
    right = raw.rfind(")")
    if left < 0 or right <= left:
        raise ValueError("malformed proc stat")
    fields = raw[right + 2:].split()
    # fields[0] is state (field 3); utime/stime/starttime are fields 14/15/22.
    if len(fields) < 20:
        raise ValueError("short proc stat")
    return StatSample(
        pid=int(raw[:left]),
        comm=raw[left + 1:right],
        state=fields[0],
        utime_ticks=int(fields[11]),
        stime_ticks=int(fields[12]),
        starttime_ticks=int(fields[19]),
    )


def read_status(path: Path) -> tuple[int, int | None]:
    values = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        key, separator, value = line.partition(":")
        if separator:
            values[key] = value.strip()
    if "Threads" not in values:
        raise ValueError("Threads missing from proc status")
    threads = int(values["Threads"])
    vmhwm = None
    if values.get("VmHWM"):
        vmhwm = int(values["VmHWM"].split()[0])
    return threads, vmhwm


def _option_value(argv: list[str], option: str) -> str | None:
    prefix = option + "="
    for index, arg in enumerate(argv):
        if arg == option:
            return argv[index + 1] if index + 1 < len(argv) else None
        if arg.startswith(prefix):
            return arg[len(prefix):]
    return None


def _inside(path: Path, root: Path) -> bool:
    if not path.is_absolute():
        return False
    try:
        return path.resolve(strict=False).is_relative_to(root.resolve(strict=False))
    except OSError:
        return False


def tree_name_from_output(path: Path) -> str:
    name = path.name
    if name.endswith(".nwk"):
        name = name[:-4]
    return _ATTEMPT_SUFFIX.sub("", name)


def identify_target(
    argv: list[str],
    stat: StatSample,
    fasttree_roots: dict[str, Path] = FASTTREE_ROOTS,
    iqtree_roots: dict[str, Path] = IQTREE_ROOTS,
) -> Target | None:
    common = stat.comm.lower()
    executable = Path(argv[0]).name.lower() if argv else common
    if executable.startswith("fasttree") or common.startswith("fasttree"):
        output = _option_value(argv, "-out")
        if not output:
            return None
        path = Path(output)
        for run, root in fasttree_roots.items():
            if _inside(path, root):
                return Target(stat.pid, stat.starttime_ticks, run,
                              tree_name_from_output(path))
        return None
    if executable.startswith("iqtree3") or common.startswith("iqtree3"):
        prefix = _option_value(argv, "--prefix")
        if not prefix:
            return None
        path = Path(prefix)
        for run, root in iqtree_roots.items():
            if _inside(path, root):
                return Target(stat.pid, stat.starttime_ticks, run, path.name)
    return None


def scan_targets(
    proc_root: Path = Path("/proc"),
    uid: int | None = None,
    fasttree_roots: dict[str, Path] = FASTTREE_ROOTS,
    iqtree_roots: dict[str, Path] = IQTREE_ROOTS,
) -> list[Target]:
    uid = os.getuid() if uid is None else uid
    targets = []
    try:
        entries = list(proc_root.iterdir())
    except (FileNotFoundError, PermissionError, ProcessLookupError):
        return targets
    for proc_dir in entries:
        if not proc_dir.name.isdigit():
            continue
        try:
            if proc_dir.stat().st_uid != uid:
                continue
            stat = parse_stat((proc_dir / "stat").read_text(
                encoding="utf-8", errors="replace"))
        except (FileNotFoundError, PermissionError, ProcessLookupError, ValueError):
            continue
        if stat.state in ("Z", "X"):
            continue
        try:
            raw = (proc_dir / "cmdline").read_bytes()
        except (FileNotFoundError, PermissionError, ProcessLookupError):
            continue
        argv = [os.fsdecode(part) for part in raw.split(b"\0") if part]
        if not argv:
            continue
        target = identify_target(argv, stat, fasttree_roots, iqtree_roots)
        if target is not None:
            targets.append(target)
    targets.sort(key=lambda item: (item.run, item.tree, item.pid,
                                   item.starttime_ticks))
    return targets


def scan_drivers(
    proc_root: Path = Path("/proc"),
    uid: int | None = None,
    driver_scripts: dict[str, Path] = DRIVER_SCRIPTS,
) -> list[Driver]:
    uid = os.getuid() if uid is None else uid
    scripts = {str(path): run for run, path in driver_scripts.items()}
    drivers = []
    try:
        entries = list(proc_root.iterdir())
    except (FileNotFoundError, PermissionError, ProcessLookupError):
        return drivers
    for proc_dir in entries:
        if not proc_dir.name.isdigit():
            continue
        try:
            if proc_dir.stat().st_uid != uid:
                continue
            stat = parse_stat((proc_dir / "stat").read_text(
                encoding="utf-8", errors="replace"))
        except (FileNotFoundError, PermissionError, ProcessLookupError, ValueError):
            continue
        if stat.state in ("Z", "X"):
            continue
        try:
            raw = (proc_dir / "cmdline").read_bytes()
        except (FileNotFoundError, PermissionError, ProcessLookupError):
            continue
        argv = [os.fsdecode(part) for part in raw.split(b"\0") if part]
        if not argv or "--execute" not in argv:
            continue
        executable = Path(argv[0]).name.lower()
        if not (executable.startswith("python") or stat.comm.lower().startswith("python")):
            continue
        for arg in argv:
            if arg in scripts:
                drivers.append(Driver(stat.pid, stat.starttime_ticks, scripts[arg]))
                break
    drivers.sort(key=lambda item: (item.run, item.pid, item.starttime_ticks))
    return drivers


def read_target(proc_root: Path, target: Target) -> tuple[StatSample, int, int | None]:
    proc_dir = proc_root / str(target.pid)
    stat = parse_stat((proc_dir / "stat").read_text(encoding="utf-8",
                                                     errors="replace"))
    if (stat.pid != target.pid
            or stat.starttime_ticks != target.starttime_ticks
            or stat.state in ("Z", "X")):
        raise ProcessLookupError(f"process {target.pid} exited or was reused")
    threads, vmhwm = read_status(proc_dir / "status")
    return stat, threads, vmhwm


def _cell(value) -> str:
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def _error_row(target: Target, timestamp: str, status: str) -> tuple[str, ...]:
    return (timestamp, target.run, _cell(target.tree), str(target.pid),
            str(target.starttime_ticks), "", "", "", "", "", "", "", status)


def sample_once(
    proc_root: Path = Path("/proc"),
    uid: int | None = None,
    previous: dict[tuple[int, int], int] | None = None,
    clk_tck: int = CLK_TCK,
    timestamp: str | None = None,
    fasttree_roots: dict[str, Path] = FASTTREE_ROOTS,
    iqtree_roots: dict[str, Path] = IQTREE_ROOTS,
) -> tuple[list[tuple[str, ...]], dict[tuple[int, int], int]]:
    previous = {} if previous is None else previous
    timestamp = timestamp or utc_timestamp()
    rows = []
    current = {}
    for target in scan_targets(proc_root, uid, fasttree_roots, iqtree_roots):
        try:
            stat, threads, vmhwm = read_target(proc_root, target)
        except (FileNotFoundError, ProcessLookupError):
            continue
        except PermissionError:
            rows.append(_error_row(target, timestamp, "permission_denied"))
            continue
        except (OSError, ValueError):
            rows.append(_error_row(target, timestamp, "read_error"))
            continue
        key = (target.pid, target.starttime_ticks)
        cpu_ticks = stat.utime_ticks + stat.stime_ticks
        old = previous.get(key)
        delta = "" if old is None else f"{(cpu_ticks - old) / clk_tck:.3f}"
        rows.append((
            timestamp, target.run, _cell(target.tree), str(target.pid),
            str(target.starttime_ticks), str(threads), str(stat.utime_ticks),
            str(stat.stime_ticks), str(cpu_ticks),
            f"{cpu_ticks / clk_tck:.3f}", delta,
            "" if vmhwm is None else str(vmhwm), "ok",
        ))
        current[key] = cpu_ticks
    return rows, current


def write_header(handle) -> None:
    handle.write(LOWER_BOUND_NOTE + "\n")
    handle.write("\t".join(TSV_FIELDS) + "\n")
    handle.flush()


def write_rows(handle, rows: list[tuple[str, ...]]) -> None:
    for row in rows:
        handle.write("\t".join(row) + "\n")
    handle.flush()


def open_exclusive_tsv(path: Path):
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    descriptor = os.open(path, flags, 0o600)
    return os.fdopen(descriptor, "w", encoding="utf-8", newline="")


def validate_job_roots(
    fasttree_roots: dict[str, Path] = FASTTREE_ROOTS,
    iqtree_roots: dict[str, Path] = IQTREE_ROOTS,
) -> None:
    for root in list(fasttree_roots.values()) + list(iqtree_roots.values()):
        if (not root.is_absolute() or root.is_symlink() or not root.is_dir()
                or root.resolve(strict=True) != root):
            raise ValueError(f"job root is not a real directory: {root}")


def ensure_output_outside_jobs(
    path: Path,
    fasttree_roots: dict[str, Path] = FASTTREE_ROOTS,
    iqtree_roots: dict[str, Path] = IQTREE_ROOTS,
) -> None:
    resolved = path.resolve(strict=False)
    for root in list(fasttree_roots.values()) + list(iqtree_roots.values()):
        if resolved.is_relative_to(root.resolve(strict=True)):
            raise ValueError(f"refusing to write under job root: {path}")


def run_sampler(
    handle,
    *,
    proc_root: Path = Path("/proc"),
    uid: int | None = None,
    fasttree_roots: dict[str, Path] = FASTTREE_ROOTS,
    iqtree_roots: dict[str, Path] = IQTREE_ROOTS,
    driver_scripts: dict[str, Path] = DRIVER_SCRIPTS,
    once: bool = False,
    interval: float = INTERVAL_SECONDS,
    max_seconds: float = MAX_SECONDS,
    clk_tck: int = CLK_TCK,
    monotonic_fn=time.monotonic,
    sleep_fn=time.sleep,
    stamp_fn=utc_timestamp,
) -> None:
    write_header(handle)
    previous: dict[tuple[int, int], int] = {}
    all_gone = 0
    started = monotonic_fn()
    while True:
        rows, previous = sample_once(proc_root, uid, previous, clk_tck,
                                     stamp_fn(), fasttree_roots, iqtree_roots)
        drivers = scan_drivers(proc_root, uid, driver_scripts)
        write_rows(handle, rows)
        if once:
            break
        if drivers or rows:
            all_gone = 0
        else:
            all_gone += 1
            if all_gone >= ALL_GONE_GRACE_SAMPLES:
                break
        elapsed = monotonic_fn() - started
        if elapsed >= max_seconds:
            break
        sleep_fn(min(interval, max_seconds - elapsed))
        if monotonic_fn() - started >= max_seconds:
            break


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Read-only 60 s cost sampler for live 47/48 FastTree and 54 IQ-TREE3 jobs")
    parser.add_argument(
        "--output", type=Path,
        help="absolute path of a new exclusive TSV; required unless --once writes to stdout")
    parser.add_argument(
        "--once", action="store_true",
        help="take one sample and exit; without --output, print it to stdout")
    parser.add_argument("--version", action="version", version="%(prog)s 1")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.output is not None and not args.output.is_absolute():
        parser.error("--output must be an absolute path")
    if args.output is None and not args.once:
        parser.error("--output is required unless --once is used")
    try:
        validate_job_roots()
        if args.output is not None:
            ensure_output_outside_jobs(args.output)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    if args.output is None:
        handle = sys.stdout
        close = False
    else:
        try:
            handle = open_exclusive_tsv(args.output)
        except OSError as exc:
            parser.error(f"cannot create exclusive TSV {args.output}: {exc}")
        close = True
    try:
        run_sampler(handle, once=args.once)
    finally:
        if close:
            handle.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
