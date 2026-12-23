#!/usr/bin/env python3
"""Plan and (only with explicit --execute) run the 1964 CP combine stage.

This stage consumes complete diploid `-a 1..1964` shard files.  It concatenates
exactly five matrices per chromosome, runs the official `fs combine` on seven
chromosome roots per subgenome without `-C`, and checks the resulting 1964 x
1964 matrices.  It never invokes ChromoPainter and never reads the old
24-individual c calibration.

`plan` is read-only.  `run` refuses to do anything unless `--execute` is given.
A plan is bound to the externally approved shard-plan SHA-256 and the runner
SHA-256 recorded by completed production statuses.  Both must match the actual
artifacts at plan time and again at run time and are carried into the run
status.  The plan is reproduced from the actual plan and statuses before
execution.  One explicit single-CPU core is selected and recorded; the scheduler
chooses that core with `--cpu` (default 0).  Output paths are fresh, exclusive,
owned real paths.  No temporary files are created or cleaned up.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import resource
import shutil
import stat
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, BinaryIO, Iterable, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import inventory  # noqa: E402
import lr1964_cp_input as cp_input  # noqa: E402
import lr1964_cp_shard as sh  # noqa: E402

SCHEMA = "wheat_cp_lr1964_cp_combine_plan_v1"
STATUS_SCHEMA = "wheat_cp_lr1964_cp_combine_status_v1"
STATISTICS_SCHEMA = "wheat_cp_lr1964_cp_combine_statistics_v1"
DIAGNOSTICS_SCHEMA = "wheat_cp_lr1964_cp_combine_diagnostics_v1"

# The production shard runner and CP-input builder hashes move as those scripts
# are fixed.  They are discovered from the current files and checked against the
# actual production plan and status records; only the official fs source is
# pinned here.  The historical 24-person c results are unrelated.
OFFICIAL_FS_SOURCE_COMMIT = "8b307598144e532f822c2d8dbf86d6de3fd5d3a9"
OFFICIAL_FS_SOURCE_MANIFEST_SHA256 = "0e28a81e3007054a578567be393783715231097049560b3da4f0b271988fe761"

RUN_ROOT = sh.RUN_ROOT
COMBINE_BASE = RUN_ROOT / "cp_combine_v1"
PLANS_BASE = COMBINE_BASE / "plans"
RUNS_BASE = COMBINE_BASE / "runs"

SUBGENOMES = ("A", "B", "D")
CHROMOSOMES = tuple(cp_input.CHROMS)
COMBINE_INPUT_SUFFIXES = (
    "chunkcounts.out",
    "chunklengths.out",
    "mutationprobs.out",
    "regionchunkcounts.out",
    "regionsquaredchunkcounts.out",
)
REGION_SUFFIXES = ("regionchunkcounts.out", "regionsquaredchunkcounts.out")
EXPECTED_INDIVIDUALS = sh.EXPECTED_INDIVIDUALS
REGION_REL_TOL = 1e-8
REGION_ABS_TOL = 1e-6
C_STDOUT_REL_TOL = 1e-5
RUNNER_SHA256_SOURCE = "completed_shard_status_runner_sha256"

_ABS_RE = re.compile(r"^[0-9a-f]{64}$")
_CHROM_RE = re.compile(r"chr([1-7])([ABD])")
_ID_WS_RE = re.compile(r"\s")
_NUMBER_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
_ROOT_LINE = re.compile(
    r"Successfully summed (\d+) file root\(s\) containing (\d+) individuals, to new file root (.+)"
)
_WRITTEN_LINE = re.compile(
    r"Successfully written chunkcounts file (.+) with c value (\S+)"
)


class CombineError(ValueError):
    """Raised when a combine contract, plan, status, or output is invalid."""


def _fail(message: str) -> None:
    raise CombineError(message)


def _json_bytes(value: Any, *, pretty: bool = True) -> bytes:
    if pretty:
        text = json.dumps(
            value, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False
        ) + "\n"
    else:
        text = json.dumps(
            value,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=True,
            allow_nan=False,
        )
    return text.encode("utf-8")


def _json_sha256(value: Any) -> str:
    return hashlib.sha256(_json_bytes(value, pretty=False)).hexdigest()


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _absolute_path(value: str | Path, label: str) -> Path:
    try:
        raw = os.fspath(value)
    except TypeError as exc:
        _fail(f"{label} is not an absolute path: {exc}")
    if not os.path.isabs(raw):
        _fail(f"{label} must be absolute: {raw}")
    return Path(os.path.abspath(raw))


def _require_owned_file(path: Path, label: str) -> None:
    try:
        sh._require_lr_file(path, label)
    except sh.ShardError as exc:
        raise CombineError(str(exc)) from exc


def _require_owned_directory(path: Path, label: str) -> None:
    try:
        sh._require_lr_directory(path, label)
    except sh.ShardError as exc:
        raise CombineError(str(exc)) from exc


def _require_sha(value: Any, label: str) -> str:
    if not isinstance(value, str) or not _ABS_RE.fullmatch(value):
        _fail(f"{label} is not a lowercase SHA-256 hex digest")
    return value


def _make_sha_binding(
    *,
    expected_shard_plan_sha256: Any,
    expected_runner_sha256: Any,
    actual_shard_plan_sha256: Any,
    actual_runner_sha256: Any,
) -> dict[str, Any] | None:
    """Validate the optional approved target and return its audit record."""
    if (expected_shard_plan_sha256 is None) != (expected_runner_sha256 is None):
        _fail("--shard-plan-sha256 and --runner-sha256 must be supplied together")
    actual_plan = _require_sha(
        actual_shard_plan_sha256, "actual shard-plan SHA-256"
    )
    actual_runner = _require_sha(actual_runner_sha256, "actual runner SHA-256")
    if expected_shard_plan_sha256 is None:
        return None
    expected_plan = _require_sha(
        expected_shard_plan_sha256, "approved shard-plan SHA-256"
    )
    expected_runner = _require_sha(
        expected_runner_sha256, "approved runner SHA-256"
    )
    if expected_plan != actual_plan:
        _fail(
            "Approved shard-plan SHA does not match the actual shard plan: "
            f"{expected_plan} != {actual_plan}"
        )
    if expected_runner != actual_runner:
        _fail(
            "Approved runner SHA does not match the actual shard runner: "
            f"{expected_runner} != {actual_runner}"
        )
    return {
        "expected_shard_plan_sha256": expected_plan,
        "expected_runner_sha256": expected_runner,
        "actual_shard_plan_sha256": actual_plan,
        "actual_runner_sha256": actual_runner,
        "verified": True,
        "runner_sha256_source": RUNNER_SHA256_SOURCE,
    }


def _validate_plan_sha_binding(plan: dict[str, Any]) -> dict[str, Any]:
    value = plan.get("sha_binding")
    if not isinstance(value, dict):
        _fail("Combine plan lacks the required approved SHA binding")
    shard_plan = plan.get("shard_plan")
    if not isinstance(shard_plan, dict):
        _fail("Combine plan lacks its shard plan summary")
    frozen = plan.get("frozen_interfaces")
    if not isinstance(frozen, dict):
        _fail("Combine plan lacks its frozen interfaces")
    shard_runner = frozen.get("shard_runner")
    if not isinstance(shard_runner, dict):
        _fail("Combine plan lacks its recorded shard runner")
    actual_plan = _require_sha(
        shard_plan.get("sha256"), "combine plan shard-plan SHA-256"
    )
    actual_runner = _require_sha(
        shard_runner.get("sha256"), "combine plan recorded runner SHA-256"
    )
    binding = _make_sha_binding(
        expected_shard_plan_sha256=value.get("expected_shard_plan_sha256"),
        expected_runner_sha256=value.get("expected_runner_sha256"),
        actual_shard_plan_sha256=value.get("actual_shard_plan_sha256"),
        actual_runner_sha256=value.get("actual_runner_sha256"),
    )
    if binding is None:
        _fail("Combine plan has an incomplete approved SHA binding")
    if value.get("verified") is not True:
        _fail("Combine plan's approved SHA binding is not verified")
    if value.get("runner_sha256_source") != RUNNER_SHA256_SOURCE:
        _fail("Combine plan's runner SHA source is not the completed shard status")
    if binding["actual_shard_plan_sha256"] != actual_plan:
        _fail("Combine plan binding's actual shard-plan SHA differs from the plan")
    if binding["actual_runner_sha256"] != actual_runner:
        _fail("Combine plan binding's actual runner SHA differs from the plan")
    return binding


def _execution_sha_binding(
    plan: dict[str, Any], sources: CombineSources
) -> dict[str, Any]:
    binding = _validate_plan_sha_binding(plan)
    if binding["actual_shard_plan_sha256"] != sources.shard_plan_sha256:
        _fail(
            "The loaded sources' actual shard-plan SHA differs from the approved "
            "actual shard-plan SHA"
        )
    if binding["actual_runner_sha256"] != sources.shard_runner_sha256:
        _fail(
            "The loaded sources' actual runner SHA differs from the approved "
            "actual runner SHA"
        )
    return binding


def _plan_cpu(plan: dict[str, Any]) -> int:
    cpu = plan.get("cpu")
    if isinstance(cpu, bool) or not isinstance(cpu, int) or cpu < 0:
        _fail(f"Combine plan CPU is invalid: {cpu!r}")
    try:
        return sh.validate_cpu(cpu)
    except sh.ShardError as exc:
        _fail(f"Combine plan CPU is not in the current process affinity: {exc}")


def _require_abs_string(value: Any, label: str) -> str:
    if not isinstance(value, str) or not os.path.isabs(value):
        _fail(f"{label} must be an absolute path string")
    return value


def _read_bytes(path: Path, label: str) -> bytes:
    path = _absolute_path(path, label)
    _require_owned_file(path, label)
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        _fail(f"Cannot open {label}: {path}: {exc}")
    try:
        st = os.fstat(descriptor)
        if not stat.S_ISREG(st.st_mode):
            _fail(f"{label} is not a regular file: {path}")
        if st.st_uid != os.geteuid() or st.st_gid != os.getegid():
            _fail(f"{label} ownership changed: {path}")
        with os.fdopen(descriptor, "rb") as handle:
            return handle.read()
    except OSError as exc:
        _fail(f"Cannot read {label}: {path}: {exc}")


def _open_input_stream(path: Path, label: str) -> BinaryIO:
    path = _absolute_path(path, label)
    _require_owned_file(path, label)
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags)
        st = os.fstat(descriptor)
        if not stat.S_ISREG(st.st_mode):
            _fail(f"{label} is not a regular file: {path}")
        if st.st_uid != os.geteuid() or st.st_gid != os.getegid():
            _fail(f"{label} ownership changed: {path}")
        return os.fdopen(descriptor, "rb")
    except OSError as exc:
        _fail(f"Cannot open {label}: {path}: {exc}")


def _open_exclusive(path: Path, label: str) -> BinaryIO:
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags, 0o600)
    except OSError as exc:
        _fail(f"Cannot exclusively create {label}: {path}: {exc}")
    return os.fdopen(descriptor, "wb")


def _write_bytes_exclusive(path: Path, data: bytes, label: str) -> str:
    with _open_exclusive(path, label) as handle:
        handle.write(data)
    return _sha256_bytes(data)


def _write_json_exclusive(path: Path, value: Any, label: str) -> str:
    data = _json_bytes(value, pretty=True)
    return _write_bytes_exclusive(path, data, label)


def _read_json(path: Path, label: str) -> tuple[dict[str, Any], str]:
    raw = _read_bytes(path, label)
    try:
        value = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"Cannot parse {label}: {path}: {exc}")
    if not isinstance(value, dict):
        _fail(f"{label} is not a JSON object: {path}")
    return value, _sha256_bytes(raw)


def _is_under(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
    except ValueError:
        return False
    return True


def _validate_new_directory(path: Path, base: Path, label: str) -> Path:
    path = _absolute_path(path, label)
    _require_owned_directory(RUN_ROOT, "shared run root")
    if not _is_under(path, base) or path == base:
        _fail(f"{label} is not a fresh descendant of {base}: {path}")
    if os.path.lexists(path):
        _fail(f"{label} already exists (refusing overwrite): {path}")
    if path.resolve(strict=False) != path:
        _fail(f"{label} has a symlinked path component: {path}")
    ancestor = path.parent
    while not os.path.lexists(ancestor):
        if ancestor == RUN_ROOT or not _is_under(ancestor, RUN_ROOT):
            _fail(f"{label} parent is not under the shared run root")
        ancestor = ancestor.parent
    _require_owned_directory(ancestor, f"existing parent of {label}")
    return path


def _create_new_directory(path: Path, base: Path, label: str) -> Path:
    target = _validate_new_directory(path, base, label)
    missing: list[Path] = []
    cursor = target
    while not os.path.lexists(cursor):
        missing.append(cursor)
        cursor = cursor.parent
    _require_owned_directory(cursor, f"existing parent of {label}")
    for directory in reversed(missing):
        if os.path.lexists(directory):
            _fail(f"{label} appeared concurrently: {directory}")
        try:
            directory.mkdir(mode=0o700)
        except OSError as exc:
            _fail(f"Cannot create {label} {directory}: {exc}")
        _require_owned_directory(directory, label)
    return target


def _load_plan_file(path: Path, base: Path, label: str) -> tuple[dict[str, Any], str]:
    path = _absolute_path(path, label)
    if not _is_under(path, base):
        _fail(f"{label} is outside {base}: {path}")
    if path.name != "plan.json":
        _fail(f"{label} must be named plan.json: {path}")
    _require_owned_file(path, label)
    _require_owned_directory(path.parent, f"{label} directory")
    value, digest = _read_json(path, label)
    sums_path = path.parent / "SHA256SUMS"
    sums_raw = _read_bytes(sums_path, f"{label} SHA256SUMS")
    try:
        entries = sh.parse_sha256sums(sums_raw.decode("utf-8"))
    except (UnicodeDecodeError, sh.ShardError) as exc:
        _fail(f"Cannot parse {label} SHA256SUMS: {exc}")
    if entries != {"plan.json": digest}:
        _fail(f"{label} SHA256SUMS does not contain exactly the plan hash")
    return value, digest


def _parse_cohort_ids(text: str, expected: int) -> tuple[str, ...]:
    lines = text.splitlines()
    if len(lines) != expected:
        _fail(f"lr.ids has {len(lines)} rows, expected {expected}")
    ids: list[str] = []
    for index, line in enumerate(lines, 1):
        fields = line.split("\t")
        if len(fields) != 3:
            _fail(f"lr.ids line {index} does not have three tab fields")
        individual, population, include = fields
        if not individual:
            _fail(f"lr.ids line {index} has an empty individual ID")
        if _ID_WS_RE.search(individual):
            _fail(f"lr.ids line {index} individual ID contains whitespace")
        if individual != population:
            _fail(f"lr.ids line {index} population is not the individual ID")
        if include != "1":
            _fail(f"lr.ids line {index} include field is not 1")
        ids.append(individual)
    if len(set(ids)) != len(ids):
        _fail("lr.ids contains duplicate individual IDs")
    if "ALL" in ids:
        _fail("lr.ids contains an ALL population label")
    return tuple(ids)


def _parameters_from_value(value: Any, label: str) -> sh.Parameters:
    if not isinstance(value, dict):
        _fail(f"{label} parameters are not an object")
    try:
        parameters = sh.Parameters(
            ne=value["ne"],
            mutation=value["mutation"],
            region_chunks=value["expected_chunks_per_region"],
            seed=value["seed"],
            fold=value.get("fold", False),
        )
    except (KeyError, TypeError, ValueError, sh.ShardError) as exc:
        _fail(f"Invalid {label} parameters: {exc}")
    if parameters.as_dict() != value:
        _fail(f"{label} parameters do not match the frozen parameter schema")
    return parameters


def _resources_from_value(value: Any, label: str) -> sh.ResourceOptions:
    if not isinstance(value, dict):
        _fail(f"{label} resources are not an object")
    try:
        resources = sh.ResourceOptions(
            timeout_seconds=float(value["timeout_seconds"]),
            min_free_bytes=value["min_free_bytes"],
            max_address_space_bytes=value["max_address_space_bytes"],
        )
    except (KeyError, TypeError, ValueError, sh.ShardError) as exc:
        _fail(f"Invalid {label} resources: {exc}")
    if resources.as_dict() != value:
        _fail(f"{label} resources are not canonical")
    return resources


@dataclass(frozen=True)
class CombineContract:
    individuals: int
    ids: tuple[str, ...]
    chromosomes: tuple[str, ...] = CHROMOSOMES
    subgenomes: tuple[str, ...] = SUBGENOMES

    def __post_init__(self) -> None:
        if not isinstance(self.individuals, int) or self.individuals < 1:
            _fail("Cohort size must be a positive integer")
        ids = tuple(self.ids)
        chromosomes = tuple(self.chromosomes)
        subgenomes = tuple(self.subgenomes)
        object.__setattr__(self, "ids", ids)
        object.__setattr__(self, "chromosomes", chromosomes)
        object.__setattr__(self, "subgenomes", subgenomes)
        if len(ids) != self.individuals:
            _fail("Cohort IDs do not match the declared cohort size")
        if len(set(ids)) != len(ids) or "ALL" in ids:
            _fail("Cohort IDs must be unique and must not contain ALL")
        if any(not value or _ID_WS_RE.search(value) for value in ids):
            _fail("Cohort IDs must be nonempty and contain no whitespace")
        canonical = tuple(sg for sg in SUBGENOMES if sg in subgenomes)
        if not subgenomes or len(set(subgenomes)) != len(subgenomes) or subgenomes != canonical:
            _fail("Subgenomes must be a nonempty canonical subset of A, B, D")
        expected = tuple(
            f"chr{number}{subgenome}"
            for subgenome in subgenomes
            for number in range(1, 8)
        )
        if chromosomes != expected:
            _fail("Chromosomes must be selected subgenomes' chrom1..chrom7 in canonical order")


def _target_subgenomes(values: Sequence[str] | None = None) -> tuple[str, ...]:
    """Return a canonical, nonempty subset of A, B, D for one combine plan."""
    if values is None:
        return SUBGENOMES
    try:
        selected = tuple(values)
    except TypeError:
        _fail("Subgenome selection must be a sequence")
    if not selected or any(value not in SUBGENOMES for value in selected):
        _fail("Subgenome selection must contain only A, B, D")
    if len(set(selected)) != len(selected):
        _fail("Subgenome selection contains duplicates")
    return tuple(sg for sg in SUBGENOMES if sg in selected)


def production_contract(
    ids: Sequence[str],
    subgenomes: Sequence[str] | None = None,
) -> CombineContract:
    if len(ids) != EXPECTED_INDIVIDUALS:
        _fail(f"Production cohort must contain {EXPECTED_INDIVIDUALS} individuals")
    selected = _target_subgenomes(subgenomes)
    chromosomes = tuple(
        f"chr{number}{sg}" for sg in selected for number in range(1, 8)
    )
    return CombineContract(
        EXPECTED_INDIVIDUALS,
        tuple(ids),
        chromosomes=chromosomes,
        subgenomes=selected,
    )


@dataclass(frozen=True)
class ShardSnapshot:
    tag: str
    chromosome: str
    start: int
    end: int
    status_file: str
    status_sha256: str
    output_prefix: str
    declared_sha256: tuple[tuple[str, str], ...]
    parameters_sha256: str
    input_provenance_sha256: str

    def declared(self) -> dict[str, str]:
        return dict(self.declared_sha256)

    def as_dict(self) -> dict[str, Any]:
        return {
            "tag": self.tag,
            "chromosome": self.chromosome,
            "recipient_range": [self.start, self.end],
            "status_file": self.status_file,
            "status_sha256": self.status_sha256,
            "output_prefix": self.output_prefix,
            "declared_sha256": self.declared(),
            "parameters_sha256": self.parameters_sha256,
            "input_provenance_sha256": self.input_provenance_sha256,
        }


@dataclass(frozen=True)
class ValidatedShard:
    snapshot: ShardSnapshot
    cohort_ids_sha256: str
    cohort_ids_source_path: str
    cohort_ids_source_sha256: str
    shard_runner_sha256: str
    input_builder_path: str
    input_builder_sha256: str


@dataclass(frozen=True)
class CombineSources:
    shard_plan_path: Path
    shard_plan_sha256: str
    shard_plan_summary: dict[str, Any]
    parameters: sh.Parameters
    contract: CombineContract
    cohort_ids_path: Path
    cohort_ids_sha256: str
    cohort_ids_source_path: str
    cohort_ids_source_sha256: str
    snapshots: tuple[ShardSnapshot, ...]
    shard_runner_sha256: str
    cp_input_builder_path: str
    cp_input_builder_sha256: str


def _load_environment() -> tuple[dict[str, Any], dict[str, Any]]:
    shard_path = Path(sh.__file__).resolve()
    input_path = Path(cp_input.__file__).resolve()
    self_path = Path(__file__).resolve()
    actual_shard_sha = inventory.sha256(shard_path)
    actual_input_sha = inventory.sha256(input_path)
    binary = sh.load_cp_binary()
    tools = sh.load_tooling()
    source_manifest_path = cp_input.CP_SOURCE_ROOT / "source_manifest.json"
    source_manifest, source_manifest_sha = _read_json(
        source_manifest_path, "official fs source manifest"
    )
    if source_manifest_sha != OFFICIAL_FS_SOURCE_MANIFEST_SHA256:
        _fail("Official fs source manifest hash does not match the pinned source")
    if source_manifest.get("commit") != OFFICIAL_FS_SOURCE_COMMIT:
        _fail("Official fs source manifest commit does not match the pinned commit")
    environment: dict[str, Any] = {
        "combiner": {"path": str(self_path), "sha256": inventory.sha256(self_path)},
        "shard_runner": {"path": str(shard_path), "sha256": actual_shard_sha},
        "cp_input_builder": {
            "path": str(input_path),
            "sha256": actual_input_sha,
        },
        "official_fs": {
            "path": binary["path"],
            "sha256": binary["sha256"],
            "size": binary["size"],
            "mode": binary["mode"],
            "source_commit": OFFICIAL_FS_SOURCE_COMMIT,
            "source_manifest_sha256": OFFICIAL_FS_SOURCE_MANIFEST_SHA256,
            "source_manifest_note": "static source pin; the binary itself is rehashed",
        },
        "tools": {
            name: {"path": str(path), "sha256": inventory.sha256(Path(path))}
            for name, path in tools.items()
        },
    }
    return environment, binary


def _require_current_runner_artifact(
    environment: dict[str, Any], sources: CombineSources
) -> None:
    """Require the real runner artifact to equal completed-status provenance."""
    runner = environment.get("shard_runner")
    if not isinstance(runner, dict):
        _fail("Current environment lacks the actual shard runner artifact")
    actual_artifact = _require_sha(
        runner.get("sha256"), "current actual shard runner artifact SHA-256"
    )
    if actual_artifact != sources.shard_runner_sha256:
        _fail(
            "Current actual runner artifact SHA differs from the completed shard "
            f"status runner SHA: {actual_artifact} != {sources.shard_runner_sha256}"
        )


def _observed_environment(
    environment: dict[str, Any], sources: CombineSources
) -> dict[str, Any]:
    """Carry the actual upstream script interfaces recorded by plan and statuses.

    The shard runner and input builder are provenance for already-finished data;
    they are not launched by this stage.  The explicit approved-target flow
    separately requires the current runner artifact to match this recorded
    status runner in both plan and run.  The generic library path retains the
    status record without silently replacing it.  The combine runtime interfaces
    (combiner, official binary, GNU time/taskset/env) remain current and are
    compared separately when a plan is rebuilt at run time.
    """
    observed = dict(environment)
    observed["shard_runner"] = {
        "path": str(Path(sh.__file__).resolve()),
        "sha256": sources.shard_runner_sha256,
        "source": "completed_shard_status_runner_sha256",
    }
    observed["cp_input_builder"] = {
        "path": sources.cp_input_builder_path,
        "sha256": sources.cp_input_builder_sha256,
        "source": "shard_plan_input_provenance_builder",
    }
    return observed


def _validate_environment(value: Any) -> None:
    """Validate the plan's recorded interfaces, including status/plan provenance."""
    if not isinstance(value, dict):
        _fail("Frozen interface record is not an object")
    try:
        cast = {key: value[key] for key in ("combiner", "shard_runner", "cp_input_builder", "official_fs", "tools")}
    except KeyError as exc:
        _fail(f"Frozen interface record is missing {exc}")
    for key in ("combiner", "shard_runner", "cp_input_builder", "official_fs"):
        item = cast[key]
        if not isinstance(item, dict):
            _fail(f"Frozen interface record {key} is not an object")
        _require_abs_string(item.get("path"), f"{key} path")
        _require_sha(item.get("sha256"), f"{key} hash")
    if cast["official_fs"]["sha256"] != sh.CP_BINARY_SHA256:
        _fail("Plan official fs binary pin differs from the official binary")
    if cast["official_fs"]["path"] != str(cp_input.CP_BIN):
        _fail("Plan official fs path differs from the frozen official binary path")
    if cast["official_fs"].get("source_commit") != OFFICIAL_FS_SOURCE_COMMIT:
        _fail("Plan official fs source commit differs from the pinned source")
    if cast["official_fs"].get("source_manifest_sha256") != OFFICIAL_FS_SOURCE_MANIFEST_SHA256:
        _fail("Plan official fs source manifest hash differs from the pinned source")
    tools = cast["tools"]
    if not isinstance(tools, dict) or set(tools) != {"time", "taskset", "env"}:
        _fail("Frozen interface record tools are incomplete")
    for name, item in tools.items():
        if not isinstance(item, dict):
            _fail(f"Frozen interface tool {name} is not an object")
        _require_abs_string(item.get("path"), f"tool {name} path")
        _require_sha(item.get("sha256"), f"tool {name} hash")


def _plan_allowed_cpus(plan: dict[str, Any]) -> tuple[int, ...]:
    """Validate the plan's recorded CPU set against the actual host CPU range."""
    raw = plan.get("cpus")
    if not isinstance(raw, list) or not raw:
        _fail("Shard plan has no recorded CPU list")
    host_count = os.cpu_count()
    if not isinstance(host_count, int) or host_count < 1:
        _fail("Cannot determine the host CPU count for plan validation")
    host_affinity = range(host_count)
    allowed: list[int] = []
    for value in raw:
        try:
            allowed.append(sh.validate_cpu(value, affinity=host_affinity))
        except sh.ShardError as exc:
            _fail(f"Shard plan CPU entry is invalid: {exc}")
    if len(set(allowed)) != len(allowed):
        _fail("Shard plan CPU list contains duplicates")
    return tuple(allowed)


def _validate_recorded_cp_command(
    record: dict[str, Any],
    parameters: sh.Parameters,
    label: str,
    *,
    allowed_cpus: Sequence[int] | None = None,
) -> int:
    """Rebuild the current shard CP command and require an exact recorded match.

    The CP option builder is read from the actual shard module.  Only the
    single recorded taskset core may be non-zero; every other command token
    must equal the command built from the current code.  CPU legality is
    checked against the plan's recorded CPU set when supplied, so a combine
    process pinned to CPU 0 can still validate a shard recorded on another
    legal single core.
    """
    try:
        expected_argv = sh.build_cp_argv(
            record["chromosome"],
            Path(record["input_dir"]),
            Path(record["output_prefix"]),
            record["recipient_range"][0],
            record["recipient_range"][1],
            parameters,
            fold=parameters.fold,
        )
    except (KeyError, TypeError, ValueError, sh.ShardError) as exc:
        _fail(f"{label} cannot derive CP argv from the actual shard interface: {exc}")
    if record.get("cp_argv") != expected_argv:
        _fail(f"{label} CP argv differs from the current actual shard interface")
    command = record.get("command")
    if (
        not isinstance(command, list)
        or not command
        or not all(isinstance(token, str) and token for token in command)
    ):
        _fail(f"{label} has no valid recorded launch command")
    try:
        cpu = sh.command_cpu(command)
    except sh.ShardError as exc:
        _fail(f"{label} launch command does not use exactly one explicit taskset core: {exc}")
    declared_cpu = record.get("cpu")
    if declared_cpu is not None:
        if (
            isinstance(declared_cpu, bool)
            or not isinstance(declared_cpu, int)
            or declared_cpu != cpu
        ):
            _fail(f"{label} recorded CPU differs from its launch command")
    try:
        if allowed_cpus is None:
            sh.validate_cpu(cpu)
        else:
            sh.validate_cpu(cpu, affinity=allowed_cpus)
    except sh.ShardError as exc:
        _fail(f"{label} uses a CPU outside the recorded legal single-core set: {exc}")
    if record.get("command_sha256") is not None:
        if record["command_sha256"] != sh._json_sha256(command):
            _fail(f"{label} command hash differs from its recorded command")
    try:
        template_cpu = min(sh._process_affinity())
        expected_command = sh.full_command(expected_argv, cpu=template_cpu)
    except (ValueError, sh.ShardError) as exc:
        _fail(f"{label} cannot build the current actual runtime command: {exc}")
    positions = [
        index for index, token in enumerate(expected_command)
        if token == sh.TASKSET_PATH
    ]
    if len(positions) != 1 or positions[0] + 2 >= len(expected_command):
        _fail(f"{label} current runtime command lacks one explicit taskset")
    expected_command[positions[0] + 2] = str(cpu)
    if command != expected_command:
        _fail(f"{label} launch command differs outside the recorded single CPU core")
    if sh.command_cpu(command) != cpu:
        _fail(f"{label} launch command changed its taskset core")
    return cpu


def _validate_shard_plan(
    plan: dict[str, Any], path: Path, plan_sha256: str
) -> tuple[sh.Parameters, list[dict[str, Any]], dict[str, Any]]:
    if plan.get("schema") != sh.PLAN_SCHEMA:
        _fail("Shard plan schema is not the frozen production plan schema")
    if plan.get("stage") != "production_plan_only":
        _fail("Shard plan stage is not production_plan_only")
    if plan.get("target") != "all" or plan.get("dry_run") is not False:
        _fail("Shard plan must be a real all-chromosome plan")
    if plan.get("provenance_verified") is not True:
        _fail("Shard plan provenance was not verified")
    chromosomes = tuple(plan.get("chromosomes", ()))
    if chromosomes != CHROMOSOMES:
        _fail("Shard plan must contain exactly the 21 canonical chromosomes")
    if plan.get("expected_chromosomes") != list(CHROMOSOMES):
        _fail("Shard plan expected chromosomes differ from the frozen set")
    parameters = _parameters_from_value(plan.get("parameters"), "shard plan")
    if plan.get("parameters_sha256") != parameters.sha256():
        _fail("Shard plan parameters_sha256 does not match its parameters")
    if plan.get("fold_requested") is not parameters.fold:
        _fail("Shard plan fold_requested differs from its parameters")
    if plan.get("fold_used") is not False or plan.get("fold_runtime_verified") is not False:
        _fail("Shard plan records execution-time fold state before execution")
    allowed_cpus = _plan_allowed_cpus(plan)
    range_size = plan.get("range_size")
    if not isinstance(range_size, int) or isinstance(range_size, bool) or range_size < 2:
        _fail("Shard plan range_size is invalid")
    jobs = plan.get("jobs")
    if not isinstance(jobs, list) or not jobs:
        _fail("Shard plan has no jobs")
    if plan.get("job_count") != len(jobs):
        _fail("Shard plan job_count is inconsistent")
    by_chrom: dict[str, list[dict[str, Any]]] = {chrom: [] for chrom in CHROMOSOMES}
    tags: set[str] = set()
    for job in jobs:
        if not isinstance(job, dict):
            _fail("Shard plan contains a non-object job")
        chrom = job.get("chromosome")
        if chrom not in by_chrom:
            _fail(f"Shard plan job has invalid chromosome: {chrom!r}")
        tag = job.get("tag")
        if not isinstance(tag, str) or tag in tags:
            _fail(f"Shard plan contains an invalid or duplicate tag: {tag!r}")
        tags.add(tag)
        recipient_range = job.get("recipient_range")
        if (
            not isinstance(recipient_range, list)
            or len(recipient_range) != 2
            or not all(isinstance(value, int) and not isinstance(value, bool) for value in recipient_range)
        ):
            _fail(f"Shard plan job {tag} has an invalid recipient_range")
        start, end = recipient_range
        if start < 1 or end < start or end > EXPECTED_INDIVIDUALS:
            _fail(f"Shard plan job {tag} has an invalid recipient range")
        if tag != f"{chrom}:{start:04d}-{end:04d}":
            _fail(f"Shard plan job tag differs from its chromosome/range: {tag}")
        if job.get("recipient_count") != end - start + 1:
            _fail(f"Shard plan job {tag} has an inconsistent recipient_count")
        if job.get("parameters_sha256") != parameters.sha256():
            _fail(f"Shard plan job {tag} uses different parameters")
        if job.get("parameters") != parameters.as_dict():
            _fail(f"Shard plan job {tag} parameter object differs")
        output_dir = _absolute_path(job.get("output_dir"), f"job {tag} output_dir")
        if not _is_under(output_dir, sh.OUTPUT_BASE) or output_dir == sh.OUTPUT_BASE:
            _fail(f"Shard plan job {tag} output_dir is outside the shard output base")
        output_prefix = _absolute_path(job.get("output_prefix"), f"job {tag} output_prefix")
        status_file = _absolute_path(job.get("status_file"), f"job {tag} status_file")
        if output_prefix != output_dir / "cp" or status_file != output_dir / "status.json":
            _fail(f"Shard plan job {tag} output/status paths are inconsistent")
        if job.get("input_dir") != str(cp_input.OUTPUT_BASE / chrom):
            _fail(f"Shard plan job {tag} input_dir is not the frozen input v2 directory")
        if job.get("fold_requested") is not parameters.fold:
            _fail(f"Shard plan job {tag} fold_requested differs from its parameters")
        if job.get("fold_used") is not False or job.get("fold_runtime_verified") is not False:
            _fail(f"Shard plan job {tag} records execution-time fold state before execution")
        if job.get("all_vs_all") is not True:
            _fail(f"Shard plan job {tag} does not have the diploid -a flag")
        if job.get("haploid_flag") is not False or job.get("donor_file") is not False:
            _fail(f"Shard plan job {tag} has a forbidden haploid/donor-file flag")
        if job.get("expected_donor_columns") != EXPECTED_INDIVIDUALS:
            _fail(f"Shard plan job {tag} expected_donor_columns is wrong")
        if job.get("expected_donor_individuals_per_recipient") != EXPECTED_INDIVIDUALS - 1:
            _fail(f"Shard plan job {tag} expected donor count is wrong")
        cp_argv = job.get("cp_argv")
        if (
            not isinstance(cp_argv, list)
            or not cp_argv
            or not all(isinstance(token, str) and token for token in cp_argv)
        ):
            _fail(f"Shard plan job {tag} has no valid CP argv")
        command = job.get("command")
        if (
            not isinstance(command, list)
            or not command
            or not all(isinstance(token, str) and token for token in command)
        ):
            _fail(f"Shard plan job {tag} has no valid launch command")
        if job.get("command_sha256") != sh._json_sha256(command):
            _fail(f"Shard plan job {tag} command hash differs from its command")
        _validate_recorded_cp_command(
            job,
            parameters,
            f"shard plan job {tag}",
            allowed_cpus=allowed_cpus,
        )
        _require_sha(job.get("input_provenance_sha256"), f"job {tag} input provenance")
        by_chrom[chrom].append(job)
    for chrom in CHROMOSOMES:
        expected_start = 1
        ranges_for_chrom = sorted(
            (job["recipient_range"][0], job["recipient_range"][1])
            for job in by_chrom[chrom]
        )
        for start, end in ranges_for_chrom:
            if start != expected_start:
                _fail(
                    f"Shard plan does not exactly cover 1..{EXPECTED_INDIVIDUALS} "
                    f"for {chrom} without gaps or overlaps"
                )
            expected_start = end + 1
        if expected_start != EXPECTED_INDIVIDUALS + 1:
            _fail(
                f"Shard plan does not exactly cover 1..{EXPECTED_INDIVIDUALS} for {chrom}"
            )
    summary = {
        "path": str(path),
        "sha256": plan_sha256,
        "schema": plan["schema"],
        "target": plan["target"],
        "job_count": len(jobs),
        "range_size": range_size,
        "chromosomes": list(CHROMOSOMES),
        "parameters_sha256": parameters.sha256(),
        "fold_requested": parameters.fold,
        "cpus": list(allowed_cpus),
        "cpu_assignment": plan.get("cpu_assignment"),
    }
    return parameters, jobs, summary


def _validate_plan_input_provenances(
    plan: dict[str, Any],
    jobs: Sequence[dict[str, Any]],
) -> tuple[str, str]:
    """Bind the actual shard plan's input provenance across all its jobs.

    The plan records one input provenance per chromosome and the same canonical
    digest on every job of that chromosome.  The production statuses repeat that
    digest.  The builder hash is therefore the plan-time builder recorded by the
    actual production plan, not a compile-time pin or the currently present file.
    """
    provenances = plan.get("input_provenances")
    if not isinstance(provenances, dict) or set(provenances) != set(CHROMOSOMES):
        _fail("Shard plan does not carry input provenance for every chromosome")
    independent = plan.get("independent_hashes")
    if not isinstance(independent, dict):
        _fail("Shard plan is missing its independent hashes")
    per_chromosome = independent.get("input_provenance_per_chromosome")
    if (
        not isinstance(per_chromosome, dict)
        or set(per_chromosome) != set(CHROMOSOMES)
    ):
        _fail("Shard plan is missing independent input provenance hashes")
    jobs_by_chromosome: dict[str, list[dict[str, Any]]] = {
        chrom: [] for chrom in CHROMOSOMES
    }
    for job in jobs:
        jobs_by_chromosome[job["chromosome"]].append(job)
    builder_path: str | None = None
    builder_sha256: str | None = None
    for chrom in CHROMOSOMES:
        provenance = provenances[chrom]
        if not isinstance(provenance, dict):
            _fail(f"Shard plan input provenance for {chrom} is not an object")
        digest = sh._json_sha256(provenance)
        if per_chromosome.get(chrom) != digest:
            _fail(f"Shard plan independent input provenance hash differs for {chrom}")
        for job in jobs_by_chromosome[chrom]:
            if job.get("input_provenance_sha256") != digest:
                _fail(f"Shard plan job {job['tag']} input provenance differs from its chromosome")
        if provenance.get("chromosome") != chrom:
            _fail(f"Shard plan input provenance chromosome differs for {chrom}")
        if provenance.get("input_dir") != str(cp_input.OUTPUT_BASE / chrom):
            _fail(f"Shard plan input provenance directory differs for {chrom}")
        if provenance.get("input_schema") != cp_input.SCHEMA:
            _fail(f"Shard plan input provenance is not CP input v2 for {chrom}")
        if provenance.get("input_status") != "prepared_not_run":
            _fail(f"Shard plan input provenance status differs for {chrom}")
        builder = provenance.get("builder")
        if not isinstance(builder, dict):
            _fail(f"Shard plan input provenance for {chrom} has no builder")
        path = _require_abs_string(
            builder.get("path"), f"shard plan input builder path for {chrom}"
        )
        sha = _require_sha(
            builder.get("sha256"), f"shard plan input builder hash for {chrom}"
        )
        if builder.get("verified_against_current_file") is not True:
            _fail(f"Shard plan input builder was not verified for {chrom}")
        if builder_path is None:
            builder_path, builder_sha256 = path, sha
        elif (builder_path, builder_sha256) != (path, sha):
            _fail("Shard plan input provenance uses different builders across chromosomes")
    if builder_path is None or builder_sha256 is None:
        _fail("Shard plan input provenance has no builder")
    return builder_path, builder_sha256


def validate_shard_status(
    status: Any,
    job: dict[str, Any],
    *,
    contract: CombineContract,
    parameters: sh.Parameters,
    binary: dict[str, Any],
    status_sha256: str,
    expected_ids_sha256: str,
    allowed_cpus: Sequence[int] | None = None,
) -> ValidatedShard:
    """Validate one completed 1964 shard status and return its plan footprint."""
    if not isinstance(status, dict):
        _fail(f"Shard status for {job.get('tag')} is not an object")
    tag = job["tag"]
    if status.get("schema") != sh.SCHEMA or status.get("stage") != "single_shard":
        _fail(f"Shard status {tag} is not a completed frozen single_shard status")
    if status.get("status") != "complete" or status.get("dry_run") not in (None, False):
        _fail(f"Shard status {tag} is not a completed real shard run")
    for key in (
        "validated",
        "runtime_verified",
        "self_exclusion_runtime_verified",
        "empar_runtime_verified",
        "input_unchanged_after_run",
    ):
        if status.get(key) is not True:
            _fail(f"Shard status {tag} has {key} != true")
    if status.get("error") is not None:
        _fail(f"Shard status {tag} has a non-null error")
    chrom = job["chromosome"]
    start, end = job["recipient_range"]
    if status.get("chromosome") != chrom or status.get("recipient_range") != [start, end]:
        _fail(f"Shard status {tag} chromosome/range mismatch")
    if status.get("recipient_count") != end - start + 1:
        _fail(f"Shard status {tag} recipient_count mismatch")
    if status.get("output_dir") != job["output_dir"] or status.get("output_prefix") != job["output_prefix"]:
        _fail(f"Shard status {tag} output path mismatch")
    if status.get("input_dir") != job["input_dir"]:
        _fail(f"Shard status {tag} input path mismatch")
    if status.get("parameters_sha256") != parameters.sha256() or status.get("parameters") != parameters.as_dict():
        _fail(f"Shard status {tag} parameters differ from the shard plan")
    cp_binary = status.get("cp_binary")
    if not isinstance(cp_binary, dict) or cp_binary.get("sha256") != binary["sha256"]:
        _fail(f"Shard status {tag} CP binary hash differs")
    if cp_binary.get("path") != binary["path"]:
        _fail(f"Shard status {tag} CP binary path differs")
    runner_sha256 = _require_sha(
        status.get("runner_sha256"), f"status {tag} shard runner"
    )
    _validate_recorded_cp_command(
        job,
        parameters,
        f"shard plan job {tag}",
        allowed_cpus=allowed_cpus,
    )
    _validate_recorded_cp_command(
        status,
        parameters,
        f"shard status {tag}",
        allowed_cpus=allowed_cpus,
    )
    if status.get("command") != job.get("command"):
        _fail(f"Shard status {tag} launch command differs from the shard plan job")
    for key in ("all_vs_all",):
        if status.get(key) is not True:
            _fail(f"Shard status {tag} does not declare {key}")
    for key in (
        "haploid_flag",
        "donor_file",
        "unlinked_flag",
    ):
        if status.get(key) is not False:
            _fail(f"Shard status {tag} has forbidden flag {key}")
    for key in ("fold_requested", "fold_used", "fold_runtime_verified"):
        if status.get(key) is not parameters.fold:
            _fail(
                f"Shard status {tag} {key} differs from the requested fold mode"
            )
    expected = status.get("expected")
    required_expected = {
        "individuals": contract.individuals,
        "haplotypes": contract.individuals * 2,
        "donor_populations": contract.individuals,
        "donor_individuals_per_recipient": contract.individuals - 1,
        "donor_haplotypes_per_recipient": (contract.individuals - 1) * 2,
        "empar_headers_per_recipient": 1,
        "empar_iteration_rows_per_recipient": 1,
        "diploid_haplotypes_per_recipient": 2,
    }
    if not isinstance(expected, dict) or any(expected.get(key) != value for key, value in required_expected.items()):
        _fail(f"Shard status {tag} expected cohort fields differ")
    checks = status.get("checks")
    if not isinstance(checks, dict):
        _fail(f"Shard status {tag} is missing completion checks")
    for key in (
        "self_excluded_all_rows",
        "nonnegative_all_counts",
        "donor_order_equals_lr_ids",
        "recipient_order_validated",
    ):
        if checks.get(key) is not True:
            _fail(f"Shard status {tag} completion check {key} is not true")
    provenance = status.get("input_provenance")
    if not isinstance(provenance, dict):
        _fail(f"Shard status {tag} is missing input provenance")
    if sh._json_sha256(provenance) != status.get("input_provenance_sha256"):
        _fail(f"Shard status {tag} input provenance hash does not match its content")
    if status.get("input_provenance_sha256") != job.get("input_provenance_sha256"):
        _fail(f"Shard status {tag} input provenance differs from the shard plan")
    if provenance.get("chromosome") != chrom or provenance.get("input_dir") != status["input_dir"]:
        _fail(f"Shard status {tag} input provenance path mismatch")
    if provenance.get("input_schema") != cp_input.SCHEMA:
        _fail(f"Shard status {tag} does not use frozen CP input v2")
    if provenance.get("input_status") != "prepared_not_run":
        _fail(f"Shard status {tag} input status is not prepared_not_run")
    for key, value in ({
        "individuals": contract.individuals,
        "haplotypes": contract.individuals * 2,
        "donor_populations": contract.individuals,
        "donor_individuals_per_recipient": contract.individuals - 1,
        "donor_haplotypes_per_recipient": (contract.individuals - 1) * 2,
        "self_exclusion_runtime_verified": False,
    }).items():
        if provenance.get(key) != value:
            _fail(f"Shard status {tag} input provenance field {key} differs")
    builder = provenance.get("builder")
    if not isinstance(builder, dict):
        _fail(f"Shard status {tag} has no input builder provenance")
    builder_path = _require_abs_string(
        builder.get("path"), f"status {tag} input builder path"
    )
    builder_sha256 = _require_sha(
        builder.get("sha256"), f"status {tag} input builder hash"
    )
    if builder.get("verified_against_current_file") is not True:
        _fail(f"Shard status {tag} input builder was not verified")
    file_hashes = provenance.get("file_sha256")
    if not isinstance(file_hashes, dict) or file_hashes.get("lr.ids") != expected_ids_sha256:
        _fail(f"Shard status {tag} lr.ids hash differs from the current cohort IDs")
    cohort = provenance.get("cohort_ids_source")
    if not isinstance(cohort, dict):
        _fail(f"Shard status {tag} has no cohort IDs source provenance")
    _require_abs_string(cohort.get("path"), f"status {tag} cohort source path")
    _require_sha(cohort.get("sha256"), f"status {tag} cohort source hash")
    if cohort.get("rehashed_verified") is not True or cohort.get("order_equals_lr_ids") is not True:
        _fail(f"Shard status {tag} cohort IDs source was not verified")
    expected_argv = job.get("cp_argv")
    if (
        not isinstance(expected_argv, list)
        or not expected_argv
        or not all(isinstance(token, str) and token for token in expected_argv)
    ):
        _fail(f"Shard plan job {tag} has no valid CP argv")
    if status.get("cp_argv") != expected_argv:
        _fail(f"Shard status {tag} CP argv differs from the shard plan job")
    output_sha = status.get("output_sha256")
    if not isinstance(output_sha, dict):
        _fail(f"Shard status {tag} has no declared output hashes")
    declared: list[tuple[str, str]] = []
    for suffix in COMBINE_INPUT_SUFFIXES:
        value = output_sha.get(f"cp.{suffix}")
        declared.append((suffix, _require_sha(value, f"status {tag} cp.{suffix}")))
    snapshot = ShardSnapshot(
        tag=tag,
        chromosome=chrom,
        start=start,
        end=end,
        status_file=job["status_file"],
        status_sha256=status_sha256,
        output_prefix=job["output_prefix"],
        declared_sha256=tuple(declared),
        parameters_sha256=parameters.sha256(),
        input_provenance_sha256=status["input_provenance_sha256"],
    )
    return ValidatedShard(
        snapshot=snapshot,
        cohort_ids_sha256=expected_ids_sha256,
        cohort_ids_source_path=cohort["path"],
        cohort_ids_source_sha256=cohort["sha256"],
        shard_runner_sha256=runner_sha256,
        input_builder_path=builder_path,
        input_builder_sha256=builder_sha256,
    )


def _validate_plan_binary(plan: dict[str, Any], binary: dict[str, Any]) -> None:
    planned_binary = plan.get("cp_binary")
    if not isinstance(planned_binary, dict):
        _fail("Shard plan has no CP binary record")
    if (
        planned_binary.get("sha256") != binary.get("sha256")
        or planned_binary.get("path") != binary.get("path")
    ):
        _fail("Shard plan CP binary differs from the current official binary")


def _load_sources(
    shard_plan_path: Path,
    binary: dict[str, Any],
    subgenomes: Sequence[str] | None = None,
    *,
    expected_shard_plan_sha256: str | None = None,
    expected_runner_sha256: str | None = None,
) -> CombineSources:
    if (expected_shard_plan_sha256 is None) != (expected_runner_sha256 is None):
        _fail("--shard-plan-sha256 and --runner-sha256 must be supplied together")
    if expected_shard_plan_sha256 is not None:
        expected_shard_plan_sha256 = _require_sha(
            expected_shard_plan_sha256, "approved shard-plan SHA-256"
        )
        expected_runner_sha256 = _require_sha(
            expected_runner_sha256, "approved runner SHA-256"
        )
    shard_plan_path = _absolute_path(shard_plan_path, "shard plan")
    shard_plan, shard_plan_sha = _load_plan_file(shard_plan_path, sh.PLANS_BASE, "shard plan")
    if (
        expected_shard_plan_sha256 is not None
        and shard_plan_sha != expected_shard_plan_sha256
    ):
        _fail(
            "Actual shard-plan SHA does not match the approved shard-plan SHA: "
            f"{shard_plan_sha} != {expected_shard_plan_sha256}"
        )
    parameters, jobs, summary = _validate_shard_plan(shard_plan, shard_plan_path, shard_plan_sha)
    _validate_plan_binary(shard_plan, binary)
    builder_path, builder_sha256 = _validate_plan_input_provenances(shard_plan, jobs)
    selected_subgenomes = _target_subgenomes(subgenomes)
    selected_chromosomes = tuple(
        chrom for sg in selected_subgenomes for chrom in CHROMOSOMES if chrom.endswith(sg)
    )
    ordered_jobs = sorted(
        (
            job for job in jobs
            if job["chromosome"] in selected_chromosomes
        ),
        key=lambda job: (
            CHROMOSOMES.index(job["chromosome"]),
            job["recipient_range"][0],
        ),
    )
    if not ordered_jobs:
        _fail("Selected subgenomes have no shard jobs in the production plan")
    first_job = ordered_jobs[0]
    first_ids_path = Path(first_job["input_dir"]) / "lr.ids"
    ids_bytes = _read_bytes(first_ids_path, "CP input v2 lr.ids")
    ids_sha = _sha256_bytes(ids_bytes)
    ids = _parse_cohort_ids(ids_bytes.decode("utf-8"), EXPECTED_INDIVIDUALS)
    contract = production_contract(ids, selected_subgenomes)
    for chrom in selected_chromosomes:
        path = cp_input.OUTPUT_BASE / chrom / "lr.ids"
        if _sha256_bytes(_read_bytes(path, f"CP input v2 lr.ids {chrom}")) != ids_sha:
            _fail(f"CP input v2 lr.ids differs for {chrom}")
    summary = dict(summary)
    summary["selected_subgenomes"] = list(selected_subgenomes)
    summary["selected_chromosomes"] = list(selected_chromosomes)
    summary["selected_job_count"] = len(ordered_jobs)
    validated: list[ValidatedShard] = []
    for job in ordered_jobs:
        status_path = Path(job["status_file"])
        status, status_sha = _read_json(status_path, f"shard status {job['tag']}")
        result = validate_shard_status(
            status,
            job,
            contract=contract,
            parameters=parameters,
            binary=binary,
            status_sha256=status_sha,
            expected_ids_sha256=ids_sha,
            allowed_cpus=tuple(summary["cpus"]),
        )
        for suffix in COMBINE_INPUT_SUFFIXES:
            _require_owned_file(
                Path(job["output_prefix"] + "." + suffix),
                f"shard input {job['tag']} {suffix}",
            )
        validated.append(result)
    identities = {
        (item.cohort_ids_source_path, item.cohort_ids_source_sha256)
        for item in validated
    }
    if len(identities) != 1:
        _fail("Shard statuses do not share one cohort IDs source")
    source_path, source_sha = next(iter(identities))
    runners = {item.shard_runner_sha256 for item in validated}
    if len(runners) != 1:
        _fail("Shard statuses do not share one recorded shard runner hash")
    runner_sha256 = next(iter(runners))
    if (
        expected_runner_sha256 is not None
        and runner_sha256 != expected_runner_sha256
    ):
        _fail(
            "Actual runner SHA does not match the approved runner SHA: "
            f"{runner_sha256} != {expected_runner_sha256}"
        )
    builders = {
        (item.input_builder_path, item.input_builder_sha256) for item in validated
    }
    if builders != {(builder_path, builder_sha256)}:
        _fail("Shard statuses do not use the actual plan's input builder")
    snapshots = tuple(item.snapshot for item in validated)
    return CombineSources(
        shard_plan_path=shard_plan_path,
        shard_plan_sha256=shard_plan_sha,
        shard_plan_summary=summary,
        parameters=parameters,
        contract=contract,
        cohort_ids_path=first_ids_path,
        cohort_ids_sha256=ids_sha,
        cohort_ids_source_path=source_path,
        cohort_ids_source_sha256=source_sha,
        snapshots=snapshots,
        shard_runner_sha256=runner_sha256,
        cp_input_builder_path=builder_path,
        cp_input_builder_sha256=builder_sha256,
    )


def _combine_argv(output_prefix: Path, roots: Sequence[str]) -> list[str]:
    if len(roots) != 7:
        _fail("Each subgenome combine must receive exactly seven chromosome roots")
    argv = [str(cp_input.CP_BIN), "combine", "-o", str(output_prefix), *roots]
    if "-C" in argv:
        _fail("Complete-genome -C must not be passed to the official combine")
    return argv


def _check_combine_argv(argv: Any, output_prefix: str, roots: Sequence[str]) -> bool:
    expected = _combine_argv(Path(output_prefix), roots)
    return argv == expected


def _plan_coverage(contract: CombineContract, shards: Sequence[ShardSnapshot]) -> None:
    expected = {chrom: list(range(1, contract.individuals + 1)) for chrom in contract.chromosomes}
    observed: dict[str, list[int]] = {chrom: [] for chrom in contract.chromosomes}
    for shard in shards:
        if shard.chromosome not in observed:
            _fail(f"Plan shard chromosome is not part of the contract: {shard.chromosome}")
        if shard.start < 1 or shard.end < shard.start or shard.end > contract.individuals:
            _fail(f"Plan shard {shard.tag} has an out-of-contract range")
        observed[shard.chromosome].extend(range(shard.start, shard.end + 1))
    for chrom in contract.chromosomes:
        if observed[chrom] != expected[chrom]:
            _fail(f"Plan shards for {chrom} do not cover 1..{contract.individuals} exactly once")


def _plan_driver_command(
    plan_file: Path,
    *,
    cpu: int = 0,
    shard_plan_sha256: str | None = None,
    runner_sha256: str | None = None,
) -> list[str]:
    selected = _plan_cpu({"cpu": cpu})
    executable = _absolute_path(sys.executable, "Python executable")
    script = Path(__file__).resolve()
    command = [
        sh.TASKSET_PATH,
        "-c",
        str(selected),
        str(executable),
        str(script),
        "run",
        "--plan",
        str(plan_file),
        "--cpu",
        str(selected),
    ]
    if (shard_plan_sha256 is None) != (runner_sha256 is None):
        _fail("--shard-plan-sha256 and --runner-sha256 must be supplied together")
    if shard_plan_sha256 is not None:
        command.extend([
            "--shard-plan-sha256",
            _require_sha(shard_plan_sha256, "approved shard-plan SHA-256"),
            "--runner-sha256",
            _require_sha(runner_sha256, "approved runner SHA-256"),
        ])
    command.append("--execute")
    return command


def build_combine_plan(
    *,
    contract: CombineContract,
    parameters: sh.Parameters,
    shard_plan_summary: dict[str, Any],
    shards: Sequence[ShardSnapshot],
    cohort_ids_path: Path,
    cohort_ids_sha256: str,
    cohort_ids_source_path: Path,
    cohort_ids_source_sha256: str,
    environment: dict[str, Any],
    resources: sh.ResourceOptions,
    plan_dir: Path,
    run_dir: Path,
    created_utc: str,
    shard_plan_sha256: str | None = None,
    runner_sha256: str | None = None,
    cpu: int = 0,
) -> dict[str, Any]:
    """Pure plan construction; used both to plan and to reproduce a plan at run."""
    if contract.individuals != EXPECTED_INDIVIDUALS:
        _fail("Production combine plan must cover the frozen 1964 cohort")
    _validate_environment(environment)
    if resources != _resources_from_value(resources.as_dict(), "combine"):
        _fail("Combine resources are not canonical")
    if not isinstance(created_utc, str) or not created_utc:
        _fail("Plan created_utc is missing")
    selected_cpu = _plan_cpu({"cpu": cpu})
    actual_shard_plan_sha256 = _require_sha(
        shard_plan_summary.get("sha256"), "shard plan summary SHA-256"
    )
    actual_runner_sha256 = _require_sha(
        environment["shard_runner"].get("sha256"), "recorded shard runner SHA-256"
    )
    sha_binding = _make_sha_binding(
        expected_shard_plan_sha256=shard_plan_sha256,
        expected_runner_sha256=runner_sha256,
        actual_shard_plan_sha256=actual_shard_plan_sha256,
        actual_runner_sha256=actual_runner_sha256,
    )
    plan_dir = _absolute_path(plan_dir, "combine plan directory")
    run_dir = _absolute_path(run_dir, "combine run directory")
    cohort_ids_path = _absolute_path(cohort_ids_path, "cohort IDs file")
    cohort_ids_source_path = _absolute_path(
        cohort_ids_source_path, "cohort IDs source file"
    )
    if not _is_under(cohort_ids_path, cp_input.OUTPUT_BASE):
        _fail("Cohort IDs file is not under the frozen CP input v2 base")
    if not _is_under(plan_dir, PLANS_BASE) or plan_dir == PLANS_BASE:
        _fail("Combine plan directory must be a descendant of the combine plan base")
    if not _is_under(run_dir, RUNS_BASE) or run_dir == RUNS_BASE:
        _fail("Combine run directory must be a descendant of the combine run base")
    if plan_dir == run_dir:
        _fail("Combine plan and run directories must differ")
    plan_file = plan_dir / "plan.json"
    if shard_plan_summary.get("parameters_sha256") != parameters.sha256() or shard_plan_summary.get("target") != "all":
        _fail("Shard plan summary is inconsistent with the combine plan")
    if shard_plan_summary.get("chromosomes") != list(CHROMOSOMES):
        _fail("Shard plan summary chromosome set is not the all-chromosome set")
    if shard_plan_summary.get("selected_subgenomes") != list(contract.subgenomes):
        _fail("Shard plan summary does not select this combine plan's subgenomes")
    if shard_plan_summary.get("selected_chromosomes") != list(contract.chromosomes):
        _fail("Shard plan summary does not select this combine plan's chromosomes")
    if not isinstance(shards, Sequence) or len(shards) != shard_plan_summary.get("selected_job_count"):
        _fail("Shard snapshots do not match the selected shard plan job count")
    _plan_coverage(contract, shards)
    by_chrom: dict[str, list[ShardSnapshot]] = {chrom: [] for chrom in contract.chromosomes}
    for shard in shards:
        if shard.parameters_sha256 != parameters.sha256():
            _fail(f"Shard snapshot {shard.tag} parameters differ from the combine plan")
        _require_sha(shard.status_sha256, f"{shard.tag} status hash")
        _require_abs_string(shard.status_file, f"{shard.tag} status file")
        if not _is_under(Path(shard.status_file), sh.OUTPUT_BASE):
            _fail(f"Shard snapshot {shard.tag} status file is outside the shard base")
        _require_abs_string(shard.output_prefix, f"{shard.tag} output prefix")
        if not _is_under(Path(shard.output_prefix + ".out"), sh.OUTPUT_BASE):
            _fail(f"Shard snapshot {shard.tag} output prefix is outside the shard base")
        declared = shard.declared()
        if set(declared) != set(COMBINE_INPUT_SUFFIXES):
            _fail(f"Shard snapshot {shard.tag} does not declare exactly the five combine inputs")
        for suffix, digest in declared.items():
            _require_sha(digest, f"{shard.tag} {suffix} hash")
        by_chrom[shard.chromosome].append(shard)
    for chrom in contract.chromosomes:
        by_chrom[chrom].sort(key=lambda item: item.start)
    subgenome_plans: dict[str, Any] = {}
    for subgenome in contract.subgenomes:
        chroms = [chrom for chrom in contract.chromosomes if chrom.endswith(subgenome)]
        if len(chroms) != 7:
            _fail(f"Subgenome {subgenome} does not have exactly seven chromosomes")
        merge_records: list[dict[str, Any]] = []
        roots: list[str] = []
        for chrom in chroms:
            root = run_dir / "merged" / chrom / chrom
            files = {suffix: f"{root}.{suffix}" for suffix in COMBINE_INPUT_SUFFIXES}
            merge_records.append(
                {
                    "chromosome": chrom,
                    "root": str(root),
                    "files": files,
                    "rows": contract.individuals,
                    "columns": contract.individuals,
                    "shards": [item.as_dict() for item in by_chrom[chrom]],
                }
            )
            roots.append(str(root))
        sg_dir = run_dir / "combine" / f"sg{subgenome}"
        prefix = sg_dir / "combine"
        argv = _combine_argv(prefix, roots)
        command = sh.full_command(argv, cpu=selected_cpu)
        subgenome_plans[subgenome] = {
            "chromosomes": chroms,
            "merge": merge_records,
            "combine": {
                "sg_dir": str(sg_dir),
                "output_prefix": str(prefix),
                "roots": roots,
                "argv": argv,
                "command": command,
                "outputs": {suffix: f"{prefix}.{suffix}" for suffix in COMBINE_INPUT_SUFFIXES},
                "stdout_log": str(sg_dir / "stdout.log"),
            },
        }
    plan = {
        "schema": SCHEMA,
        "stage": "combine_plan_only",
        "created_utc": created_utc,
        "combiner": environment["combiner"],
        "frozen_interfaces": environment,
        "shard_plan": shard_plan_summary,
        "sha_binding": sha_binding,
        "cpu": selected_cpu,
        "target_subgenomes": list(contract.subgenomes),
        "target_chromosomes": list(contract.chromosomes),
        "parameters": parameters.as_dict(),
        "parameters_sha256": parameters.sha256(),
        "cp_region_chunks": {
            "value": parameters.region_chunks,
            "meaning": "expected chunks per region (ChromoPainter -k); not a clustering K",
        },
        "source_cohort": {
            "individuals": contract.individuals,
            "ids_file": str(cohort_ids_path),
            "ids_sha256": _require_sha(cohort_ids_sha256, "cohort IDs hash"),
            "cohort_ids_source_path": str(cohort_ids_source_path),
            "cohort_ids_source_sha256": _require_sha(cohort_ids_source_sha256, "cohort source hash"),
            "order": "lr.ids tab-order",
        },
        "cohort": {
            "individuals": contract.individuals,
            "recipient_rows": contract.individuals,
            "donor_columns": contract.individuals,
            "chromosomes": list(contract.chromosomes),
            "subgenomes": list(contract.subgenomes),
        },
        "run_dir": str(run_dir),
        "plan_dir": str(plan_dir),
        "plan_file": str(plan_file),
        "resources": resources.as_dict(),
        "driver_argv": _plan_driver_command(
            plan_file,
            cpu=selected_cpu,
            shard_plan_sha256=shard_plan_sha256,
            runner_sha256=runner_sha256,
        ),
        "driver_environment": {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
        },
        "execution_gate": {
            "plan_does_not_execute": True,
            "explicit_execute_required": "--execute",
            "no_automatic_launch": True,
        },
        "subgenomes": subgenome_plans,
        "semantics": {
            "statistics_and_formal_diagnostics_are_separate": True,
            "cp_region_k_is_not_clustering_K": True,
            "legacy_24_c_used": False,
            "legacy_24_c_usable_for_1964": False,
            "complete_genome_flag_C_used": False,
            "combine_inputs": list(COMBINE_INPUT_SUFFIXES),
            "rows_and_columns_preserved": [contract.individuals, contract.individuals],
            "five_files_concatenated_and_hashed_independently_per_chromosome": True,
            "seven_roots_per_subgenome": 7,
            "subgenomes_selected": list(contract.subgenomes),
            "subgenome_status_checks_are_isolated": True,
            "shards_cover_1_to": contract.individuals,
            "approved_shard_plan_and_runner_sha_required_for_execution": True,
            "single_cpu_core": selected_cpu,
        },
        "statistics_contract": [
            "c factor read from each combined chunkcounts file",
            "c value read from each official combine stdout log",
            "actual matrix byte sizes and SHA-256 values",
            "actual GNU time wall clock and maximum RSS",
            "num.regions totals and ranges",
        ],
        "formal_diagnostics_contract": [
            "frozen interfaces and plan reproducibility",
            "complete diploid -a shard statuses (dense or recorded fold mode) and exactly 1..1964 coverage",
            "all declared input hashes rehashed while streaming",
            "each chromosome output is 1964 x 1964",
            "official combine argv has seven roots and no -C",
            "combine success, exit status, c positivity and c consistency",
            "bidirectional num.regions checks for both region files",
            "legacy 24-person c is not used",
        ],
    }
    if parameters.sha256() != plan["parameters_sha256"]:
        _fail("Internal parameters hash inconsistency")
    return plan


@dataclass(frozen=True)
class SourceMeta:
    tag: str
    suffix: str
    start: int
    end: int
    expected_sha256: str


@dataclass(frozen=True)
class MatrixMergeResult:
    suffix: str
    sha256: str
    bytes: int
    rows: int
    donor_columns: int
    source_count: int
    region_counts: tuple[float, ...] | None


@dataclass(frozen=True)
class CombinedMatrixResult:
    suffix: str
    sha256: str
    bytes: int
    rows: int
    donor_columns: int
    c_factor: float | None
    region_counts: tuple[float, ...] | None


def _matrix_header(ids: Sequence[str], region_column: bool) -> bytes:
    middle = "num.regions " if region_column else ""
    return f"Recipient {middle}{' '.join(ids)}\n".encode("utf-8")


def _line_tokens(raw: bytes, label: str) -> list[bytes]:
    if not raw.endswith(b"\n") or raw.endswith(b"\r\n"):
        _fail(f"{label} does not end with a bare LF")
    tokens = raw[:-1].split()
    if not tokens:
        _fail(f"{label} is empty")
    return tokens


def _parse_region_token(raw: bytes, label: str) -> float:
    if not _NUMBER_RE.fullmatch(raw.decode("ascii", errors="strict")):
        _fail(f"{label} num.regions is not numeric")
    value = float(raw)
    if not math.isfinite(value) or value < 0:
        _fail(f"{label} num.regions is not finite nonnegative")
    return value


def merge_matrix_streams(
    pieces: Iterable[tuple[SourceMeta, BinaryIO]],
    *,
    ids: Sequence[str],
    suffix: str,
    region_column: bool,
    output: BinaryIO,
) -> MatrixMergeResult:
    """Stream-merge one matrix, rehashing each input in the same pass."""
    header = _matrix_header(ids, region_column)
    output.write(header)
    output_digest = hashlib.sha256(header)
    output_bytes = len(header)
    expected_next = 1
    seen: set[int] = set()
    region_counts = [0.0] * len(ids) if region_column else None
    source_count = 0
    expected_header_tokens = header[:-1].split()
    expected_width = len(ids) + (2 if region_column else 1)
    for meta, stream in pieces:
        if meta.suffix != suffix:
            _fail(f"Matrix source suffix mismatch for {meta.tag}: {meta.suffix} != {suffix}")
        if meta.start != expected_next or meta.end < meta.start or meta.end > len(ids):
            _fail(f"Matrix source {meta.tag} is not the next contiguous recipient range")
        expected_next = meta.end + 1
        _require_sha(meta.expected_sha256, f"{meta.tag} declared hash")
        source_digest = hashlib.sha256()
        raw_header = stream.readline()
        source_digest.update(raw_header)
        header_tokens = _line_tokens(raw_header, f"{meta.tag} header")
        if header_tokens != expected_header_tokens:
            _fail(f"Matrix source {meta.tag} header differs from the frozen cohort order")
        for position in range(meta.start - 1, meta.end):
            raw = stream.readline()
            if raw == b"":
                _fail(f"Matrix source {meta.tag} ended before recipient {position + 1}")
            source_digest.update(raw)
            tokens = _line_tokens(raw, f"{meta.tag} row {position + 1}")
            if len(tokens) != expected_width:
                _fail(f"Matrix source {meta.tag} row {position + 1} has the wrong width")
            if tokens[0] != ids[position].encode("utf-8"):
                _fail(f"Matrix source {meta.tag} recipient order differs at row {position + 1}")
            if region_column:
                region_counts[position] += _parse_region_token(
                    tokens[1], f"{meta.tag} row {position + 1}"  # type: ignore[index]
                )
            if position + 1 in seen:
                _fail(f"Matrix source {meta.tag} repeats recipient {position + 1}")
            seen.add(position + 1)
            output.write(raw)
            output_digest.update(raw)
            output_bytes += len(raw)
        extra = stream.readline()
        if extra:
            _fail(f"Matrix source {meta.tag} has bytes after its declared recipient range")
        actual_sha = source_digest.hexdigest()
        if actual_sha != meta.expected_sha256:
            _fail(f"Matrix source {meta.tag} {suffix} actual SHA differs from the shard status")
        source_count += 1
    if source_count == 0 or expected_next != len(ids) + 1 or len(seen) != len(ids):
        _fail(f"Matrix sources for {suffix} do not cover every recipient exactly once")
    return MatrixMergeResult(
        suffix=suffix,
        sha256=output_digest.hexdigest(),
        bytes=output_bytes,
        rows=len(ids),
        donor_columns=len(ids),
        source_count=source_count,
        region_counts=None if region_counts is None else tuple(region_counts),
    )


def inspect_combined_matrix(
    stream: BinaryIO,
    *,
    ids: Sequence[str],
    suffix: str,
    region_column: bool,
    with_cfactor: bool,
) -> CombinedMatrixResult:
    """Read one final matrix once; validate shape, labels and numeric domains."""
    digest = hashlib.sha256()
    byte_count = 0
    c_factor: float | None = None
    region_counts = [0.0] * len(ids) if region_column else None
    expected_header_tokens = _matrix_header(ids, region_column)[:-1].split()
    expected_width = len(ids) + (2 if region_column else 1)

    def read_line(label: str) -> bytes:
        nonlocal byte_count
        raw = stream.readline()
        if raw == b"":
            _fail(f"Combined {suffix} ended while reading {label}")
        digest.update(raw)
        byte_count += len(raw)
        return raw

    first = read_line("first line")
    if with_cfactor:
        tokens = _line_tokens(first, f"Combined {suffix} #Cfactor")
        if len(tokens) != 2 or tokens[0] != b"#Cfactor":
            _fail(f"Combined {suffix} lacks its #Cfactor line")
        try:
            c_factor = float(tokens[1])
        except ValueError as exc:
            _fail(f"Combined {suffix} #Cfactor is not a number: {exc}")
        header_raw = read_line("header")
    else:
        header_raw = first
    if _line_tokens(header_raw, f"Combined {suffix} header") != expected_header_tokens:
        _fail(f"Combined {suffix} header differs from the 1964 cohort order")
    for position in range(len(ids)):
        raw = read_line(f"row {position + 1}")
        tokens = _line_tokens(raw, f"Combined {suffix} row {position + 1}")
        if len(tokens) != expected_width:
            _fail(f"Combined {suffix} row {position + 1} has the wrong width")
        if tokens[0] != ids[position].encode("utf-8"):
            _fail(f"Combined {suffix} recipient order differs at row {position + 1}")
        number_tokens = tokens[1:]
        if region_column:
            region_counts[position] = _parse_region_token(  # type: ignore[index]
                number_tokens[0], f"Combined {suffix} row {position + 1}"
            )
            number_tokens = number_tokens[1:]
        total = 0.0
        for token in number_tokens:
            try:
                value = float(token)
            except ValueError:
                _fail(f"Combined {suffix} row {position + 1} contains a non-numeric cell")
            if not math.isfinite(value) or value < 0:
                _fail(f"Combined {suffix} row {position + 1} contains an invalid cell")
            total += value
        if suffix == "chunkcounts.out" and total <= 0:
            _fail(f"Combined {suffix} row {position + 1} has a nonpositive count sum")
    if stream.readline() != b"":
        _fail(f"Combined {suffix} has extra data after its 1964 recipient rows")
    if with_cfactor and c_factor is None:
        _fail(f"Combined {suffix} is missing c")
    return CombinedMatrixResult(
        suffix=suffix,
        sha256=digest.hexdigest(),
        bytes=byte_count,
        rows=len(ids),
        donor_columns=len(ids),
        c_factor=c_factor,
        region_counts=None if region_counts is None else tuple(region_counts),
    )


def _region_close(expected: Sequence[float], actual: Sequence[float]) -> tuple[bool, float]:
    if len(expected) != len(actual):
        return False, math.inf
    maximum = 0.0
    for left, right in zip(expected, actual):
        left_value = float(left)
        right_value = float(right)
        if not math.isfinite(left_value) or not math.isfinite(right_value):
            return False, math.inf
        maximum = max(maximum, abs(left_value - right_value))
    scale = max(
        [REGION_ABS_TOL]
        + [abs(float(value)) for value in expected]
        + [abs(float(value)) for value in actual]
    )
    return maximum <= max(REGION_ABS_TOL, REGION_REL_TOL * scale), maximum


def _sum_vectors(vectors: Sequence[Sequence[float]], reverse: bool = False) -> tuple[float, ...]:
    ordered = list(reversed(vectors)) if reverse else list(vectors)
    size = len(ordered[0])
    totals = [0.0] * size
    for vector in ordered:
        if len(vector) != size:
            _fail("num.regions vectors have inconsistent lengths")
        for index, value in enumerate(vector):
            totals[index] += float(value)
    return tuple(totals)


def _reverse_num_regions(
    combined: Sequence[float], chromosome_vectors: Sequence[Sequence[float]]
) -> tuple[bool, float]:
    """Reverse direction: subtract the other chromosomes from the combined row."""
    if not chromosome_vectors:
        return False, math.inf
    size = len(combined)
    if any(len(vector) != size for vector in chromosome_vectors):
        return False, math.inf
    overall = 0.0
    for index, chromosome_vector in enumerate(chromosome_vectors):
        # Sum the other-vector matrix by recipient, not as one flattened total.
        other_sums = [0.0] * size
        other_vectors = list(chromosome_vectors)
        del other_vectors[index]
        for vector in other_vectors:
            for column, value in enumerate(vector):
                other_sums[column] += float(value)
        inferred = tuple(float(combined[column]) - other_sums[column] for column in range(size))
        close, difference = _region_close(inferred, chromosome_vector)
        if not close:
            return False, difference
        overall = max(overall, difference)
    return True, overall


def parse_combine_stdout(
    text: str,
    *,
    output_prefix: str,
    expected_roots: int,
    expected_individuals: int,
    c_factor: float,
) -> dict[str, Any]:
    """Require official success text, no warnings, positive c, and c agreement."""
    lines = text.splitlines()
    for line in lines:
        if re.search(r"(?i)\bwarning\b", line):
            _fail(f"Official combine emitted a warning: {line.strip()}")
        if re.search(r"(?i)(error (reading|writing|opening)|cannot continue|failed to)", line):
            _fail(f"Official combine emitted an error: {line.strip()}")
    root_lines = [match for match in (_ROOT_LINE.fullmatch(line) for line in lines) if match]
    written_lines = [
        match for match in (_WRITTEN_LINE.fullmatch(line) for line in lines) if match
    ]
    completed = [line for line in lines if line == "ChromoCombine completed successfully."]
    if len(root_lines) != 1:
        _fail("Official combine did not emit exactly one summed-roots success line")
    root_match = root_lines[0]
    if int(root_match.group(1)) != expected_roots:
        _fail("Official combine sums a different number of roots than seven")
    if int(root_match.group(2)) != expected_individuals:
        _fail("Official combine reports a different individual count")
    if root_match.group(3) != output_prefix:
        _fail("Official combine output root differs from the requested prefix")
    if len(written_lines) != 1:
        _fail("Official combine did not emit exactly one chunkcounts c success line")
    written = written_lines[0]
    if written.group(1) != output_prefix + ".chunkcounts.out":
        _fail("Official combine reports an unexpected chunkcounts output path")
    try:
        stdout_c = float(written.group(2))
    except ValueError as exc:
        _fail(f"Official combine stdout c is not numeric: {exc}")
    if not math.isfinite(stdout_c) or stdout_c <= 0:
        _fail("Official combine stdout c is not finite positive")
    if not math.isfinite(c_factor) or c_factor <= 0:
        _fail("Official combine #Cfactor is not finite positive")
    difference = abs(stdout_c - c_factor)
    if difference > max(1e-12, C_STDOUT_REL_TOL * max(abs(stdout_c), abs(c_factor))):
        _fail("Official combine #Cfactor and stdout c differ beyond tolerance")
    if len(completed) != 1:
        _fail("Official combine did not emit exactly one successful completion line")
    if not any("When using these files with fineSTRUCTURE" in line for line in lines):
        _fail("Official combine did not report a positive-c fineSTRUCTURE notice")
    return {
        "root_count": expected_roots,
        "individuals": expected_individuals,
        "stdout_c": stdout_c,
        "c_factor": c_factor,
        "c_abs_difference": difference,
    }


def _run_command(
    command: Sequence[str],
    *,
    output_dir: Path,
    log_path: Path,
    timeout_seconds: float,
    min_free_bytes: int,
    max_address_space_bytes: int | None,
) -> dict[str, Any]:
    before = shutil.disk_usage(output_dir).free
    if before < min_free_bytes:
        return {
            "exit_code": None,
            "timed_out": False,
            "disk_reserve_hit": True,
            "wallclock_seconds": 0.0,
            "disk_free_before_bytes": before,
            "disk_free_after_bytes": before,
            "launch_skipped": True,
            "launch_error": f"free space below reserve before launch: {before} < {min_free_bytes}",
        }
    environment = os.environ.copy()
    environment.update(
        {
            "PYTHONDONTWRITEBYTECODE": "1",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
        }
    )
    preexec = None
    if max_address_space_bytes is not None:
        limit = max_address_space_bytes

        def preexec() -> None:  # type: ignore[no-untyped-def]
            resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    try:
        with _open_exclusive(log_path, "official combine stdout log") as log_handle:
            process = subprocess.Popen(
                list(command),
                stdout=log_handle,
                stderr=subprocess.STDOUT,
                close_fds=True,
                start_new_session=True,
                cwd=str(output_dir),
                env=environment,
                preexec_fn=preexec,
            )
    except (OSError, CombineError) as exc:
        return {
            "exit_code": None,
            "timed_out": False,
            "disk_reserve_hit": False,
            "wallclock_seconds": 0.0,
            "disk_free_before_bytes": before,
            "disk_free_after_bytes": before,
            "launch_skipped": False,
            "launch_error": f"cannot launch official fs combine: {exc}",
        }
    try:
        waited = sh._monitor_process(
            process,
            output_dir=output_dir,
            timeout_seconds=timeout_seconds,
            min_free_bytes=min_free_bytes,
        )
    except BaseException:
        if process.poll() is None:
            sh._terminate_process_group(process)
        raise
    after = shutil.disk_usage(output_dir).free
    waited["disk_free_before_bytes"] = before
    waited["disk_free_after_bytes"] = after
    waited["launch_skipped"] = False
    if after < min_free_bytes:
        waited["disk_reserve_hit"] = True
        if waited.get("exit_code") == 0:
            waited["launch_error"] = f"free space below reserve after exit: {after} < {min_free_bytes}"
    return waited


@dataclass
class RunState:
    plan: dict[str, Any]
    plan_sha256: str
    run_dir: Path
    contract: CombineContract
    started_utc: str
    formal_checks: dict[str, Any] = field(default_factory=dict)
    statistics: dict[str, Any] = field(default_factory=dict)
    run_files: dict[str, str] = field(default_factory=dict)
    stage: str = "preflight"
    cpu: int = 0
    sha_binding: dict[str, Any] | None = None


def _record_file(state: RunState, path: Path, digest: str) -> None:
    relative = path.relative_to(state.run_dir).as_posix()
    if relative in state.run_files:
        _fail(f"Duplicate run artifact: {relative}")
    state.run_files[relative] = digest


def _write_sha_manifest(path: Path, entries: dict[str, str], label: str) -> str:
    text = "".join(f"{entries[name]}  {name}\n" for name in sorted(entries))
    return _write_bytes_exclusive(path, text.encode("utf-8"), label)


def _finalize_success(state: RunState, *, plan: dict[str, Any], started: str) -> dict[str, Any]:
    all_passed = all(
        isinstance(item, dict) and item.get("passed") is True
        for item in state.formal_checks.values()
    )
    if not all_passed:
        _fail("Formal diagnostics contain a failed or incomplete check")
    finished = sh._utc_now()
    diagnostics = {
        "schema": DIAGNOSTICS_SCHEMA,
        "status": "complete",
        "passed": True,
        "run_dir": str(state.run_dir),
        "plan_sha256": state.plan_sha256,
        "created_utc": finished,
        "scope": (
            "formal checks of the frozen combine mechanics, matrix identity, and "
            "c consistency only; this is not a scientific c-calibration or "
            "population-genetic acceptance test"
        ),
        "checks": state.formal_checks,
        "errors": [],
    }
    diagnostics_sha = _write_json_exclusive(
        state.run_dir / "formal_diagnostics.json", diagnostics, "formal diagnostics"
    )
    state.statistics.update(
        {
            "schema": STATISTICS_SCHEMA,
            "status": "complete",
            "kind": "descriptive_statistics_not_a_formal_gate",
            "created_utc": finished,
            "plan_sha256": state.plan_sha256,
            "run_dir": str(state.run_dir),
            "python_max_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "formal_diagnostics_file": "formal_diagnostics.json",
            "formal_diagnostics_sha256": diagnostics_sha,
        }
    )
    statistics_sha = _write_json_exclusive(
        state.run_dir / "statistics.json", state.statistics, "statistics"
    )
    status = {
        "schema": STATUS_SCHEMA,
        "stage": "subgenome_combine",
        "status": "complete",
        "validated": True,
        "run_dir": str(state.run_dir),
        "plan_file": plan["plan_file"],
        "plan_sha256": state.plan_sha256,
        "shard_plan": plan["shard_plan"],
        "sha_binding": state.sha_binding,
        "cpu": state.cpu,
        "cohort": plan["cohort"],
        "run_manifest_file": str(state.run_dir / "SHA256SUMS"),
        "statistics_file": str(state.run_dir / "statistics.json"),
        "statistics_sha256": statistics_sha,
        "formal_diagnostics_file": str(state.run_dir / "formal_diagnostics.json"),
        "formal_diagnostics_sha256": diagnostics_sha,
        "started_utc": started,
        "finished_utc": finished,
        "tool_exit_code": 0,
        "legacy_24_c_used": False,
        "legacy_24_c_usable_for_1964": False,
        "validation_scope": (
            "formal combine mechanics, 1964 x 1964 matrices and num.regions; "
            "c is reported, not scientifically validated by this stage"
        ),
        "c_factors": {
            sg: state.statistics.get("subgenomes", {}).get(sg, {}).get("c_factor")
            for sg in plan["subgenomes"]
        },
    }
    status_sha = _write_json_exclusive(state.run_dir / "status.json", status, "run status")
    entries = dict(state.run_files)
    entries["formal_diagnostics.json"] = diagnostics_sha
    entries["statistics.json"] = statistics_sha
    entries["status.json"] = status_sha
    _write_sha_manifest(state.run_dir / "SHA256SUMS", entries, "run SHA256SUMS")
    return {
        "status": "complete",
        "validated": True,
        "run_dir": str(state.run_dir),
        "status_file": str(state.run_dir / "status.json"),
        "statistics_file": str(state.run_dir / "statistics.json"),
        "formal_diagnostics_file": str(state.run_dir / "formal_diagnostics.json"),
        "c_factors": status["c_factors"],
    }


def _write_failure_documents(state: RunState, error: Exception, finished: str) -> None:
    formal = {
        "schema": DIAGNOSTICS_SCHEMA,
        "status": "failed",
        "passed": False,
        "stage": state.stage,
        "run_dir": str(state.run_dir),
        "plan_sha256": state.plan_sha256,
        "created_utc": finished,
        "checks": state.formal_checks,
        "errors": [f"{type(error).__name__}: {error}"],
    }
    formal_sha = _write_json_exclusive(
        state.run_dir / "formal_diagnostics.json", formal, "failed formal diagnostics"
    )
    statistics = dict(state.statistics)
    statistics.update(
        {
            "status": "failed",
            "created_utc": finished,
            "failure_stage": state.stage,
            "error": f"{type(error).__name__}: {error}",
            "formal_diagnostics_file": "formal_diagnostics.json",
            "formal_diagnostics_sha256": formal_sha,
        }
    )
    statistics_sha = _write_json_exclusive(
        state.run_dir / "statistics.json", statistics, "partial statistics"
    )
    status = {
        "schema": STATUS_SCHEMA,
        "stage": "subgenome_combine",
        "status": "failed",
        "validated": False,
        "run_dir": str(state.run_dir),
        "plan_sha256": state.plan_sha256,
        "shard_plan": state.plan.get("shard_plan"),
        "sha_binding": state.sha_binding,
        "cpu": state.cpu,
        "statistics_file": str(state.run_dir / "statistics.json"),
        "statistics_sha256": statistics_sha,
        "formal_diagnostics_file": str(state.run_dir / "formal_diagnostics.json"),
        "formal_diagnostics_sha256": formal_sha,
        "failure_stage": state.stage,
        "error": f"{type(error).__name__}: {error}",
        "started_utc": state.started_utc,
        "finished_utc": finished,
        "tool_exit_code": 1,
        "legacy_24_c_used": False,
        "legacy_24_c_usable_for_1964": False,
        "run_manifest_file": None,
    }
    _write_json_exclusive(state.run_dir / "status.json", status, "failed run status")


def _read_expected_sources(
    state: RunState, sources: CombineSources, plan: dict[str, Any]
) -> None:
    _plan_coverage(state.contract, sources.snapshots)
    state.formal_checks["shard_input_contract"] = {
        "passed": True,
        "statuses_complete_and_validated": len(sources.snapshots),
        "all_have_five_combine_inputs": len(sources.snapshots) * len(COMBINE_INPUT_SUFFIXES),
        "coverage_per_chromosome": EXPECTED_INDIVIDUALS,
        "chromosome_count": len(state.contract.chromosomes),
        "frozen_input_schema": cp_input.SCHEMA,
        "all_ranges_nonoverlapping_and_exact_1_to_1964": True,
    }


def execute_plan(
    plan: dict[str, Any],
    plan_sha256: str,
    sources: CombineSources,
    *,
    preflight_reproduced: bool = False,
) -> dict[str, Any]:
    """Execute only after explicit CLI gating; never called by plan building."""
    if preflight_reproduced is not True:
        _fail("Execution requires a reproduced, SHA-verified plan from run preflight")
    sha_binding = _execution_sha_binding(plan, sources)
    plan_cpu = _plan_cpu(plan)
    started = sh._utc_now()
    run_dir = _create_new_directory(Path(plan["run_dir"]), RUNS_BASE, "combine run directory")
    state = RunState(
        plan=plan,
        plan_sha256=plan_sha256,
        run_dir=run_dir,
        contract=sources.contract,
        started_utc=started,
        cpu=plan_cpu,
        sha_binding=sha_binding,
    )
    state.statistics = {
        "schema": STATISTICS_SCHEMA,
        "kind": "descriptive_statistics_not_a_formal_gate",
        "plan_sha256": plan_sha256,
        "run_dir": str(run_dir),
        "cohort": plan["cohort"],
        "per_chromosome": {},
        "subgenomes": {},
        "totals": {
            "per_chromosome_matrix_bytes": 0,
            "combined_matrix_bytes": 0,
            "merge_wall_seconds": 0.0,
            "combine_wall_seconds": 0.0,
            "maximum_rss_bytes": 0,
        },
    }
    state.formal_checks["frozen_interfaces_and_plan_identity"] = {
        "passed": True,
        "plan_file": plan["plan_file"],
        "plan_sha256": plan_sha256,
        "shard_runner_sha256": plan["frozen_interfaces"]["shard_runner"]["sha256"],
        "cp_input_builder_sha256": plan["frozen_interfaces"]["cp_input_builder"]["sha256"],
        "official_fs_sha256": plan["frozen_interfaces"]["official_fs"]["sha256"],
        "combiner_sha256": plan["frozen_interfaces"]["combiner"]["sha256"],
        "complete_genome_flag_C_used": False,
        "legacy_24_c_used": False,
        "plan_does_not_auto_execute": True,
        "plan_reproduced_from_current_sources_before_run": True,
        "plan_sha256_verified_against_plan_file_and_SHA256SUMS": True,
    }
    state.formal_checks["approved_sha_binding"] = {
        "passed": True,
        "expected_shard_plan_sha256": sha_binding["expected_shard_plan_sha256"],
        "expected_runner_sha256": sha_binding["expected_runner_sha256"],
        "actual_shard_plan_sha256": sha_binding["actual_shard_plan_sha256"],
        "actual_runner_sha256": sha_binding["actual_runner_sha256"],
        "verified": True,
        "runner_sha256_source": RUNNER_SHA256_SOURCE,
        "shard_plan_job_count": plan["shard_plan"]["job_count"],
        "shard_plan_chromosome_count": len(plan["shard_plan"]["chromosomes"]),
        "selected_job_count": plan["shard_plan"]["selected_job_count"],
        "single_cpu_core": plan_cpu,
    }
    try:
        _read_expected_sources(state, sources, plan)
        resources = _resources_from_value(plan["resources"], "combine plan")
        initial_free = shutil.disk_usage(run_dir).free
        if initial_free < resources.min_free_bytes:
            _fail("Free space is below the combine reserve before work starts")
        state.formal_checks["initial_disk_reserve"] = {
            "passed": True,
            "free_bytes_before": initial_free,
            "minimum_free_bytes": resources.min_free_bytes,
        }
        ids = sources.contract.ids
        resources_by_sg = plan["subgenomes"]
        per_chrom_region: dict[str, dict[str, tuple[float, ...]]] = {}
        state.stage = "merge_five_matrices_per_chromosome"
        for subgenome in sources.contract.subgenomes:
            sg_plan = resources_by_sg[subgenome]
            for merge_plan in sg_plan["merge"]:
                chrom = merge_plan["chromosome"]
                chrom_dir = Path(merge_plan["root"]).parent
                _create_new_directory(chrom_dir, RUNS_BASE, f"merged directory {chrom}")
                shards_plan = merge_plan["shards"]
                shards = [ShardSnapshot(**{
                    "tag": item["tag"],
                    "chromosome": item["chromosome"],
                    "start": item["recipient_range"][0],
                    "end": item["recipient_range"][1],
                    "status_file": item["status_file"],
                    "status_sha256": item["status_sha256"],
                    "output_prefix": item["output_prefix"],
                    "declared_sha256": tuple(item["declared_sha256"].items()),
                    "parameters_sha256": item["parameters_sha256"],
                    "input_provenance_sha256": item["input_provenance_sha256"],
                }) for item in shards_plan]
                start_monotonic = time.monotonic()
                files: dict[str, Any] = {}
                region_vectors: dict[str, tuple[float, ...]] = {}
                for suffix in COMBINE_INPUT_SUFFIXES:
                    output_path = Path(merge_plan["files"][suffix])
                    if not os.path.lexists(chrom_dir):
                        _fail(f"Merged directory disappeared: {chrom_dir}")
                    def source_generator(
                        suffix_name: str = suffix,
                        shard_list: list[ShardSnapshot] = shards,
                    ) -> Iterable[tuple[SourceMeta, BinaryIO]]:
                        for shard in shard_list:
                            path = Path(shard.output_prefix + "." + suffix_name)
                            meta = SourceMeta(
                                tag=shard.tag,
                                suffix=suffix_name,
                                start=shard.start,
                                end=shard.end,
                                expected_sha256=shard.declared()[suffix_name],
                            )
                            with _open_input_stream(path, f"shard input {shard.tag} {suffix_name}") as stream:
                                yield meta, stream

                    with _open_exclusive(output_path, f"merged {chrom} {suffix}") as output:
                        result = merge_matrix_streams(
                            source_generator(),
                            ids=ids,
                            suffix=suffix,
                            region_column=suffix in REGION_SUFFIXES,
                            output=output,
                        )
                    files[suffix] = {
                        "sha256": result.sha256,
                        "bytes": result.bytes,
                        "source_count": result.source_count,
                    }
                    if result.region_counts is not None:
                        region_vectors[suffix] = result.region_counts
                    _record_file(state, output_path, result.sha256)
                wall = time.monotonic() - start_monotonic
                if set(region_vectors) != set(REGION_SUFFIXES):
                    _fail(f"Chromosome {chrom} lacks both region count matrices")
                close, difference = _region_close(
                    region_vectors[REGION_SUFFIXES[0]], region_vectors[REGION_SUFFIXES[1]]
                )
                if not close:
                    _fail(
                        f"Chromosome {chrom} regionchunkcounts/regionsquared num.regions disagree "
                        f"(max_abs={difference})"
                    )
                per_chrom_stats = {
                    "files": files,
                    "wall_seconds": wall,
                    "region_num_difference_between_region_files": difference,
                    "region_num.regions_total": sum(region_vectors[REGION_SUFFIXES[0]]),
                }
                per_chrom_region[chrom] = region_vectors
                state.statistics["per_chromosome"][chrom] = per_chrom_stats
                state.statistics["totals"]["per_chromosome_matrix_bytes"] += sum(
                    item["bytes"] for item in files.values()
                )
                manifest_entries = {
                    f"{chrom}.{suffix}": files[suffix]["sha256"]
                    for suffix in COMBINE_INPUT_SUFFIXES
                }
                manifest_sha = _write_sha_manifest(
                    chrom_dir / "SHA256SUMS", manifest_entries, f"merged {chrom} SHA256SUMS"
                )
                _record_file(state, chrom_dir / "SHA256SUMS", manifest_sha)
        state.statistics["totals"]["merge_wall_seconds"] = sum(
            record["wall_seconds"] for record in state.statistics["per_chromosome"].values()
        )
        state.formal_checks["per_chromosome_merged_matrices"] = {
            "passed": True,
            "chromosomes": list(state.contract.chromosomes),
            "rows_per_chromosome": EXPECTED_INDIVIDUALS,
            "donor_columns_per_chromosome": EXPECTED_INDIVIDUALS,
            "five_files_per_chromosome": len(COMBINE_INPUT_SUFFIXES),
            "all_declared_input_hashes_verified_while_streaming": True,
        }
        state.formal_checks["num_regions_per_chromosome_both_files"] = {
            "passed": True,
            "chromosomes_checked": len(per_chrom_region),
            "max_abs_difference": max(
                record["region_num_difference_between_region_files"]
                for record in state.statistics["per_chromosome"].values()
            ),
        }
        state.stage = "official_fs_combine_per_subgenome"
        for subgenome in sources.contract.subgenomes:
            sg_plan = resources_by_sg[subgenome]
            chroms = sg_plan["chromosomes"]
            if len(chroms) != 7:
                _fail(f"Subgenome {subgenome} does not contain seven chromosomes")
            roots = [str(Path(merge_plan["root"])) for merge_plan in sg_plan["merge"]]
            combine = sg_plan["combine"]
            if roots != combine["roots"]:
                _fail(f"Subgenome {subgenome} combine roots differ from its merge records")
            if not _check_combine_argv(combine["argv"], combine["output_prefix"], roots):
                _fail(f"Subgenome {subgenome} official combine argv is not the seven-root no-C form")
            expected_command = sh.full_command(combine["argv"], cpu=plan_cpu)
            if combine["command"] != expected_command:
                _fail(
                    f"Subgenome {subgenome} combine command is not the frozen "
                    f"single-CPU-{plan_cpu} launcher command"
                )
            sg_dir = _create_new_directory(Path(combine["sg_dir"]), RUNS_BASE, f"combine directory sg{subgenome}")
            if not _is_under(sg_dir, Path(plan["run_dir"])):
                _fail("Subgenome combine directory is outside this run")
            log_path = Path(combine["stdout_log"])
            for output_path in combine["outputs"].values():
                if os.path.lexists(output_path):
                    _fail(f"Official combine output already exists: {output_path}")
            combine_started = time.monotonic()
            metrics = _run_command(
                expected_command,
                output_dir=sg_dir,
                log_path=log_path,
                timeout_seconds=float(resources.timeout_seconds),
                min_free_bytes=resources.min_free_bytes,
                max_address_space_bytes=resources.max_address_space_bytes,
            )
            state.statistics["subgenomes"][subgenome] = {
                "c_factor": None,
                "c_stdout": None,
                "combine": {
                    "argv": combine["argv"],
                    "command": expected_command,
                    "metrics": metrics,
                    "time": None,
                    "stdout_log": str(log_path),
                    "stdout_log_sha256": None,
                    "wall_seconds": time.monotonic() - combine_started,
                },
                "outputs": {},
            }
            if metrics.get("launch_skipped") is True or metrics.get("launch_error"):
                _fail(f"Subgenome {subgenome} combine did not launch successfully")
            if metrics.get("timed_out") is True or metrics.get("disk_reserve_hit") is True:
                _fail(f"Subgenome {subgenome} combine hit a timeout or disk reserve")
            if metrics.get("exit_code") != 0:
                _fail(f"Subgenome {subgenome} combine exited with {metrics.get('exit_code')!r}")
            log_raw = _read_bytes(log_path, f"combine stdout log sg{subgenome}")
            log_text = log_raw.decode("utf-8")
            log_sha = _sha256_bytes(log_raw)
            time_stats = sh._parse_time_v(log_text)
            sg_stage = state.statistics["subgenomes"][subgenome]
            sg_stage["combine"]["time"] = time_stats
            sg_stage["combine"]["stdout_log_sha256"] = log_sha
            if time_stats.get("time_exit_status") != 0 or time_stats.get("terminated_signal") is not None:
                _fail(f"Subgenome {subgenome} GNU time did not record a normal exit")
            if time_stats.get("max_rss_bytes") is None or time_stats.get("wall_seconds_from_time") is None:
                _fail(f"Subgenome {subgenome} GNU time resource fields are missing")
            state.formal_checks[f"combine_process_{subgenome}"] = {
                "passed": True,
                "roots": 7,
                "exit_code": 0,
                "time_exit_status": 0,
                "terminated_signal": None,
                "max_rss_bytes": time_stats["max_rss_bytes"],
                "wall_seconds_from_time": time_stats["wall_seconds_from_time"],
                "seven_roots": roots,
                "complete_genome_flag_C_used": False,
            }
            output_results: dict[str, CombinedMatrixResult] = {}
            for suffix in COMBINE_INPUT_SUFFIXES:
                path = Path(combine["outputs"][suffix])
                _require_owned_file(path, f"combined {subgenome} {suffix}")
                with _open_input_stream(path, f"combined {subgenome} {suffix}") as stream:
                    result = inspect_combined_matrix(
                        stream,
                        ids=sources.contract.ids,
                        suffix=suffix,
                        region_column=suffix in REGION_SUFFIXES,
                        with_cfactor=suffix == "chunkcounts.out",
                    )
                output_results[suffix] = result
                state.statistics["subgenomes"][subgenome]["outputs"][suffix] = {
                    "sha256": result.sha256,
                    "bytes": result.bytes,
                }
                _record_file(state, path, result.sha256)
            chunk = output_results["chunkcounts.out"]
            if chunk.c_factor is None:
                _fail("Combined chunkcounts has no #Cfactor")
            c_header = float(chunk.c_factor)
            stdout_info = parse_combine_stdout(
                log_text,
                output_prefix=combine["output_prefix"],
                expected_roots=7,
                expected_individuals=EXPECTED_INDIVIDUALS,
                c_factor=c_header,
            )
            state.statistics["subgenomes"][subgenome]["c_factor"] = c_header
            state.statistics["subgenomes"][subgenome]["c_stdout"] = stdout_info["stdout_c"]
            state.statistics["subgenomes"][subgenome]["c_abs_difference"] = stdout_info["c_abs_difference"]
            state.formal_checks[f"combine_outputs_{subgenome}"] = {
                "passed": True,
                "row_count": EXPECTED_INDIVIDUALS,
                "donor_columns": EXPECTED_INDIVIDUALS,
                "five_files_present": len(output_results),
                "c_factor_finite_positive": True,
                "stdout_success": True,
                "no_warnings": True,
                "c_factor_stdout_consistent": True,
            }
            for suffix in COMBINE_INPUT_SUFFIXES:
                result = output_results[suffix]
                if result.rows != EXPECTED_INDIVIDUALS or result.donor_columns != EXPECTED_INDIVIDUALS:
                    _fail(f"Combined {subgenome} {suffix} is not 1964 x 1964")
                if not _is_under(Path(combine["outputs"][suffix]), Path(plan["run_dir"])):
                    _fail("Combined output is outside this run")
            sg_stage["c_factor"] = c_header
            state.statistics["totals"]["combined_matrix_bytes"] += sum(
                item["bytes"] for item in sg_stage["outputs"].values()
            )
            state.statistics["totals"]["combine_wall_seconds"] += sg_stage["combine"]["wall_seconds"]
            state.statistics["totals"]["maximum_rss_bytes"] = max(
                state.statistics["totals"]["maximum_rss_bytes"], int(time_stats["max_rss_bytes"])
            )
            region_outputs = {
                suffix: output_results[suffix].region_counts
                for suffix in REGION_SUFFIXES
            }
            for suffix, region_output in region_outputs.items():
                if region_output is None:
                    _fail(f"Combined {subgenome} {suffix} lacks num.regions")
                stage_vectors = [per_chrom_region[chrom][suffix] for chrom in chroms]
                expected_forward = _sum_vectors(stage_vectors)
                expected_reverse = _sum_vectors(stage_vectors, reverse=True)
                forward_ok, forward_max = _region_close(expected_forward, region_output)
                reverse_order_ok, reverse_order_max = _region_close(expected_reverse, region_output)
                reverse_ok, reverse_max = _reverse_num_regions(region_output, stage_vectors)
                if not forward_ok or not reverse_order_ok or not reverse_ok:
                    _fail(
                        f"Combined {subgenome} {suffix} num.regions does not match the "
                        "stage-to-output and output-to-stage checks"
                    )
                for check_name, value in (
                    ("num_regions_forward", forward_max),
                    ("num_regions_reverse_order", reverse_order_max),
                    ("num_regions_reverse", reverse_max),
                ):
                    state.formal_checks.setdefault(check_name, {
                        "passed": True,
                        "subgenomes": {},
                        "max_abs_difference": 0.0,
                    })
                    state.formal_checks[check_name]["subgenomes"].setdefault(subgenome, {})[suffix] = value
                    state.formal_checks[check_name]["max_abs_difference"] = max(
                        state.formal_checks[check_name]["max_abs_difference"], value
                    )
            combined_both = output_results[REGION_SUFFIXES[0]].region_counts
            combined_both2 = output_results[REGION_SUFFIXES[1]].region_counts
            if combined_both is None or combined_both2 is None:
                _fail("Combined region files do not both expose num.regions")
            both_ok, both_diff = _region_close(combined_both, combined_both2)
            if not both_ok:
                _fail(
                    f"Combined {subgenome} region files disagree on num.regions "
                    f"(max_abs={both_diff})"
                )
            state.formal_checks.setdefault("num_regions_both_files", {
                "passed": True,
                "subgenomes": {},
                "max_abs_difference": 0.0,
            })
            state.formal_checks["num_regions_both_files"]["subgenomes"][subgenome] = both_diff
            state.formal_checks["num_regions_both_files"]["max_abs_difference"] = max(
                state.formal_checks["num_regions_both_files"]["max_abs_difference"], both_diff
            )
            sg_stage["num_regions"] = {
                suffix: {
                    "total": sum(region_outputs[suffix]),
                    "minimum": min(region_outputs[suffix]),
                    "maximum": max(region_outputs[suffix]),
                }
                for suffix in REGION_SUFFIXES
            }
            sg_stage["combined_region_files_num_regions_max_abs_difference"] = both_diff
            sg_manifest = {
                f"combine.{suffix}": output_results[suffix].sha256
                for suffix in COMBINE_INPUT_SUFFIXES
            }
            sg_manifest["stdout.log"] = log_sha
            sg_manifest_sha = _write_sha_manifest(
                sg_dir / "SHA256SUMS", sg_manifest, f"subgenome {subgenome} SHA256SUMS"
            )
            _record_file(state, sg_dir / "SHA256SUMS", sg_manifest_sha)
            _record_file(state, log_path, log_sha)
        state.stage = "finalization"
        if len(state.statistics["subgenomes"]) != len(sources.contract.subgenomes):
            _fail("Subgenome combine did not complete every selected subgenome")
        if len(per_chrom_region) != len(sources.contract.chromosomes):
            _fail("Not every selected chromosome has num.regions evidence")
        state.formal_checks["legacy_24_c_exclusion"] = {
            "passed": True,
            "legacy_24_c_used": False,
            "legacy_24_c_usable_for_1964": False,
            "only_official_1964_outputs_used": True,
        }
        return _finalize_success(state, plan=plan, started=started)
    except Exception as error:
        try:
            _write_failure_documents(state, error, sh._utc_now())
        except Exception as write_error:
            print(
                f"ERROR: could not write failed combine status: {type(write_error).__name__}: {write_error}",
                file=sys.stderr,
            )
        raise


def _combine_plan_header(
    plan: dict[str, Any], path: Path
) -> tuple[Path, Path, sh.ResourceOptions, int, dict[str, Any]]:
    if plan.get("schema") != SCHEMA or plan.get("stage") != "combine_plan_only":
        _fail("Combine plan schema/stage is not frozen")
    if plan.get("execution_gate", {}).get("plan_does_not_execute") is not True:
        _fail("Combine plan does not declare that planning is non-executing")
    _validate_environment(plan.get("frozen_interfaces"))
    parameters = _parameters_from_value(plan.get("parameters"), "combine plan")
    if plan.get("parameters_sha256") != parameters.sha256():
        _fail("Combine plan parameters hash mismatch")
    resources = _resources_from_value(plan.get("resources"), "combine plan")
    if plan.get("resources") != resources.as_dict():
        _fail("Combine plan resources are not canonical")
    shard_plan = plan.get("shard_plan")
    if not isinstance(shard_plan, dict):
        _fail("Combine plan lacks its shard plan summary")
    shard_path = _absolute_path(shard_plan.get("path"), "combine plan shard plan path")
    if not _is_under(shard_path, sh.PLANS_BASE):
        _fail("Combine plan shard plan path is outside the shard plan base")
    _require_sha(shard_plan.get("sha256"), "combine plan shard plan hash")
    plan_dir = _absolute_path(plan.get("plan_dir"), "combine plan plan_dir")
    run_dir = _absolute_path(plan.get("run_dir"), "combine plan run_dir")
    plan_file = _absolute_path(plan.get("plan_file"), "combine plan plan_file")
    if plan_dir != path.parent or plan_file != path:
        _fail("Combine plan path fields do not match the plan file location")
    if not _is_under(plan_dir, PLANS_BASE) or not _is_under(run_dir, RUNS_BASE):
        _fail("Combine plan output directories are outside the combine bases")
    if plan.get("resources") != resources.as_dict():
        _fail("Combine plan resource object mismatch")
    if plan.get("run_dir") != str(run_dir):
        _fail("Combine plan run_dir is not canonical")
    if not isinstance(plan.get("created_utc"), str) or not plan["created_utc"]:
        _fail("Combine plan has no created_utc")
    if plan.get("combiner") != plan["frozen_interfaces"].get("combiner"):
        _fail("Combine plan combiner record differs from its frozen interfaces")
    target = _target_subgenomes(plan.get("target_subgenomes"))
    cohort = plan.get("cohort")
    if not isinstance(cohort, dict) or cohort.get("subgenomes") != list(target):
        _fail("Combine plan target subgenomes differ from its cohort record")
    expected_chromosomes = [
        chrom for sg in target for chrom in CHROMOSOMES if chrom.endswith(sg)
    ]
    if cohort.get("chromosomes") != expected_chromosomes:
        _fail("Combine plan target chromosomes differ from its cohort record")
    selected_cpu = _plan_cpu(plan)
    sha_binding = _validate_plan_sha_binding(plan)
    return plan_dir, run_dir, resources, selected_cpu, sha_binding


def _plan_and_sources(
    *,
    shard_plan_path: Path,
    plan_dir: Path,
    run_dir: Path,
    resources: sh.ResourceOptions,
    created_utc: str,
    environment: dict[str, Any],
    binary: dict[str, Any],
    subgenomes: Sequence[str] | None = None,
    shard_plan_sha256: str | None = None,
    runner_sha256: str | None = None,
    cpu: int = 0,
) -> tuple[dict[str, Any], CombineSources]:
    sources = _load_sources(
        shard_plan_path,
        binary,
        subgenomes,
        expected_shard_plan_sha256=shard_plan_sha256,
        expected_runner_sha256=runner_sha256,
    )
    if shard_plan_sha256 is not None:
        _require_current_runner_artifact(environment, sources)
    environment = _observed_environment(environment, sources)
    plan = build_combine_plan(
        contract=sources.contract,
        parameters=sources.parameters,
        shard_plan_summary=sources.shard_plan_summary,
        shards=sources.snapshots,
        cohort_ids_path=sources.cohort_ids_path,
        cohort_ids_sha256=sources.cohort_ids_sha256,
        cohort_ids_source_path=Path(sources.cohort_ids_source_path),
        cohort_ids_source_sha256=sources.cohort_ids_source_sha256,
        environment=environment,
        resources=resources,
        plan_dir=plan_dir,
        run_dir=run_dir,
        created_utc=created_utc,
        shard_plan_sha256=shard_plan_sha256,
        runner_sha256=runner_sha256,
        cpu=cpu,
    )
    return plan, sources


def _resources_from_args(args: argparse.Namespace) -> sh.ResourceOptions:
    max_as = None
    if args.max_address_space_gib is not None and float(args.max_address_space_gib) != 0.0:
        max_as = int(float(args.max_address_space_gib) * 1024**3)
    return sh.ResourceOptions(
        timeout_seconds=args.timeout_seconds,
        min_free_bytes=int(float(args.min_free_gib) * 1024**3),
        max_address_space_bytes=max_as,
    )


def _cmd_plan(args: argparse.Namespace) -> dict[str, Any]:
    if not args.shard_plan or not args.output_dir or not args.run_dir:
        _fail("plan requires --shard-plan, --output-dir, and --run-dir")
    if args.shard_plan_sha256 is None or args.runner_sha256 is None:
        _fail(
            "plan requires explicit --shard-plan-sha256 and --runner-sha256 "
            "approved targets"
        )
    expected_plan = _require_sha(
        args.shard_plan_sha256, "approved shard-plan SHA-256"
    )
    expected_runner = _require_sha(
        args.runner_sha256, "approved runner SHA-256"
    )
    plan_dir = _absolute_path(args.output_dir, "combine plan directory")
    run_dir = _absolute_path(args.run_dir, "combine run directory")
    _validate_new_directory(plan_dir, PLANS_BASE, "combine plan directory")
    _validate_new_directory(run_dir, RUNS_BASE, "combine run directory")
    environment, binary = _load_environment()
    resources = _resources_from_args(args)
    resources = _resources_from_value(resources.as_dict(), "command-line combine resources")
    plan, sources = _plan_and_sources(
        shard_plan_path=_absolute_path(args.shard_plan, "shard plan path"),
        plan_dir=plan_dir,
        run_dir=run_dir,
        resources=resources,
        created_utc=sh._utc_now(),
        environment=environment,
        binary=binary,
        subgenomes=args.subgenome,
        shard_plan_sha256=expected_plan,
        runner_sha256=expected_runner,
        cpu=args.cpu,
    )
    if args.dry_run:
        return {"status": "planned", "dry_run": True, "plan": plan}
    _validate_new_directory(run_dir, RUNS_BASE, "combine run directory")
    _create_new_directory(plan_dir, PLANS_BASE, "combine plan directory")
    plan_sha = _write_json_exclusive(plan_dir / "plan.json", plan, "combine plan")
    _write_bytes_exclusive(
        plan_dir / "SHA256SUMS",
        f"{plan_sha}  plan.json\n".encode("utf-8"),
        "combine plan SHA256SUMS",
    )
    return {
        "status": "planned",
        "dry_run": False,
        "plan_file": str(plan_dir / "plan.json"),
        "plan_sha256": plan_sha,
        "run_dir": str(run_dir),
        "cpu": plan["cpu"],
        "sha_binding": plan["sha_binding"],
        "shards": len(sources.snapshots),
        "subgenomes": list(sources.contract.subgenomes),
        "seven_roots_per_subgenome": 7,
        "complete_genome_flag_C_used": False,
        "legacy_24_c_used": False,
        "execution_required": "--execute",
    }


def _cmd_run(args: argparse.Namespace) -> dict[str, Any]:
    if not args.execute:
        _fail("run requires explicit --execute; nothing was read or launched")
    if args.shard_plan_sha256 is None or args.runner_sha256 is None:
        _fail(
            "run --execute requires explicit --shard-plan-sha256 and --runner-sha256 "
            "approved targets"
        )
    expected_plan = _require_sha(
        args.shard_plan_sha256, "approved shard-plan SHA-256"
    )
    expected_runner = _require_sha(
        args.runner_sha256, "approved runner SHA-256"
    )
    plan_path = _absolute_path(args.plan, "combine plan path")
    environment, binary = _load_environment()
    plan, plan_sha = _load_plan_file(plan_path, PLANS_BASE, "combine plan")
    plan_dir, run_dir, resources, plan_cpu, sha_binding = _combine_plan_header(
        plan, plan_path
    )
    if sha_binding["expected_shard_plan_sha256"] != expected_plan:
        _fail("Run shard-plan SHA differs from the plan's approved SHA binding")
    if sha_binding["expected_runner_sha256"] != expected_runner:
        _fail("Run runner SHA differs from the plan's approved SHA binding")
    if args.cpu != plan_cpu:
        _fail(
            "Run CPU differs from the plan's recorded single CPU core: "
            f"{args.cpu!r} != {plan_cpu}"
        )
    target_subgenomes = _target_subgenomes(plan.get("target_subgenomes"))
    _validate_new_directory(run_dir, RUNS_BASE, "combine run directory")
    shard_plan = plan.get("shard_plan")
    if not isinstance(shard_plan, dict):
        _fail("Stored combine plan has no shard plan")
    shard_path = _absolute_path(shard_plan.get("path"), "stored shard plan path")
    if not _is_under(shard_path, sh.PLANS_BASE):
        _fail("Stored shard plan path is outside the shard plan base")
    sources = _load_sources(
        shard_path,
        binary,
        target_subgenomes,
        expected_shard_plan_sha256=expected_plan,
        expected_runner_sha256=expected_runner,
    )
    _require_current_runner_artifact(environment, sources)
    _execution_sha_binding(plan, sources)
    observed_environment = _observed_environment(environment, sources)
    rebuilt = build_combine_plan(
        contract=sources.contract,
        parameters=sources.parameters,
        shard_plan_summary=sources.shard_plan_summary,
        shards=sources.snapshots,
        cohort_ids_path=sources.cohort_ids_path,
        cohort_ids_sha256=sources.cohort_ids_sha256,
        cohort_ids_source_path=Path(sources.cohort_ids_source_path),
        cohort_ids_source_sha256=sources.cohort_ids_source_sha256,
        environment=observed_environment,
        resources=resources,
        plan_dir=plan_dir,
        run_dir=run_dir,
        created_utc=plan["created_utc"],
        shard_plan_sha256=expected_plan,
        runner_sha256=expected_runner,
        cpu=plan_cpu,
    )
    if _json_bytes(plan, pretty=False) != _json_bytes(rebuilt, pretty=False):
        _fail("Stored combine plan is not exactly reproducible from current sources")
    return execute_plan(rebuilt, plan_sha, sources, preflight_reproduced=True)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Plan or explicitly execute the frozen 1964 diploid CP combine stage; "
            "no ChromoPainter execution and no legacy 24-person c."
        )
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    plan_parser = subparsers.add_parser("plan", help="validate shard statuses and build a plan only")
    plan_parser.add_argument("--shard-plan", required=True)
    plan_parser.add_argument(
        "--subgenome",
        action="append",
        choices=SUBGENOMES,
        default=None,
        help="accept/merge only this subgenome; repeat for more; default all three",
    )
    plan_parser.add_argument("--output-dir", required=True)
    plan_parser.add_argument("--run-dir", required=True)
    plan_parser.add_argument("--timeout-seconds", type=float, default=sh.DEFAULT_TIMEOUT_SECONDS)
    plan_parser.add_argument("--min-free-gib", type=float, default=sh.DEFAULT_MIN_FREE_GIB)
    plan_parser.add_argument("--max-address-space-gib", type=float, default=None)
    plan_parser.add_argument("--dry-run", action="store_true")
    plan_parser.add_argument("--shard-plan-sha256", default=None)
    plan_parser.add_argument("--runner-sha256", default=None)
    plan_parser.add_argument(
        "--cpu",
        type=int,
        default=0,
        help="single core for the proposed run; scheduler selects an idle CPU",
    )
    run_parser = subparsers.add_parser("run", help="execute a stored plan only with --execute")
    run_parser.add_argument("--plan", required=True)
    run_parser.add_argument("--execute", action="store_true")
    run_parser.add_argument("--shard-plan-sha256", default=None)
    run_parser.add_argument("--runner-sha256", default=None)
    run_parser.add_argument(
        "--cpu",
        type=int,
        default=0,
        help="single core that must equal the stored plan's CPU",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "plan":
            result = _cmd_plan(args)
        else:
            result = _cmd_run(args)
    except (CombineError, sh.ShardError, cp_input.InputBuildError, OSError,
            UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
