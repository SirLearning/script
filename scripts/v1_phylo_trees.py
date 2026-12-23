#!/usr/bin/env python
"""Unattended V1_phylo tree builder for the current run only.

The driver does not select samples, filter sites, publish, or edit source.
It waits (bounded) for the 42 A/B/D site-filter success markers and their
real PLINK 2 files, revalidates complete arms by invoking the current filter's
read-only ``--preflight-only --only-incomplete`` path, calls the existing
``v1_phylo_4dtv.py --stage all`` under the stats Python, verifies every
complete group FASTA and leaf ID, runs FastTreeMP ``-nt -gtr`` with the 47/48
seed (20261213) and FastTree's default SH-like local support, then roots each
tree with ``v1_phylo_root.py``.

FastTree stages run A/B/D concurrently, one process per subgenome, four
OpenMP threads each, under ``nice 19`` with BLAS fixed at one thread.  Memory,
load, and free-disk admission is checked before the 4DTv extractor and again
before launching FastTree.  Every stage has separate stdout/stderr, FastTree
and GNU-time resource logs.  The 4DTv and tree timeout defaults are 48 hours
and seven days; both are adjustable with ``--fourdtv-timeout`` and
``--fasttree-timeout``.

Outputs are restricted to ``<run>/trees/`` and the existing extractor's
``<run>/fourdtv/``.  A lock is held at ``<run>/trees/.lock``; an existing
non-empty trees directory is never overwritten.  Default mode is ``--dry-run``;
pass ``--execute`` only after review.  Non-monophyletic outgroups keep the root
script's ``diagnostic.json`` and do not block the other subgenomes, but a run
with any unresolved root is reported as ``partial`` and exits nonzero; it is
never marked complete.

Exit codes:
  0  all trees built and every root rooted
  1  runtime/tree failure, or a completed run with an unresolved root (partial)
  2  preflight, dependency, lock, or overwrite refusal
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import math
import os
import re
import shutil
import signal
import stat
import subprocess
import sys
import threading
import time
import traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

REPO_ROOT = Path(__file__).resolve().parents[1]

DEFAULT_RUN_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/58run_v1_phylo"
)
DEFAULT_STATS_PYTHON = Path(
    "/data/home/tusr1/miniconda3/envs/stats/bin/python"
)
DEFAULT_FASTTREE = Path(
    "/data/home/tusr1/miniconda3/envs/popstruct/bin/FastTreeMP"
)
DEFAULT_FOURDTV_SCRIPT = REPO_ROOT / "scripts" / "v1_phylo_4dtv.py"
DEFAULT_ROOT_SCRIPT = REPO_ROOT / "scripts" / "v1_phylo_root.py"
TIME_BIN = Path("/usr/bin/time")
NICE_BIN = Path("/usr/bin/nice")

SUBGENOMES = ("A", "B", "D")
SUBGENOME_ARMS: dict[str, tuple[int, ...]] = {
    "A": (1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38),
    "B": (3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40),
    "D": (5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42),
}
SUBGENOME_BY_ARM = {
    number: subgenome
    for subgenome, arms in SUBGENOME_ARMS.items()
    for number in arms
}
TREE_ARMS = tuple(sorted(SUBGENOME_BY_ARM))

FILTER_SUCCESS_SCHEMA = "v1_phylo_filter.success.v1"
GROUP_SCHEMA = "v1_phylo_4dtv.group.v1"
RUN_SCHEMA = "v1_phylo_trees.run.v1"
DONE_SCHEMA = "v1_phylo_trees.done.v1"
PREFLIGHT_SCHEMA = "v1_phylo_trees.preflight.v1"
WAIT_SCHEMA = "v1_phylo_trees.wait.v1"
REFUSAL_SCHEMA = "v1_phylo_trees.refusal.v1"

LOCK_NAME = ".lock"
FASTTREE_SEED = 20261213
FASTTREE_THREADS = 4
DEFAULT_NICE = 19
FILTER_MIN_MAC = 5
FILTER_F_PANEL = 0.6
FILTER_HET_ALPHA = 1e-6
FILTER_HET_HELPER_ALPHA = math.nextafter(FILTER_HET_ALPHA, 0.0)
FILTER_SITE_RULE_VERSION = "v1db2"
FILTER_HET_KEEP_RULE = "drop if P < 1e-6; keep if P >= 1e-6"
FILTER_HET_HELPER_CONDITION = "helper keeps iff P > HET_HELPER_ALPHA"
FILTER_PVAR_EXTRACT_GUARD = "plink2_final_variant_count_equals_n_pass"

DEFAULT_FILTER_SCRIPT = REPO_ROOT / "scripts" / "v1_phylo_filter.py"
DEFAULT_FILTER_MAIN_DIR = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_v1"
)
DEFAULT_FILTER_POPDEP_DIR = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep/keep80"
)
DEFAULT_FILTER_PLINK2 = Path(
    "/data/home/tusr1/miniconda3/envs/stats/bin/plink2"
)
FILTER_FAILURE_SCHEMA = "v1_phylo_filter.failure.v1"
FILTER_PREFLIGHT_SCHEMA = "v1_phylo_filter.preflight.v1"
ROOT_VERIFICATION_FLAGS = ("reread", "partitions", "branch_lengths", "support")

DEFAULT_FILTER_WAIT_SECONDS = 12 * 60 * 60
DEFAULT_FILTER_POLL_SECONDS = 30.0
DEFAULT_FILTER_GRACE_SECONDS = 5 * 60.0
DEFAULT_FOURDTV_TIMEOUT_SECONDS = 48 * 60 * 60
DEFAULT_FASTTREE_TIMEOUT_SECONDS = 7 * 24 * 60 * 60
DEFAULT_ROOT_TIMEOUT_SECONDS = 2 * 60 * 60
DEFAULT_MIN_MEMORY_GIB = 600.0
DEFAULT_MIN_FREE_DISK_GIB = 200.0
DEFAULT_MAX_LOAD_PER_CPU = 0.75
DEFAULT_ADMISSION_TIMEOUT_SECONDS = 24 * 60 * 60
DEFAULT_ADMISSION_POLL_SECONDS = 30.0

FASTTREE_SUPPORT = (
    "FastTree default SH-like local support (no -nosupport; same as 47/48)"
)


class Refusal(RuntimeError):
    """A read-only safety or dependency refusal."""


class RunFailure(RuntimeError):
    """A runtime failure after the trees directory was claimed."""


@dataclass(frozen=True)
class Tools:
    stats_python: Path
    fasttree: Path
    fourdtv_script: Path
    root_script: Path
    filter_script: Path


@dataclass(frozen=True)
class SampleSet:
    core: tuple[str, ...]
    outgroup: tuple[str, ...]
    tree: tuple[str, ...]


@dataclass(frozen=True)
class CommandResult:
    command: tuple[str, ...]
    wrapped_command: tuple[str, ...]
    exit_code: int
    timed_out: bool
    wall_seconds: float
    max_rss_kib: int | None
    started_utc: str
    finished_utc: str
    timeout_seconds: float
    stdout_log: Path
    stderr_log: Path
    time_log: Path

    def ok(self) -> bool:
        return self.exit_code == 0 and not self.timed_out

    def to_dict(self) -> dict[str, Any]:
        return {
            "command": list(self.command),
            "wrapped_command": list(self.wrapped_command),
            "exit_code": self.exit_code,
            "timed_out": self.timed_out,
            "wall_seconds": round(self.wall_seconds, 3),
            "max_rss_kib": self.max_rss_kib,
            "timeout_seconds": self.timeout_seconds,
            "started_utc": self.started_utc,
            "finished_utc": self.finished_utc,
            "logs": {
                "stdout": str(self.stdout_log),
                "stderr": str(self.stderr_log),
                "time": str(self.time_log),
            },
        }


@dataclass
class LockHandle:
    path: Path
    fd: int

    def release(self) -> None:
        try:
            fcntl.flock(self.fd, fcntl.LOCK_UN)
        finally:
            os.close(self.fd)


class EventLog:
    """Thread-safe append-only orchestrator log plus stderr narration."""

    def __init__(self, path: Path):
        self.path = path
        self._handle = path.open("x", encoding="utf-8")
        self._lock = threading.Lock()

    def emit(self, message: str, **fields: Any) -> None:
        record: dict[str, Any] = {"utc": utc_now(), "message": message}
        record.update(fields)
        line = json.dumps(record, sort_keys=True, ensure_ascii=False) + "\n"
        with self._lock:
            self._handle.write(line)
            self._handle.flush()
            print(f"[v1_phylo_trees] {message}", file=sys.stderr, flush=True)

    def close(self) -> None:
        self._handle.close()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json_exclusive(path: Path, payload: Mapping[str, Any]) -> None:
    text = (
        json.dumps(
            payload,
            indent=2,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
        )
        + "\n"
    )
    with path.open("x", encoding="utf-8") as handle:
        handle.write(text)


def read_json(path: Path, label: str) -> dict[str, Any]:
    if path.is_symlink() or not path.is_file():
        raise Refusal(f"{label} is not a regular file: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise Refusal(f"{label} is unreadable: {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise Refusal(f"{label} is not a JSON object: {path}")
    return payload


def validate_run_dir(value: str | Path) -> Path:
    path = Path(value)
    if not path.is_absolute():
        raise Refusal("--run-dir must be an absolute path")
    if path.is_symlink():
        raise Refusal("--run-dir must not be a symlink")
    try:
        resolved = path.resolve(strict=True)
    except FileNotFoundError as exc:
        raise Refusal(f"--run-dir does not exist: {path}") from exc
    if resolved != path:
        raise Refusal(f"--run-dir is not canonical: {path} -> {resolved}")
    if not resolved.is_dir():
        raise Refusal(f"--run-dir is not a directory: {resolved}")
    if resolved.stat().st_uid != os.getuid():
        raise Refusal(f"--run-dir owner differs from current uid: {resolved}")
    if not re.fullmatch(r"\d+run_v1_phylo", resolved.name):
        raise Refusal(f"--run-dir must be named NNrun_v1_phylo: {resolved.name!r}")
    return resolved


def _read_ids(path: Path, label: str) -> tuple[str, ...]:
    if path.is_symlink() or not path.is_file():
        raise Refusal(f"{label} is missing or not a regular file: {path}")
    ids: list[str] = []
    seen: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            value = line.strip()
            if not value:
                continue
            if any(char.isspace() for char in value) or not value.isascii():
                raise Refusal(f"{label}:{line_no}: invalid sample ID {value!r}")
            if value in seen:
                raise Refusal(f"{label}:{line_no}: duplicate sample ID {value!r}")
            seen.add(value)
            ids.append(value)
    if not ids:
        raise Refusal(f"{label} is empty: {path}")
    return tuple(ids)


def load_samples(run_dir: Path) -> dict[str, SampleSet]:
    samples_dir = run_dir / "samples"
    if samples_dir.is_symlink() or not samples_dir.is_dir():
        raise Refusal(f"samples directory is missing or not real: {samples_dir}")
    result: dict[str, SampleSet] = {}
    for subgenome in SUBGENOMES:
        core = _read_ids(samples_dir / f"{subgenome}.core.txt", f"{subgenome}.core")
        outgroup = _read_ids(
            samples_dir / f"{subgenome}.outgroup.txt", f"{subgenome}.outgroup"
        )
        tree = _read_ids(samples_dir / f"{subgenome}.tree.txt", f"{subgenome}.tree")
        core_set = set(core)
        outgroup_set = set(outgroup)
        tree_set = set(tree)
        if core_set & outgroup_set:
            raise Refusal(
                f"{subgenome}: core/outgroup overlap: "
                f"{sorted(core_set & outgroup_set)[:5]}"
            )
        if tree_set != core_set | outgroup_set:
            raise Refusal(
                f"{subgenome}: tree samples must equal core union outgroup"
            )
        if len(tree) != len(tree_set):
            raise Refusal(f"{subgenome}: duplicate tree sample IDs")
        if len(core) != len(core_set) or len(outgroup) != len(outgroup_set):
            raise Refusal(f"{subgenome}: duplicate core/outgroup sample IDs")
        result[subgenome] = SampleSet(core, outgroup, tree)
    return result


def _require_tool(path: Path, label: str, *, executable: bool = False) -> Path:
    if not path.is_absolute():
        raise Refusal(f"{label} must be an absolute path")
    if not path.is_file():
        raise Refusal(f"{label} is missing or not a file: {path}")
    if executable and not os.access(path, os.X_OK):
        raise Refusal(f"{label} is not executable: {path}")
    return path


def build_tools(args: argparse.Namespace) -> Tools:
    tools = Tools(
        stats_python=Path(args.stats_python),
        fasttree=Path(args.fasttree),
        fourdtv_script=Path(args.fourdtv_script),
        root_script=Path(args.root_script),
        filter_script=Path(args.filter_script),
    )
    _require_tool(tools.stats_python, "--stats-python", executable=True)
    _require_tool(tools.fasttree, "--fasttree", executable=True)
    _require_tool(tools.fourdtv_script, "--fourdtv-script")
    _require_tool(tools.root_script, "--root-script")
    _require_tool(tools.filter_script, "--filter-script")
    _require_tool(TIME_BIN, "GNU time")
    _require_tool(NICE_BIN, "nice", executable=True)
    return tools


def _check_settings(args: argparse.Namespace) -> None:
    if not 1 <= args.fasttree_threads <= 64:
        raise Refusal("--fasttree-threads must be between 1 and 64")
    if not 0 <= args.nice <= 19:
        raise Refusal("--nice must be between 0 and 19")
    if args.wait_timeout < 0:
        raise Refusal("--wait-timeout must be non-negative")
    if args.poll_seconds <= 0:
        raise Refusal("--poll-seconds must be positive")
    if args.filter_grace_seconds < 0:
        raise Refusal("--filter-grace-seconds must be non-negative")
    for name in ("fourdtv_timeout", "fasttree_timeout", "root_timeout"):
        if getattr(args, name) <= 0:
            raise Refusal(f"--{name.replace('_', '-')} must be positive")
    if args.admission_timeout < 0:
        raise Refusal("--admission-timeout must be non-negative")
    if args.admission_poll <= 0:
        raise Refusal("--admission-poll must be positive")
    if args.min_memory_gib < 0:
        raise Refusal("--min-memory-gib must be non-negative")
    if args.min_free_disk_gib < 0:
        raise Refusal("--min-free-disk-gib must be non-negative")
    if args.max_load_per_cpu < 0:
        raise Refusal("--max-load-per-cpu must be non-negative")
    for name in ("main_dir", "popdep_dir", "plink2"):
        if not getattr(args, name).is_absolute():
            raise Refusal(f"--{name.replace('_', '-')} must be an absolute path")


def _validate_final_pvar_schema(path: Path) -> str | None:
    header_found = False
    data_found = False
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##INFO="):
                return "final pvar unexpectedly contains INFO definitions"
            if not header_found:
                if line.startswith("#CHROM"):
                    header = line.rstrip("\r\n").split("\t")
                    if tuple(header[:5]) != ("#CHROM", "POS", "ID", "REF", "ALT") or len(header) != 5:
                        return "final pvar header is not xheader-only"
                    header_found = True
                elif not line.startswith("#") and line.strip():
                    return "final pvar has data before its #CHROM header"
                continue
            if line.strip() and not line.startswith("#"):
                data_found = True
                break
    if not header_found:
        return "final pvar has no #CHROM header"
    if not data_found:
        return "final pvar has no variant rows for a non-empty marker"
    return None


def _read_psam_ids(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n")
        if not header:
            raise Refusal(f"PSAM is empty: {path}")
        fields = header.split()
        iid_index: int | None = None
        has_header = header.startswith("#")
        if has_header:
            for index, name in enumerate(fields):
                if name.lstrip("#") == "IID":
                    iid_index = index
                    break
            if iid_index is None and fields and fields[0] == "#IID":
                iid_index = 0
        elif len(fields) >= 2:
            iid_index = 1
        ids: list[str] = []
        seen: set[str] = set()
        for line in handle:
            text = line.strip()
            if not text:
                continue
            row = text.split()
            if iid_index is not None and iid_index < len(row):
                value = row[iid_index]
            elif len(row) >= 2:
                value = row[1]
            else:
                value = row[0]
            if value in seen:
                raise Refusal(f"PSAM duplicate sample {value!r}: {path}")
            seen.add(value)
            ids.append(value)
    if not ids:
        raise Refusal(f"PSAM has no samples: {path}")
    return ids


_ATTEMPT_RE = re.compile(r"^(\d{8}T\d{6}\d{6})Z-([0-9a-f]{8})$")


def _attempt_time(value: Any) -> datetime | None:
    if not isinstance(value, str):
        return None
    match = _ATTEMPT_RE.fullmatch(value)
    if match is None:
        return None
    try:
        return datetime.strptime(match.group(1), "%Y%m%dT%H%M%S%f")
    except ValueError:
        return None


def _utc_timestamp(value: Any) -> datetime | None:
    if not isinstance(value, str):
        return None
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None
    if parsed.tzinfo is None:
        return None
    return parsed.astimezone(timezone.utc)


def _marker_error(
    arm: str,
    number: int,
    run_dir: Path,
    marker: Mapping[str, Any],
    core_ids: Sequence[str],
    filter_script: Path,
    filter_script_sha: str,
) -> str | None:
    if marker.get("schema") != FILTER_SUCCESS_SCHEMA:
        return "success marker schema mismatch"
    if marker.get("status") != "success":
        return "success marker status is not success"
    if marker.get("arm") != arm:
        return f"success marker arm is {marker.get('arm')!r}"
    if marker.get("sub_genome") != SUBGENOME_BY_ARM[number]:
        return f"success marker sub_genome is {marker.get('sub_genome')!r}"
    if marker.get("empty") is not False:
        return "empty success marker: no tree Pfile was written"
    if marker.get("run_dir") != str(run_dir):
        return f"success marker run_dir is {marker.get('run_dir')!r}"
    if marker.get("pvar_zst") is not False:
        return "success marker does not confirm uncompressed pvar"
    script = marker.get("script")
    if not isinstance(script, dict):
        return "success marker has no script object"
    if set(script) != {"path", "sha256"}:
        return f"success marker script keys are {sorted(script)}"
    script_path = script.get("path")
    script_sha = script.get("sha256")
    if not isinstance(script_path, str) or not Path(script_path).is_absolute():
        return "success marker script.path is not an absolute path"
    if (
        not isinstance(script_sha, str)
        or re.fullmatch(r"[0-9a-f]{64}", script_sha) is None
    ):
        return "success marker script.sha256 is not a lowercase SHA-256"
    if script_path != str(filter_script.resolve()):
        return (
            f"success marker script.path is {script_path}, "
            f"current filter is {filter_script.resolve()}"
        )
    if script_sha != filter_script_sha:
        return (
            f"success marker script.sha256 is {script_sha}, "
            f"current filter script is {filter_script_sha}"
        )
    params = marker.get("params")
    if not isinstance(params, dict):
        return "success marker has no params object"
    expected_params: dict[str, Any] = {
        "site_rule_version": FILTER_SITE_RULE_VERSION,
        "source": "main_v1",
        "popdep": "keep80",
        "snps_only": "just-acgt",
        "min_mac": FILTER_MIN_MAC,
        "f_panel": FILTER_F_PANEL,
        "het_tail": "upper",
        "het_alpha_requested": FILTER_HET_ALPHA,
        "het_alpha_requested_hex": FILTER_HET_ALPHA.hex(),
        "het_helper_alpha": FILTER_HET_HELPER_ALPHA,
        "het_helper_alpha_hex": FILTER_HET_HELPER_ALPHA.hex(),
        "het_keep_rule": FILTER_HET_KEEP_RULE,
        "het_helper_keep_condition": FILTER_HET_HELPER_CONDITION,
        "multiallelic_policy": "reject",
        "old_info_used": False,
        "pvar_zst": False,
        "pvar_extract_guard": FILTER_PVAR_EXTRACT_GUARD,
    }
    for key, expected in expected_params.items():
        if params.get(key) != expected:
            return f"success marker params.{key} is {params.get(key)!r}, expected {expected!r}"
    unexpected_params = sorted(set(params) - set(expected_params))
    if unexpected_params:
        return f"success marker params has unexpected keys: {unexpected_params}"
    counts = marker.get("counts")
    if not isinstance(counts, dict):
        return "success marker has no counts object"
    expected_counts: dict[str, Any] = {
        "site_rule_version": FILTER_SITE_RULE_VERSION,
        "het_keep_rule": FILTER_HET_KEEP_RULE,
        "het_alpha_requested": repr(FILTER_HET_ALPHA),
        "het_alpha_requested_hex": FILTER_HET_ALPHA.hex(),
        "het_helper_alpha": repr(FILTER_HET_HELPER_ALPHA),
        "het_helper_alpha_hex": FILTER_HET_HELPER_ALPHA.hex(),
        "het_helper_keep_condition": FILTER_HET_HELPER_CONDITION,
        "pvar_extract_guard": FILTER_PVAR_EXTRACT_GUARD,
        "pvar_extract_guard_ok": "true",
        "empty": "false",
        "old_info_used": "false",
        "pvar_zst": "false",
        "alpha": FILTER_HET_HELPER_ALPHA,
        "min_mac": FILTER_MIN_MAC,
        "f_panel": FILTER_F_PANEL,
    }
    for key, expected in expected_counts.items():
        if counts.get(key) != expected:
            return (
                f"success marker counts.{key} is {counts.get(key)!r}, "
                f"expected {expected!r}"
            )
    if counts.get("het_filter") is not True:
        return "success marker counts does not confirm het filtering"
    n_pass = counts.get("n_pass")
    n_final = counts.get("n_final_variants")
    if type(n_pass) is not int or n_pass < 1:
        return f"success marker counts.n_pass is {n_pass!r}, expected a positive integer"
    if type(n_final) is not int or n_final < 1:
        return (
            "success marker counts.n_final_variants is "
            f"{n_final!r}, expected a positive integer"
        )
    if n_final != n_pass:
        return (
            f"success marker final count mismatch: n_pass={n_pass}, "
            f"n_final_variants={n_final}"
        )
    if (run_dir / "v1_phylo" / f"{arm}.plink2.pvar.zst").exists():
        return "unexpected compressed final pvar exists"
    outputs = marker.get("outputs")
    if not isinstance(outputs, dict):
        return "success marker has no outputs object"
    expected_extensions = {"pgen", "pvar", "psam"}
    if set(outputs) != expected_extensions:
        return f"success marker outputs are {sorted(outputs)}"
    paths: dict[str, Path] = {}
    for extension in ("pgen", "pvar", "psam"):
        path = run_dir / "v1_phylo" / f"{arm}.plink2.{extension}"
        paths[extension] = path
        if path.is_symlink() or not path.is_file():
            return f"real Pfile is missing: {path}"
        size = path.stat().st_size
        if size <= 0:
            return f"Pfile is empty: {path}"
        meta = outputs.get(extension)
        if not isinstance(meta, dict):
            return f"marker output metadata is invalid: {extension}"
        if meta.get("path") != str(path):
            return f"marker output path differs for {extension}"
        if meta.get("size") != size:
            return f"marker output size differs for {extension}"
    pvar_error = _validate_final_pvar_schema(paths["pvar"])
    if pvar_error is not None:
        return f"{arm}: {pvar_error}"
    psam_ids = set(_read_psam_ids(paths["psam"]))
    missing_core = sorted(set(core_ids) - psam_ids)
    if missing_core:
        return f"PSAM is missing core samples: {missing_core[:5]}"
    return None


def inspect_filter(
    run_dir: Path, samples: Mapping[str, SampleSet], filter_script: Path
) -> dict[str, Any]:
    filter_script = filter_script.resolve()
    filter_script_sha = sha256_file(filter_script)
    pfile_dir = run_dir / "v1_phylo"
    audit_dir = pfile_dir / "audit"
    pending: list[str] = []
    invalid: list[dict[str, str]] = []
    failures: list[dict[str, Any]] = []
    complete_arms: list[str] = []
    success_attempts: dict[str, str] = {}
    success_times: dict[str, datetime] = {}

    if audit_dir.is_symlink() or (audit_dir.exists() and not audit_dir.is_dir()):
        return {
            "arms_total": len(TREE_ARMS),
            "complete": False,
            "completed_arms": [],
            "pending_arms": [f"chr{number:03d}" for number in TREE_ARMS],
            "invalid": [
                {
                    "arm": "all",
                    "marker": str(audit_dir),
                    "error": "filter audit path is not a real directory",
                }
            ],
            "failure_markers": [],
            "superseded_failure_markers": [],
            "filter_script": {
                "path": str(filter_script),
                "sha256": filter_script_sha,
            },
        }

    if audit_dir.is_dir():
        for path in sorted(audit_dir.glob("chr*.failed.*.json")):
            match = re.fullmatch(r"chr(\d{3})\.failed\.([^.]+)\.json", path.name)
            if match and int(match.group(1)) in SUBGENOME_BY_ARM:
                entry: dict[str, Any] = {
                    "arm": f"chr{int(match.group(1)):03d}",
                    "path": str(path),
                    "filename_attempt": match.group(2),
                }
                try:
                    data = json.loads(path.read_text(encoding="utf-8"))
                    if isinstance(data, dict):
                        entry.update(
                            {
                                "schema": data.get("schema"),
                                "status": data.get("status"),
                                "marker_arm": data.get("arm"),
                                "attempt": data.get("attempt"),
                                "timestamp_utc": data.get("timestamp_utc"),
                                "stage": data.get("stage"),
                                "error": data.get("error"),
                            }
                        )
                    else:
                        entry["error"] = "failure marker is not a JSON object"
                except (OSError, json.JSONDecodeError):
                    entry["error"] = "unreadable failure marker"
                failures.append(entry)

    for number in TREE_ARMS:
        arm = f"chr{number:03d}"
        marker_path = audit_dir / f"{arm}.success.json"
        if not marker_path.exists() and not marker_path.is_symlink():
            pending.append(arm)
            continue
        try:
            marker = read_json(marker_path, f"{arm} success marker")
            error = _marker_error(
                arm,
                number,
                run_dir,
                marker,
                samples[SUBGENOME_BY_ARM[number]].core,
                filter_script,
                filter_script_sha,
            )
        except Refusal as exc:
            error = str(exc)
        if error is not None:
            invalid.append({"arm": arm, "marker": str(marker_path), "error": error})
        else:
            complete_arms.append(arm)
            success_attempts[arm] = marker.get("attempt")
            success_timestamp = _utc_timestamp(marker.get("timestamp_utc"))
            if not isinstance(marker.get("attempt"), str) or success_timestamp is None:
                error = "success marker has no unambiguous attempt/timestamp ordering"
                invalid.append(
                    {"arm": arm, "marker": str(marker_path), "error": error}
                )
                complete_arms.remove(arm)
                success_attempts.pop(arm, None)
            elif _attempt_time(marker.get("attempt")) is not None:
                success_times[arm] = success_timestamp
            else:
                error = "success marker attempt is not parseable"
                invalid.append(
                    {"arm": arm, "marker": str(marker_path), "error": error}
                )
                complete_arms.remove(arm)
                success_attempts.pop(arm, None)

    active_failures: list[dict[str, Any]] = []
    superseded: list[dict[str, Any]] = []
    complete_set = set(complete_arms)
    for entry in failures:
        arm = entry["arm"]
        reason = None
        if arm not in complete_set:
            reason = "no valid current-script success marker for this arm"
        elif (
            entry.get("schema") != FILTER_FAILURE_SCHEMA
            or entry.get("status") != "failed"
            or entry.get("marker_arm") != arm
        ):
            reason = "failure marker identity is malformed or incomplete"
        else:
            attempt = entry.get("attempt")
            if attempt != entry.get("filename_attempt"):
                reason = "failure marker filename/payload attempt differs"
            else:
                failure_attempt_time = _attempt_time(attempt)
                success_attempt = success_attempts.get(arm)
                success_attempt_time = _attempt_time(success_attempt)
                failure_time = _utc_timestamp(entry.get("timestamp_utc"))
                success_time = success_times.get(arm)
                if (
                    failure_attempt_time is None
                    or success_attempt_time is None
                    or failure_time is None
                    or success_time is None
                ):
                    reason = "failure/success ordering is ambiguous"
                elif failure_attempt_time >= success_attempt_time:
                    reason = "failure attempt is newer than or tied with success"
                elif failure_time >= success_time:
                    reason = "failure completion is newer than or tied with success"
        if reason is not None:
            active_failures.append({**entry, "reason": reason})
        else:
            superseded.append(
                {
                    **entry,
                    "superseded_by_attempt": success_attempts.get(arm),
                    "superseded_by_timestamp_utc": success_times[arm].isoformat(),
                }
            )

    return {
        "arms_total": len(TREE_ARMS),
        "complete": not pending and not invalid and not active_failures,
        "completed_arms": complete_arms,
        "pending_arms": pending,
        "invalid": invalid,
        "failure_markers": active_failures,
        "superseded_failure_markers": superseded,
        "filter_script": {
            "path": str(filter_script),
            "sha256": filter_script_sha,
        },
    }


def filter_preflight_command(
    tools: Tools,
    run_dir: Path,
    args: argparse.Namespace,
    arms: Sequence[int] = TREE_ARMS,
) -> list[str]:
    return [
        str(tools.stats_python),
        "-B",
        str(tools.filter_script),
        "--preflight-only",
        "--only-incomplete",
        "--arms",
        ",".join(f"chr{number:03d}" for number in arms),
        "--run-dir",
        str(run_dir),
        "--main-dir",
        str(args.main_dir),
        "--popdep-dir",
        str(args.popdep_dir),
        "--plink2",
        str(args.plink2),
    ]


def validate_filter_readonly(
    tools: Tools,
    run_dir: Path,
    args: argparse.Namespace,
    arms: Sequence[int] = TREE_ARMS,
) -> dict[str, Any]:
    """Reuse the filter's own read-only preflight validation for complete arms."""

    expected_arms = [f"chr{number:03d}" for number in arms]
    expected_script = {
        "path": str(tools.filter_script.resolve()),
        "sha256": sha256_file(tools.filter_script),
    }
    command = filter_preflight_command(tools, run_dir, args, arms)
    env = _subprocess_env(1)
    env["NUMBA_DISABLE_JIT"] = "1"
    result: dict[str, Any] = {
        "ok": False,
        "mode": "preflight-only --only-incomplete",
        "command": command,
        "script": expected_script,
        "expected_script": expected_script,
        "schema": FILTER_PREFLIGHT_SCHEMA,
        "exit_code": None,
        "status": "error",
        "validated_arms": [],
        "arms_to_process": [],
        "issues": [],
        "skip_validation": None,
        "stdout_sha256": None,
        "stdout_bytes": 0,
        "stderr_tail": "",
    }
    try:
        completed = subprocess.run(
            command,
            cwd=run_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError as exc:
        result["error"] = f"cannot start filter preflight: {exc}"
        return result

    result.update(
        {
            "exit_code": completed.returncode,
            "stdout_bytes": len(completed.stdout.encode("utf-8")),
            "stdout_sha256": hashlib.sha256(
                completed.stdout.encode("utf-8")
            ).hexdigest(),
            "stderr_tail": completed.stderr[-1200:],
        }
    )
    try:
        payload = json.loads(completed.stdout)
    except (json.JSONDecodeError, TypeError) as exc:
        result["error"] = f"filter preflight did not return JSON: {exc}"
        return result
    if not isinstance(payload, dict):
        result["error"] = "filter preflight returned a non-object JSON payload"
        return result

    issues = payload.get("issues")
    validated = payload.get("skipped_complete_arms")
    to_process = payload.get("arms_to_process")
    report_script = payload.get("script")
    skip_validation = payload.get("skip_validation")
    result.update(
        {
            "schema": payload.get("schema"),
            "status": payload.get("status"),
            "validated_arms": validated if isinstance(validated, list) else [],
            "arms_to_process": to_process if isinstance(to_process, list) else [],
            "issues": issues if isinstance(issues, list) else [],
            "skip_validation": skip_validation,
            "script": report_script if isinstance(report_script, dict) else result["script"],
        }
    )
    checks = {
        "exit_zero": completed.returncode == 0,
        "schema": payload.get("schema") == FILTER_PREFLIGHT_SCHEMA,
        "status_ok": payload.get("status") == "ok",
        "no_issues": issues == [],
        "validated_exact_arms": validated == expected_arms,
        "no_arms_to_process": to_process == [],
        "script_matches_current": report_script == expected_script,
        "skip_validation_enabled": isinstance(skip_validation, dict)
        and skip_validation.get("enabled") is True
        and skip_validation.get("validated_complete_arms") == expected_arms,
    }
    result["checks"] = checks
    result["ok"] = all(checks.values())
    if not result["ok"] and result["status"] == "ok":
        result["status"] = "invalid_report"
    return result


def active_filter_pids(run_dir: Path) -> list[int]:
    """Find live filter drivers for this run, including its default run-dir."""

    target_dir = run_dir.resolve()
    pids: list[int] = []
    proc = Path("/proc")
    if not proc.is_dir():
        return pids
    for entry in proc.iterdir():
        if not entry.name.isdigit():
            continue
        try:
            raw = (entry / "cmdline").read_bytes()
        except OSError:
            continue
        if not raw:
            continue
        args = [os.fsdecode(part) for part in raw.rstrip(b"\0").split(b"\0")]
        if not any(
            Path(arg).name in {"v1_phylo_filter.py", "v1_phylo_filter"}
            or arg == "scripts.v1_phylo_filter"
            for arg in args
        ):
            continue
        target: str | None = None
        for index, arg in enumerate(args):
            if arg == "--run-dir" and index + 1 < len(args):
                target = args[index + 1]
            elif arg.startswith("--run-dir="):
                target = arg.split("=", 1)[1]
        if target is None:
            target = str(DEFAULT_RUN_DIR)
        path = Path(target)
        if not path.is_absolute():
            try:
                cwd = Path(os.readlink(entry / "cwd"))
            except OSError:
                continue
            path = cwd / path
        try:
            if path.resolve(strict=False) == target_dir:
                pids.append(int(entry.name))
        except OSError:
            continue
    return sorted(set(pids))


def _wait_note(scan: Mapping[str, Any], pids: Sequence[int], grace: float) -> str:
    if pids:
        active = f"active filter PID(s): {', '.join(str(pid) for pid in pids)}"
    else:
        active = f"no active filter process (grace {grace:g}s)"
    superseded = scan.get("superseded_failure_markers", [])
    return (
        f"filter {len(scan['completed_arms'])}/{scan['arms_total']} arms ready; "
        f"pending={len(scan['pending_arms'])}, invalid={len(scan['invalid'])}, "
        f"failure_markers={len(scan['failure_markers'])}, "
        f"superseded_failures={len(superseded)}; {active}"
    )


def wait_for_filter(
    run_dir: Path,
    samples: Mapping[str, SampleSet],
    *,
    filter_script: Path,
    timeout: float,
    poll: float,
    grace: float,
    notify: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    started = time.monotonic()
    inactive_since: float | None = None
    last_note: str | None = None
    while True:
        scan = inspect_filter(run_dir, samples, filter_script)
        pids = active_filter_pids(run_dir)
        now = time.monotonic()
        elapsed = now - started
        if scan["failure_markers"]:
            return {
                "ok": False,
                "status": "filter_failure_marker",
                "elapsed_seconds": round(elapsed, 3),
                "filter": scan,
                "active_filter_pids": pids,
            }
        if scan["invalid"]:
            return {
                "ok": False,
                "status": "filter_success_invalid",
                "elapsed_seconds": round(elapsed, 3),
                "filter": scan,
                "active_filter_pids": pids,
            }
        if scan["complete"]:
            return {
                "ok": True,
                "status": "ready",
                "elapsed_seconds": round(elapsed, 3),
                "filter": scan,
                "active_filter_pids": pids,
            }
        if pids:
            inactive_since = None
        elif inactive_since is None:
            inactive_since = now

        if elapsed >= timeout:
            return {
                "ok": False,
                "status": "filter_timeout",
                "elapsed_seconds": round(elapsed, 3),
                "filter": scan,
                "active_filter_pids": pids,
            }
        if not pids and inactive_since is not None and now - inactive_since >= grace:
            return {
                "ok": False,
                "status": "filter_not_running",
                "elapsed_seconds": round(elapsed, 3),
                "filter": scan,
                "active_filter_pids": pids,
            }

        note = _wait_note(scan, pids, grace)
        if notify is not None and note != last_note:
            notify(note)
            last_note = note

        sleep_for = poll
        sleep_for = min(sleep_for, max(0.0, timeout - elapsed))
        if not pids and inactive_since is not None:
            sleep_for = min(sleep_for, max(0.0, grace - (now - inactive_since)))
        if sleep_for <= 0:
            continue
        time.sleep(sleep_for)


def _mem_available_bytes() -> int | None:
    try:
        for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("MemAvailable:"):
                fields = line.split()
                return int(fields[1]) * 1024
    except (OSError, ValueError, IndexError):
        return None
    return None


def _disk_free_bytes(path: Path) -> int | None:
    try:
        return shutil.disk_usage(path).free
    except OSError:
        return None


def resource_snapshot(
    min_memory_gib: float,
    max_load_per_cpu: float,
    *,
    disk_path: Path,
    min_free_disk_gib: float,
) -> dict[str, Any]:
    mem_bytes = _mem_available_bytes()
    try:
        load1 = float(os.getloadavg()[0])
    except OSError:
        load1 = None
    cpus = os.cpu_count() or 0
    load_per_cpu = load1 / cpus if load1 is not None and cpus > 0 else None
    mem_gib = mem_bytes / (1024**3) if mem_bytes is not None else None
    disk_bytes = _disk_free_bytes(disk_path)
    disk_gib = disk_bytes / (1024**3) if disk_bytes is not None else None
    mem_ok = mem_gib is not None and mem_gib >= min_memory_gib
    load_ok = load_per_cpu is not None and load_per_cpu <= max_load_per_cpu
    disk_ok = disk_gib is not None and disk_gib >= min_free_disk_gib
    return {
        "timestamp_utc": utc_now(),
        "cpu_count": cpus,
        "load1": load1,
        "load_per_cpu": None if load_per_cpu is None else round(load_per_cpu, 4),
        "mem_available_bytes": mem_bytes,
        "mem_available_gib": None if mem_gib is None else round(mem_gib, 3),
        "min_memory_gib": min_memory_gib,
        "max_load_per_cpu": max_load_per_cpu,
        "disk_path": str(disk_path),
        "disk_free_bytes": disk_bytes,
        "disk_free_gib": None if disk_gib is None else round(disk_gib, 3),
        "min_free_disk_gib": min_free_disk_gib,
        "mem_ok": mem_ok,
        "load_ok": load_ok,
        "disk_ok": disk_ok,
        "ok": bool(mem_ok and load_ok and disk_ok),
    }


def wait_for_admission(
    *,
    min_memory_gib: float,
    max_load_per_cpu: float,
    disk_path: Path,
    min_free_disk_gib: float,
    timeout: float,
    poll: float,
    notify: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    started = time.monotonic()
    announced = False
    while True:
        snapshot = resource_snapshot(
            min_memory_gib,
            max_load_per_cpu,
            disk_path=disk_path,
            min_free_disk_gib=min_free_disk_gib,
        )
        elapsed = time.monotonic() - started
        if snapshot["ok"]:
            snapshot.update(
                {
                    "admission": "ok",
                    "waited_seconds": round(elapsed, 3),
                    "timed_out": False,
                }
            )
            return snapshot
        if elapsed >= timeout:
            snapshot.update(
                {
                    "admission": "timeout",
                    "waited_seconds": round(elapsed, 3),
                    "timed_out": True,
                }
            )
            return snapshot
        if notify is not None and not announced:
            notify(
                "waiting for resource admission: "
                f"mem_available={snapshot['mem_available_gib']}GiB "
                f"disk_free={snapshot['disk_free_gib']}GiB "
                f"load_per_cpu={snapshot['load_per_cpu']}"
            )
            announced = True
        sleep_for = min(poll, max(0.0, timeout - elapsed))
        if sleep_for <= 0:
            continue
        time.sleep(sleep_for)


def _nice_prefix(nice: int) -> list[str]:
    return [str(NICE_BIN), "-n", str(nice)]


def fourdtv_command(tools: Tools, run_dir: Path, nice: int) -> list[str]:
    return _nice_prefix(nice) + [
        str(tools.stats_python),
        "-B",
        str(tools.fourdtv_script),
        "--run-dir",
        str(run_dir),
        "--stage",
        "all",
    ]


def fasttree_command(
    tools: Tools,
    *,
    nice: int,
    seed: int,
    fasta: Path,
    tree: Path,
    log_path: Path,
) -> list[str]:
    return _nice_prefix(nice) + [
        str(tools.fasttree),
        "-nt",
        "-gtr",
        "-seed",
        str(seed),
        "-log",
        str(log_path),
        "-out",
        str(tree),
        str(fasta),
    ]


def root_command(
    tools: Tools,
    *,
    nice: int,
    tree: Path,
    core: Path,
    outgroup: Path,
    outdir: Path,
) -> list[str]:
    return _nice_prefix(nice) + [
        str(tools.stats_python),
        "-B",
        str(tools.root_script),
        "--tree",
        str(tree),
        "--core",
        str(core),
        "--outgroup",
        str(outgroup),
        "--outdir",
        str(outdir),
    ]


def _subprocess_env(threads: int) -> dict[str, str]:
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": str(threads),
            "OMP_THREAD_LIMIT": str(threads),
            "OMP_DYNAMIC": "FALSE",
            "OMP_WAIT_POLICY": "PASSIVE",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )
    return env


def _max_rss_kib(path: Path) -> int | None:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    match = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
    if match is None:
        return None
    return int(match.group(1))


def _tail(path: Path, limit: int = 1200) -> str:
    try:
        with path.open("rb") as handle:
            size = os.fstat(handle.fileno()).st_size
            handle.seek(max(0, size - limit))
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def run_logged(
    command: Sequence[str],
    *,
    cwd: Path,
    env: Mapping[str, str],
    stdout_log: Path,
    stderr_log: Path,
    time_log: Path,
    timeout: float,
) -> CommandResult:
    for target in (stdout_log, stderr_log, time_log):
        if target.exists() or target.is_symlink():
            raise Refusal(f"refusing to overwrite existing log: {target}")
    wrapped = [str(TIME_BIN), "-v", "-o", str(time_log), *command]
    started_utc = utc_now()
    started = time.monotonic()
    with stdout_log.open("xb") as stdout_handle, stderr_log.open("xb") as stderr_handle:
        try:
            process = subprocess.Popen(
                wrapped,
                cwd=str(cwd),
                env=dict(env),
                stdin=subprocess.DEVNULL,
                stdout=stdout_handle,
                stderr=stderr_handle,
                start_new_session=True,
                close_fds=True,
            )
        except OSError as exc:
            raise RunFailure(f"could not start command {command[0]}: {exc}") from exc
        timed_out = False
        try:
            exit_code = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait()
            exit_code = process.returncode
    wall = time.monotonic() - started
    return CommandResult(
        command=tuple(command),
        wrapped_command=tuple(wrapped),
        exit_code=exit_code,
        timed_out=timed_out,
        wall_seconds=wall,
        max_rss_kib=_max_rss_kib(time_log),
        started_utc=started_utc,
        finished_utc=utc_now(),
        timeout_seconds=timeout,
        stdout_log=stdout_log,
        stderr_log=stderr_log,
        time_log=time_log,
    )


def _parse_newick_leaves(text: str) -> list[str]:
    s = text.strip()
    if not s.endswith(";"):
        raise RunFailure("Newick tree has no terminating semicolon")
    s = s[:-1].strip()
    pos = 0
    leaves: list[str] = []

    def skip_length() -> None:
        nonlocal pos
        if pos < len(s) and s[pos] == ":":
            pos += 1
            while pos < len(s) and s[pos] not in ",();":
                pos += 1

    def parse_node() -> None:
        nonlocal pos
        if pos < len(s) and s[pos] == "(":
            pos += 1
            parse_node()
            while pos < len(s) and s[pos] == ",":
                pos += 1
                parse_node()
            if pos >= len(s) or s[pos] != ")":
                raise RunFailure("unbalanced Newick parentheses")
            pos += 1
            while pos < len(s) and s[pos] not in ",():":
                pos += 1
        else:
            start = pos
            while pos < len(s) and s[pos] not in ",():":
                pos += 1
            name = s[start:pos].strip()
            if len(name) >= 2 and name[0] == name[-1] and name[0] in {"'", '"'}:
                name = name[1:-1]
            if not name:
                raise RunFailure("empty Newick leaf label")
            leaves.append(name)
        skip_length()

    parse_node()
    if pos != len(s):
        raise RunFailure(f"unexpected Newick suffix at byte {pos}")
    return leaves


def _verify_tree_file(path: Path, expected_ids: Sequence[str], label: str) -> dict[str, Any]:
    if path.is_symlink() or not path.is_file():
        raise RunFailure(f"{label} is missing or not a regular file: {path}")
    if path.stat().st_size <= 0:
        raise RunFailure(f"{label} is empty: {path}")
    leaves = _parse_newick_leaves(path.read_text(encoding="utf-8"))
    seen: set[str] = set()
    duplicates: list[str] = []
    for leaf in leaves:
        if leaf in seen:
            duplicates.append(leaf)
        seen.add(leaf)
    if duplicates:
        raise RunFailure(
            f"{label} has duplicate leaves: {', '.join(sorted(set(duplicates))[:5])}"
        )
    expected = list(expected_ids)
    missing = sorted(set(expected) - set(leaves))
    extra = sorted(set(leaves) - set(expected))
    if missing or extra or len(leaves) != len(expected):
        raise RunFailure(
            f"{label} leaf check failed; missing={missing[:5]}, extra={extra[:5]}, "
            f"observed={len(leaves)}, expected={len(expected)}"
        )
    return {
        "path": str(path),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
        "leaves": len(leaves),
    }


def _verify_fasttree_log(path: Path) -> dict[str, Any]:
    if path.is_symlink() or not path.is_file():
        raise RunFailure(f"FastTree log is missing or not a regular file: {path}")
    size = path.stat().st_size
    if size <= 0:
        raise RunFailure(f"FastTree log is empty: {path}")
    with path.open("rb") as handle:
        handle.seek(max(0, size - 131072))
        tail = handle.read().decode("utf-8", errors="replace")
    if "TreeCompleted" not in tail and "Total time" not in tail:
        raise RunFailure(f"FastTree log has no completion line: {path}")
    return {"path": str(path), "bytes": size, "complete": True}


def _inspect_fasta(
    path: Path,
    expected_ids: Sequence[str],
    expected_sites: int,
    expected_bytes: int,
    expected_sha256: str,
) -> dict[str, Any]:
    if path.is_symlink() or not path.is_file():
        raise RunFailure(f"group FASTA is missing or not a regular file: {path}")
    if path.stat().st_size != expected_bytes:
        raise RunFailure(f"group FASTA byte count differs from done.json: {path}")
    digest = hashlib.sha256()
    observed_bytes = 0
    pending_header: bytes | None = None
    with path.open("rb") as handle:
        for expected in expected_ids:
            header = pending_header if pending_header is not None else handle.readline()
            pending_header = None
            if not header:
                raise RunFailure(f"group FASTA is truncated before leaf {expected}")
            digest.update(header)
            observed_bytes += len(header)
            if header != f">{expected}\n".encode("utf-8"):
                raise RunFailure(
                    f"group FASTA header/order mismatch: expected >{expected}, got {header!r}"
                )
            sequence_length = 0
            while True:
                line = handle.readline()
                if not line:
                    break
                if line.startswith(b">"):
                    # Hash this next header when it becomes the current header,
                    # not here, so it is counted exactly once.
                    pending_header = line
                    break
                digest.update(line)
                observed_bytes += len(line)
                sequence_length += len(line.rstrip(b"\r\n"))
            if sequence_length != expected_sites:
                raise RunFailure(
                    f"group FASTA sequence length for {expected} is "
                    f"{sequence_length}, expected {expected_sites}"
                )
        if pending_header is not None:
            raise RunFailure(
                f"group FASTA has extra leaf after {expected_ids[-1]}: "
                f"{pending_header[:80]!r}"
            )
        extra = handle.read()
        if extra:
            digest.update(extra)
            observed_bytes += len(extra)
            raise RunFailure(f"group FASTA has trailing data: {path}")
    if observed_bytes != expected_bytes:
        raise RunFailure(f"group FASTA byte count changed during verification: {path}")
    observed_sha256 = digest.hexdigest()
    if observed_sha256 != expected_sha256:
        raise RunFailure(f"group FASTA SHA-256 differs from done.json: {path}")
    return {
        "bytes": observed_bytes,
        "sha256": observed_sha256,
        "leaves": len(expected_ids),
        "sites": expected_sites,
    }


def verify_group_fasta(
    run_dir: Path, samples: Mapping[str, SampleSet], subgenome: str
) -> dict[str, Any]:
    group_dir = run_dir / "fourdtv" / "by_group" / subgenome
    if group_dir.is_symlink() or not group_dir.is_dir():
        raise RunFailure(f"4dtv group directory is missing or not real: {group_dir}")
    done = read_json(group_dir / "done.json", f"{subgenome} 4dtv done marker")
    if done.get("schema") != GROUP_SCHEMA or done.get("status") != "complete":
        raise RunFailure(f"{subgenome}: invalid 4dtv completion marker")
    if done.get("subgenome") != subgenome:
        raise RunFailure(f"{subgenome}: 4dtv marker subgenome mismatch")
    group = samples[subgenome]
    expected_counts = {
        "tree_samples": len(group.tree),
        "core_samples": len(group.core),
        "outgroup_samples": len(group.outgroup),
    }
    for key, expected in expected_counts.items():
        if done.get(key) != expected:
            raise RunFailure(
                f"{subgenome}: 4dtv {key}={done.get(key)!r}, expected {expected}"
            )
    usable_sites = done.get("usable_sites")
    if not isinstance(usable_sites, int) or usable_sites <= 0:
        raise RunFailure(f"{subgenome}: invalid usable_sites in 4dtv marker")
    counts = done.get("counts")
    if not isinstance(counts, dict) or counts.get("usable_sites") != usable_sites:
        raise RunFailure(f"{subgenome}: 4dtv counts usable_sites mismatch")
    if counts.get("all_N_leaves") != 0:
        raise RunFailure(f"{subgenome}: 4dtv reports all-N leaves")
    checks = done.get("checks")
    if not isinstance(checks, list) or not checks:
        raise RunFailure(f"{subgenome}: 4dtv completion marker has no checks")
    if not all(isinstance(check, dict) and check.get("ok") is True for check in checks):
        raise RunFailure(f"{subgenome}: 4dtv completion marker has a failed check")

    fasta_name = f"{subgenome}.4dtv.fa"
    outputs = done.get("outputs")
    if not isinstance(outputs, dict):
        raise RunFailure(f"{subgenome}: 4dtv marker has no outputs object")
    metadata = outputs.get(fasta_name)
    if not isinstance(metadata, dict):
        raise RunFailure(f"{subgenome}: 4dtv marker has no FASTA metadata")
    expected_bytes = metadata.get("bytes")
    expected_sha256 = metadata.get("sha256")
    if not isinstance(expected_bytes, int) or not isinstance(expected_sha256, str):
        raise RunFailure(f"{subgenome}: 4dtv FASTA metadata is invalid")
    fasta_path = group_dir / fasta_name
    inspected = _inspect_fasta(
        fasta_path,
        group.tree,
        usable_sites,
        expected_bytes,
        expected_sha256,
    )
    return {
        "subgenome": subgenome,
        "path": str(fasta_path),
        "bytes": inspected["bytes"],
        "sha256": inspected["sha256"],
        "usable_sites": usable_sites,
        "leaves": inspected["leaves"],
        "core_samples": len(group.core),
        "outgroup_samples": len(group.outgroup),
        "done": str(group_dir / "done.json"),
    }


def _tree_dir_state(run_dir: Path) -> dict[str, Any]:
    trees = run_dir / "trees"
    if trees.is_symlink() or (trees.exists() and not trees.is_dir()):
        return {
            "ok": False,
            "issues": ["trees path is a symlink or not a directory"],
            "entries": [],
        }
    if not trees.exists():
        return {"ok": True, "issues": [], "entries": [], "exists": False}
    entries = sorted(path.name for path in trees.iterdir())
    issues: list[str] = []
    unexpected = [name for name in entries if name != LOCK_NAME]
    if unexpected:
        issues.append(
            "trees directory is not empty; refusing to overwrite: "
            + ", ".join(unexpected[:10])
        )
    lock_state = _lock_state(trees)
    if lock_state == "invalid":
        issues.append("trees/.lock is not a regular file")
    elif lock_state == "held":
        issues.append("trees/.lock is currently held by another driver")
    elif lock_state == "unreadable":
        issues.append("cannot inspect trees/.lock")
    return {
        "ok": not issues,
        "issues": issues,
        "entries": entries,
        "exists": True,
        "lock_state": lock_state,
    }


def _lock_state(trees: Path) -> str:
    lock = trees / LOCK_NAME
    if lock.is_symlink():
        return "invalid"
    if not lock.exists():
        return "absent"
    if not lock.is_file():
        return "invalid"
    try:
        fd = os.open(lock, os.O_RDONLY | os.O_CLOEXEC | os.O_NOFOLLOW)
    except FileNotFoundError:
        return "absent"
    except OSError:
        return "unreadable"
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return "held"
        fcntl.flock(fd, fcntl.LOCK_UN)
        return "free"
    finally:
        os.close(fd)


def _prepare_trees_dir(run_dir: Path) -> Path:
    trees = run_dir / "trees"
    if trees.is_symlink():
        raise Refusal(f"trees path must not be a symlink: {trees}")
    if trees.exists():
        if not trees.is_dir():
            raise Refusal(f"trees path is not a directory: {trees}")
        return trees
    try:
        trees.mkdir(mode=0o700)
    except FileExistsError as exc:
        raise Refusal(f"trees path appeared concurrently; refusing to reuse: {trees}") from exc
    return trees


def _ensure_trees_empty(trees: Path) -> None:
    if trees.is_symlink() or not trees.is_dir():
        raise Refusal(f"trees path is not a real directory: {trees}")
    unexpected = sorted(
        path.name for path in trees.iterdir() if path.name != LOCK_NAME
    )
    if unexpected:
        raise Refusal(
            "trees directory is not empty; refusing to overwrite: "
            + ", ".join(unexpected[:10])
        )


def _acquire_lock(trees: Path) -> LockHandle:
    lock_path = trees / LOCK_NAME
    try:
        fd = os.open(
            lock_path,
            os.O_RDWR | os.O_CREAT | os.O_CLOEXEC | os.O_NOFOLLOW,
            0o600,
        )
    except OSError as exc:
        raise Refusal(f"could not open run lock {lock_path}: {exc}") from exc
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise Refusal(f"run lock is not a regular file: {lock_path}")
        if info.st_uid != os.getuid():
            raise Refusal(f"run lock owner differs from current uid: {lock_path}")
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise Refusal(f"run lock is already held: {lock_path}") from exc
    except BaseException:
        os.close(fd)
        raise
    return LockHandle(lock_path, fd)


def _settings(args: argparse.Namespace) -> dict[str, Any]:
    return {
        "filter_wait_seconds": args.wait_timeout,
        "filter_poll_seconds": args.poll_seconds,
        "filter_grace_seconds": args.filter_grace_seconds,
        "fourdtv_timeout_seconds": args.fourdtv_timeout,
        "fasttree_timeout_seconds": args.fasttree_timeout,
        "root_timeout_seconds": args.root_timeout,
        "fasttree_threads": args.fasttree_threads,
        "fasttree_concurrency": len(SUBGENOMES),
        "fasttree_seed": args.fasttree_seed,
        "fasttree_support": FASTTREE_SUPPORT,
        "nice": args.nice,
        "blas_threads": 1,
        "min_memory_gib": args.min_memory_gib,
        "min_free_disk_gib": args.min_free_disk_gib,
        "max_load_per_cpu": args.max_load_per_cpu,
        "admission_timeout_seconds": args.admission_timeout,
        "admission_poll_seconds": args.admission_poll,
        "filter_validation_mode": "preflight-only --only-incomplete",
    }


def _script_hashes(tools: Tools) -> dict[str, str]:
    return {
        "trees_driver": sha256_file(Path(__file__).resolve()),
        "filter_script": sha256_file(tools.filter_script),
        "fourdtv_script": sha256_file(tools.fourdtv_script),
        "root_script": sha256_file(tools.root_script),
        "fasttree": sha256_file(tools.fasttree),
    }


def _samples_summary(samples: Mapping[str, SampleSet]) -> dict[str, Any]:
    return {
        subgenome: {
            "core": len(group.core),
            "outgroup": len(group.outgroup),
            "tree": len(group.tree),
        }
        for subgenome, group in samples.items()
    }


def build_commands(
    tools: Tools,
    run_dir: Path,
    args: argparse.Namespace,
) -> dict[str, Any]:
    trees = run_dir / "trees"
    logs = trees / "logs"
    return {
        "fourdtv": fourdtv_command(tools, run_dir, args.nice),
        "fasttree": {
            subgenome: fasttree_command(
                tools,
                nice=args.nice,
                seed=args.fasttree_seed,
                fasta=(
                    run_dir
                    / "fourdtv"
                    / "by_group"
                    / subgenome
                    / f"{subgenome}.4dtv.fa"
                ),
                tree=trees / f"{subgenome}.nwk",
                log_path=logs / f"fasttree.{subgenome}.log",
            )
            for subgenome in SUBGENOMES
        },
        "root": {
            subgenome: root_command(
                tools,
                nice=args.nice,
                tree=trees / f"{subgenome}.nwk",
                core=run_dir / "samples" / f"{subgenome}.core.txt",
                outgroup=run_dir / "samples" / f"{subgenome}.outgroup.txt",
                outdir=trees / "root" / subgenome,
            )
            for subgenome in SUBGENOMES
        },
    }


def dry_run_report(
    run_dir: Path,
    samples: Mapping[str, SampleSet],
    tools: Tools,
    args: argparse.Namespace,
) -> dict[str, Any]:
    scan = inspect_filter(run_dir, samples, tools.filter_script)
    pids = active_filter_pids(run_dir)
    issues: list[dict[str, str]] = []
    filter_validation = None
    validation_scan_issue: str | None = None
    if scan["complete"]:
        filter_validation = validate_filter_readonly(tools, run_dir, args)
        scan = inspect_filter(run_dir, samples, tools.filter_script)
        if filter_validation.get("script") != scan["filter_script"]:
            validation_scan_issue = (
                "filter script changed while read-only validation was running"
            )
    if scan["failure_markers"]:
        issues.append(
            {
                "code": "filter_failure_marker",
                "detail": f"{len(scan['failure_markers'])} failed arm marker(s) present",
            }
        )
    if scan["invalid"]:
        issues.append(
            {
                "code": "filter_success_invalid",
                "detail": f"{len(scan['invalid'])} success marker(s) invalid or missing Pfile",
            }
        )
    if scan["pending_arms"]:
        issues.append(
            {
                "code": "filter_incomplete",
                "detail": f"{len(scan['pending_arms'])} of {scan['arms_total']} arms pending",
            }
        )
    if filter_validation is not None and not filter_validation["ok"]:
        issues.append(
            {
                "code": "filter_preflight_invalid",
                "detail": (
                    "filter --preflight-only --only-incomplete did not validate "
                    "all complete arms: "
                    f"status={filter_validation.get('status')!r}, "
                    f"issues={len(filter_validation.get('issues', []))}"
                ),
            }
        )
    if validation_scan_issue is not None:
        issues.append(
            {"code": "filter_script_changed_during_validation", "detail": validation_scan_issue}
        )
    trees_state = _tree_dir_state(run_dir)
    for message in trees_state["issues"]:
        issues.append({"code": "trees_target", "detail": message})
    resources = resource_snapshot(
        args.min_memory_gib,
        args.max_load_per_cpu,
        disk_path=run_dir,
        min_free_disk_gib=args.min_free_disk_gib,
    )
    warnings = []
    if not resources["ok"]:
        warnings.append(
            "resource admission is not currently satisfied; --execute would wait"
        )
    return {
        "schema": PREFLIGHT_SCHEMA,
        "mode": "dry-run",
        "status": "ok" if not issues else "blocked",
        "run_dir": str(run_dir),
        "issues": issues,
        "warnings": warnings,
        "filter": scan,
        "filter_validation": filter_validation,
        "active_filter_pids": pids,
        "samples": _samples_summary(samples),
        "trees_target": trees_state,
        "resources": resources,
        "settings": _settings(args),
        "tools": {
            "stats_python": str(tools.stats_python),
            "fasttree": str(tools.fasttree),
            "fourdtv_script": str(tools.fourdtv_script),
            "root_script": str(tools.root_script),
            "filter_script": str(tools.filter_script),
        },
        "script_hashes": _script_hashes(tools),
        "outputs": {
            "trees_root": str(run_dir / "trees"),
            "fourdtv_root": str(run_dir / "fourdtv"),
            "trees": {
                subgenome: str(run_dir / "trees" / f"{subgenome}.nwk")
                for subgenome in SUBGENOMES
            },
            "roots": {
                subgenome: str(run_dir / "trees" / "root" / subgenome)
                for subgenome in SUBGENOMES
            },
        },
        "planned_commands": build_commands(tools, run_dir, args),
    }


def _run_fasttree_group(
    run_dir: Path,
    trees: Path,
    logs: Path,
    samples: Mapping[str, SampleSet],
    group_checks: Mapping[str, Mapping[str, Any]],
    tools: Tools,
    args: argparse.Namespace,
    log: EventLog,
    subgenome: str,
) -> dict[str, Any]:
    fasta = Path(str(group_checks[subgenome]["path"]))
    tree_path = trees / f"{subgenome}.nwk"
    fasttree_log = logs / f"fasttree.{subgenome}.log"
    stdout_log = logs / f"fasttree.{subgenome}.stdout.log"
    stderr_log = logs / f"fasttree.{subgenome}.stderr.log"
    time_log = logs / f"fasttree.{subgenome}.time.txt"
    command = fasttree_command(
        tools,
        nice=args.nice,
        seed=args.fasttree_seed,
        fasta=fasta,
        tree=tree_path,
        log_path=fasttree_log,
    )
    log.emit(
        f"starting FastTree {subgenome}",
        command=command,
        threads=args.fasttree_threads,
    )
    result = run_logged(
        command,
        cwd=run_dir,
        env=_subprocess_env(args.fasttree_threads),
        stdout_log=stdout_log,
        stderr_log=stderr_log,
        time_log=time_log,
        timeout=args.fasttree_timeout,
    )
    outcome: dict[str, Any] = {
        "status": "failed",
        **result.to_dict(),
        "seed": args.fasttree_seed,
        "threads": args.fasttree_threads,
        "support": FASTTREE_SUPPORT,
        "input": {
            "path": str(fasta),
            "sha256": group_checks[subgenome]["sha256"],
            "leaves": group_checks[subgenome]["leaves"],
            "sites": group_checks[subgenome]["usable_sites"],
        },
    }
    if not result.ok():
        outcome["error"] = (
            f"FastTree {subgenome} exited {result.exit_code}"
            + (" after timeout" if result.timed_out else "")
        )
        outcome["stderr_tail"] = _tail(stderr_log)
        log.emit(f"FastTree {subgenome} failed", exit_code=result.exit_code)
        return outcome
    try:
        output = _verify_tree_file(tree_path, samples[subgenome].tree, f"{subgenome}.nwk")
        log_check = _verify_fasttree_log(fasttree_log)
    except RunFailure as exc:
        outcome["error"] = str(exc)
        outcome["stderr_tail"] = _tail(stderr_log)
        log.emit(f"FastTree {subgenome} output verification failed", error=str(exc))
        return outcome
    outcome.update(
        {
            "status": "ok",
            "output": output,
            "validation": {
                "leaf_count": output["leaves"],
                "leaf_set_match": True,
                "log_complete": log_check["complete"],
                "fasttree_log": log_check,
            },
        }
    )
    log.emit(
        f"FastTree {subgenome} complete",
        leaves=output["leaves"],
        wall_seconds=round(result.wall_seconds, 1),
    )
    return outcome


def run_fasttrees(
    run_dir: Path,
    trees: Path,
    logs: Path,
    samples: Mapping[str, SampleSet],
    group_checks: Mapping[str, Mapping[str, Any]],
    tools: Tools,
    args: argparse.Namespace,
    log: EventLog,
) -> dict[str, dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(
        max_workers=len(SUBGENOMES), thread_name_prefix="v1-phylo-fasttree"
    ) as pool:
        futures = {
            pool.submit(
                _run_fasttree_group,
                run_dir,
                trees,
                logs,
                samples,
                group_checks,
                tools,
                args,
                log,
                subgenome,
            ): subgenome
            for subgenome in SUBGENOMES
        }
        for future in as_completed(futures):
            subgenome = futures[future]
            try:
                results[subgenome] = future.result()
            except Exception as exc:  # noqa: BLE001 - keep other groups running
                log.emit(
                    f"FastTree {subgenome} worker exception",
                    traceback=traceback.format_exc(),
                )
                results[subgenome] = {
                    "status": "failed",
                    "error": f"{type(exc).__name__}: {exc}",
                }
    return {
        subgenome: results.get(
            subgenome, {"status": "failed", "error": "missing result"}
        )
        for subgenome in SUBGENOMES
    }


def _verify_root_outputs(
    outdir: Path,
    expected_ids: Sequence[str],
    group: SampleSet,
) -> dict[str, Any]:
    if outdir.is_symlink() or not outdir.is_dir():
        raise RunFailure(f"root output is missing or not real: {outdir}")
    rooted = outdir / "rooted.nwk"
    qc_path = outdir / "qc.json"
    tree_output = _verify_tree_file(rooted, expected_ids, "rooted.nwk")
    qc = read_json(qc_path, f"{outdir.name} root QC")
    if qc.get("status") != "ok":
        raise RunFailure(f"{outdir.name}: root QC status is {qc.get('status')!r}")
    tips = qc.get("tips")
    if not isinstance(tips, dict):
        raise RunFailure(f"{outdir.name}: root QC has no tips counts")
    expected_tips = {
        "total": len(expected_ids),
        "core": len(group.core),
        "outgroup": len(group.outgroup),
    }
    for key, expected in expected_tips.items():
        if tips.get(key) != expected:
            raise RunFailure(
                f"{outdir.name}: root QC tips.{key}={tips.get(key)!r}, expected {expected}"
            )
    verification = qc.get("verification")
    if not isinstance(verification, dict):
        raise RunFailure(f"{outdir.name}: root QC has no verification object")
    missing = [
        key for key in ROOT_VERIFICATION_FLAGS if verification.get(key) is not True
    ]
    if missing:
        raise RunFailure(
            f"{outdir.name}: root QC verification flags are not explicitly true: "
            + ", ".join(missing)
        )
    non_true = sorted(
        key for key, value in verification.items() if value is not True
    )
    if non_true:
        raise RunFailure(
            f"{outdir.name}: root QC verification has non-true flags: "
            + ", ".join(non_true)
        )
    return {
        "rooted": str(rooted),
        "qc": str(qc_path),
        "qc_payload": qc,
        "tree": tree_output,
    }


def _verify_root_diagnostic(
    outdir: Path, group: SampleSet
) -> dict[str, Any]:
    if outdir.is_symlink() or not outdir.is_dir():
        raise RunFailure(f"root diagnostic directory is missing or not real: {outdir}")
    if (outdir / "rooted.nwk").exists():
        raise RunFailure(f"{outdir}: diagnostic result unexpectedly has rooted.nwk")
    path = outdir / "diagnostic.json"
    diagnostic = read_json(path, f"{outdir.name} root diagnostic")
    if diagnostic.get("status") != "outgroup_not_monophyletic":
        raise RunFailure(f"{outdir.name}: diagnostic status is {diagnostic.get('status')!r}")
    if diagnostic.get("outgroup_tips") != len(group.outgroup):
        raise RunFailure(f"{outdir.name}: diagnostic outgroup_tips mismatch")
    if diagnostic.get("core_tips") != len(group.core):
        raise RunFailure(f"{outdir.name}: diagnostic core_tips mismatch")
    return {
        "diagnostic": str(path),
        "misclassified_count": diagnostic.get("misclassified_count"),
    }


def _run_root_group(
    run_dir: Path,
    trees: Path,
    logs: Path,
    samples: Mapping[str, SampleSet],
    tools: Tools,
    args: argparse.Namespace,
    log: EventLog,
    subgenome: str,
    fasttree_results: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    fasttree = fasttree_results.get(subgenome, {})
    if fasttree.get("status") != "ok":
        return {"status": "skipped", "reason": "fasttree_failed"}
    outdir = trees / "root" / subgenome
    if outdir.exists() or outdir.is_symlink():
        return {
            "status": "failed",
            "error": f"refusing to overwrite existing root output: {outdir}",
        }
    command = root_command(
        tools,
        nice=args.nice,
        tree=trees / f"{subgenome}.nwk",
        core=run_dir / "samples" / f"{subgenome}.core.txt",
        outgroup=run_dir / "samples" / f"{subgenome}.outgroup.txt",
        outdir=outdir,
    )
    stdout_log = logs / f"root.{subgenome}.stdout.log"
    stderr_log = logs / f"root.{subgenome}.stderr.log"
    time_log = logs / f"root.{subgenome}.time.txt"
    log.emit(f"starting root {subgenome}", command=command)
    result = run_logged(
        command,
        cwd=run_dir,
        env=_subprocess_env(1),
        stdout_log=stdout_log,
        stderr_log=stderr_log,
        time_log=time_log,
        timeout=args.root_timeout,
    )
    outcome: dict[str, Any] = {
        "status": "failed",
        **result.to_dict(),
        "outdir": str(outdir),
    }
    if result.ok():
        try:
            verified = _verify_root_outputs(
                outdir, samples[subgenome].tree, samples[subgenome]
            )
        except RunFailure as exc:
            outcome["error"] = str(exc)
            outcome["stderr_tail"] = _tail(stderr_log)
            log.emit(f"root {subgenome} verification failed", error=str(exc))
            return outcome
        qc_payload = verified.pop("qc_payload")
        outcome.update(
            {
                "status": "rooted",
                "outputs": verified,
                "support": qc_payload.get("support"),
                "root_edge": qc_payload.get("root_edge"),
            }
        )
        log.emit(f"root {subgenome} complete", status="rooted")
        return outcome
    if result.exit_code == 1 and not result.timed_out:
        try:
            diagnostic = _verify_root_diagnostic(outdir, samples[subgenome])
        except Refusal as exc:
            outcome["error"] = str(exc)
            outcome["stderr_tail"] = _tail(stderr_log)
            log.emit(f"root {subgenome} diagnostic is invalid", error=str(exc))
            return outcome
        except RunFailure as exc:
            outcome["error"] = str(exc)
            outcome["stderr_tail"] = _tail(stderr_log)
            log.emit(f"root {subgenome} diagnostic is invalid", error=str(exc))
            return outcome
        outcome.update(
            {
                "status": "unresolved_outgroup_not_monophyletic",
                **diagnostic,
                "note": "diagnostic retained; no rooted tree was fabricated",
            }
        )
        log.emit(
            f"root {subgenome} unresolved",
            status=outcome["status"],
            misclassified_count=diagnostic.get("misclassified_count"),
        )
        return outcome
    outcome["error"] = (
        f"root {subgenome} exited {result.exit_code}"
        + (" after timeout" if result.timed_out else "")
        + " without diagnostic.json"
    )
    outcome["stderr_tail"] = _tail(stderr_log)
    log.emit(f"root {subgenome} failed", exit_code=result.exit_code)
    return outcome


def run_roots(
    run_dir: Path,
    trees: Path,
    logs: Path,
    samples: Mapping[str, SampleSet],
    tools: Tools,
    args: argparse.Namespace,
    log: EventLog,
    fasttree_results: Mapping[str, Mapping[str, Any]],
) -> dict[str, dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    for subgenome in SUBGENOMES:
        if fasttree_results.get(subgenome, {}).get("status") != "ok":
            results[subgenome] = {"status": "skipped", "reason": "fasttree_failed"}
            log.emit(f"root {subgenome} skipped", reason="fasttree_failed")
            continue
        try:
            results[subgenome] = _run_root_group(
                run_dir,
                trees,
                logs,
                samples,
                tools,
                args,
                log,
                subgenome,
                fasttree_results,
            )
        except Exception as exc:  # noqa: BLE001 - never block other subgenomes
            log.emit(
                f"root {subgenome} worker exception",
                traceback=traceback.format_exc(),
            )
            results[subgenome] = {
                "status": "failed",
                "error": f"{type(exc).__name__}: {exc}",
            }
    return results


def _finalize_outcome(summary: dict[str, Any]) -> None:
    failures: list[dict[str, Any]] = []
    unresolved: list[str] = []
    fasttree_results = summary.get("fasttree", {})
    root_results = summary.get("roots", {})
    for subgenome in SUBGENOMES:
        fasttree = fasttree_results.get(subgenome, {})
        if fasttree.get("status") != "ok":
            failures.append(
                {
                    "stage": "fasttree",
                    "subgenome": subgenome,
                    "message": fasttree.get("error", "missing FastTree result"),
                }
            )
            continue
        root = root_results.get(subgenome, {})
        root_status = root.get("status")
        if root_status == "unresolved_outgroup_not_monophyletic":
            unresolved.append(subgenome)
        elif root_status != "rooted":
            failures.append(
                {
                    "stage": "root",
                    "subgenome": subgenome,
                    "message": root.get("error", f"unexpected root status {root_status!r}"),
                }
            )
    summary["unresolved_roots"] = unresolved
    summary["failures"] = failures
    if failures:
        summary["status"] = "failed"
    elif unresolved:
        summary["status"] = "partial"
    else:
        summary["status"] = "complete"


def _build_done(summary: Mapping[str, Any], trees: Path) -> dict[str, Any]:
    tree_outputs: dict[str, Any] = {}
    root_outputs: dict[str, Any] = {}
    for subgenome in SUBGENOMES:
        fasttree = summary["fasttree"][subgenome]
        output = fasttree["output"]
        tree_outputs[subgenome] = {
            "path": output["path"],
            "sha256": output["sha256"],
            "leaves": output["leaves"],
        }
        root = summary["roots"][subgenome]
        if root["status"] == "rooted":
            root_outputs[subgenome] = {
                "status": root["status"],
                "rooted": root["outputs"]["rooted"],
                "qc": root["outputs"]["qc"],
            }
        elif root["status"] == "unresolved_outgroup_not_monophyletic":
            root_outputs[subgenome] = {
                "status": root["status"],
                "diagnostic": root["diagnostic"],
            }
    return {
        "schema": DONE_SCHEMA,
        "status": summary["status"],
        "run_dir": summary["run_dir"],
        "trees": tree_outputs,
        "roots": root_outputs,
        "unresolved_roots": summary["unresolved_roots"],
        "scripts": summary.get("scripts", {}),
        "filter": {
            "script": summary.get("filter_validation", {}).get("script"),
            "validation": summary.get("filter_validation"),
        },
        "summary": str(trees / "summary.json"),
        "finished_utc": summary["finished_utc"],
    }


def _stage_failure(stage: str, exc: BaseException, log: EventLog) -> dict[str, Any]:
    if not isinstance(exc, (RunFailure, Refusal, OSError, ValueError)):
        log.emit("unexpected exception", traceback=traceback.format_exc())
    return {
        "stage": stage,
        "message": f"{type(exc).__name__}: {exc}",
    }


def execute_run(
    run_dir: Path,
    samples: Mapping[str, SampleSet],
    tools: Tools,
    args: argparse.Namespace,
    *,
    started_utc: str,
    started_mono: float,
    filter_wait: Mapping[str, Any],
    filter_validation: Mapping[str, Any],
) -> tuple[dict[str, Any], int]:
    trees = _prepare_trees_dir(run_dir)
    _ensure_trees_empty(trees)
    lock = _acquire_lock(trees)
    try:
        _ensure_trees_empty(trees)
        logs = trees / "logs"
        try:
            logs.mkdir(mode=0o700)
        except FileExistsError as exc:
            raise Refusal(f"logs directory already exists: {logs}") from exc
        log = EventLog(logs / "orchestrator.log")
        try:
            summary: dict[str, Any] = {
                "schema": RUN_SCHEMA,
                "status": "failed",
                "run_dir": str(run_dir),
                "started_utc": started_utc,
                "filter_wait": {
                    "ok": filter_wait.get("ok"),
                    "status": filter_wait.get("status"),
                    "elapsed_seconds": filter_wait.get("elapsed_seconds"),
                    "completed_arms": len(
                        filter_wait.get("filter", {}).get("completed_arms", [])
                    ),
                    "active_filter_pids": filter_wait.get("active_filter_pids", []),
                    "filter_script": filter_wait.get("filter", {}).get("filter_script"),
                    "superseded_failure_markers": filter_wait.get("filter", {}).get(
                        "superseded_failure_markers", []
                    ),
                },
                "filter_validation": dict(filter_validation),
                "settings": _settings(args),
                "scripts": _script_hashes(tools),
                "failures": [],
                "unresolved_roots": [],
                "fourdtv": None,
                "group_fastas": {},
                "admission_pre_fourdtv": None,
                "admission": None,
                "fasttree": {},
                "roots": {},
            }
            log.emit(
                "filter read-only validation accepted",
                validated_arms=len(filter_validation.get("validated_arms", [])),
                filter_script_sha256=filter_validation.get("script", {}).get("sha256"),
            )
            stage = "admission_pre_fourdtv"
            try:
                pre_admission = wait_for_admission(
                    min_memory_gib=args.min_memory_gib,
                    max_load_per_cpu=args.max_load_per_cpu,
                    disk_path=run_dir,
                    min_free_disk_gib=args.min_free_disk_gib,
                    timeout=args.admission_timeout,
                    poll=args.admission_poll,
                    notify=lambda message: log.emit(message),
                )
                summary["admission_pre_fourdtv"] = pre_admission
                if not pre_admission["ok"]:
                    raise RunFailure(
                        "pre-4dtv resource/disk admission timed out: "
                        f"mem_available={pre_admission.get('mem_available_gib')}GiB, "
                        f"disk_free={pre_admission.get('disk_free_gib')}GiB, "
                        f"load_per_cpu={pre_admission.get('load_per_cpu')}"
                    )
                log.emit(
                    "pre-4dtv resource admission ok",
                    mem_available_gib=pre_admission.get("mem_available_gib"),
                    disk_free_gib=pre_admission.get("disk_free_gib"),
                    load_per_cpu=pre_admission.get("load_per_cpu"),
                )
                stage = "fourdtv"
                log.emit("starting v1_phylo_4dtv.py --stage all")
                fourdtv_result = run_logged(
                    fourdtv_command(tools, run_dir, args.nice),
                    cwd=run_dir,
                    env=_subprocess_env(1),
                    stdout_log=logs / "fourdtv.stdout.log",
                    stderr_log=logs / "fourdtv.stderr.log",
                    time_log=logs / "fourdtv.time.txt",
                    timeout=args.fourdtv_timeout,
                )
                summary["fourdtv"] = fourdtv_result.to_dict()
                if not fourdtv_result.ok():
                    raise RunFailure(
                        "v1_phylo_4dtv.py failed: "
                        f"exit={fourdtv_result.exit_code}, timeout={fourdtv_result.timed_out}; "
                        f"stderr_tail={_tail(fourdtv_result.stderr_log)!r}"
                    )
                log.emit(
                    "v1_phylo_4dtv.py complete",
                    wall_seconds=round(fourdtv_result.wall_seconds, 1),
                )

                stage = "verify_group_fastas"
                checks: dict[str, Any] = {}
                for subgenome in SUBGENOMES:
                    log.emit(f"verifying complete group FASTA {subgenome}")
                    checks[subgenome] = verify_group_fasta(
                        run_dir, samples, subgenome
                    )
                summary["group_fastas"] = checks
                log.emit("all group FASTAs and leaf IDs verified")

                stage = "admission"
                admission = wait_for_admission(
                    min_memory_gib=args.min_memory_gib,
                    max_load_per_cpu=args.max_load_per_cpu,
                    disk_path=run_dir,
                    min_free_disk_gib=args.min_free_disk_gib,
                    timeout=args.admission_timeout,
                    poll=args.admission_poll,
                    notify=lambda message: log.emit(message),
                )
                summary["admission"] = admission
                if not admission["ok"]:
                    raise RunFailure(
                        "resource admission timed out: "
                        f"mem_available={admission.get('mem_available_gib')}GiB, "
                        f"disk_free={admission.get('disk_free_gib')}GiB, "
                        f"load_per_cpu={admission.get('load_per_cpu')}"
                    )
                log.emit(
                    "resource admission ok",
                    mem_available_gib=admission.get("mem_available_gib"),
                    disk_free_gib=admission.get("disk_free_gib"),
                    load_per_cpu=admission.get("load_per_cpu"),
                )

                stage = "fasttree"
                fasttree_results = run_fasttrees(
                    run_dir,
                    trees,
                    logs,
                    samples,
                    checks,
                    tools,
                    args,
                    log,
                )
                summary["fasttree"] = fasttree_results

                stage = "root"
                root_results = run_roots(
                    run_dir,
                    trees,
                    logs,
                    samples,
                    tools,
                    args,
                    log,
                    fasttree_results,
                )
                summary["roots"] = root_results
                stage = "finish"
                _finalize_outcome(summary)
            except Exception as exc:  # noqa: BLE001 - record every runtime failure
                summary["status"] = "failed"
                summary["failures"] = [_stage_failure(stage, exc, log)]
                log.emit(
                    "stage failed",
                    stage=stage,
                    error=f"{type(exc).__name__}: {exc}",
                )

            summary["finished_utc"] = utc_now()
            summary["elapsed_seconds"] = round(time.monotonic() - started_mono, 3)
            summary_path = trees / "summary.json"
            write_json_exclusive(summary_path, summary)
            log.emit("summary written", path=str(summary_path))

            if summary["status"] in {"complete", "partial"}:
                done_path = trees / "done.json"
                write_json_exclusive(done_path, _build_done(summary, trees))
                log.emit("done marker written", path=str(done_path))
                if summary["status"] == "complete":
                    log.emit("run complete", unresolved_roots=[])
                    return summary, 0
                log.emit(
                    "run partial",
                    unresolved_roots=summary["unresolved_roots"],
                    failures=summary["failures"],
                )
                return summary, 1
            log.emit(
                "run failed",
                failures=summary["failures"],
            )
            return summary, 1
        finally:
            log.close()
    finally:
        lock.release()


def _print_json(payload: Mapping[str, Any]) -> None:
    print(
        json.dumps(
            payload,
            indent=2,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
        )
    )


def _wait_notify(message: str) -> None:
    print(f"[v1_phylo_trees] {message}", file=sys.stderr, flush=True)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Wait for the 42 V1_phylo filter arms, build complete 4DTv group "
            "FASTAs, run three concurrent FastTreeMP trees, then root them. "
            "Default is read-only --dry-run; pass --execute after review."
        )
    )
    parser.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    parser.add_argument("--execute", action="store_true", help="write trees (default is dry-run)")
    parser.add_argument("--dry-run", action="store_true", help="read-only readiness check (default)")
    parser.add_argument("--stats-python", type=Path, default=DEFAULT_STATS_PYTHON)
    parser.add_argument("--fasttree", type=Path, default=DEFAULT_FASTTREE)
    parser.add_argument("--fourdtv-script", type=Path, default=DEFAULT_FOURDTV_SCRIPT)
    parser.add_argument("--root-script", type=Path, default=DEFAULT_ROOT_SCRIPT)
    parser.add_argument("--filter-script", type=Path, default=DEFAULT_FILTER_SCRIPT)
    parser.add_argument("--main-dir", type=Path, default=DEFAULT_FILTER_MAIN_DIR)
    parser.add_argument("--popdep-dir", type=Path, default=DEFAULT_FILTER_POPDEP_DIR)
    parser.add_argument("--plink2", type=Path, default=DEFAULT_FILTER_PLINK2)
    parser.add_argument("--fasttree-threads", type=int, default=FASTTREE_THREADS)
    parser.add_argument("--fasttree-seed", type=int, default=FASTTREE_SEED)
    parser.add_argument("--nice", type=int, default=DEFAULT_NICE)
    parser.add_argument("--wait-timeout", type=float, default=DEFAULT_FILTER_WAIT_SECONDS)
    parser.add_argument("--poll-seconds", type=float, default=DEFAULT_FILTER_POLL_SECONDS)
    parser.add_argument(
        "--filter-grace-seconds",
        type=float,
        default=DEFAULT_FILTER_GRACE_SECONDS,
        help="fail when no live filter process is seen for this long while markers are pending",
    )
    parser.add_argument(
        "--fourdtv-timeout", type=float, default=DEFAULT_FOURDTV_TIMEOUT_SECONDS
    )
    parser.add_argument(
        "--fasttree-timeout", type=float, default=DEFAULT_FASTTREE_TIMEOUT_SECONDS
    )
    parser.add_argument("--root-timeout", type=float, default=DEFAULT_ROOT_TIMEOUT_SECONDS)
    parser.add_argument("--min-memory-gib", type=float, default=DEFAULT_MIN_MEMORY_GIB)
    parser.add_argument(
        "--min-free-disk-gib", type=float, default=DEFAULT_MIN_FREE_DISK_GIB
    )
    parser.add_argument("--max-load-per-cpu", type=float, default=DEFAULT_MAX_LOAD_PER_CPU)
    parser.add_argument(
        "--admission-timeout",
        type=float,
        default=DEFAULT_ADMISSION_TIMEOUT_SECONDS,
    )
    parser.add_argument(
        "--admission-poll",
        type=float,
        default=DEFAULT_ADMISSION_POLL_SECONDS,
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.execute and args.dry_run:
        parser.error("--execute and --dry-run are mutually exclusive")
    execute = bool(args.execute) and not bool(args.dry_run)
    started_utc = utc_now()
    started_mono = time.monotonic()
    try:
        _check_settings(args)
        run_dir = validate_run_dir(args.run_dir)
        tools = build_tools(args)
        samples = load_samples(run_dir)
        if not execute:
            report = dry_run_report(run_dir, samples, tools, args)
            _print_json(report)
            return 0 if report["status"] == "ok" else 2

        target_state = _tree_dir_state(run_dir)
        if not target_state["ok"]:
            raise Refusal("; ".join(target_state["issues"]))
        filter_wait = wait_for_filter(
            run_dir,
            samples,
            filter_script=tools.filter_script,
            timeout=args.wait_timeout,
            poll=args.poll_seconds,
            grace=args.filter_grace_seconds,
            notify=_wait_notify,
        )
        if not filter_wait["ok"]:
            report = {
                "schema": WAIT_SCHEMA,
                "status": "blocked",
                "reason": filter_wait["status"],
                "run_dir": str(run_dir),
                "elapsed_seconds": filter_wait["elapsed_seconds"],
                "filter": filter_wait["filter"],
                "active_filter_pids": filter_wait["active_filter_pids"],
            }
            _print_json(report)
            return 2

        filter_validation = validate_filter_readonly(tools, run_dir, args)
        post_scan = inspect_filter(run_dir, samples, tools.filter_script)
        failure_reason: str | None = None
        if post_scan["failure_markers"]:
            failure_reason = "filter_failure_marker"
        elif post_scan["invalid"]:
            failure_reason = "filter_success_invalid"
        elif post_scan["pending_arms"]:
            failure_reason = "filter_incomplete"
        elif filter_validation.get("script") != post_scan["filter_script"]:
            failure_reason = "filter_script_changed_during_validation"
        elif not filter_validation["ok"]:
            failure_reason = "filter_validation_failed"
        if failure_reason is not None:
            report = {
                "schema": WAIT_SCHEMA,
                "status": "blocked",
                "reason": failure_reason,
                "run_dir": str(run_dir),
                "elapsed_seconds": filter_wait["elapsed_seconds"],
                "filter": post_scan,
                "filter_validation": filter_validation,
                "active_filter_pids": active_filter_pids(run_dir),
            }
            _print_json(report)
            return 2
        filter_wait = {**filter_wait, "filter": post_scan}

        summary, exit_code = execute_run(
            run_dir,
            samples,
            tools,
            args,
            started_utc=started_utc,
            started_mono=started_mono,
            filter_wait=filter_wait,
            filter_validation=filter_validation,
        )
        _print_json(summary)
        return exit_code
    except Refusal as exc:
        report = {
            "schema": REFUSAL_SCHEMA,
            "status": "blocked",
            "run_dir": str(args.run_dir),
            "reason": str(exc),
        }
        _print_json(report)
        print(f"v1_phylo_trees: {exc}", file=sys.stderr)
        return 2
    except Exception as exc:  # noqa: BLE001 - unattended CLI boundary
        traceback.print_exc()
        report = {
            "schema": REFUSAL_SCHEMA,
            "status": "error",
            "run_dir": str(args.run_dir),
            "reason": f"{type(exc).__name__}: {exc}",
        }
        _print_json(report)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
