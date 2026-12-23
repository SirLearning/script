#!/usr/bin/env python
"""Run-local V1_phylo site filter for one arm or an unfinished subset.

The driver starts from the existing ``main_v1`` pfiles, selects the
subgenome-specific core samples, and applies the fixed site rules through the
canonical :mod:`genetics.genomics.variant.panel_site_filter` implementation:

* SNP-only (``--snps-only just-acgt``), starting from ``main_v1``;
* PopDep ``keep80`` intervals (0-based half-open BED);
* MAC >= 5 recomputed from raw core genotypes (heterozygotes count); old
  pvar ``INFO/AC`` is never used;
* excess-heterozygosity upper-tail P(F=0.6) < 1e-6 dropped, P == 1e-6
  retained, core only.  The shared helper keeps only when P is strictly greater
  than its cutoff, so the driver passes the immediately preceding float.

No other genotype, MAF, or INFO-based threshold is added.  Outgroup sample
files are deliberately not inputs here: they do not participate in site
thresholds.  The final per-arm pfile is emitted only under the run directory,
with an uncompressed pvar and no pvar INFO column.  Tests and a first
production run should be reviewed separately; this command does not publish.

``--only-incomplete`` revalidates the success marker, current fixed parameters,
script/PLINK2 versions, source/keep/BED input fingerprints, the counts audit,
and final output metadata before it skips a complete arm.

Arms run in separate spawned worker processes, keeping each helper stdout
capture process-local so concurrent arms cannot corrupt another arm's log or
the final JSON report on the parent's stdout.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import gzip
import hashlib
import io
import json
import math
import multiprocessing
import os
import re
import subprocess
import sys
import tempfile
import time
import traceback
import uuid
from dataclasses import dataclass
from datetime import datetime, timezone
from multiprocessing.connection import wait
from pathlib import Path
from typing import Any

# Keep the Python process and every PLINK2 child within the two-thread arm
# budget.  These are set before importing pandas/scipy via panel_site_filter.
for _thread_env in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_thread_env] = "1"
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
# This driver does not use the package's UMAP/Numba helpers.  Importing the
# package normally decorates those functions; provide an explicit writable
# cache root so a read-only preflight does not depend on site-packages write
# permission.
os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault(
    "NUMBA_CACHE_DIR",
    str(Path(tempfile.gettempdir()) / "v1_phylo_filter_numba_cache"),
)

sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_PYTHON = REPO_ROOT / "src" / "python"
if str(SRC_PYTHON) not in sys.path:
    sys.path.insert(0, str(SRC_PYTHON))

from genetics.genomics.variant.panel_site_filter import (  # noqa: E402
    filter_gcount_panel,
)

DEFAULT_RUN_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/58run_v1_phylo"
)
DEFAULT_MAIN_DIR = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_v1"
)
DEFAULT_POPDEP_DIR = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep/keep80"
)
DEFAULT_PLINK2 = Path(
    "/data/home/tusr1/miniconda3/envs/stats/bin/plink2"
)

def _strict_lt_helper_alpha(requested: float) -> float:
    """Return the adjacent lower float used as the shared helper's strict cutoff."""

    helper = math.nextafter(requested, 0.0)
    if helper >= requested or math.nextafter(helper, math.inf) != requested:
        raise RuntimeError(
            f"requested alpha {requested!r} has no verified adjacent lower float"
        )
    return helper


MIN_MAC = 5
F_PANEL = 0.6
HET_ALPHA = 1e-6
HET_HELPER_ALPHA = _strict_lt_helper_alpha(HET_ALPHA)
HET_KEEP_RULE = "drop if P < 1e-6; keep if P >= 1e-6"
HET_HELPER_CONDITION = "helper keeps iff P > HET_HELPER_ALPHA"
SITE_RULE_VERSION = "v1db2"
INPUT_VALIDATION_POLICY = (
    "source pgen/pvar: metadata only (size,mtime_ns,device,inode); "
    "source psam, keep80 BED, core keep, counts TSV, and script: SHA-256; "
    "final pgen/pvar/psam: metadata only"
)
MAX_JOBS = 4
MAX_THREADS = 2
PLINK2_MIN_MEMORY_MB = 640
DEFAULT_THREADS = 2
DEFAULT_MEMORY_MB = 8000
DEFAULT_NICE = 19

A_ARMS = (1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38)
B_ARMS = (3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40)
D_ARMS = (5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42)
OTHER_ARMS = (0, 43, 44)
SUBGENOME_BY_ARM = {
    **{arm: "A" for arm in A_ARMS},
    **{arm: "B" for arm in B_ARMS},
    **{arm: "D" for arm in D_ARMS},
    **{arm: "Others" for arm in OTHER_ARMS},
}
ALL_ARMS = tuple(sorted(SUBGENOME_BY_ARM))

PREFLIGHT_SCHEMA = "v1_phylo_filter.preflight.v1"
SUCCESS_SCHEMA = "v1_phylo_filter.success.v1"
RUN_SCHEMA = "v1_phylo_filter.run.v1"
FAILURE_SCHEMA = "v1_phylo_filter.failure.v1"

_ARM_RE = re.compile(r"^chr(\d{3})$")
_PLINK2_PFILE_PVAR_COLUMNS = ("#CHROM", "POS", "ID", "REF", "ALT")
_FINAL_VARIANT_COUNT_RE = re.compile(
    r"^\s*(\d+)\s+variants? remaining after main filters\.\s*$", re.MULTILINE
)


class InputError(RuntimeError):
    """A read-only preflight failure with an explicit arm/stage context."""


class FilterError(RuntimeError):
    """A filtering-stage failure; details are written to a failed marker."""

    def __init__(
        self,
        message: str,
        *,
        stage: str,
        exit_code: int | None = None,
        command: list[str] | None = None,
        log_tail: str = "",
    ) -> None:
        super().__init__(message)
        self.stage = stage
        self.exit_code = exit_code
        self.command = command
        self.log_tail = log_tail


@dataclass(frozen=True)
class Layout:
    run_dir: Path
    main_dir: Path
    popdep_dir: Path
    plink2: Path
    samples_dir: Path
    out_dir: Path
    audit_dir: Path
    work_dir: Path


@dataclass(frozen=True)
class Settings:
    jobs: int
    threads: int
    nice: int
    memory_mb: int
    only_incomplete: bool


@dataclass(frozen=True)
class KeepList:
    label: str
    path: Path
    ids: tuple[str, ...]
    sha256: str


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _script_sha256() -> str:
    return _sha256_file(Path(__file__).resolve())


def _rule_params() -> dict[str, Any]:
    """Fixed site-filter contract recorded in markers and validated on resume."""

    return {
        "site_rule_version": SITE_RULE_VERSION,
        "source": "main_v1",
        "popdep": "keep80",
        "snps_only": "just-acgt",
        "min_mac": MIN_MAC,
        "f_panel": F_PANEL,
        "het_tail": "upper",
        "het_alpha_requested": HET_ALPHA,
        "het_alpha_requested_hex": HET_ALPHA.hex(),
        "het_helper_alpha": HET_HELPER_ALPHA,
        "het_helper_alpha_hex": HET_HELPER_ALPHA.hex(),
        "het_keep_rule": HET_KEEP_RULE,
        "het_helper_keep_condition": HET_HELPER_CONDITION,
        "multiallelic_policy": "reject",
        "old_info_used": False,
        "pvar_zst": False,
        "pvar_extract_guard": "plink2_final_variant_count_equals_n_pass",
    }


def _stat_fingerprint(path: Path, *, with_sha: bool = False) -> dict[str, Any]:
    stat = path.stat()
    entry: dict[str, Any] = {
        "path": str(path),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "device": stat.st_dev,
        "inode": stat.st_ino,
    }
    if with_sha:
        entry["sha256"] = _sha256_file(path)
    return entry


def _arm_name(number: int) -> str:
    return f"chr{number:03d}"


def _arm_number(name: str) -> int:
    match = _ARM_RE.match(name)
    if match is None:
        raise ValueError(f"arm must look like chrNNN, got {name!r}")
    number = int(match.group(1))
    if number not in SUBGENOME_BY_ARM:
        raise ValueError(f"arm {name!r} is not one of the 45 V1_phylo arms")
    return number


def _keep_source_for_arm(number: int) -> str:
    subgenome = SUBGENOME_BY_ARM[number]
    return "AB" if subgenome == "Others" else subgenome


def _pfile_paths(prefix: Path) -> dict[str, Path]:
    return {
        "pgen": Path(f"{prefix}.pgen"),
        "pvar": Path(f"{prefix}.pvar"),
        "psam": Path(f"{prefix}.psam"),
    }


def _bed_path(popdep_dir: Path, arm: str) -> Path:
    return popdep_dir / f"{arm}.popdep.cv_reliable.keep80.bed.gz"


def _source_prefix(main_dir: Path, arm: str) -> Path:
    return main_dir / f"{arm}.plink2"


def _input_fingerprint(layout: Layout, arm: str, keep: KeepList) -> dict[str, Any]:
    source_prefix = _source_prefix(layout.main_dir, arm)
    source_files = _pfile_paths(source_prefix)
    return {
        "source_prefix": str(source_prefix),
        "source": {
            "pgen": _stat_fingerprint(source_files["pgen"]),
            "pvar": _stat_fingerprint(source_files["pvar"]),
            "psam": _stat_fingerprint(source_files["psam"], with_sha=True),
        },
        "bed": _stat_fingerprint(_bed_path(layout.popdep_dir, arm), with_sha=True),
        "keep": {
            "label": keep.label,
            "path": str(keep.path),
            "n": len(keep.ids),
            "sha256": keep.sha256,
        },
    }


def _output_prefix(layout: Layout, arm: str) -> Path:
    return layout.out_dir / f"{arm}.plink2"


def _audit_counts_path(layout: Layout, arm: str) -> Path:
    return layout.audit_dir / f"{arm}.filter.tsv"


def _audit_success_path(layout: Layout, arm: str) -> Path:
    return layout.audit_dir / f"{arm}.success.json"


def _audit_failure_path(layout: Layout, arm: str, attempt: str) -> Path:
    return layout.audit_dir / f"{arm}.failed.{attempt}.json"


def _write_json_exclusive(path: Path, payload: dict[str, Any]) -> None:
    with path.open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True, ensure_ascii=False)
        handle.write("\n")


def _read_keep_ids(path: Path) -> tuple[str, ...]:
    ids: list[str] = []
    seen: set[str] = set()
    with path.open("r", encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 1 or fields[0].strip() != fields[0] or not fields[0]:
                raise InputError(
                    f"{path}:{line_number}: expected one tab-free sample ID per line"
                )
            sample_id = fields[0]
            if sample_id in seen:
                raise InputError(f"{path}:{line_number}: duplicate sample ID {sample_id}")
            seen.add(sample_id)
            ids.append(sample_id)
    if not ids:
        raise InputError(f"{path}: no sample IDs")
    return tuple(ids)


def _read_psam_ids(path: Path) -> tuple[str, ...]:
    with path.open("r", encoding="utf-8") as handle:
        header_line = handle.readline()
        if not header_line:
            raise InputError(f"{path}: empty psam")
        header = [field.lstrip("#") for field in header_line.rstrip("\r\n").split("\t")]
        try:
            iid_column = header.index("IID")
        except ValueError as exc:
            raise InputError(f"{path}: psam header has no IID column") from exc
        ids: list[str] = []
        for line_number, raw in enumerate(handle, start=2):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) <= iid_column:
                raise InputError(f"{path}:{line_number}: short psam row")
            sample_id = fields[iid_column]
            if not sample_id or sample_id == "0":
                raise InputError(f"{path}:{line_number}: invalid IID")
            ids.append(sample_id)
    if not ids:
        raise InputError(f"{path}: no samples")
    if len(set(ids)) != len(ids):
        raise InputError(f"{path}: duplicate IIDs")
    return tuple(ids)


def _inspect_source_pvar(path: Path, expected_chrom: str) -> dict[str, Any]:
    info_defs: list[str] = []
    header: list[str] | None = None
    first_row: list[str] | None = None
    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("##"):
                if line.startswith("##INFO="):
                    info_defs.append(line)
                continue
            if line.startswith("#CHROM"):
                header = line.split("\t")
                continue
            if header is None:
                raise InputError(f"{path}: data before #CHROM header")
            first_row = line.split("\t")
            break
    if header is None:
        raise InputError(f"{path}: missing #CHROM header")
    if tuple(header[:5]) != _PLINK2_PFILE_PVAR_COLUMNS:
        raise InputError(f"{path}: unexpected pvar header columns {header[:5]!r}")
    if first_row is None:
        raise InputError(f"{path}: no variant rows")
    if len(first_row) < 5:
        raise InputError(f"{path}: short first variant row")
    if first_row[0] != expected_chrom:
        raise InputError(
            f"{path}: first variant chromosome is {first_row[0]!r}, expected {expected_chrom!r}"
        )
    return {
        "header_includes_info": "INFO" in header,
        "info_definition_count": len(info_defs),
        "first_chrom": first_row[0],
        "first_pos": int(first_row[1]),
    }


def _inspect_bed(path: Path, expected_chrom: str) -> int:
    intervals = 0
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            if line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                raise InputError(f"{path}:{line_number}: BED row has fewer than 3 columns")
            chrom, start_text, end_text = parts[:3]
            if chrom != expected_chrom:
                raise InputError(
                    f"{path}:{line_number}: BED chromosome {chrom!r} != {expected_chrom!r}"
                )
            try:
                start, end = int(start_text), int(end_text)
            except ValueError as exc:
                raise InputError(f"{path}:{line_number}: non-integer BED coordinate") from exc
            if start < 0 or end <= start:
                raise InputError(
                    f"{path}:{line_number}: invalid half-open BED interval [{start}, {end})"
                )
            intervals += 1
    return intervals


def _classify_arm(layout: Layout, arm: str) -> str:
    """Return missing / partial / complete without changing any file."""

    prefix = _output_prefix(layout, arm)
    outputs = _pfile_paths(prefix)
    pvar_zst = Path(f"{prefix}.pvar.zst")
    counts = _audit_counts_path(layout, arm)
    success = _audit_success_path(layout, arm)
    final_present = any(path.exists() for path in outputs.values()) or pvar_zst.exists()
    if not success.exists():
        return "partial" if final_present or counts.exists() else "missing"
    try:
        payload = json.loads(success.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return "partial"
    if (
        payload.get("schema") != SUCCESS_SCHEMA
        or payload.get("status") != "success"
        or payload.get("arm") != arm
    ):
        return "partial"
    if not counts.exists():
        return "partial"
    if pvar_zst.exists():
        return "partial"
    if payload.get("empty") is True:
        if final_present:
            return "partial"
        return "complete"
    if payload.get("empty") is not False:
        return "partial"
    if all(path.exists() for path in outputs.values()):
        return "complete"
    return "partial"


def _read_counts_row(path: Path) -> dict[str, str]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if len(rows) != 1:
        raise InputError(f"expected exactly one counts row in {path}; got {len(rows)}")
    return rows[0]


def _changed_keys(expected: dict[str, Any], actual: Any) -> list[str]:
    if not isinstance(actual, dict):
        return ["<not-an-object>"]
    return sorted(
        key for key in set(expected) | set(actual) if expected.get(key) != actual.get(key)
    )


def _validate_skipped_success(
    layout: Layout,
    arm: str,
    keep: KeepList,
    *,
    script_sha: str,
    plink2_version: str | None,
) -> list[tuple[str, str]]:
    """Read-only validation of an existing success marker and its outputs."""

    issues: list[tuple[str, str]] = []

    def bad(code: str, message: str) -> None:
        issues.append((code, message))

    success = _audit_success_path(layout, arm)
    try:
        payload = json.loads(success.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return [("marker_read_error", f"cannot read success marker {success}: {exc}")]
    if not isinstance(payload, dict):
        return [("marker_identity_mismatch", "success marker is not a JSON object")]

    number = _arm_number(arm)
    if (
        payload.get("schema") != SUCCESS_SCHEMA
        or payload.get("status") != "success"
        or payload.get("arm") != arm
    ):
        bad("marker_identity_mismatch", "success marker schema/status/arm mismatch")
    if payload.get("sub_genome") != SUBGENOME_BY_ARM[number]:
        bad("marker_identity_mismatch", "marker sub_genome mismatch")
    if payload.get("pvar_zst") is not False:
        bad("marker_identity_mismatch", "marker does not declare plain pvar")
    if payload.get("input_validation_policy") != INPUT_VALIDATION_POLICY:
        bad("marker_policy_mismatch", "marker input-validation policy differs from current code")

    expected_locations = {
        "run_dir": str(layout.run_dir),
        "main_dir": str(layout.main_dir),
        "popdep_dir": str(layout.popdep_dir),
        "source_prefix": str(_source_prefix(layout.main_dir, arm)),
    }
    actual_locations = {key: payload.get(key) for key in expected_locations}
    location_diff = _changed_keys(expected_locations, actual_locations)
    if location_diff:
        bad("marker_context_mismatch", f"marker context differs: {location_diff}")

    expected_script = {
        "path": str(Path(__file__).resolve()),
        "sha256": script_sha,
    }
    if payload.get("script") != expected_script:
        bad("marker_script_mismatch", "current script path/SHA differs from the success marker")
    if payload.get("plink2") != str(layout.plink2) or payload.get("plink2_version") != plink2_version:
        bad("marker_plink2_mismatch", "current PLINK2 path/version differs from the success marker")

    param_diff = _changed_keys(_rule_params(), payload.get("params"))
    if param_diff:
        bad("marker_params_mismatch", f"marker parameters differ: {param_diff}")

    try:
        current_inputs = _input_fingerprint(layout, arm, keep)
    except (OSError, InputError) as exc:
        current_inputs = None
        bad("marker_input_read_error", f"cannot read current inputs: {exc}")
    if current_inputs is not None:
        input_diff = _changed_keys(current_inputs, payload.get("inputs"))
        if input_diff:
            bad("marker_inputs_mismatch", f"current inputs differ from marker: {input_diff}")

    expected_keep = {
        "label": keep.label,
        "path": str(keep.path),
        "n": len(keep.ids),
        "sha256": keep.sha256,
    }
    if payload.get("keep") != expected_keep:
        bad("marker_keep_mismatch", "current core keep metadata differs from marker")

    expected_counts_path = _audit_counts_path(layout, arm)
    if payload.get("counts_path") != str(expected_counts_path):
        bad("marker_counts_metadata_mismatch", "marker counts path mismatch")
    if not expected_counts_path.is_file():
        bad("marker_counts_metadata_mismatch", "current counts TSV is missing")
    else:
        if payload.get("counts_sha256") != _sha256_file(expected_counts_path):
            bad("marker_counts_metadata_mismatch", "current counts SHA differs from marker")
        if payload.get("counts_file") != _stat_fingerprint(expected_counts_path):
            bad("marker_counts_metadata_mismatch", "current counts metadata differs from marker")

    marker_counts = payload.get("counts")
    if not isinstance(marker_counts, dict):
        bad("marker_counts_mismatch", "marker has no counts object")
        marker_counts = {}
    marker_empty = payload.get("empty")
    if type(marker_empty) is not bool:
        bad("marker_empty_consistency", "marker empty flag is not a boolean")
    n_pass = marker_counts.get("n_pass")
    n_final = marker_counts.get("n_final_variants")
    if type(n_pass) is not int or n_pass < 0:
        bad("marker_counts_mismatch", "marker n_pass is not a nonnegative integer")
    if type(n_final) is not int or n_final < 0:
        bad("marker_counts_mismatch", "marker n_final_variants is not a nonnegative integer")
    if (
        marker_counts.get("alpha") != HET_HELPER_ALPHA
        or marker_counts.get("min_mac") != MIN_MAC
        or marker_counts.get("f_panel") != F_PANEL
        or marker_counts.get("het_filter") is not True
    ):
        bad("marker_params_mismatch", "marker counts record a different fixed helper cutoff")
    if marker_empty is not None and type(n_pass) is int:
        if marker_empty != (n_pass == 0):
            bad("marker_empty_consistency", "marker empty flag disagrees with n_pass")

    if expected_counts_path.is_file():
        try:
            counts_row = _read_counts_row(expected_counts_path)
        except (OSError, InputError) as exc:
            counts_row = {}
            bad("marker_counts_mismatch", f"cannot parse counts TSV: {exc}")
        if counts_row:
            for key in (
                "n_pass",
                "n_final_variants",
                "empty",
                "pvar_extract_guard_ok",
                "site_rule_version",
                "het_keep_rule",
                "het_alpha_requested",
                "het_alpha_requested_hex",
                "het_helper_alpha",
                "het_helper_alpha_hex",
                "het_helper_keep_condition",
                "pvar_extract_guard",
            ):
                if str(marker_counts.get(key)) != counts_row.get(key):
                    bad("marker_counts_mismatch", f"marker/counts TSV disagree on {key}")

    expected_outputs = _pfile_paths(_output_prefix(layout, arm))
    marker_outputs = payload.get("outputs")
    if not isinstance(marker_outputs, dict):
        bad("marker_outputs_mismatch", "marker has no outputs object")
        marker_outputs = {}
    if marker_empty is True:
        if marker_outputs:
            bad("marker_outputs_mismatch", "empty success marker has output entries")
        if n_final != 0:
            bad("marker_empty_consistency", "empty success marker has nonzero n_final_variants")
        if marker_counts.get("pvar_extract_guard_ok") != "not_applicable_empty":
            bad("marker_empty_consistency", "empty success marker lacks the empty guard audit")
        if any(path.exists() or path.is_symlink() for path in expected_outputs.values()):
            bad("marker_outputs_mismatch", "empty success arm has final pfiles present")
        if Path(f"{_output_prefix(layout, arm)}.pvar.zst").exists():
            bad("marker_outputs_mismatch", "empty success arm has a pvar.zst file")
    elif marker_empty is False:
        if set(marker_outputs) != set(expected_outputs):
            bad("marker_outputs_mismatch", "marker output names do not match pgen/pvar/psam")
        if n_final != n_pass:
            bad("marker_empty_consistency", "nonempty marker n_final_variants != n_pass")
        if marker_counts.get("pvar_extract_guard_ok") != "true":
            bad("marker_empty_consistency", "nonempty success marker lacks the count guard audit")
        for name, target in expected_outputs.items():
            entry = marker_outputs.get(name)
            if not isinstance(entry, dict) or entry.get("path") != str(target):
                bad("marker_outputs_mismatch", f"marker output path mismatch for {name}")
                continue
            if not target.is_file():
                bad("marker_outputs_mismatch", f"current final output missing: {target}")
                continue
            if _stat_fingerprint(target) != entry:
                bad("marker_output_changed", f"current final output changed: {target}")
        if Path(f"{_output_prefix(layout, arm)}.pvar.zst").exists():
            bad("marker_outputs_mismatch", "final arm has an unexpected pvar.zst")
        if all(path.is_file() for path in expected_outputs.values()):
            try:
                _verify_final_pvar(expected_outputs["pvar"])
                if not expected_outputs["pgen"].stat().st_size or not expected_outputs["psam"].stat().st_size:
                    raise FilterError("final pgen/psam is empty", stage="verify-final-pfile")
                observations = sorted(set(_read_psam_ids(expected_outputs["psam"])))
                if observations != sorted(keep.ids):
                    raise FilterError(
                        "final psam sample set differs from the core keep file",
                        stage="verify-final-pfile",
                    )
            except (OSError, InputError, FilterError) as exc:
                bad("marker_output_invalid", str(exc))

    return issues


def _parse_arm_selection(raw: str, popdep_dir: Path) -> tuple[list[str], list[str]]:
    if raw.strip().lower() == "all":
        target: list[str] = []
        skipped_others: list[str] = []
        for number in ALL_ARMS:
            arm = _arm_name(number)
            if number in OTHER_ARMS and not _bed_path(popdep_dir, arm).is_file():
                skipped_others.append(arm)
                continue
            target.append(arm)
        return target, skipped_others
    tokens = [token.strip() for token in raw.split(",")]
    if not tokens or any(not token for token in tokens):
        raise ValueError("--arms must be 'all' or a comma-separated list of chrNNN arms")
    numbers = [_arm_number(token) for token in tokens]
    if len(set(numbers)) != len(numbers):
        raise ValueError("--arms contains duplicate arms")
    return [_arm_name(number) for number in numbers], []


def _required_keep_sources(arms: list[str]) -> set[str]:
    required: set[str] = set()
    for arm in arms:
        number = _arm_number(arm)
        if SUBGENOME_BY_ARM[number] == "Others":
            required.update({"A", "B"})
        else:
            required.add(SUBGENOME_BY_ARM[number])
    return required


def _run_limits(jobs: int, threads: int, nice: int, memory_mb: int) -> None:
    if not 1 <= jobs <= MAX_JOBS:
        raise ValueError(f"--jobs must be between 1 and {MAX_JOBS}")
    if not 1 <= threads <= MAX_THREADS:
        raise ValueError(f"--threads must be between 1 and {MAX_THREADS}")
    if not 0 <= nice <= 19:
        raise ValueError("--nice must be between 0 and 19")
    if memory_mb < PLINK2_MIN_MEMORY_MB:
        raise ValueError(f"--memory-mb must be at least {PLINK2_MIN_MEMORY_MB}")


def _make_layout(args: argparse.Namespace) -> Layout:
    path_args = {
        "run-dir": args.run_dir,
        "main-dir": args.main_dir,
        "popdep-dir": args.popdep_dir,
        "plink2": args.plink2,
    }
    for option, path in path_args.items():
        if not path.is_absolute():
            raise ValueError(f"--{option} must be an absolute path")
    run_dir = args.run_dir
    out_dir = run_dir / "v1_phylo"
    return Layout(
        run_dir=run_dir,
        main_dir=args.main_dir,
        popdep_dir=args.popdep_dir,
        plink2=args.plink2,
        samples_dir=run_dir / "samples",
        out_dir=out_dir,
        audit_dir=out_dir / "audit",
        work_dir=run_dir / "v1_phylo_work",
    )


def _add_issue(issues: list[dict[str, Any]], arm: str | None, code: str, message: str) -> None:
    issues.append({"arm": arm, "code": code, "message": message})


def _plink2_version(plink2: Path) -> str:
    completed = subprocess.run(
        [str(plink2), "--version"],
        capture_output=True,
        text=True,
        check=False,
    )
    text = (completed.stdout + "\n" + completed.stderr).strip()
    lines = [line for line in text.splitlines() if line.strip()]
    if completed.returncode != 0:
        raise InputError(
            f"plink2 --version exited {completed.returncode}: {' | '.join(lines[-3:])}"
        )
    if not lines:
        raise InputError("plink2 --version produced no text")
    return lines[0]


def preflight(
    layout: Layout,
    settings: Settings,
    arms_raw: str,
    *,
    script_sha: str,
) -> dict[str, Any]:
    """Read-only checks for every arm that would run."""

    issues: list[dict[str, Any]] = []
    target_arms, skipped_others = _parse_arm_selection(arms_raw, layout.popdep_dir)

    states = {arm: _classify_arm(layout, arm) for arm in target_arms}
    if settings.only_incomplete:
        skipped_complete = [arm for arm in target_arms if states[arm] == "complete"]
        to_process = [arm for arm in target_arms if states[arm] != "complete"]
    else:
        skipped_complete = []
        to_process = list(target_arms)
    checked_arms = [arm for arm in to_process if states[arm] == "missing"]
    inspection_arms = [*checked_arms, *skipped_complete]

    for arm in target_arms:
        state = states[arm]
        if state == "complete" and arm not in skipped_complete:
            _add_issue(
                issues,
                arm,
                "complete_output_present",
                "complete output exists; refusing to overwrite (use --only-incomplete to skip it)",
            )
        if state == "partial":
            _add_issue(
                issues,
                arm,
                "partial_output_present",
                "partial/inconsistent output exists; no overwrite or cleanup is performed",
            )

    if not layout.run_dir.exists():
        _add_issue(issues, None, "run_dir_missing", f"run directory is missing: {layout.run_dir}")
    if layout.run_dir.exists() and not layout.run_dir.is_dir():
        _add_issue(issues, None, "run_dir_not_directory", f"run path is not a directory: {layout.run_dir}")
    if layout.out_dir.exists() and (
        layout.out_dir.is_symlink() or not layout.out_dir.is_dir()
    ):
        _add_issue(issues, None, "out_dir_invalid", f"output path is not a plain directory: {layout.out_dir}")
    if layout.audit_dir.exists() and (
        layout.audit_dir.is_symlink() or not layout.audit_dir.is_dir()
    ):
        _add_issue(issues, None, "audit_dir_invalid", f"audit path is not a plain directory: {layout.audit_dir}")
    if layout.work_dir.exists() and (
        layout.work_dir.is_symlink() or not layout.work_dir.is_dir()
    ):
        _add_issue(issues, None, "work_dir_invalid", f"scratch path is not a plain directory: {layout.work_dir}")

    plink2_version: str | None = None
    keep_lists: dict[str, KeepList | None] = {}

    if inspection_arms:
        if not layout.main_dir.is_dir():
            _add_issue(issues, None, "main_dir_missing", f"main_v1 directory missing: {layout.main_dir}")
        if not layout.popdep_dir.is_dir():
            _add_issue(issues, None, "popdep_dir_missing", f"keep80 directory missing: {layout.popdep_dir}")
        if not layout.samples_dir.is_dir():
            _add_issue(issues, None, "samples_dir_missing", f"core-list directory missing: {layout.samples_dir}")
        if not layout.plink2.is_file():
            _add_issue(issues, None, "plink2_missing", f"plink2 not found: {layout.plink2}")
        elif not os.access(layout.plink2, os.X_OK):
            _add_issue(issues, None, "plink2_not_executable", f"plink2 is not executable: {layout.plink2}")
        else:
            try:
                plink2_version = _plink2_version(layout.plink2)
            except (OSError, InputError) as exc:
                _add_issue(issues, None, "plink2_version_failed", str(exc))

    required_keep = _required_keep_sources(inspection_arms)
    for label in sorted(required_keep):
        path = layout.samples_dir / f"{label}.core.txt"
        if not path.is_file():
            _add_issue(
                issues,
                None,
                "core_file_missing",
                f"{label} core list missing: {path}",
            )
            keep_lists[label] = None
            continue
        try:
            ids = _read_keep_ids(path)
            keep_lists[label] = KeepList(label=label, path=path, ids=ids, sha256=_sha256_file(path))
        except (OSError, InputError) as exc:
            _add_issue(issues, None, "core_file_invalid", str(exc))
            keep_lists[label] = None

    if any(SUBGENOME_BY_ARM[_arm_number(arm)] == "Others" for arm in inspection_arms):
        a_keep = keep_lists.get("A")
        b_keep = keep_lists.get("B")
        if a_keep is not None and b_keep is not None and set(a_keep.ids) != set(b_keep.ids):
            _add_issue(
                issues,
                None,
                "ab_core_lists_differ",
                "A/B core lists differ; Others arms require the identical AB core list",
            )

    arm_rows: list[dict[str, Any]] = []
    for arm in target_arms:
        number = _arm_number(arm)
        subgenome = SUBGENOME_BY_ARM[number]
        row: dict[str, Any] = {
            "arm": arm,
            "sub_genome": subgenome,
            "keep_source": _keep_source_for_arm(number),
            "state": states[arm],
            "selected": arm in to_process,
            "source_files_ok": None,
            "pvar_ok": None,
            "bed_ok": None,
            "psam_ok": None,
            "keep_ids_ok": None,
            "bed_intervals": None,
            "skip_validation_ok": None,
        }
        arm_rows.append(row)
        if arm not in checked_arms:
            if arm in skipped_complete:
                keep_label = _keep_source_for_arm(number)
                keep = keep_lists.get("A" if keep_label == "AB" else keep_label)
                if keep is None:
                    row["skip_validation_ok"] = False
                    _add_issue(
                        issues,
                        arm,
                        "marker_validation_unavailable",
                        "cannot validate existing success without the current core list",
                    )
                else:
                    validation_issues = _validate_skipped_success(
                        layout,
                        arm,
                        keep,
                        script_sha=script_sha,
                        plink2_version=plink2_version,
                    )
                    for code, message in validation_issues:
                        _add_issue(issues, arm, code, message)
                    row["skip_validation_ok"] = not validation_issues
            continue

        source_prefix = _source_prefix(layout.main_dir, arm)
        source_files = _pfile_paths(source_prefix)
        missing_sources = [str(path) for path in source_files.values() if not path.is_file()]
        if missing_sources:
            _add_issue(
                issues,
                arm,
                "source_pfile_incomplete",
                "missing main_v1 files: " + ", ".join(missing_sources),
            )
            row["source_files_ok"] = False
        else:
            row["source_files_ok"] = True

        if source_files["pvar"].is_file():
            try:
                pvar_info = _inspect_source_pvar(source_files["pvar"], str(number))
                row["pvar_ok"] = True
                row["source_pvar"] = pvar_info
            except (OSError, InputError) as exc:
                row["pvar_ok"] = False
                _add_issue(issues, arm, "source_pvar_invalid", str(exc))
        else:
            row["pvar_ok"] = False

        bed = _bed_path(layout.popdep_dir, arm)
        if bed.is_file():
            try:
                row["bed_intervals"] = _inspect_bed(bed, str(number))
                row["bed_ok"] = True
            except (OSError, EOFError, InputError) as exc:
                row["bed_ok"] = False
                _add_issue(issues, arm, "bed_invalid", str(exc))
        else:
            row["bed_ok"] = False
            _add_issue(issues, arm, "bed_missing", f"PopDep keep80 BED missing: {bed}")

        psam_ids: set[str] | None = None
        if source_files["psam"].is_file():
            try:
                psam_ids = set(_read_psam_ids(source_files["psam"]))
                row["psam_ok"] = True
            except (OSError, InputError) as exc:
                row["psam_ok"] = False
                _add_issue(issues, arm, "source_psam_invalid", str(exc))
        else:
            row["psam_ok"] = False
            _add_issue(issues, arm, "source_psam_missing", f"source psam missing: {source_files['psam']}")

        keep_label = _keep_source_for_arm(number)
        keep = keep_lists.get("A" if keep_label == "AB" else keep_label)
        if psam_ids is not None and keep is not None:
            absent = [sample for sample in keep.ids if sample not in psam_ids]
            if absent:
                row["keep_ids_ok"] = False
                _add_issue(
                    issues,
                    arm,
                    "keep_ids_missing_in_source",
                    f"{len(absent)} {keep.label} core IDs absent from source psam; "
                    f"first={absent[:5]}",
                )
            else:
                row["keep_ids_ok"] = True

    report: dict[str, Any] = {
        "schema": PREFLIGHT_SCHEMA,
        "mode": "preflight",
        "status": "blocked" if issues else "ok",
        "run_dir": str(layout.run_dir),
        "out_dir": str(layout.out_dir),
        "target_arms": target_arms,
        "arms_to_process": to_process,
        "skipped_complete_arms": skipped_complete,
        "others_skipped_no_keep80": skipped_others,
        "plink2": {"path": str(layout.plink2), "version": plink2_version},
        "settings": {
            "jobs": settings.jobs,
            "threads": settings.threads,
            "nice": settings.nice,
            "memory_mb": settings.memory_mb,
            "only_incomplete": settings.only_incomplete,
        },
        "params": _rule_params(),
        "skip_validation": {
            "enabled": settings.only_incomplete,
            "validated_complete_arms": skipped_complete,
            "sha256_checked": [
                "source psam",
                "keep80 bed.gz",
                "core keep list",
                "counts TSV",
                "script",
            ],
            "metadata_checked": [
                "source pgen",
                "source pvar",
                "source psam",
                "keep80 bed.gz",
                "final pgen",
                "final pvar",
                "final psam",
                "counts TSV",
            ],
            "large_input_hash_policy": INPUT_VALIDATION_POLICY,
            "plink2_version_checked": bool(skipped_complete),
        },
        "keep_lists": {
            label: {
                "path": str(keep.path),
                "n": len(keep.ids),
                "sha256": keep.sha256,
            }
            for label, keep in sorted(keep_lists.items())
            if keep is not None
        },
        "arms": arm_rows,
        "issues": issues,
        "script": {"path": str(Path(__file__).resolve()), "sha256": script_sha},
    }
    return report


def _parse_final_variant_count(log_text: str) -> int:
    matches = _FINAL_VARIANT_COUNT_RE.findall(log_text)
    if len(matches) != 1:
        raise FilterError(
            "could not find exactly one PLINK2 'variant(s) remaining after main filters' "
            f"line in the final log; matches={matches!r}",
            stage="verify-final-count",
        )
    return int(matches[0])


def _run_plink2(
    command: list[str],
    *,
    stage: str,
    log_path: Path,
) -> str:
    with log_path.open("w", encoding="utf-8") as log_handle:
        completed = subprocess.run(
            command,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if completed.returncode != 0:
        tail = ""
        try:
            tail = log_path.read_text(encoding="utf-8", errors="replace")[-6000:]
        except OSError:
            pass
        raise FilterError(
            f"plink2 {stage} exited {completed.returncode}",
            stage=stage,
            exit_code=completed.returncode,
            command=command,
            log_tail=tail,
        )
    try:
        return log_path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise FilterError(
            f"cannot read plink2 {stage} log: {exc}",
            stage=stage,
            command=command,
        ) from exc


def _plink_command(
    layout: Layout,
    settings: Settings,
    source_prefix: Path,
    keep_path: Path,
    stage: str,
    out_prefix: Path,
    pass_ids: Path | None = None,
) -> list[str]:
    command = [
        str(layout.plink2),
        "--pfile",
        str(source_prefix),
        "--keep",
        str(keep_path),
        "--allow-extra-chr",
    ]
    if stage == "geno-counts":
        command.extend(
            [
                "--snps-only",
                "just-acgt",
                "--geno-counts",
                "cols=chrom,pos,homref,refalt,altxy",
            ]
        )
    elif stage == "final-pfile":
        if pass_ids is None:
            raise ValueError("final-pfile needs a pass ID file")
        command.extend(
            [
                "--extract",
                str(pass_ids),
                "--snps-only",
                "just-acgt",
                "--make-pgen",
                "pvar-cols=xheader",
            ]
        )
    else:
        raise ValueError(f"unknown PLINK2 stage {stage}")
    command.extend(
        [
            "--threads",
            str(settings.threads),
            "--memory",
            str(settings.memory_mb),
            "--out",
            str(out_prefix),
        ]
    )
    return command


def _verify_final_pvar(path: Path) -> None:
    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("##INFO="):
                raise FilterError(
                    f"final pvar unexpectedly contains INFO definitions: {path}",
                    stage="verify-final-pvar",
                )
            if line.startswith("#CHROM"):
                header = line.split("\t")
                if tuple(header[:5]) != _PLINK2_PFILE_PVAR_COLUMNS or len(header) != 5:
                    raise FilterError(
                        f"final pvar header is not xheader-only: {header!r}",
                        stage="verify-final-pvar",
                    )
                return
    raise FilterError(
        f"final pvar has no #CHROM header: {path}",
        stage="verify-final-pvar",
    )


def _commit_outputs_exclusive(
    sources: list[tuple[Path, Path]],
) -> None:
    """Hard-link finished scratch files to new names; never replace a target."""

    for source, target in sources:
        if target.exists() or target.is_symlink():
            raise FilterError(
                f"refusing to overwrite existing path: {target}",
                stage="commit-output",
            )
    for source, target in sources:
        target.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.link(source, target)
        except FileExistsError as exc:
            raise FilterError(
                f"refusing to overwrite concurrently created path: {target}",
                stage="commit-output",
            ) from exc


def _counts_labels(arm: str, keep: KeepList) -> dict[str, Any]:
    number = _arm_number(arm)
    return {
        "arm": arm,
        "chrom": str(number),
        "sub_genome": SUBGENOME_BY_ARM[number],
        "source": "main_v1",
        "keep_source": keep.label,
        "keep_n": str(len(keep.ids)),
        "popdep": "keep80",
        "snps_only": "just-acgt",
        "old_info_used": "false",
        "pvar_zst": "false",
        "multiallelic_policy": "reject",
        "site_rule_version": SITE_RULE_VERSION,
        "het_keep_rule": HET_KEEP_RULE,
        "het_alpha_requested": repr(HET_ALPHA),
        "het_alpha_requested_hex": HET_ALPHA.hex(),
        "het_helper_alpha": repr(HET_HELPER_ALPHA),
        "het_helper_alpha_hex": HET_HELPER_ALPHA.hex(),
        "het_helper_keep_condition": HET_HELPER_CONDITION,
        "pvar_extract_guard": "plink2_final_variant_count_equals_n_pass",
    }


def _augment_counts_tsv(path: Path, extras: dict[str, Any]) -> None:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    if not fieldnames or len(rows) != 1:
        raise FilterError(
            f"expected one filter counts row in {path}; got {len(rows)}",
            stage="augment-counts",
        )
    row = rows[0]
    for key, value in extras.items():
        if key not in fieldnames:
            fieldnames.append(key)
        row[key] = value
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow(row)


def _filter_one_arm(
    layout: Layout,
    settings: Settings,
    arm: str,
    keep: KeepList,
    attempt: str,
    script_sha: str,
    commands: list[dict[str, Any]],
) -> dict[str, Any]:
    started = time.monotonic()
    number = _arm_number(arm)
    keep_for_arm = keep
    source_prefix = _source_prefix(layout.main_dir, arm)
    source_files = _pfile_paths(source_prefix)
    if not all(path.is_file() for path in source_files.values()):
        raise FilterError(
            f"main_v1 source files missing for {arm}", stage="source-check"
        )
    target_prefix = _output_prefix(layout, arm)
    target_outputs = _pfile_paths(target_prefix)
    target_counts = _audit_counts_path(layout, arm)
    target_success = _audit_success_path(layout, arm)
    target_pvar_zst = Path(f"{target_prefix}.pvar.zst")
    for path in [*target_outputs.values(), target_counts, target_success, target_pvar_zst]:
        if path.exists() or path.is_symlink():
            raise FilterError(
                f"refusing to overwrite existing output path: {path}",
                stage="pre-run-output-check",
            )
    try:
        inputs = _input_fingerprint(layout, arm, keep_for_arm)
        plink2_version = _plink2_version(layout.plink2)
    except (OSError, InputError) as exc:
        raise FilterError(
            f"could not fingerprint inputs or PLINK2 version: {exc}",
            stage="input-fingerprint",
        ) from exc

    with tempfile.TemporaryDirectory(
        prefix=f"{arm}.{attempt}.", dir=str(layout.work_dir)
    ) as scratch_text:
        scratch = Path(scratch_text)
        final_dir = scratch / "final"
        final_dir.mkdir()
        gcount_prefix = scratch / f"{arm}.core.gcount"
        pass_ids = scratch / "pass.ids"
        counts_scratch = scratch / f"{arm}.filter.tsv"
        final_prefix = final_dir / f"{arm}.plink2"

        gcount_command = _plink_command(
            layout,
            settings,
            source_prefix,
            keep_for_arm.path,
            "geno-counts",
            gcount_prefix,
        )
        commands.append({"stage": "geno-counts", "args": gcount_command})
        _run_plink2(
            gcount_command,
            stage="geno-counts",
            log_path=scratch / "geno-counts.log",
        )
        commands[-1]["exit_code"] = 0

        filter_output = io.StringIO()
        try:
            with contextlib.redirect_stdout(filter_output):
                stats = filter_gcount_panel(
                    str(gcount_prefix) + ".gcount",
                    str(_bed_path(layout.popdep_dir, arm)),
                    f_panel=F_PANEL,
                    output_ids=str(pass_ids),
                    output_counts=str(counts_scratch),
                    min_mac=MIN_MAC,
                    alpha=HET_HELPER_ALPHA,
                    labels=_counts_labels(arm, keep_for_arm),
                )
        except Exception as exc:  # explicit failure, including scalar multi-allelic counts
            raise FilterError(
                "gcount MAC/PopDep/F-P filtering failed; main_v1 must contain "
                "biallelic sites (multi-allelic count columns are rejected, not "
                f"silently collapsed): {type(exc).__name__}: {exc}",
                stage="site-filter",
            ) from exc
        if (
            float(stats.get("alpha", math.nan)) != HET_HELPER_ALPHA
            or stats.get("het_filter") is not True
            or int(stats.get("min_mac", -1)) != MIN_MAC
            or float(stats.get("f_panel", math.nan)) != F_PANEL
        ):
            raise FilterError(
                "site-filter audit does not match the fixed helper cutoff: "
                f"alpha={stats.get('alpha')!r}, het_filter={stats.get('het_filter')!r}, "
                f"min_mac={stats.get('min_mac')!r}, f_panel={stats.get('f_panel')!r}",
                stage="site-filter-audit",
            )

        # This is scratch created by the attempt, not a caller-owned file.
        gcount_file = Path(str(gcount_prefix) + ".gcount")
        if gcount_file.exists():
            gcount_file.unlink()

        n_pass = int(stats.get("n_pass", -1))
        if n_pass < 0:
            raise FilterError("panel filter did not return n_pass", stage="site-filter")
        empty = n_pass == 0
        final_paths = _pfile_paths(final_prefix)
        n_final = 0
        if not empty:
            final_command = _plink_command(
                layout,
                settings,
                source_prefix,
                keep_for_arm.path,
                "final-pfile",
                final_prefix,
                pass_ids,
            )
            commands.append({"stage": "final-pfile", "args": final_command})
            final_log_text = _run_plink2(
                final_command,
                stage="final-pfile",
                log_path=scratch / "final-pfile.log",
            )
            commands[-1]["exit_code"] = 0
            n_final = _parse_final_variant_count(final_log_text)
            if n_final != n_pass:
                raise FilterError(
                    f"final PLINK2 extraction produced {n_final} records but the site "
                    f"filter passed {n_pass}; this can happen when duplicate pvar IDs "
                    "broaden --extract to non-passing sites, or when source/filter "
                    "counts disagree; refusing to commit outputs",
                    stage="verify-final-count",
                )
            missing_final = [path for path in final_paths.values() if not path.is_file()]
            if missing_final:
                raise FilterError(
                    "plink2 final-pfile did not write all outputs: "
                    + ", ".join(str(path) for path in missing_final),
                    stage="verify-final-pfile",
                )
            if Path(f"{final_prefix}.pvar.zst").exists():
                raise FilterError("final pvar is zst; plain .pvar required", stage="verify-final-pfile")
            _verify_final_pvar(final_paths["pvar"])
            if not final_paths["pgen"].stat().st_size or not final_paths["psam"].stat().st_size:
                raise FilterError("final pgen/psam is empty", stage="verify-final-pfile")
            observations = sorted(set(_read_psam_ids(final_paths["psam"])))
            if observations != sorted(keep_for_arm.ids):
                raise FilterError(
                    "final psam sample set differs from the core keep file",
                    stage="verify-final-pfile",
                )

        extras = {
            "n_final_variants": n_final,
            "empty": "true" if empty else "false",
            "pvar_extract_guard_ok": "not_applicable_empty" if empty else "true",
        }
        try:
            inputs_after = _input_fingerprint(layout, arm, keep_for_arm)
        except (OSError, InputError) as exc:
            raise FilterError(
                f"could not re-check inputs before commit: {exc}",
                stage="verify-input-stability",
            ) from exc
        if inputs_after != inputs:
            raise FilterError(
                "source pfile, keep80 BED, or core keep file changed while the arm was running",
                stage="verify-input-stability",
            )
        stats.update(extras)
        _augment_counts_tsv(counts_scratch, extras)

        sources: list[tuple[Path, Path]] = []
        if not empty:
            sources.extend(
                (final_paths[extension], target_outputs[extension])
                for extension in ("pgen", "pvar", "psam")
            )
        sources.append((counts_scratch, target_counts))
        _commit_outputs_exclusive(sources)

        elapsed = round(time.monotonic() - started, 3)
        payload: dict[str, Any] = {
            "schema": SUCCESS_SCHEMA,
            "status": "success",
            "arm": arm,
            "sub_genome": SUBGENOME_BY_ARM[number],
            "empty": empty,
            "attempt": attempt,
            "worker_pid": os.getpid(),
            "timestamp_utc": _utc_now(),
            "elapsed_s": elapsed,
            "run_dir": str(layout.run_dir),
            "main_dir": str(layout.main_dir),
            "popdep_dir": str(layout.popdep_dir),
            "source_prefix": str(source_prefix),
            "keep": {
                "label": keep_for_arm.label,
                "path": str(keep_for_arm.path),
                "n": len(keep_for_arm.ids),
                "sha256": keep_for_arm.sha256,
            },
            "inputs": inputs,
            "input_validation_policy": INPUT_VALIDATION_POLICY,
            "counts": stats,
            "filter_log": filter_output.getvalue().strip(),
            "counts_path": str(target_counts),
            "counts_sha256": _sha256_file(target_counts),
            "counts_file": _stat_fingerprint(target_counts),
            "outputs": {},
            "pvar_zst": False,
            "params": _rule_params(),
            "commands": commands,
            "plink2": str(layout.plink2),
            "plink2_version": plink2_version,
            "settings": {
                "threads": settings.threads,
                "nice": settings.nice,
                "memory_mb": settings.memory_mb,
            },
            "script": {"path": str(Path(__file__).resolve()), "sha256": script_sha},
        }
        if not empty:
            payload["outputs"] = {
                name: _stat_fingerprint(path)
                for name, path in target_outputs.items()
            }
        _write_json_exclusive(target_success, payload)
        return {
            "arm": arm,
            "status": "empty" if empty else "succeeded",
            "empty": empty,
            "n_pass": n_pass,
            "n_final_variants": n_final,
            "elapsed_s": elapsed,
        }


def _write_failure(
    layout: Layout,
    arm: str,
    attempt: str,
    settings: Settings,
    script_sha: str,
    error: BaseException,
    commands: list[dict[str, Any]],
    started: float,
) -> Path:
    stage = getattr(error, "stage", "unhandled")
    payload: dict[str, Any] = {
        "schema": FAILURE_SCHEMA,
        "status": "failed",
        "arm": arm,
        "attempt": attempt,
        "stage": stage,
        "error_type": type(error).__name__,
        "error": str(error),
        "traceback": traceback.format_exc(limit=8),
        "exit_code": getattr(error, "exit_code", None),
        "commands": commands,
        "log_tail": getattr(error, "log_tail", ""),
        "timestamp_utc": _utc_now(),
        "elapsed_s": round(time.monotonic() - started, 3),
        "run_dir": str(layout.run_dir),
        "params": _rule_params(),
        "settings": {
            "threads": settings.threads,
            "nice": settings.nice,
            "memory_mb": settings.memory_mb,
        },
        "script": {"path": str(Path(__file__).resolve()), "sha256": script_sha},
    }
    path = _audit_failure_path(layout, arm, attempt)
    _write_json_exclusive(path, payload)
    return path


def _execute_arm(
    layout: Layout,
    settings: Settings,
    arm: str,
    keep: KeepList,
    script_sha: str,
) -> dict[str, Any]:
    attempt = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ") + "-" + uuid.uuid4().hex[:8]
    started = time.monotonic()
    commands: list[dict[str, Any]] = []
    try:
        return _filter_one_arm(
            layout,
            settings,
            arm,
            keep,
            attempt,
            script_sha,
            commands,
        )
    except Exception as exc:
        failure_path = _write_failure(
            layout, arm, attempt, settings, script_sha, exc, commands, started
        )
        return {
            "arm": arm,
            "status": "failed",
            "stage": getattr(exc, "stage", "unhandled"),
            "error": str(exc),
            "failure_marker": str(failure_path),
        }


def _worker_payload(
    layout: Layout,
    settings: Settings,
    arm: str,
    keep: KeepList,
    script_sha: str,
) -> dict[str, Any]:
    return {
        "arm": arm,
        "script_sha": script_sha,
        "layout": {
            "run_dir": str(layout.run_dir),
            "main_dir": str(layout.main_dir),
            "popdep_dir": str(layout.popdep_dir),
            "plink2": str(layout.plink2),
            "samples_dir": str(layout.samples_dir),
            "out_dir": str(layout.out_dir),
            "audit_dir": str(layout.audit_dir),
            "work_dir": str(layout.work_dir),
        },
        "settings": {
            "jobs": settings.jobs,
            "threads": settings.threads,
            "nice": settings.nice,
            "memory_mb": settings.memory_mb,
            "only_incomplete": settings.only_incomplete,
        },
        "keep": {
            "label": keep.label,
            "path": str(keep.path),
            "ids": list(keep.ids),
            "sha256": keep.sha256,
        },
    }


def _worker_entry(payload_path: str, result_path: str) -> None:
    # The parent owns the final JSON report on stdout.  Any stray child output
    # belongs on stderr; the helper's per-arm capture stays process-local.
    sys.stdout = sys.stderr
    payload = json.loads(Path(payload_path).read_text(encoding="utf-8"))
    layout_data = payload["layout"]
    layout = Layout(
        run_dir=Path(layout_data["run_dir"]),
        main_dir=Path(layout_data["main_dir"]),
        popdep_dir=Path(layout_data["popdep_dir"]),
        plink2=Path(layout_data["plink2"]),
        samples_dir=Path(layout_data["samples_dir"]),
        out_dir=Path(layout_data["out_dir"]),
        audit_dir=Path(layout_data["audit_dir"]),
        work_dir=Path(layout_data["work_dir"]),
    )
    settings_data = payload["settings"]
    settings = Settings(
        jobs=int(settings_data["jobs"]),
        threads=int(settings_data["threads"]),
        nice=int(settings_data["nice"]),
        memory_mb=int(settings_data["memory_mb"]),
        only_incomplete=bool(settings_data["only_incomplete"]),
    )
    _run_limits(
        settings.jobs,
        settings.threads,
        settings.nice,
        settings.memory_mb,
    )
    keep_data = payload["keep"]
    keep = KeepList(
        label=str(keep_data["label"]),
        path=Path(keep_data["path"]),
        ids=tuple(keep_data["ids"]),
        sha256=str(keep_data["sha256"]),
    )
    result = _execute_arm(
        layout,
        settings,
        str(payload["arm"]),
        keep,
        str(payload["script_sha"]),
    )
    _write_json_exclusive(Path(result_path), result)


def _execute_arms_in_processes(
    layout: Layout,
    settings: Settings,
    arms: list[str],
    keep_by_label: dict[str, KeepList | None],
    script_sha: str,
) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    max_workers = min(settings.jobs, len(arms), MAX_JOBS)
    pending = list(arms)
    active: dict[str, tuple[multiprocessing.Process, Path]] = {}
    context = multiprocessing.get_context("spawn")
    with tempfile.TemporaryDirectory(
        prefix="v1_phylo_worker.",
        dir=str(layout.work_dir),
    ) as worker_root_text:
        worker_root = Path(worker_root_text)
        try:
            while pending or active:
                while pending and len(active) < max_workers:
                    arm = pending.pop(0)
                    label = _keep_source_for_arm(_arm_number(arm))
                    keep = (
                        keep_by_label["A"]
                        if label == "AB"
                        else keep_by_label.get(label)
                    )
                    if keep is None:
                        raise InputError(f"core list unavailable for {arm}")
                    payload_path = worker_root / f"{arm}.payload.json"
                    result_path = worker_root / f"{arm}.result.json"
                    _write_json_exclusive(
                        payload_path,
                        _worker_payload(layout, settings, arm, keep, script_sha),
                    )
                    print(
                        f"[v1_phylo_filter] start {arm}",
                        file=sys.stderr,
                        flush=True,
                    )
                    process = context.Process(
                        target=_worker_entry,
                        args=(str(payload_path), str(result_path)),
                        name=f"v1_phylo_{arm}",
                    )
                    process.start()
                    active[arm] = (process, result_path)
                if not active:
                    break
                ready = wait(
                    [process.sentinel for process, _ in active.values()]
                )
                for arm, (process, result_path) in list(active.items()):
                    if process.sentinel not in ready:
                        continue
                    process.join()
                    if process.exitcode == 0 and result_path.is_file():
                        result = json.loads(result_path.read_text(encoding="utf-8"))
                        if not isinstance(result, dict) or result.get("arm") != arm:
                            result = {
                                "arm": arm,
                                "status": "failed",
                                "stage": "unhandled",
                                "error": "worker result is invalid or for another arm",
                            }
                    else:
                        result = {
                            "arm": arm,
                            "status": "failed",
                            "stage": "unhandled",
                            "error": (
                                "worker process exited with code "
                                f"{process.exitcode} without a valid result"
                            ),
                        }
                    results.append(result)
                    print(
                        f"[v1_phylo_filter] done {arm}: {result['status']}",
                        file=sys.stderr,
                        flush=True,
                    )
                    del active[arm]
        finally:
            for process, _ in active.values():
                if process.is_alive():
                    process.terminate()
            for process, _ in active.values():
                process.join()
    return results


def execute(
    layout: Layout,
    settings: Settings,
    preflight_report: dict[str, Any],
    *,
    script_sha: str,
) -> dict[str, Any]:
    arms = preflight_report["arms_to_process"]
    target_arms = preflight_report["target_arms"]
    skipped_complete = preflight_report["skipped_complete_arms"]
    results: list[dict[str, Any]] = []

    if not arms:
        return {
            "schema": RUN_SCHEMA,
            "status": "ok",
            "mode": "execute",
            "run_dir": str(layout.run_dir),
            "out_dir": str(layout.out_dir),
            "target_arms": target_arms,
            "processed": [],
            "skipped_complete_arms": skipped_complete,
            "results": results,
            "script": {"path": str(Path(__file__).resolve()), "sha256": script_sha},
        }

    layout.out_dir.mkdir(parents=True, exist_ok=True)
    layout.audit_dir.mkdir(parents=True, exist_ok=True)
    layout.work_dir.mkdir(parents=True, exist_ok=True)
    if settings.nice:
        os.nice(settings.nice)

    keep_lists: dict[str, KeepList] = {}
    required_keep = _required_keep_sources(arms)
    for label in sorted(required_keep):
        path = layout.samples_dir / f"{label}.core.txt"
        keep_lists[label] = KeepList(
            label=label,
            path=path,
            ids=_read_keep_ids(path),
            sha256=_sha256_file(path),
        )
    if any(SUBGENOME_BY_ARM[_arm_number(arm)] == "Others" for arm in arms):
        if set(keep_lists["A"].ids) != set(keep_lists["B"].ids):
            raise InputError("A/B core lists differ; refusing Others arms")
    keep_by_label = {"A": keep_lists.get("A"), "B": keep_lists.get("B"), "D": keep_lists.get("D")}

    print(
        f"[v1_phylo_filter] executing {len(arms)} arm(s), jobs={settings.jobs}, "
        f"threads={settings.threads}, nice={settings.nice}",
        file=sys.stderr,
        flush=True,
    )
    # Spawned processes give every arm its own sys.stdout object, so the
    # helper's stdout redirection cannot race between concurrent arms.
    results.extend(
        _execute_arms_in_processes(layout, settings, arms, keep_by_label, script_sha)
    )

    results.sort(key=lambda item: item["arm"])
    failed = [item for item in results if item["status"] == "failed"]
    return {
        "schema": RUN_SCHEMA,
        "status": "failed" if failed else "ok",
        "mode": "execute",
        "run_dir": str(layout.run_dir),
        "out_dir": str(layout.out_dir),
        "target_arms": target_arms,
        "processed": arms,
        "skipped_complete_arms": skipped_complete,
        "results": results,
        "counts": {
            "succeeded": sum(item["status"] == "succeeded" for item in results),
            "empty": sum(item["status"] == "empty" for item in results),
            "failed": len(failed),
        },
        "script": {"path": str(Path(__file__).resolve()), "sha256": script_sha},
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run-local V1_phylo filter driver. Default is read-only preflight; "
            "pass --execute only after review."
        )
    )
    parser.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    parser.add_argument("--main-dir", type=Path, default=DEFAULT_MAIN_DIR)
    parser.add_argument("--popdep-dir", type=Path, default=DEFAULT_POPDEP_DIR)
    parser.add_argument("--plink2", type=Path, default=DEFAULT_PLINK2)
    parser.add_argument(
        "--arms",
        default="all",
        help="'all' (42 A/B/D arms plus others with a keep80 BED) or chrNNN[,chrNNN...]",
    )
    parser.add_argument(
        "--only-incomplete",
        action="store_true",
        help="skip complete arms instead of refusing to overwrite them",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--execute", action="store_true", help="write outputs (otherwise preflight only)")
    mode.add_argument("--preflight-only", action="store_true", help="explicit read-only preflight")
    parser.add_argument("--jobs", type=int, default=1, help=f"1..{MAX_JOBS}; default is conservative")
    parser.add_argument("--threads", type=int, default=DEFAULT_THREADS, help=f"1..{MAX_THREADS}")
    parser.add_argument("--nice", type=int, default=DEFAULT_NICE)
    parser.add_argument("--memory-mb", type=int, default=DEFAULT_MEMORY_MB)
    return parser


def _print_pretty(payload: dict[str, Any]) -> None:
    json.dump(payload, sys.stdout, indent=2, sort_keys=True, ensure_ascii=False)
    sys.stdout.write("\n")


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        _run_limits(args.jobs, args.threads, args.nice, args.memory_mb)
        layout = _make_layout(args)
        script_sha = _script_sha256()
        settings = Settings(
            jobs=args.jobs,
            threads=args.threads,
            nice=args.nice,
            memory_mb=args.memory_mb,
            only_incomplete=args.only_incomplete,
        )
        report = preflight(layout, settings, args.arms, script_sha=script_sha)
    except (OSError, ValueError, InputError) as exc:
        print(f"v1_phylo_filter: {exc}", file=sys.stderr)
        return 2

    if not args.execute or report["status"] != "ok":
        _print_pretty(report)
        return 0 if report["status"] == "ok" else 2

    try:
        run_report = execute(layout, settings, report, script_sha=script_sha)
    except (OSError, ValueError, InputError) as exc:
        print(f"v1_phylo_filter: execution setup failed: {exc}", file=sys.stderr)
        return 2
    _print_pretty(run_report)
    return 0 if run_report["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
