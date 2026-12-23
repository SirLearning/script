#!/usr/bin/env python3
"""R101 LR24 fineSTRUCTURE feasibility harness.

This module prepares, validates, executes, and summarizes a deliberately small
fineSTRUCTURE experiment over the frozen 24 R92 LR donors.  It never runs
ChromoPainter.  It uses the nine fixed R100 ChromoCombine matrices
(three subgenomes x k=5/10/20), validates each against its R100 combine
status, the pinned R100 source script, and the pinned final R100 summary, and
reuses the already installed official fineSTRUCTURE binary in ``finestructure`` mode.
Fine-grid thresholds did not pass (old_gate_pass=false); this is conditional
exploratory work with matrix k=5 primary and k=10/20 sensitivity only.  The
actual R100 recipient x k shortfall counts are carried into check, manifest,
and summary diagnostics.  Every fs invocation is bracketed by revalidation of
the binary, R92 IDs, all matrices/statuses, and the R100 summary, followed by
a final run-level revalidation.

The ``check`` action is read-only.  Real fineSTRUCTURE calls require
``run --execute`` and always target the fresh, exclusive output root
``56run_wheat_cp_stability/lr24_fs_v1``.  The verified real interface is
``finestructure -s SEED -I n -x B -y S -z T MATRIX MCMC.xml`` followed by the
two official extraction modes, with no explicit population start file and no
``-I 1``.  Every matrix Cfactor is read from the input header, checked to be
finite and positive, and left unchanged; no ``-c`` override is passed to
fineSTRUCTURE.  All three steps must exit zero without error and produce a
readable official output before the next step may start.

All inputs are the frozen R92 chr1-5 LR24 matrices.  This module never reads
genotypes, chr6, chr7, protected samples, or any 51run/44run source files.  It
does not delete, move, commit, or create links.  Short chains are engineering
diagnostics only; passing the declared short-chain gates does not establish
convergence or a biological clustering claim.  Each matrix has four chains
from four distinct seeds at one ``-I n`` start type; there is no
cross-initialization comparison.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import resource
import signal
import stat
import subprocess
import sys
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

import numpy as np

Refusal = ValueError

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
RUN_DIR = ROOT / "56run_wheat_cp_stability"
SOURCE_ROOT = RUN_DIR / "lr24_c_v1"
OUT_ROOT = RUN_DIR / "lr24_fs_v1"
R92_IDS = RUN_DIR / "oob_inputs_v1" / "chr1A" / "donors.ids"
FS_BIN = (
    ROOT
    / "44run_finescale_ibd_pilot"
    / "finestructure_official_8b30759"
    / "build"
    / "fs"
)
RUNNER_DIR = Path(__file__).resolve().parent
R100_SCRIPT = RUNNER_DIR / "lr24_c.py"
R100_SUMMARY = SOURCE_ROOT / "summary.json"

R92_IDS_SHA256 = "bcb2498a1daf759063ba2844658f7527889cf0548f2e856e00b271c14bea08e7"
FS_SHA256 = "91bc60c09eb0f02cd9625b2d342c93f4f7258a61e490ffc0986ed51a2e5c6b80"
R100_SCRIPT_SHA256 = "3f9ca485b766b5497a22a80372eb50c3cd9b8c9991cc7cdf825f81f22ac29f0f"
R100_SUMMARY_SHA256 = "ac26e1ecf1b41705f99a7299e84e00d144eaa2306c8ca4fcbf81497e9a285358"

EXPECTED_DONORS = (
    "ABD_0339",
    "ABD_0058",
    "ABD_0085_0219_P1845A",
    "JZ145",
    "ABD_1115",
    "JZ101",
    "ABD_0162",
    "ABD_0194",
    "ABD_0878",
    "SAMEA10943998",
    "SAMEA10944077",
    "JZ130",
    "SAMEA10944093",
    "ABD_0875",
    "SAMEA10944390",
    "ABD_0636_P1362A",
    "SAMEA10944075",
    "ABD_0241",
    "ABD_0624_P1507A",
    "ABD_0881",
    "SAMEA10943955",
    "ABD_0103_P1784A",
    "ABD_0110_P1833A",
    "ABD_0778",
)
N_DONORS = len(EXPECTED_DONORS)
SG_ORDER = ("A", "B", "D")
K_VALUES = (5, 10, 20)
PRIMARY_MATRIX_K = 5
SENSITIVITY_MATRIX_KS = (10, 20)
UPSTREAM_FINE_GRID_THRESHOLD_PASSED = False
UPSTREAM_MODE = "conditional_exploratory"
MATRIX_COMBINE_ROOT = SOURCE_ROOT / "combine"
MATRIX_PATHS = {
    (sg, k): MATRIX_COMBINE_ROOT / f"sg{sg}_k{k}" / "combine.chunkcounts.out"
    for sg in SG_ORDER
    for k in K_VALUES
}
MATRIX_STATUS_PATHS = {
    (sg, k): MATRIX_COMBINE_ROOT / f"sg{sg}_k{k}" / "status.json"
    for sg in SG_ORDER
    for k in K_VALUES
}
DEFAULT_SEEDS = (4101, 4102, 4103, 4104)
START_MODES = ("kn",)
START_TYPE = "kn"
START_FLAG = "-I"
START_FLAG_VALUE = "n"
CROSS_INITIALIZATION_TEST = False
DEFAULT_BURNIN = 5000
DEFAULT_SAMPLES = 5000
DEFAULT_THIN = 100
DEFAULT_TIMEOUT_SECONDS = 1800.0
MATRIX_SET_SCHEMA = "wheat_lr24_fs_fixed_matrix_set_v1"
CHAIN_DESIGN = "four_independent_seeds_single_kn_start"
INDEPENDENT_SEEDS_CLAIM = True
INDEPENDENT_RANDOM_STREAMS_CLAIM = True
MANIFEST_SCHEMA = "wheat_lr24_fs_run_manifest_v1"
CHAIN_STATUS_SCHEMA = "wheat_lr24_fs_chain_status_v1"
SUMMARY_SCHEMA = "wheat_lr24_fs_summary_v1"

MAX_ADDRESS_SPACE_BYTES = 4 * 1024**3
THREAD_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "NUMBA_NUM_THREADS": "1",
}

# Predeclared descriptive short-chain support gates.  They are not a formal
# convergence test and are not calibrated biological thresholds.
MODE_FRACTION_MIN = 0.80
MIN_INTERCHAIN_ARI = 0.80
MAX_COASSIGN_MEAN_ABS_DIFF = 0.10
MIN_EXTRACTED_ITERATIONS = 20
DEGENERATE_K_VALUES = {1, N_DONORS}

FS_SUCCESS_MARKER = "FineStructure completed successfully."
INTERFACE_TEXT = (
    "Official fs only: 'fs finestructure -s SEED -I n -x B -y S -z T "
    "MATRIX MCMC_XML' then 'fs finestructure -e meancoincidence MATRIX "
    "MCMC_XML OUT' and 'fs finestructure -e maxstate MATRIX MCMC_XML OUT'.  "
    "No -c override, no explicit population start file, and no cp/combine.  "
    "Per matrix, four distinct seeds use one -I n start type; there is no "
    "cross-initialization comparison."
)


# ---------------------------------------------------------------------------
# Generic filesystem and hashing helpers


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _json_text(obj: Mapping[str, Any]) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _real_path(path: Path, label: str) -> Path:
    candidate = Path(path)
    if not candidate.is_absolute():
        raise Refusal(f"{label} must be an absolute path: {candidate}")
    try:
        real = Path(os.path.realpath(str(candidate)))
        info = candidate.lstat()
    except FileNotFoundError as exc:
        raise Refusal(f"{label} does not exist: {candidate}") from exc
    if real != candidate:
        raise Refusal(f"{label} contains a symlink or non-canonical component: {candidate}")
    if stat.S_ISLNK(info.st_mode):
        raise Refusal(f"{label} is a symlink: {candidate}")
    return candidate


def _assert_real_file(path: Path, label: str) -> Path:
    candidate = _real_path(path, label)
    if not stat.S_ISREG(candidate.lstat().st_mode):
        raise Refusal(f"{label} is not a regular file: {candidate}")
    return candidate


def _assert_real_dir(path: Path, label: str) -> Path:
    candidate = _real_path(path, label)
    if not stat.S_ISDIR(candidate.lstat().st_mode):
        raise Refusal(f"{label} is not a directory: {candidate}")
    return candidate


def _write_exclusive(path: Path, text: str) -> None:
    path = Path(path)
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"Refusing to overwrite existing path: {path}")
    fd = os.open(
        path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
    )
    try:
        os.fchmod(fd, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
    except BaseException:
        # The zero-length or partial file is retained as raw state.
        raise


def _mkdir_exclusive(path: Path) -> None:
    path = Path(path)
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"Refusing to reuse existing directory: {path}")
    os.mkdir(path, 0o700)


def _tsv_text(columns: Sequence[str], rows: Iterable[Sequence[Any]]) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(list(columns))
    for row in rows:
        writer.writerow(list(row))
    return buffer.getvalue()


def _csv_matrix_text(names: Sequence[str], matrix: np.ndarray) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter=",", lineterminator="\n")
    writer.writerow(["coincidence", *names])
    for index, name in enumerate(names):
        writer.writerow([name, *[f"{matrix[index, j]:.12g}" for j in range(len(names))]])
    return buffer.getvalue()


# ---------------------------------------------------------------------------
# Frozen R92 identity and installed fs


def _parse_r92_ids_text(text: str) -> list[str]:
    lines = text.splitlines()
    if len(lines) != N_DONORS:
        raise Refusal("R92 donors.ids must contain exactly 24 rows")
    ids: list[str] = []
    for line in lines:
        parts = line.split("\t")
        if len(parts) != 3 or parts[0] != parts[1] or parts[2] != "1":
            raise Refusal("Malformed R92 donors.ids row")
        ids.append(parts[0])
    if tuple(ids) != EXPECTED_DONORS:
        raise Refusal("R92 donors.ids order differs from the frozen LR24 order")
    return ids


def verify_r92_identity(path: Path = R92_IDS) -> dict[str, Any]:
    path = _assert_real_file(path, "R92 donors.ids")
    digest = sha256_file(path)
    if digest != R92_IDS_SHA256:
        raise Refusal("R92 donors.ids SHA-256 differs from the frozen identity")
    ids = _parse_r92_ids_text(path.read_text())
    return {"path": str(path), "sha256": digest, "ids": ids}


def verify_installed_fs(path: Path = FS_BIN) -> dict[str, Any]:
    path = _assert_real_file(path, "installed official fs binary")
    digest = sha256_file(path)
    if digest != FS_SHA256:
        raise Refusal("installed official fs binary SHA-256 differs")
    if not os.access(path, os.X_OK):
        raise Refusal("installed official fs binary is not executable")
    return {"path": str(path), "sha256": digest}


# ---------------------------------------------------------------------------
# ChromoPainter matrix validation


@dataclass(frozen=True)
class MatrixEntry:
    sg: str
    k: int
    path: Path
    sha256: str
    cfactor: float
    row_sums: tuple[float, ...]

    @property
    def role(self) -> str:
        return "main" if self.k == 5 else "sensitivity"


def parse_chunkcounts_text(text: str) -> dict[str, Any]:
    """Strictly validate one merged ChromoPainter matrix.

    The matrix must start with a finite positive ``#Cfactor`` line, use the
    frozen 24-person R92 order in both header and rows, have a zero diagonal,
    non-negative finite values, and finite positive row sums.
    """
    lines = text.splitlines()
    if not lines:
        raise Refusal("Matrix is empty")
    cfactor_fields = lines[0].split()
    if len(cfactor_fields) != 2 or cfactor_fields[0] != "#Cfactor":
        raise Refusal("Matrix lacks the required '#Cfactor <value>' header")
    try:
        cfactor = float(cfactor_fields[1])
    except ValueError as exc:
        raise Refusal("Matrix Cfactor is not numeric") from exc
    if not math.isfinite(cfactor) or cfactor <= 0.0:
        raise Refusal("Matrix Cfactor must be finite and positive")

    if len(lines) < 2:
        raise Refusal("Matrix lacks the Recipient header")
    header = lines[1].split()
    if not header or header[0] != "Recipient":
        raise Refusal("Matrix second line is not a Recipient header")
    names = tuple(header[1:])
    if names != EXPECTED_DONORS:
        raise Refusal("Matrix donor order differs from the frozen R92 order")

    rows = lines[2:]
    if len(rows) != N_DONORS:
        raise Refusal("Matrix must contain exactly 24 recipient rows")
    row_sums: list[float] = []
    for row_index, line in enumerate(rows):
        fields = line.split()
        if len(fields) != N_DONORS + 1:
            raise Refusal(f"Matrix row {row_index + 1} has the wrong width")
        if fields[0] != names[row_index]:
            raise Refusal("Matrix row order differs from the R92 order")
        values = []
        for value_text in fields[1:]:
            try:
                value = float(value_text)
            except ValueError as exc:
                raise Refusal("Matrix contains a non-numeric value") from exc
            if not math.isfinite(value):
                raise Refusal("Matrix contains a non-finite value")
            if value < 0.0:
                raise Refusal("Matrix contains a negative value")
            values.append(value)
        if values[row_index] != 0.0:
            raise Refusal(f"Matrix diagonal is not zero at {names[row_index]}")
        row_sum = sum(values)
        if not math.isfinite(row_sum) or row_sum <= 0.0:
            raise Refusal("Matrix row sum must be finite and positive")
        row_sums.append(row_sum)
    return {
        "cfactor": cfactor,
        "names": names,
        "row_sums": tuple(row_sums),
        "max_row_sum": max(row_sums),
        "min_row_sum": min(row_sums),
    }


def load_matrix_file(
    path: Path,
    expected_sha256: str,
    *,
    sg: str,
    k: int,
    source_root: Path,
) -> MatrixEntry:
    path = _assert_real_file(path, "LR24 merged matrix")
    if expected_sha256.lower() != sha256_file(path):
        raise Refusal(f"LR24 merged matrix SHA-256 differs: {path}")
    if not _is_under(path, source_root):
        raise Refusal(f"LR24 merged matrix is outside the accepted source root: {path}")
    lowered = str(path).lower()
    if "chr6" in lowered or "chr7" in lowered:
        raise Refusal(f"LR24 merged matrix path mentions protected chr6/chr7: {path}")
    parsed = parse_chunkcounts_text(path.read_text())
    return MatrixEntry(
        sg=sg,
        k=k,
        path=path,
        sha256=expected_sha256.lower(),
        cfactor=parsed["cfactor"],
        row_sums=parsed["row_sums"],
    )


def _is_under(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
    except ValueError:
        return False
    return True


def verify_r100_script(path: Path = R100_SCRIPT) -> dict[str, Any]:
    path = _assert_real_file(path, "R100 LR24 c source script")
    digest = sha256_file(path)
    if digest != R100_SCRIPT_SHA256:
        raise Refusal("R100 LR24 c source script SHA-256 differs")
    return {"path": str(path), "sha256": digest}


def verify_r100_summary(
    path: Path = R100_SUMMARY,
    expected_sha256: str = R100_SUMMARY_SHA256,
) -> dict[str, Any]:
    """Validate the pinned final R100 summary and expose its actual gate failures.

    The R100 final summary (sha256 ac26e1ec...) records old_gate_pass=false and
    the number of recipients meeting the >=20-regional-block condition at each
    k.  The complement is the actual failed recipient x k count; these values
    are returned explicitly for R101 diagnostics.
    """
    path = _assert_real_file(path, "R100 final summary")
    digest = sha256_file(path)
    if digest != expected_sha256.lower():
        raise Refusal("R100 final summary SHA-256 differs from the pinned value")
    try:
        summary = json.loads(path.read_text())
    except Exception as exc:
        raise Refusal(f"Invalid R100 final summary JSON: {path}: {exc}") from exc
    if not isinstance(summary, dict):
        raise Refusal("R100 final summary is not an object")
    if summary.get("analysis_step") != "R100":
        raise Refusal("R100 final summary analysis_step differs")
    if summary.get("status") != "COMPLETED":
        raise Refusal("R100 final summary is not COMPLETED")
    if summary.get("error") is not None or summary.get("failed_step") is not None:
        raise Refusal("R100 final summary records an error")
    if summary.get("formal_all") is not False or summary.get("old_gate_pass") is not False:
        raise Refusal("R100 final summary does not record the expected failed gates")
    if summary.get("exploratory_primary_k") != PRIMARY_MATRIX_K:
        raise Refusal("R100 final summary exploratory primary k differs from 5")
    script = summary.get("script")
    if not isinstance(script, Mapping):
        raise Refusal("R100 final summary lacks its source script identity")
    if script.get("sha256") != R100_SCRIPT_SHA256:
        raise Refusal("R100 final summary source script SHA-256 differs")
    if Path(str(script.get("path"))) != R100_SCRIPT:
        raise Refusal("R100 final summary source script path differs")
    if summary.get("completed_cp_cells") != 45 or summary.get("validated_cp_cells") != 45:
        raise Refusal("R100 final summary does not record 45 validated CP cells")
    if summary.get("completed_combines") != 9 or summary.get("validated_combines") != 9:
        raise Refusal("R100 final summary does not record 9 validated combines")
    sg_gates = summary.get("sg_gates")
    if not isinstance(sg_gates, Mapping) or set(sg_gates) != set(SG_ORDER):
        raise Refusal("R100 final summary sg_gates do not match A/B/D")
    passed_by_sg: dict[str, dict[str, int]] = {}
    failed_by_sg: dict[str, dict[str, int]] = {}
    for sg in SG_ORDER:
        gate = sg_gates[sg]
        if not isinstance(gate, Mapping):
            raise Refusal(f"R100 final summary SG {sg} gate is not an object")
        if gate.get("parameter_mode") != UPSTREAM_MODE:
            raise Refusal(f"R100 final summary SG {sg} mode is not conditional exploratory")
        if gate.get("primary_k") != PRIMARY_MATRIX_K:
            raise Refusal(f"R100 final summary SG {sg} primary k differs from 5")
        if gate.get("old_gate_pass") is not False:
            raise Refusal(f"R100 final summary SG {sg} old_gate_pass is not false")
        if gate.get("windows_complete") != 5:
            raise Refusal(f"R100 final summary SG {sg} does not record 5 complete windows")
        counts = gate.get("recipients_ge20_by_k")
        if not isinstance(counts, Mapping) or set(counts) != {str(k) for k in K_VALUES}:
            raise Refusal(f"R100 final summary SG {sg} recipient counts lack k=5/10/20")
        passed: dict[str, int] = {}
        failed: dict[str, int] = {}
        for k in K_VALUES:
            value = counts[str(k)]
            if not isinstance(value, int) or isinstance(value, bool) or not 0 <= value <= N_DONORS:
                raise Refusal(f"R100 final summary SG {sg} k={k} recipient count is invalid")
            passed[str(k)] = value
            failed[str(k)] = N_DONORS - value
        passed_by_sg[sg] = passed
        failed_by_sg[sg] = failed
    failed_total = sum(sum(counts.values()) for counts in failed_by_sg.values())
    primary_failed = sum(failed_by_sg[sg]["5"] for sg in SG_ORDER)
    diagnostics = {
        "definition": "recipient x k checks with fewer than 20 regional blocks",
        "old_gate_pass": False,
        "formal_all": False,
        "sg_old_gate_pass": {sg: False for sg in SG_ORDER},
        "recipients_ge20_by_k": passed_by_sg,
        "recipients_failing_20_blocks_by_k": failed_by_sg,
        "failed_recipient_k_pairs_by_sg": {
            sg: sum(failed_by_sg[sg].values()) for sg in SG_ORDER
        },
        "failed_recipient_k_pairs_total": failed_total,
        "recipient_k_checks_total": len(SG_ORDER) * len(K_VALUES) * N_DONORS,
        "failed_recipient_k_pairs_primary_k5": primary_failed,
        "primary_k5_recipient_k_checks_total": len(SG_ORDER) * N_DONORS,
    }
    return {
        "path": str(path),
        "sha256": digest,
        "status": "COMPLETED",
        "formal_all": False,
        "old_gate_pass": False,
        "exploratory_primary_k": PRIMARY_MATRIX_K,
        "source_script": {
            "path": str(R100_SCRIPT),
            "sha256": R100_SCRIPT_SHA256,
        },
        "diagnostics": diagnostics,
    }


def _validate_r100_combine_status(
    status: Mapping[str, Any],
    *,
    sg: str,
    k: int,
    matrix_path: Path,
    status_path: Path,
    combine_root: Path,
    source_root: Path,
) -> dict[str, Any]:
    combine_id = f"sg{sg}_k{k}"
    work_dir = combine_root / combine_id
    prefix = work_dir / "combine"
    expected_identity = {
        "kind": "combine",
        "combine_id": combine_id,
        "sg": sg,
        "k": k,
    }
    for field_name, expected in expected_identity.items():
        if status.get(field_name) != expected:
            raise Refusal(f"R100 status {status_path} has invalid {field_name}")
    if status.get("status") != "VALIDATED" or status.get("validated") is not True:
        raise Refusal(f"R100 status {status_path} is not validated")
    if status.get("runner_sha256") != R100_SCRIPT_SHA256:
        raise Refusal(f"R100 status {status_path} source script SHA-256 differs")
    if status.get("parameter_mode") != UPSTREAM_MODE:
        raise Refusal(f"R100 status {status_path} is not conditional exploratory")
    if status.get("primary_k") != PRIMARY_MATRIX_K:
        raise Refusal(f"R100 status {status_path} primary k differs from 5")
    if Path(str(status.get("stage_root"))) != source_root:
        raise Refusal(f"R100 status {status_path} stage root differs")
    if Path(str(status.get("work_dir"))) != work_dir:
        raise Refusal(f"R100 status {status_path} work directory differs")
    if Path(str(status.get("prefix"))) != prefix:
        raise Refusal(f"R100 status {status_path} combine prefix differs")

    output_files = status.get("output_files")
    if not isinstance(output_files, list):
        raise Refusal(f"R100 status {status_path} lacks output_files")
    matches = [
        entry
        for entry in output_files
        if isinstance(entry, Mapping) and entry.get("name") == matrix_path.name
    ]
    if len(matches) != 1:
        raise Refusal(f"R100 status {status_path} does not record one chunkcounts output")
    output = matches[0]
    if Path(str(output.get("path"))) != matrix_path:
        raise Refusal(f"R100 status {status_path} chunkcounts path differs")
    sha = output.get("sha256")
    if not isinstance(sha, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", sha):
        raise Refusal(f"R100 status {status_path} chunkcounts SHA-256 is malformed")
    if not isinstance(output.get("bytes"), int) or isinstance(output.get("bytes"), bool):
        raise Refusal(f"R100 status {status_path} chunkcounts size is malformed")
    return {
        "combine_id": combine_id,
        "matrix_sha256": sha.lower(),
        "matrix_bytes": int(output["bytes"]),
        "combine_status_path": str(status_path),
        "combine_status_sha256": sha256_file(status_path),
        "r100_runner_sha256": R100_SCRIPT_SHA256,
        "parameter_mode": UPSTREAM_MODE,
        "primary_k": PRIMARY_MATRIX_K,
        "matrix_path": str(matrix_path),
        "prefix": str(prefix),
    }


def load_fixed_matrices(
    *,
    combine_root: Path = MATRIX_COMBINE_ROOT,
    source_root: Path = SOURCE_ROOT,
    r100_script: Path = R100_SCRIPT,
    r100_summary: Path = R100_SUMMARY,
    r100_summary_sha256: str = R100_SUMMARY_SHA256,
) -> dict[str, Any]:
    """Validate the nine fixed R100 ChromoCombine matrices and provenance."""
    source_root = _assert_real_dir(source_root, "LR24 c source root")
    combine_root = _assert_real_dir(combine_root, "LR24 c combine root")
    if not _is_under(combine_root, source_root):
        raise Refusal("LR24 c combine root is outside the accepted source root")
    if Path(r100_summary) != Path(source_root) / "summary.json":
        raise Refusal("R100 summary path is not the LR24 c source summary")
    r100_identity = verify_r100_script(r100_script)
    r100_summary_identity = verify_r100_summary(r100_summary, r100_summary_sha256)
    seen: dict[tuple[str, int], MatrixEntry] = {}
    provenance: dict[tuple[str, int], dict[str, Any]] = {}
    for sg in SG_ORDER:
        for k in K_VALUES:
            combine_id = f"sg{sg}_k{k}"
            work_dir = combine_root / combine_id
            matrix_path = _assert_real_file(
                work_dir / "combine.chunkcounts.out",
                f"R100 combine matrix {combine_id}",
            )
            status_path = _assert_real_file(
                work_dir / "status.json",
                f"R100 combine status {combine_id}",
            )
            try:
                status = json.loads(status_path.read_text())
            except Exception as exc:
                raise Refusal(f"Invalid R100 combine status JSON: {status_path}: {exc}") from exc
            if not isinstance(status, dict):
                raise Refusal(f"R100 combine status is not an object: {status_path}")
            meta = _validate_r100_combine_status(
                status,
                sg=sg,
                k=k,
                matrix_path=matrix_path,
                status_path=status_path,
                combine_root=combine_root,
                source_root=source_root,
            )
            if matrix_path.stat().st_size != meta["matrix_bytes"]:
                raise Refusal(f"R100 combine matrix size differs from status: {matrix_path}")
            entry = load_matrix_file(
                matrix_path,
                meta["matrix_sha256"],
                sg=sg,
                k=k,
                source_root=source_root,
            )
            seen[(sg, k)] = entry
            provenance[(sg, k)] = meta

    provenance_payload = {
        "schema": MATRIX_SET_SCHEMA,
        "source_root": str(source_root),
        "combine_root": str(combine_root),
        "r100_script": r100_identity,
        "r100_summary": r100_summary_identity,
        "upstream": {
            "source": "R100",
            "fine_grid_threshold_passed": UPSTREAM_FINE_GRID_THRESHOLD_PASSED,
            "mode": UPSTREAM_MODE,
            "primary_k": PRIMARY_MATRIX_K,
            "sensitivity_k": list(SENSITIVITY_MATRIX_KS),
            "r100_summary_sha256": r100_summary_identity["sha256"],
            "old_gate_pass": False,
            "formal_all": False,
        },
        "entries": [
            {
                "sg": sg,
                "k": k,
                "matrix_path": str(seen[(sg, k)].path),
                "matrix_sha256": seen[(sg, k)].sha256,
                "combine_status_path": provenance[(sg, k)]["combine_status_path"],
                "combine_status_sha256": provenance[(sg, k)]["combine_status_sha256"],
                "r100_runner_sha256": provenance[(sg, k)]["r100_runner_sha256"],
                "parameter_mode": provenance[(sg, k)]["parameter_mode"],
                "primary_k": provenance[(sg, k)]["primary_k"],
            }
            for k in K_VALUES
            for sg in SG_ORDER
        ],
    }
    return {
        "schema": MATRIX_SET_SCHEMA,
        "source_root": str(source_root),
        "combine_root": str(combine_root),
        "r100_source": r100_identity,
        "r100_summary": r100_summary_identity,
        "r100_diagnostics": r100_summary_identity["diagnostics"],
        "upstream": provenance_payload["upstream"],
        "entries": seen,
        "provenance": provenance,
        "provenance_sha256": _sha256_bytes(_json_text(provenance_payload).encode()),
    }


def verify_fixed_inputs(
    *,
    r92_path: Path = R92_IDS,
    expected_provenance_sha256: str | None = None,
) -> dict[str, Any]:
    """Re-verify binary, R92 IDs, all matrices, statuses, and R100 summary."""
    fs_identity = verify_installed_fs()
    r92_identity = verify_r92_identity(r92_path)
    matrix_set = load_fixed_matrices()
    if (
        expected_provenance_sha256 is not None
        and matrix_set["provenance_sha256"] != expected_provenance_sha256
    ):
        raise Refusal("R100 fixed-input provenance changed during the R101 run")
    return {
        "fs_identity": fs_identity,
        "r92_identity": r92_identity,
        "matrix_set": matrix_set,
    }


# ---------------------------------------------------------------------------
# Official fineSTRUCTURE output parsing and comparison metrics


def parse_meancoincidence_text(text: str) -> dict[str, Any]:
    rows = list(csv.reader(io.StringIO(text), skipinitialspace=True))
    if not rows or len(rows) != N_DONORS + 1:
        raise Refusal("Mean-coincidence output has the wrong row count")
    header = [field.strip() for field in rows[0]]
    if not header or header[0].lower() != "coincidence":
        raise Refusal("Mean-coincidence output lacks its header")
    names = tuple(header[1:])
    if names != EXPECTED_DONORS:
        raise Refusal("Mean-coincidence donor order differs from the R92 order")
    if any(len(row) != N_DONORS + 1 for row in rows[1:]):
        raise Refusal("Mean-coincidence output has a row of the wrong width")
    if any(rows[index + 1][0].strip() != names[index] for index in range(N_DONORS)):
        raise Refusal("Mean-coincidence row order differs from the R92 order")
    matrix = np.empty((N_DONORS, N_DONORS), dtype=float)
    for row_index in range(N_DONORS):
        values = []
        for field in rows[row_index + 1][1:]:
            try:
                value = float(field)
            except ValueError as exc:
                raise Refusal("Mean-coincidence output contains non-numeric data") from exc
            if not math.isfinite(value) or value < 0.0 or value > 1.0 + 1e-9:
                raise Refusal("Mean-coincidence value is outside [0, 1]")
            values.append(value)
        matrix[row_index, :] = values
    if not np.allclose(np.diag(matrix), 1.0, atol=1e-9, rtol=0.0):
        raise Refusal("Mean-coincidence diagonal is not one")
    if not np.allclose(matrix, matrix.T, atol=1e-9, rtol=0.0):
        raise Refusal("Mean-coincidence matrix is not symmetric")
    return {"names": names, "matrix": matrix}


def parse_maxstate_text(text: str) -> dict[str, Any]:
    match = re.search(r"<Pop>(.*?)</Pop>", text, flags=re.S)
    payload = match.group(1) if match else text
    groups = re.findall(r"\(([^()]*)\)", payload)
    if not groups:
        raise Refusal("Representative state contains no population group")
    labels: dict[str, int] = {}
    for cluster_index, group in enumerate(groups, start=1):
        names = [name.strip() for name in group.split(",") if name.strip()]
        if not names:
            raise Refusal("Representative state contains an empty population")
        for name in names:
            if name in labels:
                raise Refusal(f"Representative state repeats individual {name}")
            if name not in EXPECTED_DONORS:
                raise Refusal(f"Representative state contains unknown individual {name}")
            labels[name] = cluster_index
    if set(labels) != set(EXPECTED_DONORS):
        raise Refusal("Representative state does not contain all 24 R92 individuals")
    canonical: dict[str, int] = {}
    rewrite: dict[int, int] = {}
    for name in EXPECTED_DONORS:
        old = labels[name]
        if old not in rewrite:
            rewrite[old] = len(rewrite) + 1
        canonical[name] = rewrite[old]
    return {
        "labels": canonical,
        "cluster_count": len(rewrite),
        "groups": groups,
    }


def parse_mcmc_xml(
    text: str,
    *,
    expected_cfactor: float | None = None,
    expected_burnin: int | None = None,
    expected_samples: int | None = None,
    expected_thin: int | None = None,
) -> dict[str, Any]:
    def header_value(tag: str) -> str | None:
        found = re.search(rf"<{tag}>([^<]*)</{tag}>", text)
        return found.group(1).strip() if found else None

    inflation_text = header_value("inflation")
    if inflation_text is None:
        raise Refusal("MCMC output lacks an inflation header")
    try:
        inflation = float(inflation_text)
    except ValueError as exc:
        raise Refusal("MCMC inflation is not numeric") from exc
    if not math.isfinite(inflation) or inflation <= 0.0:
        raise Refusal("MCMC inflation must be finite and positive")
    if expected_cfactor is not None and not math.isclose(
        inflation, expected_cfactor, rel_tol=1e-9, abs_tol=1e-9
    ):
        raise Refusal("MCMC inflation differs from the input matrix Cfactor")

    for tag, expected in (
        ("burnin", expected_burnin),
        ("mcmclength", expected_samples),
        ("skip", expected_thin),
    ):
        if expected is None:
            continue
        raw = header_value(tag)
        if raw is None:
            raise Refusal(f"MCMC output lacks a {tag} header")
        try:
            actual = int(raw)
        except ValueError as exc:
            raise Refusal(f"MCMC {tag} is not an integer") from exc
        if actual != expected:
            raise Refusal(f"MCMC {tag} differs from the planned value")

    blocks = re.findall(r"<Iteration>(.*?)</Iteration>", text, flags=re.S)
    if not blocks:
        raise Refusal("MCMC output contains no Iteration blocks")
    counts: Counter[int] = Counter()
    numbers: list[int] = []
    for block in blocks:
        match = re.search(r"<K>(\d+)</K>", block)
        if not match:
            raise Refusal("MCMC Iteration lacks a K value")
        k = int(match.group(1))
        if k < 1 or k > N_DONORS:
            raise Refusal("MCMC K value is outside 1..24")
        counts[k] += 1
        number_match = re.search(r"<Number>(\d+)</Number>", block)
        if not number_match:
            raise Refusal("MCMC Iteration lacks a Number value")
        numbers.append(int(number_match.group(1)))
    if expected_samples is not None and expected_thin is not None:
        expected_iterations = expected_samples // expected_thin + 1
        if len(blocks) != expected_iterations:
            raise Refusal("MCMC output has an unexpected number of sampled iterations")
        expected_numbers = list(range(0, expected_samples, expected_thin))
        if expected_samples % expected_thin == 0:
            expected_numbers.append(expected_samples)
        if numbers != expected_numbers:
            raise Refusal("MCMC iteration numbers differ from the planned sampling")
    return {
        "iterations": len(blocks),
        "k_counts": dict(counts),
        "numbers": numbers,
        "inflation": inflation,
        "header": {
            "burnin": header_value("burnin"),
            "mcmclength": header_value("mcmclength"),
            "skip": header_value("skip"),
        },
    }


def k_distribution_summary(k_counts: Mapping[int, int]) -> dict[str, Any]:
    if not k_counts:
        raise Refusal("K distribution is empty")
    total = sum(k_counts.values())
    if total <= 0:
        raise Refusal("K distribution has no samples")
    ordered = sorted(k_counts.items(), key=lambda item: (-item[1], item[0]))
    mode_k, mode_count = ordered[0]
    return {
        "iterations": total,
        "mode_k": mode_k,
        "mode_fraction": mode_count / total,
        "min_k": min(k_counts),
        "max_k": max(k_counts),
        "distinct_k": len(k_counts),
    }


def canonical_labels(labels: Mapping[str, int]) -> dict[str, int]:
    rewrite: dict[int, int] = {}
    result: dict[str, int] = {}
    for name in EXPECTED_DONORS:
        if name not in labels:
            raise Refusal(f"Partition lacks individual {name}")
        old = labels[name]
        if old not in rewrite:
            rewrite[old] = len(rewrite) + 1
        result[name] = rewrite[old]
    return result


def adjusted_rand(labels_a: Sequence[Any], labels_b: Sequence[Any]) -> float:
    if len(labels_a) != len(labels_b) or len(labels_a) < 2:
        raise Refusal("ARI requires two equally sized partitions of at least two items")
    n = len(labels_a)
    counts_a = Counter(labels_a)
    counts_b = Counter(labels_b)
    contingency = Counter(zip(labels_a, labels_b))
    pair_total = n * (n - 1) / 2.0
    sum_comb = sum(value * (value - 1) / 2.0 for value in contingency.values())
    sum_a = sum(value * (value - 1) / 2.0 for value in counts_a.values())
    sum_b = sum(value * (value - 1) / 2.0 for value in counts_b.values())
    expected = sum_a * sum_b / pair_total
    denominator = (sum_a + sum_b) / 2.0 - expected
    if abs(denominator) < 1e-15:
        if sum_a == 0.0 and sum_b == 0.0:
            return 1.0
        if sum_a == pair_total and sum_b == pair_total:
            return 1.0
        return 0.0
    return (sum_comb - expected) / denominator


def _partition_vector(labels: Mapping[str, int]) -> list[int]:
    return [labels[name] for name in EXPECTED_DONORS]


def coassign_pair_stats(matrix_a: np.ndarray, matrix_b: np.ndarray) -> dict[str, Any]:
    if matrix_a.shape != (N_DONORS, N_DONORS) or matrix_b.shape != matrix_a.shape:
        raise Refusal("Coassignment matrices must both be 24 x 24")
    upper = np.triu_indices(N_DONORS, 1)
    x = matrix_a[upper]
    y = matrix_b[upper]
    difference = np.abs(x - y)
    if float(np.std(x)) > 0.0 and float(np.std(y)) > 0.0:
        pearson: float | None = float(np.corrcoef(x, y)[0, 1])
    else:
        pearson = None
    return {
        "pairs": int(len(x)),
        "mean_abs_diff": float(np.mean(difference)),
        "max_abs_diff": float(np.max(difference)),
        "agreement_at_half": float(np.mean((x >= 0.5) == (y >= 0.5))),
        "pearson_r": pearson,
    }


# ---------------------------------------------------------------------------
# Chain planning and execution


@dataclass
class ChainRecord:
    chain_id: str
    sg: str
    k: int
    seed: int
    start: str
    complete: bool
    error: str | None = None
    iterations: int = 0
    k_counts: dict[int, int] = field(default_factory=dict)
    labels: dict[str, int] | None = None
    representative_k: int | None = None
    coassign: np.ndarray | None = None


def parse_seeds(text: str) -> tuple[int, int, int, int]:
    try:
        values = [int(part) for part in text.split(",")]
    except ValueError as exc:
        raise Refusal("Seeds must be four comma-separated positive integers") from exc
    if len(values) != 4 or len(set(values)) != 4 or any(value <= 0 for value in values):
        raise Refusal("Seeds must be four distinct positive integers")
    return values[0], values[1], values[2], values[3]


def build_chain_specs(
    matrices: Mapping[tuple[str, int], MatrixEntry],
    *,
    output_root: Path,
    seeds: Sequence[int] = DEFAULT_SEEDS,
    burnin: int = DEFAULT_BURNIN,
    samples: int = DEFAULT_SAMPLES,
    thin: int = DEFAULT_THIN,
) -> list[dict[str, Any]]:
    if burnin < 0 or samples <= 0 or thin <= 0:
        raise Refusal("Chain burnin, samples, and thin parameters are invalid")
    if len(seeds) != 4 or len(set(seeds)) != 4 or any(seed <= 0 for seed in seeds):
        raise Refusal("Exactly four distinct positive seeds are required")
    specs: list[dict[str, Any]] = []
    for k in K_VALUES:
        for sg in SG_ORDER:
            matrix = matrices[(sg, k)]
            for seed in seeds:
                for start in START_MODES:
                    chain_id = f"{sg}_k{k}_s{seed}_{start}"
                    chain_dir = output_root / "chains" / chain_id
                    mcmc_xml = chain_dir / "mcmc.xml"
                    chain_argv = [
                        str(FS_BIN),
                        "finestructure",
                        "-s",
                        str(seed),
                        "-I",
                        "n",
                        "-x",
                        str(burnin),
                        "-y",
                        str(samples),
                        "-z",
                        str(thin),
                        str(matrix.path),
                        str(mcmc_xml),
                    ]
                    extract_mean_argv = [
                        str(FS_BIN),
                        "finestructure",
                        "-e",
                        "meancoincidence",
                        str(matrix.path),
                        str(mcmc_xml),
                        str(chain_dir / "meancoincidence.csv"),
                    ]
                    extract_max_argv = [
                        str(FS_BIN),
                        "finestructure",
                        "-e",
                        "maxstate",
                        str(matrix.path),
                        str(mcmc_xml),
                        str(chain_dir / "maxstate.txt"),
                    ]
                    specs.append(
                        {
                            "chain_id": chain_id,
                            "sg": sg,
                            "k": k,
                            "role": matrix.role,
                            "seed": seed,
                            "start": start,
                            "start_type": START_TYPE,
                            "start_flag": [START_FLAG, START_FLAG_VALUE],
                            "chain_design": CHAIN_DESIGN,
                            "single_start_type": True,
                            "cross_initialization_test": CROSS_INITIALIZATION_TEST,
                            "independent_seeds_claim": INDEPENDENT_SEEDS_CLAIM,
                            "independent_random_streams_claim": INDEPENDENT_RANDOM_STREAMS_CLAIM,
                            "pair_id": f"{sg}_k{k}",
                            "burnin": burnin,
                            "samples": samples,
                            "thin": thin,
                            "matrix_path": str(matrix.path),
                            "matrix_sha256": matrix.sha256,
                            "cfactor": matrix.cfactor,
                            "chain_dir": chain_dir,
                            "mcmc_xml": mcmc_xml,
                            "mcmc_stdout": chain_dir / "mcmc.stdout",
                            "mcmc_stderr": chain_dir / "mcmc.stderr",
                            "mean_csv": chain_dir / "meancoincidence.csv",
                            "mean_stdout": chain_dir / "meancoincidence.stdout",
                            "mean_stderr": chain_dir / "meancoincidence.stderr",
                            "maxstate": chain_dir / "maxstate.txt",
                            "maxstate_stdout": chain_dir / "maxstate.stdout",
                            "maxstate_stderr": chain_dir / "maxstate.stderr",
                            "status_path": chain_dir / "status.json",
                            "chain_argv": chain_argv,
                            "mean_argv": extract_mean_argv,
                            "maxstate_argv": extract_max_argv,
                        }
                    )
    _validate_chain_commands(specs)
    return specs


def _validate_chain_commands(specs: Sequence[Mapping[str, Any]]) -> None:
    if len(specs) != len(SG_ORDER) * len(K_VALUES) * len(DEFAULT_SEEDS):
        raise Refusal("The chain plan does not contain 36 chains")
    for spec in specs:
        if spec.get("start") != START_TYPE or spec.get("start_type") != START_TYPE:
            raise Refusal("A chain is not on the single -I n start type")
        if spec.get("start_flag") != [START_FLAG, START_FLAG_VALUE]:
            raise Refusal("A chain does not carry the verified -I n flag")
        if spec.get("single_start_type") is not True:
            raise Refusal("A chain does not declare a single start type")
        if spec.get("cross_initialization_test") is not False:
            raise Refusal("A chain claims a cross-initialization test")
        if spec.get("independent_seeds_claim") is not True:
            raise Refusal("A chain does not declare independent seeds")
        if spec.get("independent_random_streams_claim") is not True:
            raise Refusal("A chain does not declare independent random streams")
        expected_mcmc = [
            str(FS_BIN),
            "finestructure",
            "-s",
            str(int(spec["seed"])),
            START_FLAG,
            START_FLAG_VALUE,
            "-x",
            str(int(spec["burnin"])),
            "-y",
            str(int(spec["samples"])),
            "-z",
            str(int(spec["thin"])),
            str(spec["matrix_path"]),
            str(spec["mcmc_xml"]),
        ]
        expected_mean = [
            str(FS_BIN),
            "finestructure",
            "-e",
            "meancoincidence",
            str(spec["matrix_path"]),
            str(spec["mcmc_xml"]),
            str(spec["mean_csv"]),
        ]
        expected_maxstate = [
            str(FS_BIN),
            "finestructure",
            "-e",
            "maxstate",
            str(spec["matrix_path"]),
            str(spec["mcmc_xml"]),
            str(spec["maxstate"]),
        ]
        if list(spec["chain_argv"]) != expected_mcmc:
            raise Refusal("MCMC argv is not the verified finestructure command")
        if list(spec["mean_argv"]) != expected_mean:
            raise Refusal("Mean-coincidence argv is not the verified command")
        if list(spec["maxstate_argv"]) != expected_maxstate:
            raise Refusal("Maxstate argv is not the verified command")
        for stage in ("chain_argv", "mean_argv", "maxstate_argv"):
            argv = list(spec[stage])
            if "-c" in argv:
                raise Refusal("A planned command overrides the input Cfactor")
            if "cp" in argv or "combine" in argv:
                raise Refusal("A planned command mentions forbidden cp/combine mode")
            if any("start_state" in argument for argument in argv):
                raise Refusal("A planned command uses an explicit start-state file")


def _preexec() -> None:
    resource.setrlimit(
        resource.RLIMIT_AS,
        (MAX_ADDRESS_SPACE_BYTES, MAX_ADDRESS_SPACE_BYTES),
    )
    if hasattr(os, "sched_getaffinity"):
        cpus = sorted(os.sched_getaffinity(0))
        if not cpus:
            raise OSError("No CPU is available for the single-core chain")
        os.sched_setaffinity(0, {cpus[0]})


def _stop_process_group(process: subprocess.Popen[bytes]) -> None:
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        pass


_ERROR_MARKER_RE = re.compile(r"(?i)\b(?:error|fatal)\b")


def _has_error_marker(text: str) -> bool:
    return bool(_ERROR_MARKER_RE.search(text))


def _run_stage(
    argv: Sequence[str],
    *,
    cwd: Path,
    stdout_path: Path,
    stderr_path: Path,
    timeout: float,
) -> dict[str, Any]:
    if stdout_path.exists() or stdout_path.is_symlink():
        raise FileExistsError(f"Refusing to overwrite: {stdout_path}")
    if stderr_path.exists() or stderr_path.is_symlink():
        raise FileExistsError(f"Refusing to overwrite: {stderr_path}")
    stdout_fd = os.open(
        stdout_path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
    )
    try:
        stderr_fd = os.open(
            stderr_path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
            0o600,
        )
    except BaseException:
        os.close(stdout_fd)
        raise
    env = os.environ.copy()
    env.update(THREAD_ENV)
    started = time.monotonic()
    process = None
    timed_out = False
    try:
        try:
            process = subprocess.Popen(
                list(argv),
                cwd=str(cwd),
                env=env,
                stdout=stdout_fd,
                stderr=stderr_fd,
                preexec_fn=_preexec,
                start_new_session=True,
            )
        finally:
            os.close(stdout_fd)
            os.close(stderr_fd)
        deadline = started + timeout
        while process.poll() is None:
            if time.monotonic() >= deadline:
                timed_out = True
                _stop_process_group(process)
                break
            time.sleep(0.05)
        process.wait()
    finally:
        if process is not None and process.poll() is None:
            _stop_process_group(process)
    elapsed = time.monotonic() - started
    stdout_text = stdout_path.read_text()
    stderr_text = stderr_path.read_text()
    return {
        "argv": list(argv),
        "exit": process.returncode if process is not None else None,
        "timed_out": timed_out,
        "elapsed_wall_seconds": elapsed,
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
        "stdout_sha256": sha256_file(stdout_path),
        "stderr_sha256": sha256_file(stderr_path),
        "stdout_text": stdout_text,
        "stderr_text": stderr_text,
        "stdout_success_marker": FS_SUCCESS_MARKER in stdout_text,
        "stdout_has_error": _has_error_marker(stdout_text),
        "stderr_has_error": _has_error_marker(stderr_text),
    }


def _stage_completed(status: Mapping[str, Any], output_path: Path) -> bool:
    if (
        status["exit"] != 0
        or status["timed_out"]
        or not status["stdout_success_marker"]
        or status.get("stdout_has_error", False)
        or status.get("stderr_has_error", False)
    ):
        return False
    try:
        _assert_real_file(output_path, "official fs output")
    except Refusal:
        return False
    return True


def _stage_failure_detail(status: Mapping[str, Any], output_path: Path) -> str:
    reasons: list[str] = []
    if status.get("exit") != 0:
        reasons.append(f"exit={status.get('exit')!r}")
    if status.get("timed_out"):
        reasons.append("timed_out")
    if not status.get("stdout_success_marker"):
        reasons.append("missing_success_marker")
    if status.get("stdout_has_error"):
        reasons.append("stdout_has_error")
    if status.get("stderr_has_error"):
        reasons.append("stderr_has_error")
    try:
        _assert_real_file(output_path, "official fs output")
    except Refusal:
        reasons.append("output_missing_or_invalid")
    if status.get("stderr_path"):
        reasons.append(f"stderr={status['stderr_path']}")
    return "; ".join(reasons) or "unknown_stage_failure"


def _public_stage(status: Mapping[str, Any]) -> dict[str, Any]:
    return {
        key: value
        for key, value in status.items()
        if key not in {"stdout_text", "stderr_text"}
    }


class _R101RevalidationStop(Exception):
    """Stop a chain after a failed pre/post-fs input revalidation."""


def execute_chain(
    spec: Mapping[str, Any],
    *,
    timeout: float,
    validate_inputs: Callable[[], Any] | None = None,
) -> tuple[ChainRecord, dict[str, Any]]:
    chain_dir = Path(spec["chain_dir"])
    if not chain_dir.parent.exists():
        _mkdir_exclusive(chain_dir.parent)
    elif chain_dir.parent.is_symlink() or not chain_dir.parent.is_dir():
        raise Refusal(f"Chain parent is not a real directory: {chain_dir.parent}")
    _mkdir_exclusive(chain_dir)
    status: dict[str, Any] = {
        "schema": CHAIN_STATUS_SCHEMA,
        "chain_id": spec["chain_id"],
        "sg": spec["sg"],
        "k": spec["k"],
        "role": spec["role"],
        "seed": spec["seed"],
        "start": spec["start"],
        "start_type": spec["start_type"],
        "start_flag": list(spec["start_flag"]),
        "chain_design": CHAIN_DESIGN,
        "single_start_type": True,
        "cross_initialization_test": CROSS_INITIALIZATION_TEST,
        "independent_seeds_claim": INDEPENDENT_SEEDS_CLAIM,
        "independent_random_streams_claim": INDEPENDENT_RANDOM_STREAMS_CLAIM,
        "matrix_path": spec["matrix_path"],
        "matrix_sha256": spec["matrix_sha256"],
        "cfactor": spec["cfactor"],
        "started_utc": _utc(),
        "fs_invoked": False,
        "complete": False,
        "errors": [],
        "input_revalidation": {
            "before_and_after_each_fs": True,
            "scope": "fs binary, R92 IDs, all nine matrices/statuses, pinned R100 summary",
        },
        "stages": {},
        "limits": {
            "single_core": True,
            "address_space_bytes": MAX_ADDRESS_SPACE_BYTES,
            "timeout_seconds": timeout,
            "serial": True,
        },
    }
    parsed: dict[str, Any] | None = None

    def invoke_stage(
        argv: Sequence[str],
        stdout_path: Path,
        stderr_path: Path,
    ) -> dict[str, Any]:
        status["fs_invoked"] = True
        return _run_stage(
            argv,
            cwd=chain_dir,
            stdout_path=stdout_path,
            stderr_path=stderr_path,
            timeout=timeout,
        )

    def revalidate(phase: str, stage: str) -> None:
        if validate_inputs is None:
            return
        try:
            validate_inputs()
        except Exception as exc:
            status["errors"].append(
                f"{phase}_fs_input_revalidation_failed: {stage}: "
                f"{type(exc).__name__}: {exc}"
            )
            raise _R101RevalidationStop from exc

    try:
        revalidate("pre", "mcmc")
        mcmc = invoke_stage(
            spec["chain_argv"],
            Path(spec["mcmc_stdout"]),
            Path(spec["mcmc_stderr"]),
        )
        status["stages"]["mcmc"] = _public_stage(mcmc)
        revalidate("post", "mcmc")
        if not _stage_completed(mcmc, Path(spec["mcmc_xml"])):
            status["errors"].append(
                "mcmc_failed: "
                + _stage_failure_detail(mcmc, Path(spec["mcmc_xml"]))
            )
        else:
            try:
                xml_path = _assert_real_file(
                    Path(spec["mcmc_xml"]), "official MCMC output"
                )
                parsed_xml = parse_mcmc_xml(
                    xml_path.read_text(),
                    expected_cfactor=float(spec["cfactor"]),
                    expected_burnin=int(spec["burnin"]),
                    expected_samples=int(spec["samples"]),
                    expected_thin=int(spec["thin"]),
                )
            except Refusal as exc:
                status["errors"].append(f"mcmc_header_invalid: {exc}")
            else:
                revalidate("pre", "meancoincidence")
                mean = invoke_stage(
                    spec["mean_argv"],
                    Path(spec["mean_stdout"]),
                    Path(spec["mean_stderr"]),
                )
                status["stages"]["meancoincidence"] = _public_stage(mean)
                revalidate("post", "meancoincidence")
                if not _stage_completed(mean, Path(spec["mean_csv"])):
                    status["errors"].append(
                        "meancoincidence_failed: "
                        + _stage_failure_detail(mean, Path(spec["mean_csv"]))
                    )
                else:
                    try:
                        mean_path = _assert_real_file(
                            Path(spec["mean_csv"]),
                            "official meancoincidence output",
                        )
                        parsed_mean = parse_meancoincidence_text(mean_path.read_text())
                    except Refusal as exc:
                        status["errors"].append(
                            f"meancoincidence_output_invalid: {exc}"
                        )
                    else:
                        revalidate("pre", "maxstate")
                        maxstate = invoke_stage(
                            spec["maxstate_argv"],
                            Path(spec["maxstate_stdout"]),
                            Path(spec["maxstate_stderr"]),
                        )
                        status["stages"]["maxstate"] = _public_stage(maxstate)
                        revalidate("post", "maxstate")
                        if not _stage_completed(maxstate, Path(spec["maxstate"])):
                            status["errors"].append(
                                "maxstate_failed: "
                                + _stage_failure_detail(
                                    maxstate, Path(spec["maxstate"])
                                )
                            )
                        else:
                            try:
                                maxstate_path = _assert_real_file(
                                    Path(spec["maxstate"]),
                                    "official maxstate output",
                                )
                                parsed = {
                                    "xml": parsed_xml,
                                    "meancoincidence": parsed_mean,
                                    "maxstate": parse_maxstate_text(
                                        maxstate_path.read_text()
                                    ),
                                    "output_sha256": {
                                        "mcmc": sha256_file(xml_path),
                                        "meancoincidence": sha256_file(mean_path),
                                        "maxstate": sha256_file(maxstate_path),
                                    },
                                }
                            except Refusal as exc:
                                status["errors"].append(
                                    f"maxstate_output_invalid: {exc}"
                                )
                            else:
                                status["complete"] = True
    except _R101RevalidationStop:
        pass
    except Exception as exc:  # Keep raw state and continue serially.
        status["errors"].append(f"execution_exception: {type(exc).__name__}: {exc}")
    status["finished_utc"] = _utc()
    status["outputs"] = {}
    for name in (
        "mcmc_xml",
        "mean_csv",
        "maxstate",
        "mcmc_stdout",
        "mcmc_stderr",
        "mean_stdout",
        "mean_stderr",
        "maxstate_stdout",
        "maxstate_stderr",
    ):
        path = Path(spec[name])
        if path.exists() and not path.is_symlink():
            try:
                status["outputs"][name] = {
                    "path": str(path),
                    "sha256": sha256_file(path),
                    "bytes": path.stat().st_size,
                }
            except OSError:
                pass
    _write_exclusive(Path(spec["status_path"]), _json_text(status))

    if status["complete"] and parsed is not None:
        xml = parsed["xml"]
        distribution = k_distribution_summary(xml["k_counts"])
        record = ChainRecord(
            chain_id=spec["chain_id"],
            sg=spec["sg"],
            k=spec["k"],
            seed=spec["seed"],
            start=spec["start"],
            complete=True,
            iterations=xml["iterations"],
            k_counts=dict(xml["k_counts"]),
            labels=parsed["maxstate"]["labels"],
            representative_k=parsed["maxstate"]["cluster_count"],
            coassign=parsed["meancoincidence"]["matrix"],
        )
    else:
        error = "; ".join(status["errors"]) or "chain_incomplete"
        record = ChainRecord(
            chain_id=spec["chain_id"],
            sg=spec["sg"],
            k=spec["k"],
            seed=spec["seed"],
            start=spec["start"],
            complete=False,
            error=error,
        )
    return record, status


# ---------------------------------------------------------------------------
# Summary metrics


def summarize_records(
    records: Sequence[ChainRecord],
    specs: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    by_id: dict[str, ChainRecord] = {}
    for record in records:
        if record.chain_id in by_id:
            raise Refusal(f"Duplicate chain record: {record.chain_id}")
        by_id[record.chain_id] = record
    expected_ids = {str(spec["chain_id"]) for spec in specs}
    if set(by_id) - expected_ids:
        raise Refusal("Summary received an unexpected chain record")

    def spec_key(spec: Mapping[str, Any]) -> tuple[Any, ...]:
        return (
            SG_ORDER.index(str(spec["sg"])),
            K_VALUES.index(int(spec["k"])),
            int(spec["seed"]),
            START_MODES.index(str(spec["start"])),
        )

    ordered_specs = sorted(specs, key=spec_key)
    chain_rows: list[list[Any]] = []
    k_rows: list[list[Any]] = []
    label_rows: list[list[Any]] = []
    group_records: dict[tuple[str, int], list[ChainRecord]] = {}
    group_expected: dict[tuple[str, int], list[Mapping[str, Any]]] = {}
    for spec in ordered_specs:
        group_expected.setdefault((str(spec["sg"]), int(spec["k"])), []).append(spec)
    for record in by_id.values():
        group_records.setdefault((record.sg, record.k), []).append(record)

    complete_by_group: dict[tuple[str, int], list[ChainRecord]] = {}
    for spec in ordered_specs:
        chain_id = str(spec["chain_id"])
        record = by_id.get(chain_id)
        if record is None:
            chain_rows.append(
                [
                    str(spec["sg"]),
                    int(spec["k"]),
                    str(spec["role"]),
                    int(spec["seed"]),
                    str(spec["start"]),
                    chain_id,
                    "missing",
                    0,
                    "",
                    "",
                    "",
                    "",
                    "",
                    "",
                    "",
                    "False",
                    "missing",
                ]
            )
            continue
        distribution = None
        if record.complete and record.k_counts:
            distribution = k_distribution_summary(record.k_counts)
            for k_value in sorted(record.k_counts):
                count = record.k_counts[k_value]
                total = sum(record.k_counts.values())
                k_rows.append(
                    [
                        record.sg,
                        record.k,
                        record.seed,
                        record.start,
                        chain_id,
                        k_value,
                        count,
                        total,
                        count / total,
                        "True" if k_value == distribution["mode_k"] else "False",
                    ]
                )
            if record.labels is not None:
                labels = canonical_labels(record.labels)
                representative_k = len(set(labels.values()))
                for donor_index, donor in enumerate(EXPECTED_DONORS, start=1):
                    label_rows.append(
                        [
                            record.sg,
                            record.k,
                            record.seed,
                            record.start,
                            chain_id,
                            donor_index,
                            donor,
                            labels[donor],
                            representative_k,
                        ]
                    )
        mode_k = distribution["mode_k"] if distribution else None
        mode_fraction = distribution["mode_fraction"] if distribution else None
        degenerate = bool(
            distribution
            and (
                record.representative_k in DEGENERATE_K_VALUES
                or mode_k in DEGENERATE_K_VALUES
            )
        )
        chain_rows.append(
            [
                record.sg,
                record.k,
                str(spec["role"]),
                record.seed,
                record.start,
                chain_id,
                "complete" if record.complete else "failed",
                record.iterations,
                mode_k if mode_k is not None else "",
                mode_fraction if mode_fraction is not None else "",
                distribution["min_k"] if distribution else "",
                distribution["max_k"] if distribution else "",
                distribution["distinct_k"] if distribution else "",
                record.representative_k if record.representative_k is not None else "",
                "True" if degenerate else "False",
                "True" if record.complete else "False",
                record.error or "",
            ]
        )
        if record.complete:
            complete_by_group.setdefault((record.sg, record.k), []).append(record)

    # Pairwise chain metrics and within-k gates.
    pair_rows: list[list[Any]] = []
    pair_rows_by_group: dict[tuple[str, int], list[list[Any]]] = {}
    for sg in SG_ORDER:
        sg_records = [
            record
            for record in by_id.values()
            if record.sg == sg and record.complete and record.labels is not None
        ]
        sg_records.sort(key=lambda record: (record.k, record.seed, record.start))
        for first_index in range(len(sg_records)):
            first = sg_records[first_index]
            for second in sg_records[first_index + 1 :]:
                if first.labels is None or second.labels is None:
                    continue
                ari = adjusted_rand(
                    _partition_vector(first.labels),
                    _partition_vector(second.labels),
                )
                stats = coassign_pair_stats(first.coassign, second.coassign)
                relation = "within_k" if first.k == second.k else "cross_k"
                row = [
                    sg,
                    first.k,
                    second.k,
                    first.seed,
                    second.seed,
                    first.start,
                    second.start,
                    first.chain_id,
                    second.chain_id,
                    relation,
                    ari,
                    stats["mean_abs_diff"],
                    stats["max_abs_diff"],
                    stats["agreement_at_half"],
                    stats["pearson_r"] if stats["pearson_r"] is not None else "",
                ]
                pair_rows.append(row)
                if first.k == second.k:
                    pair_rows_by_group.setdefault((sg, first.k), []).append(row)

    # Cross-k summary, including within-k rows for completeness.
    stability_rows: list[list[Any]] = []
    stability_groups: dict[tuple[str, int, int], list[list[Any]]] = {}
    for row in pair_rows:
        k1 = min(int(row[1]), int(row[2]))
        k2 = max(int(row[1]), int(row[2]))
        stability_groups.setdefault((str(row[0]), k1, k2), []).append(row)
    for (sg, k1, k2), rows in sorted(
        stability_groups.items(),
        key=lambda item: (
            SG_ORDER.index(item[0][0]),
            item[0][1],
            item[0][2],
        ),
    ):
        aris = [float(row[10]) for row in rows]
        diffs = [float(row[11]) for row in rows]
        agreements = [float(row[13]) for row in rows]
        stability_rows.append(
            [
                sg,
                k1,
                k2,
                "within_k" if k1 == k2 else "cross_k",
                len(rows),
                sum(aris) / len(aris),
                min(aris),
                max(aris),
                sum(diffs) / len(diffs),
                min(diffs),
                max(diffs),
                sum(agreements) / len(agreements),
            ]
        )

    # Consistency consensus matrices only when every expected chain in the
    # group is complete.
    consensus: dict[tuple[str, int], tuple[tuple[str, ...], np.ndarray, int]] = {}
    for (sg, k), expected in group_expected.items():
        records_group = [
            by_id.get(str(spec["chain_id"]))
            for spec in expected
        ]
        if records_group and all(
            record is not None and record.complete and record.coassign is not None
            for record in records_group
        ):
            matrices = [record.coassign for record in records_group if record is not None]
            consensus[(sg, k)] = (
                tuple(EXPECTED_DONORS),
                np.mean(np.stack(matrices), axis=0),
                len(matrices),
            )
    consensus_rows: list[list[Any]] = []
    for sg in SG_ORDER:
        for k1_index, k1 in enumerate(K_VALUES):
            for k2 in K_VALUES[k1_index + 1 :]:
                first = consensus.get((sg, k1))
                second = consensus.get((sg, k2))
                if first is None or second is None:
                    continue
                stats = coassign_pair_stats(first[1], second[1])
                consensus_rows.append(
                    [
                        sg,
                        k1,
                        k2,
                        stats["mean_abs_diff"],
                        stats["max_abs_diff"],
                        stats["agreement_at_half"],
                        stats["pearson_r"] if stats["pearson_r"] is not None else "",
                    ]
                )

    # Expected-chain gates per SG/k.
    gate_rows: list[list[Any]] = []
    gates: list[dict[str, Any]] = []
    for sg in SG_ORDER:
        for k in K_VALUES:
            expected = group_expected.get((sg, k), [])
            if not expected:
                continue
            complete = [
                record
                for record in (
                    by_id.get(str(spec["chain_id"])) for spec in expected
                )
                if record is not None and record.complete
            ]
            missing = [
                str(spec["chain_id"])
                for spec in expected
                if by_id.get(str(spec["chain_id"])) is None
                or not by_id[str(spec["chain_id"])].complete
            ]
            reasons: list[str] = []
            if len(complete) != len(expected):
                reasons.append("incomplete_chains")
            too_few = [
                record.chain_id
                for record in complete
                if record.iterations < MIN_EXTRACTED_ITERATIONS
            ]
            if too_few:
                reasons.append("too_few_iterations")
            low_mode = []
            degenerate = []
            mode_fractions: list[float] = []
            for record in complete:
                if record.k_counts:
                    distribution = k_distribution_summary(record.k_counts)
                    mode_fractions.append(distribution["mode_fraction"])
                    if distribution["mode_fraction"] < MODE_FRACTION_MIN:
                        low_mode.append(record.chain_id)
                    if (
                        record.representative_k in DEGENERATE_K_VALUES
                        or distribution["mode_k"] in DEGENERATE_K_VALUES
                    ):
                        degenerate.append(record.chain_id)
            if low_mode:
                reasons.append("low_mode_fraction")
            if degenerate:
                reasons.append("degenerate_solution")
            gate_pairs = pair_rows_by_group.get((sg, k), [])
            min_ari = None
            max_diff = None
            if gate_pairs:
                min_ari = min(float(row[10]) for row in gate_pairs)
                max_diff = max(float(row[11]) for row in gate_pairs)
            if min_ari is None or min_ari < MIN_INTERCHAIN_ARI:
                reasons.append("low_interchain_ari")
            if max_diff is None or max_diff > MAX_COASSIGN_MEAN_ABS_DIFF:
                reasons.append("high_coassign_mean_abs_difference")
            gate_pass = not reasons and len(complete) == len(expected)
            gate = {
                "sg": sg,
                "k": k,
                "expected_chains": len(expected),
                "complete_chains": len(complete),
                "missing_or_incomplete": missing,
                "min_mode_fraction": min(mode_fractions) if mode_fractions else None,
                "min_interchain_ari": min_ari,
                "max_coassign_mean_abs_diff": max_diff,
                "degenerate_chains": degenerate,
                "reasons": reasons,
                "short_chain_gate_pass": gate_pass,
                "formal_convergence_supported": False,
                "status": (
                    "conditional_exploratory_short_chain_gates_passed"
                    if gate_pass
                    else "conditional_exploratory_gate_failed"
                ),
            }
            gates.append(gate)
            gate_rows.append(
                [
                    sg,
                    k,
                    len(expected),
                    len(complete),
                    ",".join(missing),
                    gate["min_mode_fraction"] if gate["min_mode_fraction"] is not None else "",
                    min_ari if min_ari is not None else "",
                    max_diff if max_diff is not None else "",
                    ",".join(degenerate),
                    ",".join(reasons),
                    "True" if gate_pass else "False",
                    gate["status"],
                ]
            )

    all_complete = all(
        by_id.get(str(spec["chain_id"])) is not None
        and by_id[str(spec["chain_id"])].complete
        for spec in ordered_specs
    )
    all_gates_pass = bool(gates) and all(gate["short_chain_gate_pass"] for gate in gates)
    primary_gates = [gate for gate in gates if gate["k"] == 5]
    primary_gate_pass = bool(primary_gates) and all(
        gate["short_chain_gate_pass"] for gate in primary_gates
    )
    if not all_complete:
        status = "conditional_exploratory_incomplete"
    elif all_gates_pass:
        status = "conditional_exploratory_short_chain_gates_passed"
    else:
        status = "conditional_exploratory_gate_failed"
    summary = {
        "schema": SUMMARY_SCHEMA,
        "generated_utc": _utc(),
        "status": status,
        "design": {
            "chain_design": CHAIN_DESIGN,
            "start_type": START_TYPE,
            "start_flag": [START_FLAG, START_FLAG_VALUE],
            "single_start_type": True,
            "cross_initialization_test": CROSS_INITIALIZATION_TEST,
            "independent_seeds_claim": INDEPENDENT_SEEDS_CLAIM,
            "independent_random_streams_claim": INDEPENDENT_RANDOM_STREAMS_CLAIM,
            "seeds": sorted({int(spec["seed"]) for spec in ordered_specs}),
            "start_modes": [
                mode
                for mode in START_MODES
                if any(spec["start"] == mode for spec in ordered_specs)
            ],
            "note": (
                "Per matrix, four distinct seeds use one -I n start type; there "
                "is no cross-initialization comparison, and the short chains are "
                "conditional exploratory only."
            ),
        },
        "upstream_context": {
            "source": "R100",
            "fine_grid_threshold_passed": UPSTREAM_FINE_GRID_THRESHOLD_PASSED,
            "mode": UPSTREAM_MODE,
            "primary_k": PRIMARY_MATRIX_K,
            "sensitivity_k": list(SENSITIVITY_MATRIX_KS),
            "source_script": {
                "filename": R100_SCRIPT.name,
                "sha256": R100_SCRIPT_SHA256,
            },
        },
        "conditional_exploratory": True,
        "primary_matrix_k": PRIMARY_MATRIX_K,
        "sensitivity_matrix_ks": list(SENSITIVITY_MATRIX_KS),
        "all_expected_chains_complete": all_complete,
        "all_short_chain_gates_pass": all_gates_pass,
        "primary_k5_gate_pass": primary_gate_pass,
        "formal_convergence_supported": False,
        "convergence_claim": "not_established_short_chains_conditional_exploratory",
        "claim_limit": (
            "Fine-grid thresholds did not pass; all analyses are conditional "
            "exploratory.  Short-chain engineering diagnostics only.  No formal "
            "convergence, biological cluster, ancestry, or production inference "
            "is established.  The four chains per matrix use four distinct seeds "
            "at one -I n start type; no cross-initialization comparison was made."
        ),
        "thresholds": {
            "mode_fraction_min": MODE_FRACTION_MIN,
            "min_interchain_ari": MIN_INTERCHAIN_ARI,
            "max_coassign_mean_abs_diff": MAX_COASSIGN_MEAN_ABS_DIFF,
            "min_extracted_iterations": MIN_EXTRACTED_ITERATIONS,
            "degenerate_k_values": sorted(DEGENERATE_K_VALUES),
        },
        "counts": {
            "expected_chains": len(ordered_specs),
            "complete_chains": sum(1 for record in by_id.values() if record.complete),
            "failed_or_missing_chains": len(ordered_specs)
            - sum(1 for record in by_id.values() if record.complete),
        },
        "gates": gates,
    }
    return {
        "tables": {
            "chain_summary": (
                [
                    "sg",
                    "k",
                    "role",
                    "seed",
                    "start",
                    "chain_id",
                    "status",
                    "iterations",
                    "mode_k",
                    "mode_fraction",
                    "min_k",
                    "max_k",
                    "distinct_k_values",
                    "representative_k",
                    "degenerate",
                    "complete",
                    "error",
                ],
                chain_rows,
            ),
            "k_distribution": (
                [
                    "sg",
                    "k",
                    "seed",
                    "start",
                    "chain_id",
                    "K",
                    "count",
                    "total",
                    "fraction",
                    "is_mode",
                ],
                k_rows,
            ),
            "individual_labels": (
                [
                    "sg",
                    "k",
                    "seed",
                    "start",
                    "chain_id",
                    "individual_index",
                    "individual",
                    "representative_label",
                    "representative_k",
                ],
                label_rows,
            ),
            "chain_pair_metrics": (
                [
                    "sg",
                    "k1",
                    "k2",
                    "seed1",
                    "seed2",
                    "start1",
                    "start2",
                    "chain1",
                    "chain2",
                    "relation",
                    "ari",
                    "coassign_mean_abs_diff",
                    "coassign_max_abs_diff",
                    "agreement_at_half",
                    "pearson_r",
                ],
                pair_rows,
            ),
            "stability_by_k": (
                [
                    "sg",
                    "k1",
                    "k2",
                    "relation",
                    "n_pairs",
                    "ari_mean",
                    "ari_min",
                    "ari_max",
                    "coassign_mean_abs_mean",
                    "coassign_mean_abs_min",
                    "coassign_mean_abs_max",
                    "agreement_at_half_mean",
                ],
                stability_rows,
            ),
            "cross_k_consensus": (
                [
                    "sg",
                    "k1",
                    "k2",
                    "coassign_mean_abs_diff",
                    "coassign_max_abs_diff",
                    "agreement_at_half",
                    "pearson_r",
                ],
                consensus_rows,
            ),
            "gate_summary": (
                [
                    "sg",
                    "k",
                    "expected_chains",
                    "complete_chains",
                    "missing_or_incomplete",
                    "min_mode_fraction",
                    "min_interchain_ari",
                    "max_coassign_mean_abs_diff",
                    "degenerate_chains",
                    "reasons",
                    "short_chain_gate_pass",
                    "status",
                ],
                gate_rows,
            ),
        },
        "consensus": consensus,
        "summary": summary,
    }


def write_metrics(
    output_root: Path,
    result: Mapping[str, Any],
    *,
    source_provenance_sha256: str,
    r100_summary: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    metrics_dir = Path(output_root) / "metrics"
    _mkdir_exclusive(metrics_dir)
    written: dict[str, str] = {}
    for name, (columns, rows) in result["tables"].items():
        path = metrics_dir / f"{name}.tsv"
        _write_exclusive(path, _tsv_text(columns, rows))
        written[name] = str(path)
    for (sg, k), (names, matrix, count) in result["consensus"].items():
        path = metrics_dir / f"consensus_{sg}_k{k}.csv"
        _write_exclusive(path, _csv_matrix_text(names, matrix))
        written[f"consensus_{sg}_k{k}"] = str(path)
    summary = dict(result["summary"])
    summary["source_provenance_sha256"] = source_provenance_sha256
    if r100_summary is not None:
        summary["r100_summary"] = dict(r100_summary)
        summary["r100_diagnostics"] = dict(r100_summary["diagnostics"])
        summary["upstream_context"]["old_gate_pass"] = False
        summary["upstream_context"]["formal_all"] = False
        summary["upstream_context"]["r100_summary_sha256"] = r100_summary["sha256"]
    summary["output_root"] = str(output_root)
    summary["metric_files"] = written
    summary_path = metrics_dir / "summary.json"
    _write_exclusive(summary_path, _json_text(summary))
    written["summary"] = str(summary_path)
    return summary


# ---------------------------------------------------------------------------
# Manifest and command table


def _commands_rows(specs: Sequence[Mapping[str, Any]]) -> list[list[Any]]:
    rows: list[list[Any]] = []
    for spec in specs:
        for stage, argv_key in (
            ("mcmc", "chain_argv"),
            ("meancoincidence", "mean_argv"),
            ("maxstate", "maxstate_argv"),
        ):
            rows.append(
                [
                    spec["chain_id"],
                    spec["sg"],
                    spec["k"],
                    spec["seed"],
                    spec["start"],
                    stage,
                    json.dumps(list(spec[argv_key]), separators=(",", ":")),
                ]
            )
    return rows


def _manifest_payload(
    *,
    matrix_set: Mapping[str, Any],
    matrix_entries: Mapping[tuple[str, int], MatrixEntry],
    specs: Sequence[Mapping[str, Any]],
    r92_identity: Mapping[str, Any],
    fs_identity: Mapping[str, Any],
    seeds: Sequence[int],
    burnin: int,
    samples: int,
    thin: int,
    timeout: float,
) -> dict[str, Any]:
    return {
        "schema": MANIFEST_SCHEMA,
        "created_utc": _utc(),
        "output_root": str(OUT_ROOT),
        "status": "prepared",
        "fixed_matrix_set": {
            "schema": matrix_set["schema"],
            "source_root": matrix_set["source_root"],
            "combine_root": matrix_set["combine_root"],
            "provenance_sha256": matrix_set["provenance_sha256"],
            "r100_source": matrix_set["r100_source"],
            "r100_summary": matrix_set["r100_summary"],
            "upstream": matrix_set["upstream"],
            "matrix_provenance": [
                matrix_set["provenance"][(sg, k)]
                for k in K_VALUES
                for sg in SG_ORDER
            ],
        },
        "r92_identity": {
            "path": r92_identity["path"],
            "sha256": r92_identity["sha256"],
            "donor_order": r92_identity["ids"],
        },
        "fs_identity": {
            "path": fs_identity["path"],
            "sha256": fs_identity["sha256"],
        },
        "r100_diagnostics": matrix_set["r100_diagnostics"],
        "parameters": {
            "subgenomes": list(SG_ORDER),
            "k_values": list(K_VALUES),
            "main_k": PRIMARY_MATRIX_K,
            "sensitivity_k": list(SENSITIVITY_MATRIX_KS),
            "upstream_mode": UPSTREAM_MODE,
            "fine_grid_threshold_passed": UPSTREAM_FINE_GRID_THRESHOLD_PASSED,
            "chain_design": CHAIN_DESIGN,
            "start_type": START_TYPE,
            "start_flag": [START_FLAG, START_FLAG_VALUE],
            "single_start_type": True,
            "cross_initialization_test": CROSS_INITIALIZATION_TEST,
            "independent_seeds_claim": INDEPENDENT_SEEDS_CLAIM,
            "independent_random_streams_claim": INDEPENDENT_RANDOM_STREAMS_CLAIM,
            "seeds": list(seeds),
            "start_modes": list(START_MODES),
            "burnin": burnin,
            "samples": samples,
            "thin": thin,
            "timeout_seconds": timeout,
            "single_core": True,
            "serial": True,
            "address_space_bytes": MAX_ADDRESS_SPACE_BYTES,
            "thread_env": dict(THREAD_ENV),
        },
        "matrices": [
            {
                "sg": entry.sg,
                "k": entry.k,
                "role": entry.role,
                "path": str(entry.path),
                "sha256": entry.sha256,
                "cfactor": entry.cfactor,
                "row_sum_min": min(entry.row_sums),
                "row_sum_max": max(entry.row_sums),
            }
            for entry in (
                matrix_entries[(sg, k)]
                for k in K_VALUES
                for sg in SG_ORDER
            )
        ],
        "chains": [
            {
                "chain_id": spec["chain_id"],
                "sg": spec["sg"],
                "k": spec["k"],
                "role": spec["role"],
                "seed": spec["seed"],
                "start": spec["start"],
                "start_type": spec["start_type"],
                "chain_design": CHAIN_DESIGN,
                "single_start_type": True,
                "cross_initialization_test": CROSS_INITIALIZATION_TEST,
                "independent_seeds_claim": INDEPENDENT_SEEDS_CLAIM,
                "independent_random_streams_claim": INDEPENDENT_RANDOM_STREAMS_CLAIM,
                "matrix_path": spec["matrix_path"],
                "matrix_sha256": spec["matrix_sha256"],
                "cfactor": spec["cfactor"],
                "chain_dir": str(spec["chain_dir"]),
                "mcmc_xml": str(spec["mcmc_xml"]),
                "meancoincidence_csv": str(spec["mean_csv"]),
                "maxstate": str(spec["maxstate"]),
                "chain_argv": list(spec["chain_argv"]),
                "mean_argv": list(spec["mean_argv"]),
                "maxstate_argv": list(spec["maxstate_argv"]),
            }
            for spec in specs
        ],
        "interface": INTERFACE_TEXT,
        "claim_limit": (
            "Fine-grid thresholds did not pass; this is conditional exploratory "
            "work only, with matrix k=5 primary and k=10/20 sensitivity.  Short "
            "engineering chains do not establish convergence, a biological "
            "cluster, ancestry, or a production claim.  The four chains per "
            "matrix use four distinct seeds at one -I n start type; no "
            "cross-initialization comparison was made."
        ),
    }


# ---------------------------------------------------------------------------
# Commands


def _prepare(args: argparse.Namespace) -> tuple[
    dict[str, Any],
    dict[str, Any],
    dict[str, Any],
    list[dict[str, Any]],
]:
    seeds = parse_seeds(args.seeds)
    if args.burnin < 0 or args.samples <= 0 or args.thin <= 0:
        raise Refusal("burnin must be >=0 and samples/thin must be >0")
    if not math.isfinite(args.timeout) or args.timeout <= 0.0:
        raise Refusal("timeout must be finite and positive")
    matrix_set = load_fixed_matrices()
    r92_identity = verify_r92_identity(Path(args.r92_ids))
    fs_identity = verify_installed_fs()
    specs = build_chain_specs(
        matrix_set["entries"],
        output_root=OUT_ROOT,
        seeds=seeds,
        burnin=args.burnin,
        samples=args.samples,
        thin=args.thin,
    )
    return matrix_set, r92_identity, fs_identity, specs


def _check_payload(
    matrix_set: Mapping[str, Any],
    r92_identity: Mapping[str, Any],
    fs_identity: Mapping[str, Any],
    specs: Sequence[Mapping[str, Any]],
    args: argparse.Namespace,
) -> dict[str, Any]:
    first = specs[0]
    return {
        "schema": MANIFEST_SCHEMA,
        "status": "ready_no_fs_executed",
        "output_root": str(OUT_ROOT),
        "output_root_exists": OUT_ROOT.exists() or OUT_ROOT.is_symlink(),
        "fixed_matrix_set": {
            "schema": matrix_set["schema"],
            "source_root": matrix_set["source_root"],
            "combine_root": matrix_set["combine_root"],
            "provenance_sha256": matrix_set["provenance_sha256"],
            "r100_source": matrix_set["r100_source"],
            "r100_summary": matrix_set["r100_summary"],
            "upstream": matrix_set["upstream"],
            "matrix_provenance": [
                matrix_set["provenance"][(sg, k)]
                for k in K_VALUES
                for sg in SG_ORDER
            ],
        },
        "r100_diagnostics": matrix_set["r100_diagnostics"],
        "matrices": [
            {
                "sg": entry.sg,
                "k": entry.k,
                "role": entry.role,
                "path": str(entry.path),
                "sha256": entry.sha256,
                "cfactor": entry.cfactor,
                "row_sum_min": min(entry.row_sums),
                "row_sum_max": max(entry.row_sums),
            }
            for entry in (
                matrix_set["entries"][(sg, k)]
                for k in K_VALUES
                for sg in SG_ORDER
            )
        ],
        "r92_identity": {
            "path": r92_identity["path"],
            "sha256": r92_identity["sha256"],
            "donor_order": r92_identity["ids"],
        },
        "fs_identity": {
            "path": fs_identity["path"],
            "sha256": fs_identity["sha256"],
        },
        "parameters": {
            "seeds": list(parse_seeds(args.seeds)),
            "matrix_k_values": list(K_VALUES),
            "primary_k": PRIMARY_MATRIX_K,
            "sensitivity_k": list(SENSITIVITY_MATRIX_KS),
            "upstream_mode": UPSTREAM_MODE,
            "chain_design": CHAIN_DESIGN,
            "start_type": START_TYPE,
            "start_flag": [START_FLAG, START_FLAG_VALUE],
            "single_start_type": True,
            "cross_initialization_test": CROSS_INITIALIZATION_TEST,
            "independent_seeds_claim": INDEPENDENT_SEEDS_CLAIM,
            "independent_random_streams_claim": INDEPENDENT_RANDOM_STREAMS_CLAIM,
            "burnin": args.burnin,
            "samples": args.samples,
            "thin": args.thin,
            "timeout_seconds": args.timeout,
            "single_core": True,
            "serial": True,
        },
        "plan": {
            "chain_count": len(specs),
            "stage_count": len(specs) * 3,
            "chain_order": "k=5,10,20 then A,B,D then four seeds; single kn start",
            "chains": [
                {
                    "chain_id": spec["chain_id"],
                    "sg": spec["sg"],
                    "k": spec["k"],
                    "role": spec["role"],
                    "seed": spec["seed"],
                    "start": spec["start"],
                }
                for spec in specs
            ],
        },
        "examples": {
            "chain_argv": list(first["chain_argv"]),
            "meancoincidence_argv": list(first["mean_argv"]),
            "maxstate_argv": list(first["maxstate_argv"]),
        },
        "interface": INTERFACE_TEXT,
        "gates": {
            "mode_fraction_min": MODE_FRACTION_MIN,
            "min_interchain_ari": MIN_INTERCHAIN_ARI,
            "max_coassign_mean_abs_diff": MAX_COASSIGN_MEAN_ABS_DIFF,
            "min_extracted_iterations": MIN_EXTRACTED_ITERATIONS,
            "degenerate_k_values": sorted(DEGENERATE_K_VALUES),
        },
        "claim_limit": (
            "Read-only check.  Fine-grid thresholds did not pass; all downstream "
            "R101 work is conditional exploratory.  Matrix k=5 is primary and "
            "k=10/20 are sensitivity analyses.  No fineSTRUCTURE, ChromoPainter, "
            "genotype, chr6/7, or protected-sample read is performed here, and "
            "short chains do not establish convergence or a biological claim.  "
            "The four chains per matrix use four distinct seeds at one -I n "
            "start type; there is no cross-initialization comparison."
        ),
        "upstream_context": matrix_set["upstream"],
    }


def _run(args: argparse.Namespace) -> int:
    if not args.execute:
        raise Refusal("Real fineSTRUCTURE execution requires the explicit --execute flag")
    matrix_set, r92_identity, fs_identity, specs = _prepare(args)
    if OUT_ROOT.exists() or OUT_ROOT.is_symlink():
        raise Refusal(f"Refusing to reuse existing output root: {OUT_ROOT}")

    def runtime_guard() -> None:
        verify_fixed_inputs(
            r92_path=Path(args.r92_ids),
            expected_provenance_sha256=matrix_set["provenance_sha256"],
        )

    parent = _assert_real_dir(OUT_ROOT.parent, "output root parent")
    if not _is_under(OUT_ROOT, parent):
        raise Refusal("Output root is not inside the verified run parent")
    _mkdir_exclusive(OUT_ROOT)
    manifest = _manifest_payload(
        matrix_set=matrix_set,
        matrix_entries=matrix_set["entries"],
        specs=specs,
        r92_identity=r92_identity,
        fs_identity=fs_identity,
        seeds=parse_seeds(args.seeds),
        burnin=args.burnin,
        samples=args.samples,
        thin=args.thin,
        timeout=args.timeout,
    )
    _write_exclusive(OUT_ROOT / "manifest.json", _json_text(manifest))
    commands_columns = ["chain_id", "sg", "k", "seed", "start", "stage", "argv_json"]
    _write_exclusive(
        OUT_ROOT / "commands.tsv",
        _tsv_text(commands_columns, _commands_rows(specs)),
    )
    records: list[ChainRecord] = []
    for spec in specs:
        record, _status = execute_chain(
            spec,
            timeout=args.timeout,
            validate_inputs=runtime_guard,
        )
        records.append(record)
    runtime_guard()
    result = summarize_records(records, specs)
    summary = write_metrics(
        OUT_ROOT,
        result,
        source_provenance_sha256=matrix_set["provenance_sha256"],
        r100_summary=matrix_set["r100_summary"],
    )
    print(
        json.dumps(
            {
                "status": summary["status"],
                "summary": str(OUT_ROOT / "metrics" / "summary.json"),
                "complete_chains": summary["counts"]["complete_chains"],
                "expected_chains": summary["counts"]["expected_chains"],
                "primary_k5_gate_pass": summary["primary_k5_gate_pass"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name in ("check", "run"):
        sub = subparsers.add_parser(name)
        sub.add_argument("--r92-ids", type=Path, default=R92_IDS)
        sub.add_argument("--seeds", default=",".join(str(seed) for seed in DEFAULT_SEEDS))
        sub.add_argument("--burnin", type=int, default=DEFAULT_BURNIN)
        sub.add_argument("--samples", type=int, default=DEFAULT_SAMPLES)
        sub.add_argument("--thin", type=int, default=DEFAULT_THIN)
        sub.add_argument("--timeout", type=float, default=DEFAULT_TIMEOUT_SECONDS)
        if name == "run":
            sub.add_argument("--execute", action="store_true")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "check":
            matrix_set, r92_identity, fs_identity, specs = _prepare(args)
            payload = _check_payload(
                matrix_set,
                r92_identity,
                fs_identity,
                specs,
                args,
            )
            print(json.dumps(payload, indent=2, sort_keys=True))
            return 0
        if args.command == "run":
            return _run(args)
        raise Refusal("Unknown command")
    except (Refusal, FileExistsError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
