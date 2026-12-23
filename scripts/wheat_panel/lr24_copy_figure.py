#!/usr/bin/env python3
"""R102b conditional Lr24 directed copying profiles.

The three real 24 x 24 matrices are the R100 `lr24_c_v1` combined
`combine.chunkcounts.out` matrices at k = 5.  Each matrix row is a recipient
and each column is a donor.  Rows are normalized by their raw chunk-count row
sum; the diagonal stays gray.  The panels share fixed sample order and a
common, explicitly clipped color scale.  A supplementary figure and TSV
describe the R100 c estimates and actual >= 20-block recipient counts at
k = 5/10/20.

This module reads R100 matrices only.  It never runs ChromoPainter, never runs
fineSTRUCTURE, and never infers ancestry or clusters.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import stat
import sys
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import Normalize

ANALYSIS_STEP = "R102b"
FORMAT = "wheat_cp_lr24_copy_fig_v2"
OUTPUT_FORMAT = "wheat_cp_lr24_copy_fig_v2_output_summary"
DEFAULT_R100_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/lr24_c_v1"
)
DEFAULT_OUTPUT_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/lr24_copy_fig_v2"
)
PRIOR_V1_OUTPUT_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/lr24_copy_fig_v1"
)
DEFAULT_R92_IDS = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/oob_inputs_v1/chr1A/donors.ids"
)
R100_RUNNER = Path(
    "/data/home/tusr1/git/script/scripts/wheat_panel/lr24_c.py"
)
R92_IDS_SHA256 = "bcb2498a1daf759063ba2844658f7527889cf0548f2e856e00b271c14bea08e7"
SG_NAMES = ("A", "B", "D")
KS = (5, 10, 20)
PRIMARY_K = 5
SG_WINDOWS = {
    "A": ("chr1A", "chr2A", "chr3A", "chr4A", "chr5A"),
    "B": ("chr1B", "chr2B", "chr3B", "chr4B", "chr5B"),
    "D": ("chr1D", "chr2D", "chr3D", "chr4D", "chr5D"),
}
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
EXPECTED_DONOR_SET = frozenset(EXPECTED_DONORS)

COUNT_TOLERANCE = 1e-6
COMBINE_SUM_TOLERANCE = 1e-5
C_TOLERANCE = 1e-5
OLD_BLOCK_FLOOR = 20
MAIN_K = 5
MAIN_VMAX_PERCENT = 15.0
MAIN_COLOR_MAP = "viridis"
DIAGONAL_COLOR = "#bdbdbd"
STYLE_TITLE = 16.0
STYLE_SUBTITLE = 9.5
STYLE_AXIS_TITLE = 11.0
STYLE_PANEL_TITLE = 9.6
STYLE_AXIS_LABEL = 9.0
STYLE_TICK = 6.3
STYLE_FOOTER = 7.8
PALETTE = {"A": "#0072B2", "B": "#D55E00", "D": "#009E73"}
OUTPUT_FILES = (
    "lr24_copy_figure.pdf",
    "lr24_copy_figure.png",
    "lr24_k_sensitivity.pdf",
    "lr24_k_sensitivity.png",
    "recipient_donor_k5.tsv",
    "k_sensitivity.tsv",
    "README.md",
    "summary.json",
)


class CopyFigureError(RuntimeError):
    """Raised when an R102b input, validation, or output contract is violated."""


def _fail(message: str) -> None:
    raise CopyFigureError(message)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(Path(path).read_bytes())


def _real_file(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_absolute():
        _fail(f"{label} must be absolute: {path}")
    if path.is_symlink():
        _fail(f"{label} is a symlink: {path}")
    if path.resolve(strict=True) != path:
        _fail(f"{label} resolves through a symlink: {path}")
    if not path.is_file():
        _fail(f"{label} is not a real regular file: {path}")
    return path


def _real_dir(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_absolute():
        _fail(f"{label} must be absolute: {path}")
    if path.is_symlink():
        _fail(f"{label} is a symlink: {path}")
    if path.resolve(strict=True) != path:
        _fail(f"{label} resolves through a symlink: {path}")
    if not path.is_dir():
        _fail(f"{label} is not a real directory: {path}")
    return path


def _assert_fresh_output_root(path: Path) -> None:
    path = Path(path)
    if not path.is_absolute():
        _fail(f"output root must be absolute: {path}")
    if os.path.lexists(path):
        _fail(f"output root must be fresh/absent: {path}")
    if path.is_symlink():
        _fail(f"output root must not be a symlink: {path}")
    if path.parent.resolve(strict=True) != path.parent:
        _fail(f"output root parent resolves through a symlink: {path.parent}")


def _write_exclusive(path: Path, data: bytes) -> None:
    if os.path.lexists(path):
        _fail(f"output file already exists: {path}")
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
    try:
        os.fchmod(fd, 0o600)
        view = memoryview(data)
        while view:
            written = os.write(fd, view)
            if written <= 0:
                raise OSError(f"short write: {path}")
            view = view[written:]
        os.fsync(fd)
    finally:
        os.close(fd)


def _finite_float(value: Any, label: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise CopyFigureError(f"{label} is not numeric: {value!r}") from exc
    if not math.isfinite(number):
        _fail(f"{label} is not finite")
    return number


def load_r92_ids(path: Path = DEFAULT_R92_IDS) -> tuple[str, ...]:
    """Read and pin the exact frozen R92 24-person order."""
    path = _real_file(path, "R92 donor IDs")
    data = path.read_bytes()
    actual_sha = _sha256_bytes(data)
    if actual_sha != R92_IDS_SHA256:
        _fail(
            f"R92 donor IDs SHA-256 differs: {actual_sha} != {R92_IDS_SHA256}"
        )
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CopyFigureError("R92 donor IDs are not UTF-8") from exc
    donors_list: list[str] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        fields = line.split()
        if len(fields) != 3 or fields[0] != fields[1] or fields[2] != "1":
            _fail(f"R92 donor IDs line {line_number} has an unexpected format")
        donors_list.append(fields[0])
    donors = tuple(donors_list)
    if len(donors) != 24:
        _fail(f"R92 donor IDs must contain exactly 24 rows; got {len(donors)}")
    if donors != EXPECTED_DONORS:
        _fail("R92 donor ID order differs from the frozen LR24 order")
    if len(set(donors)) != 24:
        _fail("R92 donor IDs are not 24 distinct labels")
    return donors


def _matrix_tokens(line: str, label: str) -> list[str]:
    fields = line.split("\t")
    if len(fields) != 1:
        return [field.strip() for field in fields]
    return line.split()


def _parse_optional_cfactor(
    lines: Sequence[str], label: str
) -> tuple[float | None, int]:
    c_factor: float | None = None
    index = 0
    while index < len(lines) and lines[index].startswith("#"):
        line = lines[index].strip()
        if line:
            fields = line.split()
            if len(fields) == 2 and fields[0] == "#Cfactor":
                value = _finite_float(fields[1], f"{label} #Cfactor")
                if value <= 0.0:
                    _fail(f"{label} #Cfactor must be positive")
                c_factor = value
        index += 1
    return c_factor, index


def parse_chunkcounts(
    path: Path, label: str, expected_donors: Sequence[str] = EXPECTED_DONORS
) -> dict[str, Any]:
    """Parse one 24 x 24 CP/combine chunkcounts matrix with strict checks."""
    path = _real_file(path, label)
    lines = path.read_text(encoding="utf-8").splitlines()
    c_factor, header_index = _parse_optional_cfactor(lines, label)
    if header_index >= len(lines):
        _fail(f"{label} lacks a recipient header")
    header = _matrix_tokens(lines[header_index], f"{label} header")
    if len(header) != 25 or header[0] != "Recipient":
        _fail(f"{label} header must be Recipient plus 24 donors")
    donors = tuple(header[1:])
    if donors != tuple(expected_donors):
        _fail(f"{label} donor order differs from fixed R92 order")
    row_lines = lines[header_index + 1 :]
    if len(row_lines) != 24:
        _fail(f"{label} must contain 24 recipient rows; got {len(row_lines)}")
    recipients: list[str] = []
    matrix = np.zeros((24, 24), dtype=float)
    for row_index, line in enumerate(row_lines):
        tokens = _matrix_tokens(line, f"{label} row {row_index + 1}")
        if len(tokens) != 25:
            _fail(f"{label} row {row_index + 1} must have 25 fields")
        recipients.append(tokens[0])
        for column_index, token in enumerate(tokens[1:]):
            value = _finite_float(
                token, f"{label} row {row_index + 1} column {column_index + 1}"
            )
            if value < 0.0:
                _fail(f"{label} contains a negative count")
            matrix[row_index, column_index] = value
    if tuple(recipients) != tuple(expected_donors):
        _fail(f"{label} recipient order differs from fixed R92 order")
    if not np.all(np.isfinite(matrix)):
        _fail(f"{label} contains non-finite counts")
    if np.any(matrix < 0.0):
        _fail(f"{label} contains negative counts")
    if np.any(np.diag(matrix) != 0.0):
        _fail(f"{label} diagonal is not exactly zero")
    row_sums = matrix.sum(axis=1)
    if np.any(~np.isfinite(row_sums)) or np.any(row_sums <= 0.0):
        _fail(f"{label} has a non-positive or non-finite row sum")
    return {
        "path": str(path),
        "bytes": path.stat().st_size,
        "sha256": _sha256_bytes(path.read_bytes()),
        "matrix": matrix,
        "row_sums": row_sums,
        "recipients": tuple(recipients),
        "donors": donors,
        "c_factor": c_factor,
    }


def parse_regionchunkcounts(
    path: Path, label: str, expected_donors: Sequence[str] = EXPECTED_DONORS
) -> dict[str, Any]:
    """Parse 24x24 region-chunk values plus the per-recipient block counts."""
    path = _real_file(path, label)
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        _fail(f"{label} is empty")
    header = _matrix_tokens(lines[0], f"{label} header")
    if len(header) != 26 or header[:2] != ["Recipient", "num.regions"]:
        _fail(f"{label} header must be Recipient, num.regions, and 24 donors")
    if tuple(header[2:]) != tuple(expected_donors):
        _fail(f"{label} donor order differs from fixed R92 order")
    if len(lines) != 25:
        _fail(f"{label} must contain 24 recipient rows")
    recipients: list[str] = []
    blocks = np.zeros((24,), dtype=int)
    values = np.zeros((24, 24), dtype=float)
    for row_index, line in enumerate(lines[1:]):
        tokens = _matrix_tokens(line, f"{label} row {row_index + 1}")
        if len(tokens) != 26:
            _fail(f"{label} row {row_index + 1} must have 26 fields")
        recipients.append(tokens[0])
        try:
            block_count = int(tokens[1])
        except ValueError as exc:
            raise CopyFigureError(
                f"{label} row {row_index + 1} num.regions is not an integer"
            ) from exc
        if block_count < 0:
            _fail(f"{label} row {row_index + 1} num.regions is negative")
        blocks[row_index] = block_count
        for column_index, token in enumerate(tokens[2:]):
            value = _finite_float(
                token, f"{label} row {row_index + 1} column {column_index + 1}"
            )
            if value < 0.0:
                _fail(f"{label} contains a negative region-chunk value")
            values[row_index, column_index] = value
    if tuple(recipients) != tuple(expected_donors):
        _fail(f"{label} recipient order differs from fixed R92 order")
    if np.any(np.diag(values) != 0.0):
        _fail(f"{label} region-chunk diagonal is not exactly zero")
    if np.any(values < 0.0) or not np.all(np.isfinite(values)):
        _fail(f"{label} region-chunk values are invalid")
    return {
        "path": str(path),
        "bytes": path.stat().st_size,
        "sha256": _sha256_bytes(path.read_bytes()),
        "blocks": blocks,
        "values": values,
        "recipients": tuple(recipients),
        "donors": tuple(header[2:]),
    }


def _load_status(path: Path, label: str) -> dict[str, Any]:
    path = _real_file(path, label)
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise CopyFigureError(f"{label} status is unreadable") from exc
    if not isinstance(value, dict):
        _fail(f"{label} status is not an object")
    return value


def _expected_cell_ids() -> set[str]:
    return {
        f"{window}_k{k}"
        for sg in SG_NAMES
        for window in SG_WINDOWS[sg]
        for k in KS
    }


def _expected_combine_ids() -> set[str]:
    return {f"sg{sg}_k{k}" for sg in SG_NAMES for k in KS}


def _validate_status_common(
    status: Mapping[str, Any],
    label: str,
    expected_k: int,
    runner_sha256: str,
) -> None:
    if status.get("status") != "VALIDATED" or status.get("validated") is not True:
        _fail(f"{label} is not VALIDATED")
    if status.get("exit") != 0:
        _fail(f"{label} exit is not zero")
    if status.get("k") != expected_k:
        _fail(f"{label} k differs")
    if status.get("parameter_mode") != "conditional_exploratory":
        _fail(f"{label} parameter_mode is not conditional_exploratory")
    if status.get("primary_k") != PRIMARY_K:
        _fail(f"{label} primary_k is not 5")
    if status.get("single_core") is not True:
        _fail(f"{label} single_core is not true")
    if status.get("runner_sha256") != runner_sha256:
        _fail(f"{label} runner SHA differs")


def validate_r100(
    r100_root: Path = DEFAULT_R100_ROOT,
    r92_ids_path: Path = DEFAULT_R92_IDS,
) -> dict[str, Any]:
    """Validate all R100 completion, identity, count, and diagnostic rules."""
    r100_root = Path(r100_root)
    if not r100_root.is_absolute():
        _fail("R100 root must be absolute")
    if r100_root.is_symlink() or r100_root.resolve(strict=True) != r100_root:
        _fail(f"R100 root is a symlink or resolves through one: {r100_root}")
    if not r100_root.is_dir():
        _fail(f"R100 root is not a directory: {r100_root}")

    donors = load_r92_ids(r92_ids_path)
    runner_sha256 = _sha256_file(R100_RUNNER)
    summary_path = _real_file(r100_root / "summary.json", "R100 summary")
    diagnostics_path = _real_file(
        r100_root / "diagnostics.tsv", "R100 diagnostics"
    )
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    if summary.get("analysis_step") != "R100":
        _fail("R100 summary analysis_step differs")
    if summary.get("status") != "COMPLETED":
        _fail("R100 summary is not COMPLETED")
    if summary.get("completed_cp_cells") != 45 or summary.get(
        "validated_cp_cells"
    ) != 45:
        _fail("R100 does not have 45/45 validated CP cells")
    if summary.get("completed_combines") != 9 or summary.get(
        "validated_combines"
    ) != 9:
        _fail("R100 does not have 9/9 validated combines")
    if summary.get("exploratory_primary_k") != PRIMARY_K:
        _fail("R100 exploratory primary k is not 5")
    if summary.get("formal_all") is not False or summary.get("old_gate_pass") is not False:
        _fail("R100 is not conditional exploratory")
    if summary.get("script", {}).get("sha256") != runner_sha256:
        _fail("R100 summary runner SHA differs from the loaded R100 source")

    cell_dir = _real_dir(r100_root / "cells", "R100 cells directory")
    combine_dir = _real_dir(r100_root / "combine", "R100 combine directory")
    if not cell_dir.is_dir() or not combine_dir.is_dir():
        _fail("R100 cells/combine are not directories")

    cell_status_paths = sorted(cell_dir.glob("*/status.json"))
    combine_status_paths = sorted(combine_dir.glob("*/status.json"))
    if {path.parent.name for path in cell_status_paths} != _expected_cell_ids():
        _fail("R100 cell status set differs from the 45 expected cell IDs")
    if {path.parent.name for path in combine_status_paths} != _expected_combine_ids():
        _fail("R100 combine status set differs from the 9 expected combine IDs")
    if len(cell_status_paths) != 45 or len(combine_status_paths) != 9:
        _fail("R100 status-file count is not 45 + 9")

    cell_statuses = {
        path.parent.name: _load_status(path, f"R100 cell {path.parent.name}")
        for path in cell_status_paths
    }
    combine_statuses = {
        path.parent.name: _load_status(path, f"R100 combine {path.parent.name}")
        for path in combine_status_paths
    }
    for cell_id, status in cell_statuses.items():
        _validate_status_common(
            status,
            f"R100 cell {cell_id}",
            int(cell_id.rsplit("_k", 1)[1]),
            runner_sha256,
        )
        if status.get("kind") != "cp_k":
            _fail(f"R100 cell {cell_id} kind is not cp_k")
    for combine_id, status in combine_statuses.items():
        _validate_status_common(
            status,
            f"R100 combine {combine_id}",
            int(combine_id.rsplit("_k", 1)[1]),
            runner_sha256,
        )
        sg = combine_id[2:3]
        if status.get("sg") != sg or status.get("combine_id") != combine_id:
            _fail(f"R100 combine {combine_id} SG/identity differs")
        if status.get("kind") != "combine":
            _fail(f"R100 combine {combine_id} kind is not combine")

    with diagnostics_path.open(encoding="utf-8", newline="") as handle:
        diagnostics = list(csv.DictReader(handle, delimiter="\t"))
    if len(diagnostics) != 9:
        _fail(f"R100 diagnostics must contain 9 rows; got {len(diagnostics)}")
    diag_by_key: dict[tuple[str, int], dict[str, str]] = {}
    for row in diagnostics:
        try:
            key = (row["sg"], int(row["k"]))
        except (KeyError, ValueError) as exc:
            raise CopyFigureError("R100 diagnostics has an invalid SG/k key") from exc
        if key in diag_by_key:
            _fail(f"R100 diagnostics has a duplicate key {key}")
        diag_by_key[key] = row
    if set(diag_by_key) != {(sg, k) for sg in SG_NAMES for k in KS}:
        _fail("R100 diagnostics keys differ from the 9 SG x k pairs")

    combine_data: dict[tuple[str, int], dict[str, Any]] = {}
    combine_paths: dict[str, dict[str, Any]] = {}
    matrix_files: dict[str, dict[str, Any]] = {}
    for sg in SG_NAMES:
        for k in KS:
            combine_id = f"sg{sg}_k{k}"
            prefix = combine_dir / combine_id / "combine"
            chunk_path = _real_file(
                Path(str(prefix) + ".chunkcounts.out"),
                f"R100 combine {combine_id} chunkcounts",
            )
            parsed = parse_chunkcounts(chunk_path, f"R100 combine {combine_id}")
            if parsed["c_factor"] is None:
                _fail(f"R100 combine {combine_id} chunkcounts lacks #Cfactor")
            parsed["c_factor"] = float(parsed["c_factor"])
            status = combine_statuses[combine_id]
            parsed_status = status.get("parsed", {})
            c_log = parsed_status.get("c_log")
            c_factor_status = parsed_status.get("c_factor")
            if c_log is None or c_factor_status is None:
                _fail(f"R100 combine {combine_id} status lacks c values")
            c_log = _finite_float(c_log, f"R100 combine {combine_id} c_log")
            c_factor_status = _finite_float(
                c_factor_status, f"R100 combine {combine_id} c_factor"
            )
            if not (
                c_log > 0.0
                and parsed["c_factor"] > 0.0
                and abs(c_log - parsed["c_factor"]) <= C_TOLERANCE
                and abs(c_factor_status - parsed["c_factor"]) <= C_TOLERANCE
            ):
                _fail(f"R100 combine {combine_id} c values disagree")
            if (
                parsed_status.get("c_valid") is not True
                or parsed_status.get("c_positive_finite") is not True
                or parsed_status.get("warnings")
            ):
                _fail(f"R100 combine {combine_id} c status is not clean")
            diag = diag_by_key[(sg, k)]
            if diag.get("parameter_mode") != "conditional_exploratory":
                _fail(f"R100 diagnostics {sg} k{k} mode differs")
            if diag.get("primary_k") != str(PRIMARY_K):
                _fail(f"R100 diagnostics {sg} k{k} primary k differs")
            if diag.get("windows_complete") != "5" or diag.get("recipients") != "24":
                _fail(f"R100 diagnostics {sg} k{k} windows/recipients differ")
            if float(diag["c_log"]) != c_log or float(diag["c_factor"]) != parsed[
                "c_factor"
            ]:
                _fail(f"R100 diagnostics {sg} k{k} c values differ")
            if diag.get("warning_count") != "0" or diag.get("c_valid") != "true":
                _fail(f"R100 diagnostics {sg} k{k} warning/c validity differs")
            if abs(float(diag["c_log"]) - float(diag["c_factor"])) > C_TOLERANCE:
                _fail(f"R100 diagnostics {sg} k{k} c log/factor differ")
            if diag.get("combine_status_sha256") != _sha256_file(
                combine_dir / combine_id / "status.json"
            ):
                _fail(f"R100 diagnostics {sg} k{k} does not bind actual status")
            combine_data[(sg, k)] = {
                "matrix": parsed["matrix"],
                "row_sums": parsed["row_sums"],
                "c_factor": parsed["c_factor"],
                "c_log": c_log,
                "status": status,
                "chunkcounts": parsed,
            }
            combine_paths[f"{sg}_k{k}"] = {
                "path": parsed["path"],
                "bytes": parsed["bytes"],
                "sha256": parsed["sha256"],
            }
            matrix_files[f"{sg}_k{k}"] = {
                "path": parsed["path"],
                "bytes": parsed["bytes"],
                "sha256": parsed["sha256"],
            }

    cell_chunks: dict[str, dict[str, Any]] = {}
    cell_regions: dict[str, dict[str, Any]] = {}
    max_window_count_diff = 0.0
    for sg in SG_NAMES:
        for window in SG_WINDOWS[sg]:
            for k in KS:
                cell_id = f"{window}_k{k}"
                prefix = cell_dir / cell_id / "run"
                chunk_path = _real_file(
                    Path(str(prefix) + ".chunkcounts.out"),
                    f"R100 cell {cell_id} chunkcounts",
                )
                cell_chunks[cell_id] = parse_chunkcounts(
                    chunk_path, f"R100 cell {cell_id}", expected_donors=donors
                )
                region_path = _real_file(
                    Path(str(prefix) + ".regionchunkcounts.out"),
                    f"R100 cell {cell_id} regionchunkcounts",
                )
                cell_regions[cell_id] = parse_regionchunkcounts(
                    region_path, f"R100 cell {cell_id}", expected_donors=donors
                )
                if diag_by_key[(sg, k)].get("windows_complete") != "5":
                    _fail(f"R100 cell {cell_id} diagnostics windows differ")
            for recipient_index, recipient in enumerate(donors):
                values = [
                    float(cell_chunks[f"{window}_k{k}"]["row_sums"][recipient_index])
                    for k in KS
                ]
                max_window_count_diff = max(
                    max_window_count_diff, max(values) - min(values)
                )
    if max_window_count_diff > COUNT_TOLERANCE:
        _fail(
            "R100 row sums across k differ at a window/recipient: "
            f"{max_window_count_diff}"
        )
    if summary.get("count_consistency", {}).get("consistent") is not True:
        _fail("R100 summary count consistency is not true")
    if (
        abs(
            float(summary.get("count_consistency", {}).get("max_abs_difference", 0.0))
            - max_window_count_diff
        )
        > COUNT_TOLERANCE
    ):
        _fail("R100 summary count-consistency maximum differs from independent check")

    max_combine_chunk_diff = 0.0
    max_combine_region_diff = 0.0
    max_combine_block_diff = 0
    for sg in SG_NAMES:
        for k in KS:
            combine = combine_data[(sg, k)]
            summed_matrix = np.zeros((24, 24), dtype=float)
            summed_regions = np.zeros((24, 24), dtype=float)
            summed_blocks = np.zeros((24,), dtype=int)
            for window in SG_WINDOWS[sg]:
                summed_matrix += cell_chunks[f"{window}_k{k}"]["matrix"]
                summed_regions += cell_regions[f"{window}_k{k}"]["values"]
                summed_blocks += cell_regions[f"{window}_k{k}"]["blocks"]
            max_combine_chunk_diff = max(
                max_combine_chunk_diff,
                float(np.max(np.abs(summed_matrix - combine["matrix"]))),
            )
            combine_region_path = _real_file(
                Path(str(combine_dir / f"sg{sg}_k{k}" / "combine") + ".regionchunkcounts.out"),
                f"R100 combine sg{sg}_k{k} regionchunkcounts",
            )
            combine_regions = parse_regionchunkcounts(
                combine_region_path,
                f"R100 combine sg{sg}_k{k}",
                expected_donors=donors,
            )
            max_combine_region_diff = max(
                max_combine_region_diff,
                float(np.max(np.abs(summed_regions - combine_regions["values"]))),
            )
            max_combine_block_diff = max(
                max_combine_block_diff,
                int(np.max(np.abs(summed_blocks - combine_regions["blocks"]))),
            )
            if int(np.sum(combine_regions["blocks"] >= OLD_BLOCK_FLOOR)) != int(
                diag_by_key[(sg, k)]["recipients_ge20"]
            ):
                _fail(f"R100 diagnostics {sg} k{k} recipients_ge20 differs")
            combine["blocks"] = combine_regions["blocks"]
            combine["region_values"] = combine_regions["values"]
            combine["recipients_ge20"] = int(
                np.sum(combine_regions["blocks"] >= OLD_BLOCK_FLOOR)
            )
            if (
                combine["c_log"] <= 0.0
                or combine["c_factor"] <= 0.0
                or not (
                    float(diag_by_key[(sg, k)]["blocks_min"])
                    == float(np.min(combine["blocks"]))
                )
                or not (
                    float(diag_by_key[(sg, k)]["blocks_max"])
                    == float(np.max(combine["blocks"]))
                )
            ):
                _fail(f"R100 diagnostics {sg} k{k} block summaries differ")
            if diag_by_key[(sg, k)]["all_recipients_ge20"] != "false":
                _fail(f"R100 diagnostics {sg} k{k} all_recipients_ge20 is not false")
            if diag_by_key[(sg, k)]["old_gate_pass"] != "false":
                _fail(f"R100 diagnostics {sg} k{k} old gate unexpectedly passes")
    if max_combine_chunk_diff > COMBINE_SUM_TOLERANCE:
        _fail(
            "R100 combine chunkcounts differ from the sum of their windows: "
            f"{max_combine_chunk_diff}"
        )
    if max_combine_region_diff > COMBINE_SUM_TOLERANCE:
        _fail(
            "R100 combine region chunkcounts differ from the sum of their windows: "
            f"{max_combine_region_diff}"
        )
    if max_combine_block_diff != 0:
        _fail("R100 combine num.regions differ from the sum of their windows")

    if summary.get("old_gate_pass") is not False or summary.get("formal_all") is not False:
        _fail("R100 summary is unexpectedly formal or old-gate passing")
    for sg in SG_NAMES:
        gate = summary.get("sg_gates", {}).get(sg, {})
        if gate.get("parameter_mode") != "conditional_exploratory":
            _fail(f"R100 sg_gates {sg} mode differs")
        if gate.get("primary_k") != PRIMARY_K:
            _fail(f"R100 sg_gates {sg} primary k differs")
        for k in KS:
            diag = diag_by_key[(sg, k)]
            if float(gate.get("c_by_k", {})[str(k)]) != float(diag["c_log"]):
                _fail(f"R100 sg_gates {sg} c_by_k differs")
            if gate.get("recipients_ge20_by_k", {}).get(str(k)) != int(
                diag["recipients_ge20"]
            ):
                _fail(f"R100 sg_gates {sg} recipients_ge20_by_k differs")
            if gate.get("old_gate_pass") is not False:
                _fail(f"R100 sg_gates {sg} old gate unexpectedly passes")

    main_k5 = {}
    for sg in SG_NAMES:
        diag = diag_by_key[(sg, PRIMARY_K)]
        main_k5[sg] = {
            "k": PRIMARY_K,
            "parameter_mode": "conditional_exploratory",
            "c_log": float(diag["c_log"]),
            "c_factor": float(diag["c_factor"]),
            "recipients_ge20": int(diag["recipients_ge20"]),
            "all_recipients_ge20": False,
            "blocks_min": int(float(diag["blocks_min"])),
            "blocks_median": float(diag["blocks_median"]),
            "blocks_max": int(float(diag["blocks_max"])),
            "chunk_count_min": float(diag["chunk_count_min"]),
            "chunk_count_median": float(diag["chunk_count_median"]),
            "chunk_count_max": float(diag["chunk_count_max"]),
            "cross_k_cv": float(diag["cross_k_cv"]),
            "old_gate_pass": False,
        }

    return {
        "donors": donors,
        "r92_ids": {
            "path": str(r92_ids_path),
            "sha256": R92_IDS_SHA256,
            "bytes": Path(r92_ids_path).stat().st_size,
            "rows": len(donors),
            "exact_order": True,
        },
        "r100_root": str(r100_root),
        "r100_runner": {
            "path": str(R100_RUNNER),
            "sha256": runner_sha256,
            "bytes": R100_RUNNER.stat().st_size,
        },
        "r100_summary": {
            "path": str(summary_path),
            "sha256": _sha256_file(summary_path),
            "bytes": summary_path.stat().st_size,
            "status": summary["status"],
            "started_utc": summary.get("started_utc"),
            "finished_utc": summary.get("finished_utc"),
        },
        "diagnostics": {
            "path": str(diagnostics_path),
            "sha256": _sha256_file(diagnostics_path),
            "bytes": diagnostics_path.stat().st_size,
            "rows": [dict(row) for row in diagnostics],
        },
        "completion": {
            "expected_cells": 45,
            "completed_cells": 45,
            "validated_cells": 45,
            "expected_combines": 9,
            "completed_combines": 9,
            "validated_combines": 9,
            "all_status_validated": True,
            "all_exit_zero": True,
            "status_root": str(cell_dir.parent),
        },
        "count_checks": {
            "max_window_row_sum_difference_across_k": max_window_count_diff,
            "max_combine_chunk_sum_difference": max_combine_chunk_diff,
            "max_combine_region_sum_difference": max_combine_region_diff,
            "max_combine_block_difference": max_combine_block_diff,
            "all_diagonals_zero": True,
            "all_values_nonnegative": True,
            "all_values_finite": True,
        },
        "matrices": {
            sg: {
                str(k): {
                    "path": matrix_files[f"{sg}_k{k}"]["path"],
                    "bytes": matrix_files[f"{sg}_k{k}"]["bytes"],
                    "sha256": matrix_files[f"{sg}_k{k}"]["sha256"],
                    "c_log": combine_data[(sg, k)]["c_log"],
                    "c_factor": combine_data[(sg, k)]["c_factor"],
                    "recipients_ge20": combine_data[(sg, k)]["recipients_ge20"],
                }
                for k in KS
            }
            for sg in SG_NAMES
        },
        "combine_data": combine_data,
        "cells": {
            "chunks": cell_chunks,
            "regions": cell_regions,
        },
        "main_k5": main_k5,
    }


def _normalized_main_data(data: Mapping[str, Any]) -> dict[str, Any]:
    arrays: dict[str, np.ndarray] = {}
    per_sg: dict[str, dict[str, Any]] = {}
    global_max = -1.0
    global_max_position: dict[str, str] | None = None
    clipped_total = 0
    for sg in SG_NAMES:
        matrix = np.asarray(data["combine_data"][(sg, MAIN_K)]["matrix"], dtype=float)
        row_sums = matrix.sum(axis=1)
        percentages = 100.0 * matrix / row_sums[:, None]
        arrays[sg] = percentages
        off_diagonal = ~np.eye(24, dtype=bool)
        off_values = percentages[off_diagonal]
        maximum = float(np.max(off_values))
        flat_index = int(np.argmax(np.where(off_diagonal, percentages, -1.0)))
        row_index, column_index = divmod(flat_index, 24)
        clipped = int(np.sum(off_diagonal & (percentages > MAIN_VMAX_PERCENT)))
        clipped_total += clipped
        if maximum > global_max:
            global_max = maximum
            global_max_position = {
                "sg": sg,
                "recipient": EXPECTED_DONORS[row_index],
                "donor": EXPECTED_DONORS[column_index],
                "raw_chunks": float(matrix[row_index, column_index]),
                "row_sum_chunks": float(row_sums[row_index]),
                "row_normalized_percent": maximum,
            }
        per_sg[sg] = {
            "row_count": 24,
            "donor_count": 24,
            "row_sum_min": float(np.min(row_sums)),
            "row_sum_max": float(np.max(row_sums)),
            "off_diagonal_max_percent": maximum,
            "off_diagonal_median_percent": float(np.median(off_values)),
            "clipped_count": clipped,
            "row_sums_percent": [100.0] * 24,
        }
    if global_max_position is None:
        _fail("No off-diagonal maximum was found")
    return {
        "arrays": arrays,
        "per_sg": per_sg,
        "global_max_percent": global_max,
        "global_max_position": global_max_position,
        "clipped_total": clipped_total,
        "clipped_threshold": MAIN_VMAX_PERCENT,
    }


def _configure_style() -> None:
    sns.set_style("white")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.0,
            "axes.titlesize": STYLE_AXIS_TITLE,
            "axes.labelsize": STYLE_AXIS_LABEL,
            "xtick.labelsize": STYLE_TICK,
            "ytick.labelsize": STYLE_TICK,
            "legend.fontsize": 9.0,
            "figure.titlesize": STYLE_TITLE,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 300,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def _save_figure_bytes(fig: plt.Figure) -> tuple[bytes, bytes]:
    pdf = io.BytesIO()
    png = io.BytesIO()
    fig.savefig(
        pdf,
        format="pdf",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    fig.savefig(
        png,
        format="png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    return pdf.getvalue(), png.getvalue()


def build_main_figure(data: Mapping[str, Any]) -> tuple[plt.Figure, dict[str, Any]]:
    """Build the three-panel A/B/D heatmap figure and return its inspection stats."""
    _configure_style()
    main = _normalized_main_data(data)
    donor_labels = list(EXPECTED_DONORS)
    cmap = plt.get_cmap(MAIN_COLOR_MAP).with_extremes(bad=DIAGONAL_COLOR)
    fig, axes = plt.subplots(1, 3, figsize=(18.6, 8.6))
    fig.subplots_adjust(left=0.10, right=0.90, top=0.835, bottom=0.290, wspace=0.12)
    fig.suptitle(
        "LR24 ChromoPainter directed copying profiles at k=5 (conditional exploratory)",
        fontsize=STYLE_TITLE,
        y=0.975,
    )
    fig.text(
        0.5,
        0.934,
        "Rows: recipients; columns: donors. Fixed sample order; each row sums to 100%; gray diagonal.",
        ha="center",
        va="center",
        fontsize=STYLE_SUBTITLE,
    )
    norm = Normalize(vmin=0.0, vmax=MAIN_VMAX_PERCENT, clip=False)
    image = None
    panel_titles: dict[str, str] = {}
    for index, sg in enumerate(SG_NAMES):
        ax = axes[index]
        percentages = main["arrays"][sg]
        masked = np.ma.masked_where(np.eye(24, dtype=bool), percentages)
        image = ax.imshow(
            masked,
            cmap=cmap,
            norm=norm,
            aspect="auto",
            interpolation="nearest",
        )
        passed_text = (
            "passed" if data["main_k5"][sg]["old_gate_pass"] else "not passed"
        )
        panel_title = (
            f"Subgenome {sg} | >=20 actual blocks: "
            f"{data['main_k5'][sg]['recipients_ge20']}/24 | formal gate: {passed_text}"
        )
        panel_titles[sg] = panel_title
        ax.set_title(panel_title, fontsize=STYLE_PANEL_TITLE, pad=8)
        ax.set_xticks(np.arange(24))
        ax.set_xticklabels(donor_labels, rotation=90, ha="center", va="top")
        ax.set_yticks(np.arange(24))
        if index == 0:
            ax.set_yticklabels(donor_labels)
            ax.set_ylabel("Recipient (row)", fontsize=STYLE_AXIS_LABEL, labelpad=9)
        else:
            ax.set_yticklabels([])
        ax.set_xlabel("Donor (column)", fontsize=STYLE_AXIS_LABEL, labelpad=4)
        ax.tick_params(axis="x", pad=2)
        ax.tick_params(axis="y", pad=2)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(0.5)
            spine.set_color("#666666")
    cax = fig.add_axes([0.912, 0.290, 0.012, 0.545])
    colorbar = fig.colorbar(
        image,
        cax=cax,
        extend="max",
        extendfrac="auto",
        ticks=[0, 5, 10, 15],
    )
    colorbar.set_label(
        "Row-normalized chunks (%) - clipped above 15%",
        fontsize=8.5,
        labelpad=8,
    )
    colorbar.ax.tick_params(labelsize=7.5, width=0.5)
    max_info = main["global_max_position"]
    footer_1 = (
        "Conditional exploratory only; 5 windows per subgenome; k=5 primary, "
        "k=10/20 sensitivity. ChromoPainter-only; no fineSTRUCTURE; "
        "not ancestry or clustering."
    )
    footer_2 = (
        "Fixed sample order; gray diagonal; color clipped above "
        f"{MAIN_VMAX_PERCENT:g}%; global maximum "
        f"{main['global_max_percent']:.2f}% at {max_info['sg']} "
        f"recipient {max_info['recipient']}, donor {max_info['donor']}."
    )
    fig.text(0.5, 0.105, footer_1, ha="center", va="center", fontsize=STYLE_FOOTER)
    fig.text(0.5, 0.040, footer_2, ha="center", va="center", fontsize=STYLE_FOOTER)
    return fig, {
        **main,
        "vmin": 0.0,
        "vmax": MAIN_VMAX_PERCENT,
        "cmap": MAIN_COLOR_MAP,
        "donor_count": len(donor_labels),
        "panel_titles": panel_titles,
        "figure_text": {
            "title": (
                "LR24 ChromoPainter directed copying profiles at k=5 "
                "(conditional exploratory)"
            ),
            "footer_1": footer_1,
            "footer_2": footer_2,
            "colorbar_label": "Row-normalized chunks (%) - clipped above 15%",
        },
    }


def build_sensitivity_figure(data: Mapping[str, Any]) -> tuple[plt.Figure, dict[str, Any]]:
    """Build the R100 c and >=20-block recipient k-sensitivity figure."""
    _configure_style()
    diagnostics = data["diagnostics"]["rows"]
    by_key = {(row["sg"], int(row["k"])): row for row in diagnostics}
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.80, bottom=0.26, wspace=0.28)
    fig.suptitle(
        "R100 c and >=20-block recipients across k (conditional exploratory)",
        fontsize=14.5,
        y=0.96,
    )
    fig.text(
        0.5,
        0.905,
        "k=5 is the exploratory primary matrix; k=10/20 are sensitivity only.",
        ha="center",
        va="center",
        fontsize=9.0,
    )
    for sg in SG_NAMES:
        ks = list(KS)
        c_values = [float(by_key[(sg, k)]["c_log"]) for k in ks]
        count_values = [int(by_key[(sg, k)]["recipients_ge20"]) for k in ks]
        axes[0].plot(
            ks,
            c_values,
            marker="o",
            linewidth=1.8,
            markersize=6.5,
            color=PALETTE[sg],
            label=f"SG {sg}",
        )
        axes[1].plot(
            ks,
            count_values,
            marker="o",
            linewidth=1.8,
            markersize=6.5,
            color=PALETTE[sg],
            label=f"SG {sg}",
        )
        for x, value in zip(ks, c_values):
            axes[0].annotate(
                f"{value:.3f}",
                (x, value),
                textcoords="offset points",
                xytext=(0, 8),
                ha="center",
                fontsize=7.5,
                color=PALETTE[sg],
            )
        for x, value in zip(ks, count_values):
            axes[1].annotate(
                str(value),
                (x, value),
                textcoords="offset points",
                xytext=(0, 8),
                ha="center",
                fontsize=7.5,
                color=PALETTE[sg],
            )
    for ax in axes:
        ax.set_xticks(list(KS))
        ax.set_xlabel("k (CP chunk-count parameter)", fontsize=STYLE_AXIS_LABEL)
        ax.axvline(PRIMARY_K, color="#777777", linestyle=":", linewidth=0.9)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
        sns.despine(ax=ax)
    c_values_all = [
        float(by_key[(sg, k)]["c_log"]) for sg in SG_NAMES for k in KS
    ]
    count_values_all = [
        int(by_key[(sg, k)]["recipients_ge20"]) for sg in SG_NAMES for k in KS
    ]
    axes[0].set_ylim(min(c_values_all) - 0.035, max(c_values_all) + 0.07)
    axes[1].set_ylim(-0.5, max(count_values_all) + 2.0)
    axes[0].set_ylabel("c estimate (c_log)", fontsize=STYLE_AXIS_LABEL)
    axes[1].set_ylabel("Recipients with >=20 actual blocks", fontsize=STYLE_AXIS_LABEL)
    axes[0].set_title("c estimate by k", loc="left", fontsize=STYLE_AXIS_TITLE)
    axes[1].set_title("Recipients with >=20 actual blocks by k", loc="left", fontsize=STYLE_AXIS_TITLE)
    axes[0].legend(title="Subgenome", frameon=False, loc="best")
    axes[0].text(
        5.15,
        axes[0].get_ylim()[0],
        "primary k=5",
        fontsize=7.0,
        color="#555555",
        va="bottom",
    )
    footer = (
        "Conditional exploratory only; 5 windows per subgenome. "
        "ChromoPainter-only; no fineSTRUCTURE. Not ancestry inference and not clustering or population assignment."
    )
    fig.text(0.5, 0.055, footer, ha="center", va="center", fontsize=8.0)
    return fig, {
        "k_values": list(KS),
        "primary_k": PRIMARY_K,
        "c_by_sg": {
            sg: {k: float(by_key[(sg, k)]["c_log"]) for k in KS} for sg in SG_NAMES
        },
        "recipients_ge20_by_sg": {
            sg: {k: int(by_key[(sg, k)]["recipients_ge20"]) for k in KS}
            for sg in SG_NAMES
        },
    }


def _tsv_bytes(header: Sequence[str], rows: Iterable[Sequence[Any]]) -> bytes:
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(list(header))
    for row in rows:
        writer.writerow(list(row))
    return buffer.getvalue().encode("utf-8")


def build_main_tsv(data: Mapping[str, Any]) -> bytes:
    """Write every k=5 recipient-donor raw count and row-normalized percentage."""
    main = _normalized_main_data(data)
    rows: list[list[Any]] = []
    for sg in SG_NAMES:
        matrix = np.asarray(data["combine_data"][(sg, MAIN_K)]["matrix"], dtype=float)
        percentages = main["arrays"][sg]
        row_sums = matrix.sum(axis=1)
        for recipient_index, recipient in enumerate(EXPECTED_DONORS):
            for donor_index, donor in enumerate(EXPECTED_DONORS):
                raw = float(matrix[recipient_index, donor_index])
                pct = float(percentages[recipient_index, donor_index])
                diagonal = recipient_index == donor_index
                rows.append(
                    [
                        sg,
                        MAIN_K,
                        "conditional_exploratory",
                        PRIMARY_K,
                        recipient,
                        donor,
                        f"{float(row_sums[recipient_index]):.10f}",
                        f"{raw:.10f}",
                        f"{pct:.10f}",
                        "true" if diagonal else "false",
                        "true"
                        if (not diagonal and pct > MAIN_VMAX_PERCENT)
                        else "false",
                    ]
                )
    return _tsv_bytes(
        (
            "sg",
            "k",
            "parameter_mode",
            "primary_k",
            "recipient",
            "donor",
            "row_sum_chunks",
            "raw_chunk_count",
            "row_normalized_percent",
            "diagonal",
            "clipped_at_15_percent",
        ),
        rows,
    )


def build_sensitivity_tsv(data: Mapping[str, Any]) -> bytes:
    """Write the R100 diagnostics needed for main-k and k-sensitivity review."""
    diagnostics = data["diagnostics"]["rows"]
    columns = (
        "sg",
        "k",
        "parameter_mode",
        "primary_k",
        "ne",
        "mu",
        "windows_expected",
        "windows_complete",
        "recipients",
        "recipients_ge20",
        "all_recipients_ge20",
        "blocks_min",
        "blocks_median",
        "blocks_max",
        "chunk_count_min",
        "chunk_count_median",
        "chunk_count_max",
        "blocks_le_floor_chunk_count_over_k",
        "c_log",
        "c_factor",
        "warning_count",
        "c_positive_finite",
        "c_valid",
        "cross_k_cv",
        "cross_k_cv_le_0.25",
        "old_gate_pass",
        "combine_prefix",
        "combine_chunkcounts_path",
        "combine_status_sha256",
    )
    rows = [[row.get(column, "") for column in columns] for row in diagnostics]
    return _tsv_bytes(columns, rows)


def build_readme(data: Mapping[str, Any], figure_stats: Mapping[str, Any]) -> bytes:
    """Write a short English provenance and interpretation note."""
    max_info = figure_stats["global_max_position"]
    lines = [
        "# R102b LR24 directed copying profiles",
        "",
        "This package is a **conditional exploratory** visualisation of the real "
        "R100 ChromoPainter matrices. It is independent of fineSTRUCTURE and does "
        "not run any new ChromoPainter or FS job. The prior v1 package at "
        "`lr24_copy_fig_v1` is retained unchanged.",
        "",
        "## Inputs and checks",
        "",
        "- R100 root: `%s`." % data["r100_root"],
        "- R100 completion: 45/45 CP cells and 9/9 combined matrices are present, "
        "VALIDATED, exit 0, and `parameter_mode=conditional_exploratory`; the "
        "R100 summary is `COMPLETED` with `formal_all=false` and "
        "`old_gate_pass=false`.",
        "- R92 recipients: 24 exact IDs in the frozen order, SHA-256 `%s`; every "
        "matrix header and row order matches." % data["r92_ids"]["sha256"],
        "- All 54 input chunk matrices are finite, non-negative, and exactly "
        "zero-diagonal. Window-level row sums agree across k=5/10/20, and each "
        "combined matrix equals the sum of its five windows.",
        "- R100 diagnostics: 9 rows for SG A/B/D x k=5/10/20. All R100 "
        "`recipients_ge20` values count **actual blocks**, not chunk counts.",
        "",
        "## Main figure (k=5)",
        "",
        "Three side-by-side panels show SG A, B, and D at k=5. Every row is a "
        "recipient and every column a donor. Raw ChromoPainter chunk counts are "
        "row-normalized to percentages. The diagonal is gray and excluded from "
        "the display. Rows and columns use the same fixed R92 order in every panel; "
        "no geographic ordering or reordering was used. All panels share one "
        "color scale, clipped above 15%% with an upper colorbar arrow. The global "
        "off-diagonal maximum is %.2f%% (%s recipient %s, donor %s). "
        "Each panel title reports the actual >=20-block recipient count and the "
        "formal gate status."
        % (
            figure_stats["global_max_percent"],
            max_info["sg"],
            max_info["recipient"],
            max_info["donor"],
        ),
        "",
        "| SG | c at k=5 (c_log) | Recipients with >=20 actual blocks at k=5 |",
        "|---|---:|---:|",
        "| A | %.6f | %d |" % (data["main_k5"]["A"]["c_log"], data["main_k5"]["A"]["recipients_ge20"]),
        "| B | %.6f | %d |" % (data["main_k5"]["B"]["c_log"], data["main_k5"]["B"]["recipients_ge20"]),
        "| D | %.6f | %d |" % (data["main_k5"]["D"]["c_log"], data["main_k5"]["D"]["recipients_ge20"]),
        "",
        "The companion `lr24_k_sensitivity` figure and `k_sensitivity.tsv` show "
        "c and the >=20-block recipient count at k=5, 10, and 20. `Cfactor` "
        "values in the matrices agree with the reported c values to the R100 "
        "tolerance; the full numeric table is included.",
        "",
        "## Scope limits",
        "",
        "- Conditional exploratory only. The old gate is not met; these are not "
        "formal or confirmatory results.",
        "- ChromoPainter-only. No fineSTRUCTURE run, no new ChromoPainter run, and "
        "no new c calibration were performed.",
        "- Not ancestry inference and not clustering, population assignment, or "
        "fineSTRUCTURE population labels.",
        "- There are 5 windows per subgenome. k=5 is the exploratory primary; "
        "k=10/20 are sensitivity analyses only.",
        "- The diagonal is self and is drawn gray. Color clipping and the global "
        "maximum are explicitly printed in the figure and in the TSV that marks "
        "`clipped_at_15_percent`.",
        "",
        "## Files",
        "",
        "- `lr24_copy_figure.pdf` / `.png`: main k=5 A/B/D heatmaps.",
        "- `lr24_k_sensitivity.pdf` / `.png`: c and >=20-block recipient counts by k.",
        "- `recipient_donor_k5.tsv`: every main-k raw count and row-normalized percentage.",
        "- `k_sensitivity.tsv`: R100 diagnostics for all SG x k rows.",
        "- `summary.json`: input hashes, completion checks, counts, figure metadata, and output hashes.",
        "",
    ]
    return ("\n".join(lines) + "\n").encode("utf-8")


def build_output_payloads(
    r100_root: Path = DEFAULT_R100_ROOT,
    r92_ids_path: Path = DEFAULT_R92_IDS,
) -> tuple[dict[str, Any], dict[str, bytes]]:
    """Validate inputs and construct the complete output package in memory."""
    data = validate_r100(r100_root, r92_ids_path)
    main_fig, main_stats = build_main_figure(data)
    sensitivity_fig, sensitivity_stats = build_sensitivity_figure(data)
    main_pdf, main_png = _save_figure_bytes(main_fig)
    sensitivity_pdf, sensitivity_png = _save_figure_bytes(sensitivity_fig)
    plt.close(main_fig)
    plt.close(sensitivity_fig)
    payload: dict[str, bytes] = {
        "lr24_copy_figure.pdf": main_pdf,
        "lr24_copy_figure.png": main_png,
        "lr24_k_sensitivity.pdf": sensitivity_pdf,
        "lr24_k_sensitivity.png": sensitivity_png,
        "recipient_donor_k5.tsv": build_main_tsv(data),
        "k_sensitivity.tsv": build_sensitivity_tsv(data),
        "README.md": build_readme(data, {**main_stats, **sensitivity_stats}),
    }
    output_files = {
        name: {"bytes": len(content), "sha256": _sha256_bytes(content)}
        for name, content in payload.items()
    }
    summary = {
        "analysis_step": ANALYSIS_STEP,
        "format": OUTPUT_FORMAT,
        "status": "PASSED",
        "scope": {
            "conditional_exploratory": True,
            "primary_k": PRIMARY_K,
            "windows_per_sg": 5,
            "sg_names": list(SG_NAMES),
            "not_ancestry": True,
            "not_clustering_or_population_assignment": True,
            "fineSTRUCTURE_used": False,
            "new_chromopainter_invoked": False,
            "c_recalibrated": False,
            "old_gate_pass": False,
            "formal_all": False,
        },
        "inputs": {
            "r100_root": data["r100_root"],
            "r100_summary": data["r100_summary"],
            "r100_diagnostics": data["diagnostics"],
            "r100_runner": data["r100_runner"],
            "r92_ids": data["r92_ids"],
            "matrices": data["matrices"],
        },
        "completion": data["completion"],
        "count_checks": data["count_checks"],
        "main_k5": data["main_k5"],
        "k_sensitivity": {
            sg: {
                str(row["k"]): {
                    "c_log": float(row["c_log"]),
                    "c_factor": float(row["c_factor"]),
                    "recipients_ge20": int(row["recipients_ge20"]),
                    "windows_complete": int(row["windows_complete"]),
                }
                for row in data["diagnostics"]["rows"]
                if row["sg"] == sg
            }
            for sg in SG_NAMES
        },
        "figure": {
            "conditional_exploratory": True,
            "sg_panels": list(SG_NAMES),
            "main_k": MAIN_K,
            "rows": "recipients",
            "columns": "donors",
            "row_normalization": "raw chunk count divided by recipient row sum, multiplied by 100",
            "fixed_order": "R92 donor order, same rows and columns across A/B/D",
            "geographic_ordering": False,
            "diagonal": "gray, self, excluded",
            "color_map": MAIN_COLOR_MAP,
            "vmin": 0.0,
            "vmax": MAIN_VMAX_PERCENT,
            "clip": f"values above {MAIN_VMAX_PERCENT:g}% are clipped",
            "colorbar_extend": "max",
            "clipped_offdiagonal_cells": main_stats["clipped_total"],
            "global_offdiagonal_max_percent": main_stats["global_max_percent"],
            "global_offdiagonal_max_position": main_stats["global_max_position"],
            "per_sg": main_stats["per_sg"],
            "panel_titles": main_stats["panel_titles"],
            "sensitivity_plot": sensitivity_stats,
        },
        "checks": {
            "r92_ids_sha256_matched": True,
            "r92_exact_24_order_matched": True,
            "r100_sources_and_statuses_validated": True,
            "r100_45_cells_validated": True,
            "r100_9_combines_validated": True,
            "nine_real_matrices_present": True,
            "window_counts_match_across_k": True,
            "combine_counts_equal_window_sums": True,
            "all_chunk_diagonals_zero": True,
            "all_chunk_counts_nonnegative": True,
            "diagnostic_ge20_values_recomputed_from_blocks": True,
            "only_conditional_exploratory_claimed": True,
            "no_fineSTRUCTURE_used": True,
            "no_new_chromopainter_invoked": True,
        },
        "output_files": output_files,
    }
    payload["summary.json"] = (
        json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
        + "\n"
    ).encode("utf-8")
    return data, payload


def render_new_output_root(
    r100_root: Path = DEFAULT_R100_ROOT,
    r92_ids_path: Path = DEFAULT_R92_IDS,
    output_root: Path = DEFAULT_OUTPUT_ROOT,
) -> dict[str, Any]:
    """Validate, build every artifact in memory, then create the root exclusively."""
    output_root = Path(output_root)
    _assert_fresh_output_root(output_root)
    _, payload = build_output_payloads(r100_root, r92_ids_path)
    if set(payload) != set(OUTPUT_FILES):
        _fail("output payload file set differs from the R102b contract")
    os.mkdir(output_root, 0o700)
    os.chmod(output_root, 0o700)
    for name in OUTPUT_FILES:
        _write_exclusive(output_root / name, payload[name])
    for name in OUTPUT_FILES:
        if not (output_root / name).is_file() or (output_root / name).is_symlink():
            _fail(f"written output is not a real file: {name}")
        if _sha256_file(output_root / name) != _sha256_bytes(payload[name]):
            _fail(f"written output readback differs: {name}")
    return {
        "status": "PASSED",
        "output_root": str(output_root),
        "output_root_mode": "0700",
        "output_file_modes": "0600",
        "output_files": {
            name: {
                "bytes": len(payload[name]),
                "sha256": _sha256_bytes(payload[name]),
            }
            for name in OUTPUT_FILES
        },
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command",
        choices=("check", "render"),
        help="check reads and validates only; render creates a fresh output root",
    )
    parser.add_argument("--r100-root", default=str(DEFAULT_R100_ROOT))
    parser.add_argument("--r92-ids", default=str(DEFAULT_R92_IDS))
    parser.add_argument("--output-root", default=str(DEFAULT_OUTPUT_ROOT))
    args = parser.parse_args(argv)
    try:
        if args.command == "check":
            data = validate_r100(Path(args.r100_root), Path(args.r92_ids))
            print(
                json.dumps(
                    {
                        "status": "PASSED",
                        "completion": data["completion"],
                        "count_checks": data["count_checks"],
                        "main_k5": data["main_k5"],
                    },
                    indent=2,
                    sort_keys=True,
                    allow_nan=False,
                )
            )
            return 0
        result = render_new_output_root(
            Path(args.r100_root), Path(args.r92_ids), Path(args.output_root)
        )
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
        return 0
    except (CopyFigureError, OSError, UnicodeError, ValueError) as exc:
        print(
            json.dumps(
                {"status": "FAILED", "error": str(exc)},
                indent=2,
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
