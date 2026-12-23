#!/usr/bin/env python3
"""R103 report builder for the 24-donor fineSTRUCTURE chains.

This module is read-only with respect to the R101 run and coverage metadata.
It requires a complete R101 result, verifies the 36-chain evidence, and writes
only into a new exclusive report directory.  It never invokes fineSTRUCTURE,
ChromoPainter, ChromoCombine, or any genotype reader.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

try:
    from . import lr24_fs as fs
except ImportError:  # Running as scripts/wheat_panel/lr24_fs_report.py
    import lr24_fs as fs


REPORT_SCHEMA = "wheat_lr24_fs_report_v1"
RUN_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/56run_wheat_cp_stability"
)
DEFAULT_INPUT = RUN_ROOT / "lr24_fs_v1"
DEFAULT_COVERAGE = RUN_ROOT / "coverage_v1" / "v4_panel_coverage.tsv"
DEFAULT_OUTPUT = RUN_ROOT / "lr24_fs_report_v1"

SG_ORDER = tuple(fs.SG_ORDER)
MATRIX_K_VALUES = tuple(fs.K_VALUES)
PRIMARY_MATRIX_K = int(fs.PRIMARY_MATRIX_K)
# R101c final design fields: four seeds, one explicit `-I n` start type.
R101C_SEEDS = (4101, 4102, 4103, 4104)
R101C_START_TYPE = "kn"
R101C_START_FLAG = ("-I", "n")
R101C_CHAIN_DESIGN = "four_independent_seeds_single_kn_start"
PRIMARY_CHAINS_PER_GROUP = len(R101C_SEEDS)
EXPECTED_CHAINS = len(SG_ORDER) * len(MATRIX_K_VALUES) * len(R101C_SEEDS)
EXPECTED_DONORS = tuple(fs.EXPECTED_DONORS)
N_DONORS = len(EXPECTED_DONORS)
K10_COLUMNS = {"A": "K10_A", "B": "K10_B", "D": "K10_D"}

CHAIN_SUMMARY_COLUMNS = (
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
)
LABEL_COLUMNS = (
    "sg",
    "k",
    "seed",
    "start",
    "chain_id",
    "individual_index",
    "individual",
    "representative_label",
    "representative_k",
)
PAIR_COLUMNS = (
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
)
COVERAGE_COLUMNS = (
    "sample",
    "area_coarse",
    "K10_A",
    "K10_B",
    "K10_D",
)

COMPLETED_STATUSES = {
    "conditional_exploratory_short_chain_gates_passed",
    "conditional_exploratory_gate_failed",
}


class ReportError(RuntimeError):
    """Raised when the completed R101 inputs are not safe or consistent."""


def _require_absolute(path: Path, label: str) -> Path:
    if not path.is_absolute():
        raise ReportError(f"{label} must be an absolute path: {path}")
    return path


def _input_file(path: Path, label: str) -> Path:
    if path.is_symlink():
        raise ReportError(f"{label} must not be a symlink: {path}")
    if not path.is_file():
        raise ReportError(f"{label} is not a regular file: {path}")
    return path


def _input_dir(path: Path, label: str) -> Path:
    if path.is_symlink():
        raise ReportError(f"{label} must not be a symlink: {path}")
    if not path.is_dir():
        raise ReportError(f"{label} is not a directory: {path}")
    return path


def _ensure_new_output(path: Path) -> Path:
    if path.exists() or path.is_symlink():
        raise ReportError(f"Report output already exists and is never overwritten: {path}")
    if not path.parent.is_dir():
        raise ReportError(f"Report output parent is not a directory: {path.parent}")
    return path


def _read_json(path: Path, label: str) -> dict[str, Any]:
    _input_file(path, label)
    try:
        with path.open("r", encoding="utf-8") as handle:
            payload = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise ReportError(f"Could not parse {label}: {path}") from exc
    if not isinstance(payload, dict):
        raise ReportError(f"{label} must contain a JSON object: {path}")
    return payload


def _read_tsv_rows(path: Path, columns: Sequence[str], label: str) -> list[dict[str, str]]:
    _input_file(path, label)
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise ReportError(f"{label} has no header: {path}")
            missing = [column for column in columns if column not in reader.fieldnames]
            if missing:
                raise ReportError(
                    f"{label} lacks required columns {missing}: {path}"
                )
            rows = list(reader)
    except OSError as exc:
        raise ReportError(f"Could not read {label}: {path}") from exc
    if not rows:
        raise ReportError(f"{label} has no data rows: {path}")
    return rows


def _read_coverage_rows(path: Path) -> list[dict[str, str]]:
    _input_file(path, "coverage_v1 table")
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise ReportError("coverage_v1 table has no header")
            missing = [
                column for column in COVERAGE_COLUMNS if column not in reader.fieldnames
            ]
            if missing:
                raise ReportError(
                    f"coverage_v1 table lacks required columns {missing}"
                )
            return list(reader)
    except OSError as exc:
        raise ReportError(f"Could not read coverage_v1 table: {path}") from exc


def _parse_int(value: str, label: str) -> int:
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise ReportError(f"{label} must be an integer, got {value!r}") from exc


def _parse_float(value: str, label: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ReportError(f"{label} must be numeric, got {value!r}") from exc
    if not math.isfinite(number):
        raise ReportError(f"{label} must be finite")
    return number


def _parse_bool(value: str, label: str) -> bool:
    lowered = str(value).strip().lower()
    if lowered == "true":
        return True
    if lowered == "false":
        return False
    raise ReportError(f"{label} must be True or False, got {value!r}")


def _format_float(value: float) -> str:
    return f"{float(value):.12g}"


def _read_coassign_matrix(path: Path, donor_order: Sequence[str]) -> np.ndarray:
    """Read a 24 x 24 mean-coincidence CSV and reindex it by donor ID.

    R101's own parser requires the input order to be the R92 order.  The report
    deliberately reindexes by ID so that disclosure tables remain correct when
    rows were emitted in another order.  The output order is always the fixed
    R92 order from ``fs.EXPECTED_DONORS``.
    """

    _input_file(path, "mean-coincidence matrix")
    expected = list(donor_order)
    expected_set = set(expected)
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, skipinitialspace=True))
    except OSError as exc:
        raise ReportError(f"Could not read mean-coincidence matrix: {path}") from exc
    if len(rows) != len(expected) + 1:
        raise ReportError(
            f"Mean-coincidence matrix has wrong row count: {path} "
            f"({len(rows)} rows, expected {len(expected) + 1})"
        )
    header = [field.strip() for field in rows[0]]
    if not header or header[0].lower() != "coincidence":
        raise ReportError(f"Mean-coincidence matrix lacks its header: {path}")
    column_names = [field for field in header[1:]]
    if len(column_names) != len(expected):
        raise ReportError(f"Mean-coincidence header has the wrong width: {path}")
    if len(set(column_names)) != len(column_names):
        raise ReportError(f"Mean-coincidence header contains duplicate IDs: {path}")
    if set(column_names) != expected_set:
        raise ReportError(
            f"Mean-coincidence columns do not match the fixed donor set: {path}"
        )

    row_names: list[str] = []
    row_values: list[list[float]] = []
    for row in rows[1:]:
        if len(row) != len(expected) + 1:
            raise ReportError(f"Mean-coincidence row has the wrong width: {path}")
        row_name = row[0].strip()
        if not row_name:
            raise ReportError(f"Mean-coincidence row lacks a donor ID: {path}")
        values: list[float] = []
        for field in row[1:]:
            try:
                value = float(field.strip())
            except ValueError as exc:
                raise ReportError(
                    f"Mean-coincidence matrix contains non-numeric data: {path}"
                ) from exc
            if not math.isfinite(value) or value < 0.0 or value > 1.0 + 1e-9:
                raise ReportError(
                    f"Mean-coincidence value is outside [0, 1] in {path}"
                )
            values.append(value)
        row_names.append(row_name)
        row_values.append(values)
    if len(set(row_names)) != len(row_names):
        raise ReportError(f"Mean-coincidence row IDs are duplicated: {path}")
    if set(row_names) != expected_set:
        raise ReportError(
            f"Mean-coincidence rows do not match the fixed donor set: {path}"
        )

    column_index = {name: index for index, name in enumerate(column_names)}
    row_index = {name: index for index, name in enumerate(row_names)}
    matrix = np.empty((len(expected), len(expected)), dtype=float)
    for i, row_name in enumerate(expected):
        source = row_values[row_index[row_name]]
        for j, column_name in enumerate(expected):
            matrix[i, j] = source[column_index[column_name]]
    if not np.allclose(np.diag(matrix), 1.0, atol=1e-9, rtol=0.0):
        raise ReportError(f"Mean-coincidence diagonal is not one: {path}")
    if not np.allclose(matrix, matrix.T, atol=1e-9, rtol=0.0):
        raise ReportError(f"Mean-coincidence matrix is not symmetric: {path}")
    return matrix


def _require_r101c_design_fields(payload: Mapping[str, Any], label: str) -> None:
    if payload.get("chain_design") != R101C_CHAIN_DESIGN:
        raise ReportError(f"{label} has an unexpected chain_design")
    if payload.get("start_type") != R101C_START_TYPE:
        raise ReportError(f"{label} has an unexpected start_type")
    if payload.get("single_start_type") is not True:
        raise ReportError(f"{label} does not declare a single start type")
    if payload.get("cross_initialization_test") is not False:
        raise ReportError(f"{label} claims a cross-initialization test")
    if payload.get("independent_seeds_claim") is not True:
        raise ReportError(f"{label} does not declare four independent seeds")
    if payload.get("independent_random_streams_claim") is not True:
        raise ReportError(f"{label} does not declare independent random streams")


def _validate_manifest(
    manifest: Mapping[str, Any],
) -> tuple[list[dict[str, Any]], list[str]]:
    if manifest.get("schema") != fs.MANIFEST_SCHEMA:
        raise ReportError("R101 manifest schema is not the expected schema")
    parameters = manifest.get("parameters")
    if not isinstance(parameters, dict):
        raise ReportError("R101 manifest lacks parameters")
    _require_r101c_design_fields(parameters, "R101 manifest parameters")
    flag = parameters.get("start_flag")
    if not isinstance(flag, list) or tuple(flag) != R101C_START_FLAG:
        raise ReportError("R101 manifest parameters do not record the -I n start flag")
    seeds = parameters.get("seeds")
    if not isinstance(seeds, list) or set(seeds) != set(R101C_SEEDS):
        raise ReportError("R101 manifest parameters do not record the four R101c seeds")
    if parameters.get("start_modes") != [R101C_START_TYPE]:
        raise ReportError("R101 manifest parameters do not record the single kn start")
    identity = manifest.get("r92_identity")
    if not isinstance(identity, dict):
        raise ReportError("R101 manifest lacks r92_identity")
    donor_order = identity.get("donor_order")
    if not isinstance(donor_order, list) or tuple(donor_order) != EXPECTED_DONORS:
        raise ReportError(
            "R101 manifest donor order is not the expected fixed 24-donor order"
        )
    raw_chains = manifest.get("chains")
    if not isinstance(raw_chains, list) or len(raw_chains) != EXPECTED_CHAINS:
        raise ReportError(
            f"R101 manifest must contain {EXPECTED_CHAINS} chains, "
            f"found {len(raw_chains) if isinstance(raw_chains, list) else 'no list'}"
        )

    chains: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for raw in raw_chains:
        if not isinstance(raw, dict):
            raise ReportError("R101 manifest chain entry is not an object")
        required = (
            "chain_id",
            "sg",
            "k",
            "seed",
            "start",
            "meancoincidence_csv",
            "maxstate",
        )
        missing = [key for key in required if key not in raw]
        if missing:
            raise ReportError(f"R101 manifest chain lacks keys {missing}")
        chain_id = str(raw["chain_id"])
        sg = str(raw["sg"])
        try:
            k = int(raw["k"])
            seed = int(raw["seed"])
        except (TypeError, ValueError) as exc:
            raise ReportError(
                f"R101 manifest chain has a non-integer k/seed: {chain_id}"
            ) from exc
        start = str(raw["start"])
        if sg not in SG_ORDER or k not in MATRIX_K_VALUES:
            raise ReportError(f"R101 manifest chain has an unexpected design: {chain_id}")
        if seed not in R101C_SEEDS or start != R101C_START_TYPE:
            raise ReportError(
                f"R101c manifest chain has an unexpected seed/start: {chain_id}"
            )
        _require_r101c_design_fields(raw, f"R101c manifest chain {chain_id}")
        if chain_id in seen_ids:
            raise ReportError(f"R101 manifest duplicates chain ID: {chain_id}")
        seen_ids.add(chain_id)
        mean_path = Path(raw["meancoincidence_csv"])
        maxstate_path = Path(raw["maxstate"])
        _require_absolute(mean_path, f"{chain_id} meancoincidence path")
        _require_absolute(maxstate_path, f"{chain_id} maxstate path")
        _input_file(mean_path, f"{chain_id} meancoincidence output")
        _input_file(maxstate_path, f"{chain_id} maxstate output")
        chains.append(
            {
                "chain_id": chain_id,
                "sg": sg,
                "k": k,
                "seed": seed,
                "start": start,
                "meancoincidence_csv": mean_path,
                "maxstate": maxstate_path,
            }
        )

    groups: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for chain in chains:
        groups[(chain["sg"], chain["k"])].append(chain)
    expected_groups = {(sg, k) for sg in SG_ORDER for k in MATRIX_K_VALUES}
    if set(groups) != expected_groups:
        raise ReportError("R101 chains do not cover every SG x matrix-k group")
    for (sg, k), group in groups.items():
        if len(group) != PRIMARY_CHAINS_PER_GROUP:
            raise ReportError(
                f"R101c group {sg} k={k} has {len(group)} chains, "
                f"expected {PRIMARY_CHAINS_PER_GROUP}"
            )
        if {chain["seed"] for chain in group} != set(R101C_SEEDS):
            raise ReportError(f"R101c group {sg} k={k} has unexpected seeds")
        if {chain["start"] for chain in group} != {R101C_START_TYPE}:
            raise ReportError(
                f"R101c group {sg} k={k} no longer has the single kn start"
            )
    if len(chains) != EXPECTED_CHAINS:
        raise ReportError("R101 manifest does not contain exactly 36 chains")
    return chains, donor_order


def _validate_completion(
    summary: Mapping[str, Any],
    chains: Sequence[Mapping[str, Any]],
) -> None:
    if summary.get("schema") != fs.SUMMARY_SCHEMA:
        raise ReportError("R101 summary schema is not the expected schema")
    design = summary.get("design")
    if not isinstance(design, dict):
        raise ReportError("R101 summary lacks the R101c design fields")
    _require_r101c_design_fields(design, "R101 summary design")
    flag = design.get("start_flag")
    if not isinstance(flag, list) or tuple(flag) != R101C_START_FLAG:
        raise ReportError("R101 summary design does not record the -I n start flag")
    seeds = design.get("seeds")
    if not isinstance(seeds, list) or set(seeds) != set(R101C_SEEDS):
        raise ReportError("R101 summary design does not record the four R101c seeds")
    if design.get("start_modes") != [R101C_START_TYPE]:
        raise ReportError("R101 summary design does not record the single kn start")
    if summary.get("conditional_exploratory") is not True:
        raise ReportError("R101 summary does not identify conditional exploratory work")
    if summary.get("formal_convergence_supported") is not False:
        raise ReportError("R101 summary does not preserve the formal convergence limit")
    counts = summary.get("counts")
    if not isinstance(counts, dict):
        raise ReportError("R101 summary lacks completion counts")
    if counts.get("expected_chains") != EXPECTED_CHAINS:
        raise ReportError(
            f"R101 summary expected_chains is not {EXPECTED_CHAINS}: "
            f"{counts.get('expected_chains')!r}"
        )
    if counts.get("complete_chains") != EXPECTED_CHAINS:
        raise ReportError(
            f"R101 summary does not report {EXPECTED_CHAINS} complete chains"
        )
    if counts.get("failed_or_missing_chains") != 0:
        raise ReportError("R101 summary reports failed or missing chains")
    if summary.get("all_expected_chains_complete") is not True:
        raise ReportError("R101 summary does not confirm that all expected chains completed")
    status = summary.get("status")
    if status not in COMPLETED_STATUSES:
        raise ReportError(f"R101 summary is not a completed status: {status!r}")
    if len(chains) != EXPECTED_CHAINS:
        raise ReportError("Completion evidence has the wrong chain count")


def _load_chain_summary(
    path: Path,
    chains: Sequence[Mapping[str, Any]],
) -> dict[str, dict[str, Any]]:
    rows = _read_tsv_rows(path, CHAIN_SUMMARY_COLUMNS, "chain_summary.tsv")
    if len(rows) != EXPECTED_CHAINS:
        raise ReportError(
            f"chain_summary.tsv must contain {EXPECTED_CHAINS} rows, found {len(rows)}"
        )
    chain_by_id = {str(chain["chain_id"]): chain for chain in chains}
    summary_by_id: dict[str, dict[str, Any]] = {}
    for row in rows:
        chain_id = str(row["chain_id"]).strip()
        if chain_id in summary_by_id:
            raise ReportError(f"chain_summary.tsv duplicates chain ID: {chain_id}")
        if chain_id not in chain_by_id:
            raise ReportError(f"chain_summary.tsv has unknown chain ID: {chain_id}")
        chain = chain_by_id[chain_id]
        for field in ("sg", "k", "seed", "start"):
            expected = str(chain[field])
            if str(row[field]).strip() != expected:
                raise ReportError(
                    f"chain_summary.tsv {field} does not match manifest for {chain_id}"
                )
        status = str(row["status"]).strip()
        complete = _parse_bool(row["complete"], f"chain_summary {chain_id} complete")
        if status != "complete" or not complete:
            raise ReportError(f"Chain {chain_id} is not complete in chain_summary.tsv")
        if str(row["error"]).strip():
            raise ReportError(f"Complete chain {chain_id} carries an error message")
        iterations = _parse_int(row["iterations"], f"{chain_id} iterations")
        if iterations <= 0:
            raise ReportError(f"Chain {chain_id} has no sampled iterations")
        representative_k = _parse_int(
            row["representative_k"], f"{chain_id} representative_k"
        )
        mode_k = _parse_int(row["mode_k"], f"{chain_id} mode_k")
        min_k = _parse_int(row["min_k"], f"{chain_id} min_k")
        max_k = _parse_int(row["max_k"], f"{chain_id} max_k")
        distinct_k = _parse_int(row["distinct_k_values"], f"{chain_id} distinct_k")
        mode_fraction = _parse_float(row["mode_fraction"], f"{chain_id} mode_fraction")
        degenerate = _parse_bool(row["degenerate"], f"{chain_id} degenerate")
        if not 1 <= min_k <= mode_k <= max_k <= N_DONORS:
            raise ReportError(f"Chain {chain_id} has an invalid sampled K range")
        if not 1 <= representative_k <= N_DONORS:
            raise ReportError(f"Chain {chain_id} has an invalid representative K")
        if distinct_k < 1:
            raise ReportError(f"Chain {chain_id} has invalid distinct K count")
        expected_degenerate = (
            representative_k in fs.DEGENERATE_K_VALUES
            or mode_k in fs.DEGENERATE_K_VALUES
        )
        if degenerate != expected_degenerate:
            raise ReportError(
                f"Chain {chain_id} degenerate flag is inconsistent with its K values"
            )
        summary_by_id[chain_id] = {
            "sg": chain["sg"],
            "k": chain["k"],
            "role": str(row["role"]).strip(),
            "seed": chain["seed"],
            "start": chain["start"],
            "chain_id": chain_id,
            "iterations": iterations,
            "mode_k": mode_k,
            "mode_fraction": mode_fraction,
            "min_k": min_k,
            "max_k": max_k,
            "distinct_k_values": distinct_k,
            "representative_k": representative_k,
            "degenerate": degenerate,
        }
    if set(summary_by_id) != set(chain_by_id) or len(summary_by_id) != EXPECTED_CHAINS:
        raise ReportError("chain_summary.tsv does not cover exactly the 36 manifest chains")
    return summary_by_id


def _load_chain_labels(
    path: Path,
    chains: Sequence[Mapping[str, Any]],
    summary_by_id: Mapping[str, Mapping[str, Any]],
    donor_order: Sequence[str],
) -> dict[str, tuple[int, ...]]:
    rows = _read_tsv_rows(path, LABEL_COLUMNS, "individual_labels.tsv")
    chain_by_id = {str(chain["chain_id"]): chain for chain in chains}
    donor_set = set(donor_order)
    labels_by_chain: dict[str, dict[str, int]] = defaultdict(dict)
    representative_k_by_chain: dict[str, int] = {}
    for row in rows:
        chain_id = str(row["chain_id"]).strip()
        if chain_id not in chain_by_id:
            raise ReportError(f"individual_labels.tsv has unknown chain ID: {chain_id}")
        chain = chain_by_id[chain_id]
        for field in ("sg", "k", "seed", "start"):
            if str(row[field]).strip() != str(chain[field]):
                raise ReportError(
                    f"individual_labels.tsv {field} does not match manifest for {chain_id}"
                )
        individual = str(row["individual"]).strip()
        if individual not in donor_set:
            raise ReportError(
                f"individual_labels.tsv has unknown donor ID {individual!r} for {chain_id}"
            )
        if individual in labels_by_chain[chain_id]:
            raise ReportError(
                f"individual_labels.tsv duplicates donor {individual!r} for {chain_id}"
            )
        label = _parse_int(row["representative_label"], f"{chain_id} representative_label")
        representative_k = _parse_int(
            row["representative_k"], f"{chain_id} label representative_k"
        )
        if representative_k != summary_by_id[chain_id]["representative_k"]:
            raise ReportError(
                f"individual_labels.tsv representative K differs from chain_summary for {chain_id}"
            )
        if chain_id in representative_k_by_chain:
            if representative_k_by_chain[chain_id] != representative_k:
                raise ReportError(
                    f"individual_labels.tsv has conflicting representative K for {chain_id}"
                )
        else:
            representative_k_by_chain[chain_id] = representative_k
        labels_by_chain[chain_id][individual] = label

    if set(labels_by_chain) != set(chain_by_id):
        raise ReportError("individual_labels.tsv does not cover exactly the 36 chains")
    result: dict[str, tuple[int, ...]] = {}
    for chain_id in chain_by_id:
        labels = labels_by_chain[chain_id]
        if len(labels) != N_DONORS or set(labels) != donor_set:
            raise ReportError(
                f"individual_labels.tsv does not contain all {N_DONORS} donors for {chain_id}"
            )
        expected_k = summary_by_id[chain_id]["representative_k"]
        if len(set(labels.values())) != expected_k:
            raise ReportError(
                f"individual_labels.tsv label count differs from chain_summary for {chain_id}"
            )
        result[chain_id] = tuple(labels[name] for name in donor_order)
    if len(rows) != EXPECTED_CHAINS * N_DONORS:
        raise ReportError(
            f"individual_labels.tsv must have {EXPECTED_CHAINS * N_DONORS} rows, "
            f"found {len(rows)}"
        )
    return result


def _load_within_pairs(
    path: Path,
    chains: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    rows = _read_tsv_rows(path, PAIR_COLUMNS, "chain_pair_metrics.tsv")
    chain_by_id = {str(chain["chain_id"]): chain for chain in chains}
    groups: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        relation = str(row["relation"]).strip()
        if relation == "cross_k":
            continue
        if relation != "within_k":
            raise ReportError(f"chain_pair_metrics.tsv has unknown relation: {relation!r}")
        sg = str(row["sg"]).strip()
        k1 = _parse_int(row["k1"], "chain_pair_metrics k1")
        k2 = _parse_int(row["k2"], "chain_pair_metrics k2")
        if sg not in SG_ORDER or k1 != k2 or k1 not in MATRIX_K_VALUES:
            raise ReportError("chain_pair_metrics.tsv has an invalid within-k group")
        chain1 = str(row["chain1"]).strip()
        chain2 = str(row["chain2"]).strip()
        if chain1 not in chain_by_id or chain2 not in chain_by_id:
            raise ReportError("chain_pair_metrics.tsv has an unknown chain ID")
        if chain1 == chain2:
            raise ReportError("chain_pair_metrics.tsv compares a chain with itself")
        first = chain_by_id[chain1]
        second = chain_by_id[chain2]
        if first["sg"] != sg or second["sg"] != sg:
            raise ReportError("chain_pair_metrics.tsv pairs chains from different SGs")
        if first["k"] != k1 or second["k"] != k2:
            raise ReportError("chain_pair_metrics.tsv pair does not match its matrix k")
        mapping_checks = (
            ("seed1", first, "seed"),
            ("seed2", second, "seed"),
            ("start1", first, "start"),
            ("start2", second, "start"),
        )
        for field, chain, chain_field in mapping_checks:
            if str(row[field]).strip() != str(chain[chain_field]):
                raise ReportError(
                    f"chain_pair_metrics.tsv {field} does not match chain {chain['chain_id']}"
                )
        pair_key = frozenset((chain1, chain2))
        groups[(sg, k1)].append(
            {
                "sg": sg,
                "k": k1,
                "relation": relation,
                "chain1": chain1,
                "chain2": chain2,
                "seed1": first["seed"],
                "seed2": second["seed"],
                "start1": first["start"],
                "start2": second["start"],
                "ari": _parse_float(row["ari"], "chain_pair_metrics ari"),
                "coassign_mean_abs_diff": _parse_float(
                    row["coassign_mean_abs_diff"],
                    "chain_pair_metrics coassign_mean_abs_diff",
                ),
                "coassign_max_abs_diff": _parse_float(
                    row["coassign_max_abs_diff"],
                    "chain_pair_metrics coassign_max_abs_diff",
                ),
                "agreement_at_half": _parse_float(
                    row["agreement_at_half"], "chain_pair_metrics agreement_at_half"
                ),
                "pearson_r": (
                    _parse_float(row["pearson_r"], "chain_pair_metrics pearson_r")
                    if str(row["pearson_r"]).strip()
                    else None
                ),
                "_pair_key": pair_key,
            }
        )
        if not -1.0 - 1e-9 <= groups[(sg, k1)][-1]["ari"] <= 1.0 + 1e-9:
            raise ReportError("chain_pair_metrics.tsv has an ARI outside [-1, 1]")
        for field in (
            "coassign_mean_abs_diff",
            "coassign_max_abs_diff",
            "agreement_at_half",
        ):
            value = groups[(sg, k1)][-1][field]
            if value < 0.0 or value > 1.0 + 1e-9:
                raise ReportError(f"chain_pair_metrics.tsv {field} is outside [0, 1]")
    expected_group_pairs = PRIMARY_CHAINS_PER_GROUP * (PRIMARY_CHAINS_PER_GROUP - 1) // 2
    for sg in SG_ORDER:
        for k in MATRIX_K_VALUES:
            group_rows = groups.get((sg, k), [])
            if len(group_rows) != expected_group_pairs:
                raise ReportError(
                    f"chain_pair_metrics.tsv needs {expected_group_pairs} within-k pairs "
                    f"for {sg} k={k}, found {len(group_rows)}"
                )
            keys = [row["_pair_key"] for row in group_rows]
            if len(set(keys)) != len(keys):
                raise ReportError(
                    f"chain_pair_metrics.tsv duplicates a pair for {sg} k={k}"
                )
    pairs = []
    for sg in SG_ORDER:
        for k in MATRIX_K_VALUES:
            group_rows = sorted(
                groups[(sg, k)], key=lambda row: (row["chain1"], row["chain2"])
            )
            pairs.extend(group_rows)
    return pairs


def _load_coverage(
    path: Path, donor_order: Sequence[str]
) -> dict[str, dict[str, str]]:
    rows = _read_coverage_rows(path)
    donor_set = set(donor_order)
    found: dict[str, dict[str, str]] = {}
    for row in rows:
        sample = str(row["sample"]).strip()
        if sample not in donor_set:
            continue
        if sample in found:
            raise ReportError(f"coverage_v1 table duplicates donor ID: {sample}")
        values = {}
        for column in COVERAGE_COLUMNS:
            value = str(row[column]).strip()
            if not value:
                raise ReportError(
                    f"coverage_v1 table has an empty {column} for donor {sample}"
                )
            values[column] = value
        found[sample] = values
    missing = sorted(donor_set - set(found))
    if missing:
        raise ReportError(f"coverage_v1 table is missing donors: {missing}")
    return found


def _load_primary_mean(
    input_root: Path,
    chains: Sequence[Mapping[str, Any]],
    donor_order: Sequence[str],
) -> dict[str, np.ndarray]:
    primary_pairs: dict[str, list[np.ndarray]] = defaultdict(list)
    for chain in chains:
        matrix = _read_coassign_matrix(
            Path(chain["meancoincidence_csv"]), donor_order
        )
        if chain["k"] == PRIMARY_MATRIX_K:
            primary_pairs[chain["sg"]].append(matrix)
    means: dict[str, np.ndarray] = {}
    for sg in SG_ORDER:
        matrices = primary_pairs.get(sg, [])
        if len(matrices) != PRIMARY_CHAINS_PER_GROUP:
            raise ReportError(
                f"Primary k={PRIMARY_MATRIX_K} group {sg} has {len(matrices)} matrices, "
                f"expected {PRIMARY_CHAINS_PER_GROUP}"
            )
        mean = np.mean(np.stack(matrices, axis=0), axis=0)
        consensus_path = (
            input_root / "metrics" / f"consensus_{sg}_k{PRIMARY_MATRIX_K}.csv"
        )
        consensus = _read_coassign_matrix(consensus_path, donor_order)
        if not np.allclose(mean, consensus, atol=1e-9, rtol=0.0):
            raise ReportError(
                f"Four-chain mean does not match R101 consensus for {sg} k={PRIMARY_MATRIX_K}"
            )
        means[sg] = mean
    return means


def load_report_data(
    input_root: Path,
    coverage_path: Path,
) -> dict[str, Any]:
    input_root = _require_absolute(input_root, "R101 input root")
    coverage_path = _require_absolute(coverage_path, "coverage_v1 table")
    _input_dir(input_root, "R101 input root")
    manifest = _read_json(input_root / "manifest.json", "R101 manifest")
    chains, donor_order = _validate_manifest(manifest)
    summary = _read_json(input_root / "metrics" / "summary.json", "R101 summary")
    _validate_completion(summary, chains)

    metrics = input_root / "metrics"
    summary_by_id = _load_chain_summary(metrics / "chain_summary.tsv", chains)
    labels_by_chain = _load_chain_labels(
        metrics / "individual_labels.tsv", chains, summary_by_id, donor_order
    )
    pairs = _load_within_pairs(metrics / "chain_pair_metrics.tsv", chains)
    coverage = _load_coverage(coverage_path, donor_order)
    mean_coassign = _load_primary_mean(input_root, chains, donor_order)

    chain_by_id = {str(chain["chain_id"]): chain for chain in chains}
    return {
        "input_root": input_root,
        "coverage_path": coverage_path,
        "manifest": manifest,
        "summary": summary,
        "chains": chains,
        "chain_by_id": chain_by_id,
        "chain_summary": summary_by_id,
        "labels": labels_by_chain,
        "donor_order": donor_order,
        "coverage": coverage,
        "within_pairs": pairs,
        "mean_coassign": mean_coassign,
    }


def _primary_chains(data: Mapping[str, Any], sg: str) -> list[dict[str, Any]]:
    chains = [
        chain
        for chain in data["chains"]
        if chain["sg"] == sg and chain["k"] == PRIMARY_MATRIX_K
    ]
    return sorted(chains, key=lambda chain: (chain["seed"], chain["start"]))


def build_tables(data: Mapping[str, Any]) -> dict[str, tuple[tuple[str, ...], list[list[Any]]]]:
    donor_order = data["donor_order"]
    coverage = data["coverage"]
    chain_summary = data["chain_summary"]
    labels = data["labels"]
    pairs = data["within_pairs"]

    metadata_rows: list[list[Any]] = []
    for index, sample in enumerate(donor_order, start=1):
        record = coverage[sample]
        metadata_rows.append(
            [
                index,
                sample,
                record["area_coarse"],
                record["K10_A"],
                record["K10_B"],
                record["K10_D"],
            ]
        )

    pair_rows_by_chain: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for pair in pairs:
        pair_rows_by_chain[pair["chain1"]].append(pair)
        pair_rows_by_chain[pair["chain2"]].append(pair)
    sensitivity_rows: list[list[Any]] = []
    for sg in SG_ORDER:
        for k in MATRIX_K_VALUES:
            group_chains = sorted(
                (
                    chain
                    for chain in data["chains"]
                    if chain["sg"] == sg and chain["k"] == k
                ),
                key=lambda chain: (chain["seed"], chain["start"]),
            )
            for chain in group_chains:
                chain_id = chain["chain_id"]
                chain_rows = chain_summary[chain_id]
                peer_pairs = pair_rows_by_chain.get(chain_id, [])
                if len(peer_pairs) != PRIMARY_CHAINS_PER_GROUP - 1:
                    raise ReportError(
                        f"Chain {chain_id} does not have three within-k peer pairs"
                    )
                ari_values = [pair["ari"] for pair in peer_pairs]
                diff_values = [pair["coassign_mean_abs_diff"] for pair in peer_pairs]
                sensitivity_rows.append(
                    [
                        sg,
                        k,
                        chain_rows["role"],
                        chain["seed"],
                        chain["start"],
                        chain_id,
                        chain_rows["iterations"],
                        chain_rows["representative_k"],
                        chain_rows["mode_k"],
                        chain_rows["min_k"],
                        chain_rows["max_k"],
                        chain_rows["distinct_k_values"],
                        _format_float(chain_rows["mode_fraction"]),
                        "True" if chain_rows["degenerate"] else "False",
                        N_DONORS,
                        _format_float(min(ari_values)),
                        _format_float(sum(ari_values) / len(ari_values)),
                        _format_float(max(ari_values)),
                        _format_float(sum(diff_values) / len(diff_values)),
                        _format_float(max(diff_values)),
                    ]
                )

    pair_output_rows: list[list[Any]] = []
    for pair in pairs:
        pair_output_rows.append(
            [
                pair["sg"],
                pair["k"],
                pair["relation"],
                pair["chain1"],
                pair["chain2"],
                pair["seed1"],
                pair["seed2"],
                pair["start1"],
                pair["start2"],
                _format_float(pair["ari"]),
                _format_float(pair["coassign_mean_abs_diff"]),
                _format_float(pair["coassign_max_abs_diff"]),
                _format_float(pair["agreement_at_half"]),
                (
                    _format_float(pair["pearson_r"])
                    if pair["pearson_r"] is not None
                    else ""
                ),
                N_DONORS,
            ]
        )

    k10_rows: list[list[Any]] = []
    for sg in SG_ORDER:
        k10_column = K10_COLUMNS[sg]
        k10_values = [coverage[sample][k10_column] for sample in donor_order]
        k10_count = len(set(k10_values))
        for chain in _primary_chains(data, sg):
            chain_id = chain["chain_id"]
            chain_labels = list(labels[chain_id])
            try:
                ari = fs.adjusted_rand(chain_labels, k10_values)
            except fs.Refusal as exc:
                raise ReportError(
                    f"Could not calculate K10 ARI for primary chain {chain_id}"
                ) from exc
            chain_rows = chain_summary[chain_id]
            k10_rows.append(
                [
                    sg,
                    PRIMARY_MATRIX_K,
                    chain["seed"],
                    chain["start"],
                    chain_id,
                    chain_rows["representative_k"],
                    chain_rows["mode_k"],
                    "True" if chain_rows["degenerate"] else "False",
                    N_DONORS,
                    k10_column,
                    k10_count,
                    _format_float(ari),
                ]
            )

    return {
        "sample_metadata": (
            ("donor_index", "sample", "area_coarse", "K10_A", "K10_B", "K10_D"),
            metadata_rows,
        ),
        "sensitivity": (
            (
                "sg",
                "k",
                "role",
                "seed",
                "start",
                "chain_id",
                "iterations",
                "representative_K",
                "sampled_K_mode",
                "sampled_K_min",
                "sampled_K_max",
                "sampled_K_distinct",
                "mode_fraction",
                "degenerate",
                "n_donors",
                "peer_ari_min",
                "peer_ari_mean",
                "peer_ari_max",
                "peer_coassign_mean_abs_diff_mean",
                "peer_coassign_mean_abs_diff_max",
            ),
            sensitivity_rows,
        ),
        "sensitivity_pairs": (
            (
                "sg",
                "k",
                "relation",
                "chain1",
                "chain2",
                "seed1",
                "seed2",
                "start1",
                "start2",
                "ari",
                "coassign_mean_abs_diff",
                "coassign_max_abs_diff",
                "agreement_at_half",
                "pearson_r",
                "n_donors",
            ),
            pair_output_rows,
        ),
        "k10_comparison": (
            (
                "sg",
                "k",
                "seed",
                "start",
                "chain_id",
                "representative_K",
                "sampled_K_mode",
                "degenerate",
                "n_donors",
                "k10_column",
                "k10_n_categories",
                "ari_chain_vs_k10",
            ),
            k10_rows,
        ),
    }


def _primary_summary_lines(data: Mapping[str, Any], sg: str) -> list[str]:
    chains = _primary_chains(data, sg)
    chain_summary = data["chain_summary"]
    coverage = data["coverage"]
    donor_order = data["donor_order"]
    labels = data["labels"]
    k10_column = K10_COLUMNS[sg]
    k10_values = [coverage[sample][k10_column] for sample in donor_order]
    k10_count = len(set(k10_values))
    ari_values = []
    for chain in chains:
        try:
            ari_values.append(
                fs.adjusted_rand(list(labels[chain["chain_id"]]), k10_values)
            )
        except fs.Refusal as exc:
            raise ReportError(
                f"Could not calculate K10 ARI for primary chain {chain['chain_id']}"
            ) from exc
    degenerate = [
        chain["chain_id"]
        for chain in chains
        if chain_summary[chain["chain_id"]]["degenerate"]
    ]
    combo = ", ".join(
        f"{chain['chain_id']} (representative/sampled mode K: "
        f"{chain_summary[chain['chain_id']]['representative_k']}/"
        f"{chain_summary[chain['chain_id']]['mode_k']})"
        for chain in chains
    )
    lines = [
        f"### Subgenome {sg}",
        "",
        f"- Figure: [PNG](primary_k5_{sg}.png) | [PDF](primary_k5_{sg}.pdf)",
        f"- Sample size: n={N_DONORS}; chains: {len(chains)} (all complete).",
        f"- Chains: {combo}.",
        f"- Degenerate chains: {', '.join(degenerate) if degenerate else 'none'}.",
        (
            f"- Existing {k10_column} categories among these donors: {k10_count}; "
            f"chain-to-K10 ARI range: {_format_float(min(ari_values))} to "
            f"{_format_float(max(ari_values))}."
        ),
        "",
    ]
    return lines


def render_summary(
    data: Mapping[str, Any],
    tables: Mapping[str, tuple[tuple[str, ...], list[list[Any]]]],
) -> str:
    summary = data["summary"]
    chain_summary = data["chain_summary"]
    degenerate_by_k: dict[int, list[str]] = defaultdict(list)
    for chain in data["chains"]:
        if chain_summary[chain["chain_id"]]["degenerate"]:
            degenerate_by_k[chain["k"]].append(chain["chain_id"])
    lines = [
        "# R103 LR24 fineSTRUCTURE preliminary display",
        "",
        "**Claim limit:** " + str(summary.get("claim_limit", "")),
        "",
        "## Completion evidence",
        "",
        (
            f"- R101 summary status: `{summary.get('status')}`; "
            f"{summary['counts']['complete_chains']}/"
            f"{summary['counts']['expected_chains']} expected chains complete."
        ),
        (
            f"- Donors: {N_DONORS}; fixed common donor order from the R101 manifest. "
            "All donor IDs are matched by ID, not by row position."
        ),
        (
            "- Every chain's mean-coincidence matrix was parsed; primary k=5 four-chain "
            "means were recomputed and matched the R101 consensus matrices."
        ),
        (
            f"- Per-chain metadata: {len(chain_summary)} chains; labels: "
            f"{len(data['chains']) * N_DONORS} individual records; "
            f"within-k pairs: {len(data['within_pairs'])}."
        ),
        (
            f"- R101c design: four seeds ({', '.join(str(seed) for seed in R101C_SEEDS)}) "
            f"at the single `-I n` start (`start_type={R101C_START_TYPE}`) for every "
            "SG x matrix-k group."
        ),
        "",
        (
            f"Primary matrix k={PRIMARY_MATRIX_K} is shown in three per-subgenome "
            "four-chain mean coassignment heatmaps. Matrix k=10/20 are sensitivity "
            "analyses. The figures use the fixed 24-donor order. Each row label includes "
            "the donor ID, the corresponding subgenome-specific K10 label, and the "
            "coarse region label. K10 labels are not merged across subgenomes."
        ),
        "",
        "## Primary matrix k=5",
        "",
    ]
    for sg in SG_ORDER:
        lines.extend(_primary_summary_lines(data, sg))

    lines.extend(
        [
            "## Sensitivity and chain-pair diagnostics",
            "",
            (
                "- `sensitivity.tsv`: one row per chain, with representative K, sampled "
                "K summary, degenerate flag, and peer-pair ARI/coassignment-difference "
                "summaries."
            ),
            (
                "- `sensitivity_pairs.tsv`: every within-k chain pair, with ARI, mean "
                "and maximum coassignment difference, agreement at 0.5, and Pearson r."
            ),
            "- `k10_comparison.tsv`: every primary k=5 chain compared with its own SG's "
            "existing K10 labels using ARI.",
            (
                "- Degenerate chains by matrix k: "
                + "; ".join(
                    f"k={k}: {len(degenerate_by_k.get(k, []))}"
                    for k in MATRIX_K_VALUES
                )
                + "."
            ),
            (
                "- R101 short-chain gate flags (not a convergence test): "
                f"primary_k5_gate_pass={summary.get('primary_k5_gate_pass')}; "
                f"all_short_chain_gates_pass={summary.get('all_short_chain_gates_pass')}."
            ),
            "",
            "## K10 and region metadata",
            "",
            (
                "- `sample_metadata.tsv` lists the fixed 24-donor order with "
                "`K10_A`, `K10_B`, `K10_D`, and `area_coarse`."
            ),
            (
                "- The K10 columns are existing per-subgenome coverage labels; they are "
                "not R101 cluster labels and are not merged across A/B/D."
            ),
            (
                "- Chain-to-K10 ARI is label-invariant: it uses no label matching and "
                "does not force the chain partition to have 10 groups."
            ),
            (
                "- Region labels are coarse existing metadata, not geographic origin, "
                "ancestry, or biological-cluster inference."
            ),
            (
                "- Degenerate means the R101 flag for representative K or sampled mode "
                "K equal to 1 or 24; it is not a biological-quality claim."
            ),
            "",
            "No formal convergence, biological cluster, ancestry, geographic origin, "
            "or production inference is established.",
            "",
        ]
    )
    return "\n".join(lines)


def _write_tsv_exclusive(
    path: Path, columns: Sequence[str], rows: Sequence[Sequence[Any]]
) -> None:
    if path.exists() or path.is_symlink():
        raise ReportError(f"Refusing to overwrite report file: {path}")
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def _plot_primary_heatmaps(
    data: Mapping[str, Any], output_root: Path
) -> list[str]:
    try:
        os.environ.setdefault("MPLBACKEND", "Agg")
        from infra.utils.graph import plot_heatmap_custom
    except (ImportError, ModuleNotFoundError) as exc:
        raise ReportError(
            "Could not import infra.utils.graph.plot_heatmap_custom; "
            "set PYTHONPATH to include src/python"
        ) from exc

    donor_order = data["donor_order"]
    coverage = data["coverage"]
    written: list[str] = []
    x_labels = list(donor_order)
    for sg in SG_ORDER:
        k10_column = K10_COLUMNS[sg]
        y_labels = [
            f"{sample} | {k10_column} {coverage[sample][k10_column]} | "
            f"{coverage[sample]['area_coarse']}"
            for sample in donor_order
        ]
        for suffix in ("png", "pdf"):
            filename = output_root / f"primary_k5_{sg}.{suffix}"
            if filename.exists() or filename.is_symlink():
                raise ReportError(f"Refusing to overwrite report figure: {filename}")
            plot_heatmap_custom(
                data["mean_coassign"][sg],
                x_labels,
                y_labels,
                (
                    f"Subgenome {sg} | primary matrix k={PRIMARY_MATRIX_K} | "
                    f"4-chain mean coassignment | n={N_DONORS} | "
                    "conditional exploratory"
                ),
                str(filename),
                xlabel="Donor",
                ylabel="Donor (ID | K10 | region)",
                cmap="viridis",
                cbar_label="Mean coassignment",
                x_tick_step=1,
                y_tick_step=1,
                x_rotation=90,
                y_rotation=0,
                vmin=0.0,
                vmax=1.0,
            )
            written.append(str(filename))
    return written


def run_report(
    input_root: Path,
    coverage_path: Path,
    output_root: Path,
) -> dict[str, Any]:
    input_root = _require_absolute(Path(input_root), "R101 input root")
    coverage_path = _require_absolute(Path(coverage_path), "coverage_v1 table")
    output_root = _require_absolute(Path(output_root), "report output root")
    _ensure_new_output(output_root)
    data = load_report_data(input_root, coverage_path)
    tables = build_tables(data)
    summary_text = render_summary(data, tables)

    output_root.mkdir(mode=0o755, exist_ok=False)
    written: list[str] = []
    for name, (columns, rows) in tables.items():
        path = output_root / f"{name}.tsv"
        _write_tsv_exclusive(path, columns, rows)
        written.append(str(path))
    summary_path = output_root / "summary.md"
    if summary_path.exists() or summary_path.is_symlink():
        raise ReportError(f"Refusing to overwrite report summary: {summary_path}")
    with summary_path.open("x", encoding="utf-8", newline="") as handle:
        handle.write(summary_text)
    written.append(str(summary_path))
    written.extend(_plot_primary_heatmaps(data, output_root))
    return {
        "output_root": str(output_root),
        "schema": REPORT_SCHEMA,
        "n_donors": N_DONORS,
        "chain_count": EXPECTED_CHAINS,
        "files": written,
        "mean_coassign": data["mean_coassign"],
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build the R103 primary k=5 coassignment report from a complete "
            "R101 lr24_fs_v1 result and coverage_v1 metadata."
        )
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
        help=f"Completed R101 output root (default: {DEFAULT_INPUT})",
    )
    parser.add_argument(
        "--coverage",
        type=Path,
        default=DEFAULT_COVERAGE,
        help=f"coverage_v1 sample table (default: {DEFAULT_COVERAGE})",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help=f"New exclusive report root (default: {DEFAULT_OUTPUT})",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        result = run_report(args.input, args.coverage, args.output)
    except (ReportError, FileExistsError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        json.dumps(
            {
                "output_root": result["output_root"],
                "n_donors": result["n_donors"],
                "chain_count": result["chain_count"],
                "files": result["files"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
