#!/usr/bin/env python3
"""CL1576 projection onto frozen LR community group-mean baselines.

This module fits a non-negative combination of group-mean donor-propagated
profiles to each target's donor-copy profile.  It is deliberately independent
of fineSTRUCTURE: only the official representative strict-IBD and raw network
partitions are consumed, and the two partitions are reported in separate
namespaces.  It does not infer communities, align raw and strict group numbers,
or aggregate fineSTRUCTURE chains.

The primary reference is the strict-IBD representative community partition.
The raw representative partition is a sensitivity analysis.  For each target
the profile is row-normalized before donor-group means are formed.  LR targets
exclude themselves from their own group's basis (n_k - 1); CL targets are not
cohort members and use n_k.  A basis column is renormalized after averaging.
Weights are reported from the raw NNLS solver and after normalization to sum
one.  Direct group shares are computed independently from the target profile.

The default mode is a read-only, stdout-only trial.  Only an explicit
``--execute --output-dir`` creates a new directory and exclusively writes
results.  No existing file is overwritten, and no partial output is cleaned up.

CL mode must explicitly bind the official CL ``combine_status.json`` plus the
seven per-chromosome matrices and the frozen official ``cl.ids`` SHA-256.  It
also verifies the external manifest/sources SHAs, all source shard statuses,
and the exact contiguous recipient order.  Simulated tests use in-memory
fixtures only and never read CL data.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.optimize import nnls

N_LR = 1964
N_CL = 1576
N_CHROMOSOMES = 7
SUBGENOMES = ("A", "B", "D")
COMBINE_STATUS_SCHEMA = "wheat_cp_lr1964_cp_combine_status_v1"
COMBINE_PLAN_SCHEMA = "wheat_cp_lr1964_cp_combine_plan_v1"
SHARD_STATUS_SCHEMA = "wheat_cp_lr1964_shard_v1"
SOURCE_STAGE = "single_shard"
COMBINE_STAGE = "subgenome_combine"
PLAN_STAGE = "combine_plan_only"
CL_COMBINE_STATUS_SCHEMA = "wheat_cp_cl1576_combine_status_v1"
CL_SHARD_STATUS_SCHEMA = "wheat_cp_cl1576_shard_v1"
CL_SHARD_STAGE = "single_cl_shard"
CL_EXPECTED_SHARDS = 33
CL_CHUNK_SIZE = 48
CL_FINAL_SHARD_SIZE = 40
CL_MANIFEST_HEADER = (
    "kind",
    "sg",
    "chromosome",
    "file",
    "bytes",
    "sha256",
    "rows",
    "donor_columns",
    "row_sum_min",
    "row_sum_max",
    "recompute_from",
)
CL_SOURCES_HEADER = (
    "sg",
    "chromosome",
    "shard_id",
    "status_file",
    "status_sha256",
    "provenance_file",
    "provenance_sha256",
    "log_file",
    "log_sha256",
    "chunkcounts_file",
    "chunkcounts_sha256",
    "parameters_sha256",
    "runner_sha256",
    "cp_binary_sha256",
    "recipient_count",
)
# Frozen by the official cl1576_cp.py driver (EXPECTED_CL_IDS_SHA256).
CL_IDS_SHA256 = "44a2a33c8d9a1578de3f84d3a8b43574a64f1c450440760e5c037cab80dddd33"
NETWORK_THRESHOLD = 0.01
NETWORK_RESOLUTION = 1.0
LR95_REFERENCE_INCLUDES_SELF = True
CONDITION_POLICY = "report_only"
COMBINE_INPUT_SUFFIXES = (
    "chunkcounts.out",
    "chunklengths.out",
    "mutationprobs.out",
    "regionchunkcounts.out",
    "regionsquaredchunkcounts.out",
)
SUM_RTOL = 1e-10
SUM_ATOL = 1e-8
CF_RTOL = 1e-12
SHA_PATTERN = re.compile(r"^[0-9a-f]{64}$")
PROB_EPS = 0.0

SUMMARY_SCHEMA = "cl1576_nnls_read_only_summary_v1"


class NNLSRefusal(ValueError):
    """A refused input, inconsistent contract, or unsafe output path."""


def _refuse(message: str) -> None:
    raise NNLSRefusal(message)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _require_sha(value: Any, label: str) -> str:
    if not isinstance(value, str) or not SHA_PATTERN.fullmatch(value):
        _refuse(f"{label} must be a lowercase 64-hex SHA-256: {value!r}")
    return value


def _assert_real_file(path: Any, label: str) -> Path:
    candidate = Path(path)
    if not candidate.is_absolute():
        _refuse(f"{label} must be an absolute path: {candidate}")
    try:
        real = Path(os.path.realpath(str(candidate)))
        info = candidate.lstat()
    except FileNotFoundError:
        _refuse(f"{label} does not exist: {candidate}")
    except OSError as exc:
        _refuse(f"{label} cannot be inspected: {exc}")
    if real != candidate:
        _refuse(f"{label} contains a symlink or non-canonical component: {candidate}")
    if stat.S_ISLNK(info.st_mode):
        _refuse(f"{label} is a symlink: {candidate}")
    if not stat.S_ISREG(info.st_mode):
        _refuse(f"{label} is not a regular file: {candidate}")
    return candidate


def _read_bytes(
    path: Any, label: str, expected_sha256: str | None = None
) -> tuple[bytes, str]:
    candidate = _assert_real_file(path, label)
    try:
        data = candidate.read_bytes()
    except OSError as exc:
        _refuse(f"{label} cannot be read: {exc}")
    actual = _sha256_bytes(data)
    if expected_sha256 is not None:
        _require_sha(expected_sha256, f"{label} expected SHA-256")
        if actual != expected_sha256:
            _refuse(
                f"{label} SHA-256 mismatch: actual={actual} expected={expected_sha256}"
            )
    return data, actual


def _reject_json_constant(value: str) -> None:
    _refuse(f"JSON contains a non-finite number: {value}")


def _parse_json_bytes(data: bytes, label: str) -> Any:
    try:
        text = data.decode("utf-8")
        value = json.loads(text, parse_constant=_reject_json_constant)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _refuse(f"{label} is not valid UTF-8 JSON: {exc}")
    return value


def _load_json_file(
    path: Any, expected_sha256: str, label: str
) -> tuple[Any, str]:
    data, actual = _read_bytes(path, label, expected_sha256)
    return _parse_json_bytes(data, label), actual


def _require_dict(value: Any, label: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        _refuse(f"{label} must be a JSON object")
    return value


def _same_path(left: Any, right: Any) -> bool:
    return os.path.normpath(str(left)) == os.path.normpath(str(right))


def _as_int(value: Any, label: str) -> int:
    if isinstance(value, bool):
        _refuse(f"{label} must be an integer")
    try:
        parsed = int(value)
    except (TypeError, ValueError):
        _refuse(f"{label} must be an integer: {value!r}")
    if isinstance(value, float) and not value.is_integer():
        _refuse(f"{label} must be an integer: {value!r}")
    return parsed


def _as_positive_float(value: Any, label: str) -> float:
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        _refuse(f"{label} must be a finite positive number: {value!r}")
    if not math.isfinite(parsed) or parsed <= 0.0:
        _refuse(f"{label} must be a finite positive number: {value!r}")
    return parsed


def _as_nonnegative_float(value: Any, label: str) -> float:
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        _refuse(f"{label} must be a finite nonnegative number: {value!r}")
    if not math.isfinite(parsed) or parsed < 0.0:
        _refuse(f"{label} must be a finite nonnegative number: {value!r}")
    return parsed


def _truthy(value: Any, label: str) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        lowered = value.strip().lower()
        if lowered in ("true", "1"):
            return True
        if lowered in ("false", "0"):
            return False
    _refuse(f"{label} is not a boolean value: {value!r}")


def _close_float(left: float, right: float, label: str) -> None:
    if not math.isclose(left, right, rel_tol=CF_RTOL, abs_tol=0.0):
        _refuse(f"{label} differs: {left!r} != {right!r}")


def _chromosomes(sg: str) -> tuple[str, ...]:
    if sg not in SUBGENOMES:
        _refuse(f"subgenome must be one of {SUBGENOMES}: {sg!r}")
    return tuple(f"chr{i}{sg}" for i in range(1, N_CHROMOSOMES + 1))


@dataclass(frozen=True)
class ChromSpec:
    chromosome: str
    path: Path
    sha256: str


@dataclass
class FitBatch:
    raw_weights: np.ndarray
    normalized_weights: np.ndarray
    S: np.ndarray
    residual_raw: np.ndarray
    residual_norm: np.ndarray
    rank: np.ndarray
    condition: np.ndarray
    target_valid: np.ndarray
    basis_hash: tuple[str, ...] | None = None
    group_sums: np.ndarray | None = None
    full_basis: np.ndarray | None = None


@dataclass
class ResidualAnnotation:
    threshold_raw: float
    threshold_norm: float
    rank_raw: np.ndarray
    percentile_raw: np.ndarray
    rank_norm: np.ndarray
    percentile_norm: np.ndarray
    above_raw: np.ndarray
    above_norm: np.ndarray


@dataclass
class Partition:
    mode: str
    run_id: str
    seed: int
    K: int
    groups: tuple[str, ...]
    group_keys: tuple[str, ...]
    labels: np.ndarray
    sizes: np.ndarray
    membership_sha256: str


@dataclass
class HoldoutRanges:
    n_valid: np.ndarray
    raw_min: np.ndarray
    raw_max: np.ndarray
    raw_range: np.ndarray
    norm_min: np.ndarray
    norm_max: np.ndarray
    norm_range: np.ndarray
    S_min: np.ndarray
    S_max: np.ndarray
    res_raw_min: np.ndarray
    res_raw_max: np.ndarray
    res_norm_min: np.ndarray
    res_norm_max: np.ndarray


@dataclass
class PartitionRun:
    partition: Partition
    batch: FitBatch
    direct_shares: np.ndarray
    annotation: ResidualAnnotation
    states: list[str]
    admissible: np.ndarray
    holdout_batches: list[FitBatch]
    holdout_ranges: HoldoutRanges
    removed_batch: FitBatch
    donor_indices: np.ndarray
    donor_counts: np.ndarray
    donor_group_keys: tuple[str, ...]


@dataclass
class RunResult:
    sg: str
    lr_only: bool
    lr_ids: tuple[str, ...]
    cl_ids: tuple[str, ...] | None
    target_ids: tuple[str, ...]
    target_kinds: tuple[str, ...]
    partitions: dict[str, Partition]
    runs: dict[str, PartitionRun]
    validation: dict[str, Any]
    inputs: dict[str, Any]
    lr_cfactor: float
    cl_cfactor: float | None


def parse_ids_bytes(data: bytes, expected_count: int, label: str) -> tuple[str, ...]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _refuse(f"{label} is not UTF-8: {exc}")
    lines = text.splitlines()
    if len(lines) != expected_count:
        _refuse(
            f"{label} must contain exactly {expected_count} IDs; got {len(lines)}"
        )
    for index, ident in enumerate(lines, 1):
        if not ident:
            _refuse(f"{label} line {index} is empty")
        if ident != ident.strip() or any(char.isspace() for char in ident):
            _refuse(f"{label} line {index} contains whitespace: {ident!r}")
    first_seen: dict[str, int] = {}
    for index, ident in enumerate(lines, 1):
        if ident in first_seen:
            _refuse(
                f"{label} duplicates {ident!r} at lines {first_seen[ident]} and {index}"
            )
        first_seen[ident] = index
    return tuple(lines)


def _read_ids_file(
    path: Any, expected_sha256: str, expected_count: int, label: str
) -> tuple[str, ...]:
    data, _ = _read_bytes(path, label, expected_sha256)
    return parse_ids_bytes(data, expected_count, label)


def parse_chunkcounts_bytes(
    data: bytes,
    expected_rows: Sequence[str],
    expected_donors: Sequence[str],
    label: str,
    *,
    require_cfactor: bool = False,
) -> tuple[np.ndarray, float | None]:
    """Parse a ChromoPainter chunkcounts matrix from bytes.

    The first line may be ``#Cfactor <positive finite>`` followed by a
    ``Recipient <1964 donor IDs>`` header.  Per-chromosome merged matrices may
    omit the Cfactor line and start directly with the Recipient header.  Every
    row is checked for exact recipient order, width, non-negativity, finiteness,
    and absence of trailing rows.
    """
    expected_rows = tuple(expected_rows)
    expected_donors = tuple(expected_donors)
    if len(set(expected_rows)) != len(expected_rows):
        _refuse(f"{label}: expected recipient IDs are not unique")
    if len(set(expected_donors)) != len(expected_donors):
        _refuse(f"{label}: expected donor IDs are not unique")

    stream = io.BytesIO(data)
    first = stream.readline()
    if not first:
        _refuse(f"{label} is empty")
    cfactor: float | None = None
    if first.startswith(b"#Cfactor"):
        cfactor = _parse_cfactor_line(first, label)
        header = stream.readline()
    else:
        header = first
    if not header:
        _refuse(f"{label} lacks a Recipient header")
    header_tokens = header.split()
    if not header_tokens or header_tokens[0] != b"Recipient":
        _refuse(f"{label} header must start with Recipient")
    if len(header_tokens) != len(expected_donors) + 1:
        _refuse(
            f"{label} donor-column count {len(header_tokens) - 1} "
            f"!= expected {len(expected_donors)}"
        )
    try:
        donors = tuple(token.decode("utf-8") for token in header_tokens[1:])
    except UnicodeDecodeError as exc:
        _refuse(f"{label} donor IDs are not UTF-8: {exc}")
    if len(set(donors)) != len(donors):
        _refuse(f"{label} donor header contains duplicate IDs")
    if donors != expected_donors:
        mismatch = next(
            (
                index
                for index, (got, expected) in enumerate(zip(donors, expected_donors))
                if got != expected
            ),
            len(donors),
        )
        _refuse(
            f"{label} donor order differs at index {mismatch}: "
            f"{donors[mismatch] if mismatch < len(donors) else '<missing>'!r} "
            f"!= {expected_donors[mismatch] if mismatch < len(expected_donors) else '<extra>'!r}"
        )

    values = np.empty((len(expected_rows), len(expected_donors)), dtype=np.float64)
    for row_index, expected_recipient in enumerate(expected_rows):
        line = stream.readline()
        if not line:
            _refuse(
                f"{label} ended before row {row_index + 1} "
                f"({expected_recipient})"
            )
        tokens = line.split()
        if len(tokens) != len(expected_donors) + 1:
            _refuse(
                f"{label} row {row_index + 1} has {len(tokens) - 1} values, "
                f"expected {len(expected_donors)}"
            )
        try:
            recipient = tokens[0].decode("utf-8")
        except UnicodeDecodeError as exc:
            _refuse(f"{label} row {row_index + 1} recipient is not UTF-8: {exc}")
        if recipient != expected_recipient:
            _refuse(
                f"{label} recipient order differs at row {row_index + 1}: "
                f"{recipient!r} != {expected_recipient!r}"
            )
        try:
            row = np.fromiter(
                (float(token) for token in tokens[1:]),
                dtype=np.float64,
                count=len(expected_donors),
            )
        except ValueError as exc:
            _refuse(f"{label} row {row_index + 1} has a non-numeric value: {exc}")
        if not np.isfinite(row).all():
            _refuse(f"{label} row {row_index + 1} contains a non-finite value")
        if (row < 0.0).any():
            _refuse(f"{label} row {row_index + 1} contains a negative value")
        values[row_index] = row

    if stream.read().strip():
        _refuse(f"{label} contains trailing content after the last recipient row")
    if require_cfactor and cfactor is None:
        _refuse(f"{label} must contain a #Cfactor line")
    return values, cfactor


def _parse_cfactor_line(line: bytes, label: str) -> float:
    tokens = line.split()
    if len(tokens) != 2 or tokens[0] != b"#Cfactor":
        _refuse(f"{label} has a malformed #Cfactor line")
    try:
        value = float(tokens[1])
    except ValueError as exc:
        _refuse(f"{label} Cfactor is not numeric: {exc}")
    if not math.isfinite(value) or value <= 0.0:
        _refuse(f"{label} Cfactor must be finite and positive: {value!r}")
    return value


def _load_matrix_file(
    spec: ChromSpec,
    expected_rows: Sequence[str],
    expected_donors: Sequence[str],
    label: str,
    *,
    require_cfactor: bool = False,
    expected_bytes: int | None = None,
) -> tuple[np.ndarray, float | None]:
    data, _ = _read_bytes(spec.path, label, spec.sha256)
    if expected_bytes is not None and len(data) != expected_bytes:
        _refuse(f"{label} is {len(data)} bytes; combine status declares {expected_bytes}")
    return parse_chunkcounts_bytes(
        data,
        expected_rows,
        expected_donors,
        label,
        require_cfactor=require_cfactor,
    )


def _parse_chrom_specs(
    specs: Sequence[str], expected_chromosomes: Sequence[str], label: str
) -> tuple[ChromSpec, ...]:
    parsed: list[ChromSpec] = []
    for item in specs:
        if item.count("=") < 2:
            _refuse(f"{label} expected CHROM=PATH=SHA256, got {item!r}")
        chrom, rest = item.split("=", 1)
        path_text, sha256 = rest.rsplit("=", 1)
        _require_sha(sha256, f"{label} {chrom} SHA-256")
        path = Path(path_text)
        if not path.is_absolute():
            _refuse(f"{label} {chrom} path must be absolute: {path}")
        parsed.append(ChromSpec(chrom, path, sha256))
    found = tuple(spec.chromosome for spec in parsed)
    if found != tuple(expected_chromosomes):
        _refuse(
            f"{label} chromosome order must be {tuple(expected_chromosomes)}; got {found}"
        )
    return tuple(parsed)


def _group_sizes(labels: np.ndarray, K: int) -> np.ndarray:
    sizes = np.bincount(labels, minlength=K).astype(np.int64)
    if sizes.sum() != len(labels):
        _refuse("group sizes do not cover all cohort members")
    return sizes


def _group_indicator(labels: np.ndarray, K: int) -> np.ndarray:
    indicator = np.zeros((K, len(labels)), dtype=np.float64)
    indicator[labels, np.arange(len(labels))] = 1.0
    return indicator


def _normalize_counts(
    counts: np.ndarray,
    label: str,
    *,
    allow_zero_rows: bool = False,
    allow_tiny_negative: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.asarray(counts, dtype=np.float64)
    if matrix.ndim != 2:
        _refuse(f"{label} must be a two-dimensional matrix")
    if not np.isfinite(matrix).all():
        _refuse(f"{label} contains a non-finite count")
    minimum = float(matrix.min()) if matrix.size else 0.0
    if minimum < 0.0:
        if allow_tiny_negative and minimum >= -SUM_ATOL:
            matrix = np.where(matrix < 0.0, 0.0, matrix)
        else:
            _refuse(f"{label} contains a negative count: {minimum!r}")
    row_sums = matrix.sum(axis=1)
    if not np.isfinite(row_sums).all():
        _refuse(f"{label} has a non-finite row sum")
    if not allow_zero_rows and (row_sums <= 0.0).any():
        bad = int(np.flatnonzero(row_sums <= 0.0)[0])
        _refuse(f"{label} row {bad + 1} has a non-positive total")
    normalized = np.zeros_like(matrix)
    positive = row_sums > 0.0
    normalized[positive] = matrix[positive] / row_sums[positive, None]
    return normalized, row_sums


def _normalize_basis_columns(means: np.ndarray) -> np.ndarray:
    sums = means.sum(axis=1)
    normalized = np.zeros_like(means)
    good = sums > 0.0
    normalized[good] = means[good] / sums[good, None]
    return normalized


def _basis_rank_condition(B: np.ndarray) -> tuple[int, float]:
    singular = np.linalg.svd(B, full_matrices=False, compute_uv=False)
    if singular.size == 0:
        return 0, math.inf
    smax = float(singular[0])
    tol = smax * max(B.shape) * np.finfo(np.float64).eps
    rank = int((singular > tol).sum())
    smin = float(singular[-1])
    if smax <= 0.0 or smin <= 0.0:
        return rank, math.inf
    return rank, float(smax / smin)


def _basis_hash(B: np.ndarray) -> str:
    return hashlib.sha256(
        np.ascontiguousarray(B, dtype="<f8").tobytes()
    ).hexdigest()


def fit_projection_batch(
    X_ref: np.ndarray,
    X_targets: np.ndarray,
    labels: np.ndarray,
    group_sizes: np.ndarray,
    self_indices: np.ndarray,
    *,
    compute_basis_hash: bool = False,
) -> FitBatch:
    """Fit targets against target-specific group-mean baselines.

    ``X_ref`` and ``X_targets`` are already row-normalized profile matrices.
    ``self_indices[t]`` is the LR cohort index to exclude from its own group
    for that target, or -1 for a CL target.  The basis columns are normalized
    after forming means and after any self-exclusion.
    """
    X_ref = np.asarray(X_ref, dtype=np.float64)
    X_targets = np.asarray(X_targets, dtype=np.float64)
    labels = np.asarray(labels, dtype=np.int64)
    sizes = np.asarray(group_sizes, dtype=np.int64)
    self_indices = np.asarray(self_indices, dtype=np.int64)
    if X_ref.ndim != 2 or X_targets.ndim != 2 or X_ref.shape[1] != X_targets.shape[1]:
        _refuse("reference and target profiles have incompatible shapes")
    if X_ref.shape[0] != len(labels):
        _refuse("reference labels are inconsistent with the cohort")
    K = len(sizes)
    if self_indices.shape[0] != X_targets.shape[0]:
        _refuse("self-index length differs from target rows")
    if (labels < 0).any() or (labels >= K).any():
        _refuse("labels contain an out-of-range group index")
    if (self_indices < -1).any() or (
        self_indices >= X_ref.shape[0]
    ).any():
        _refuse("self-index contains an out-of-range reference index")
    base_indicator = _group_indicator(labels, K)
    group_sums = base_indicator @ X_ref
    group_means = group_sums / sizes[:, None]
    full_basis = _normalize_basis_columns(group_means)

    m = X_targets.shape[0]
    raw_weights = np.zeros((m, K), dtype=np.float64)
    normalized_weights = np.full((m, K), math.nan, dtype=np.float64)
    S_values = np.zeros(m, dtype=np.float64)
    residual_raw = np.full(m, math.nan, dtype=np.float64)
    residual_norm = np.full(m, math.nan, dtype=np.float64)
    ranks = np.zeros(m, dtype=np.int64)
    conditions = np.full(m, math.inf, dtype=np.float64)
    target_valid = np.zeros(m, dtype=bool)
    hashes: list[str] | None = [] if compute_basis_hash else None

    for target_index in range(m):
        self_index = int(self_indices[target_index])
        basis = full_basis
        if self_index >= 0:
            basis = full_basis.copy()
            own_group = int(labels[self_index])
            available = int(sizes[own_group] - 1)
            if available > 0:
                column = (group_sums[own_group] - X_ref[self_index]) / available
                column_sum = float(column.sum())
                if column_sum > 0.0:
                    basis[own_group] = column / column_sum
                else:
                    basis[own_group] = 0.0
            else:
                basis[own_group] = 0.0
        if hashes is not None:
            hashes.append(_basis_hash(basis))
        target = X_targets[target_index]
        valid = bool(np.isfinite(target).all() and float(target.sum()) > 0.0)
        target_valid[target_index] = valid
        rank, condition = _basis_rank_condition(basis)
        ranks[target_index] = rank
        conditions[target_index] = condition
        if not valid:
            continue
        try:
            raw, _ = nnls(basis.T, target, maxiter=1000)
        except RuntimeError as exc:
            _refuse(f"NNLS did not converge for target {target_index}: {exc}")
        raw = np.asarray(raw, dtype=np.float64)
        if (raw < 0.0).any() or not np.isfinite(raw).all():
            _refuse("NNLS returned a negative or non-finite weight")
        raw_weights[target_index] = raw
        S_values[target_index] = float(raw.sum())
        residual_raw[target_index] = float(np.linalg.norm(basis.T @ raw - target))
        if S_values[target_index] > 0.0:
            p = raw / S_values[target_index]
            normalized_weights[target_index] = p
            residual_norm[target_index] = float(
                np.linalg.norm(basis.T @ p - target)
            )
    return FitBatch(
        raw_weights=raw_weights,
        normalized_weights=normalized_weights,
        S=S_values,
        residual_raw=residual_raw,
        residual_norm=residual_norm,
        rank=ranks,
        condition=conditions,
        target_valid=target_valid,
        basis_hash=tuple(hashes) if hashes is not None else None,
        group_sums=group_sums,
        full_basis=full_basis,
    )


def fit_remove_max_donor_batch(
    X_ref: np.ndarray,
    X_targets: np.ndarray,
    labels: np.ndarray,
    group_sizes: np.ndarray,
    self_indices: np.ndarray,
    donor_indices: np.ndarray,
    *,
    compute_basis_hash: bool = False,
) -> FitBatch:
    """Refit each target after dropping its max-copy donor dimension/person.

    For every group, the removed donor's reference vector is subtracted (and
    its count removed); the donor coordinate is then deleted from every vector,
    and the target and each basis column are renormalized over the remaining
    dimensions.  A LR target remains excluded from its own group as well.
    """
    X_ref = np.asarray(X_ref, dtype=np.float64)
    X_targets = np.asarray(X_targets, dtype=np.float64)
    labels = np.asarray(labels, dtype=np.int64)
    sizes = np.asarray(group_sizes, dtype=np.int64)
    self_indices = np.asarray(self_indices, dtype=np.int64)
    donor_indices = np.asarray(donor_indices, dtype=np.int64)
    if X_ref.ndim != 2 or X_targets.ndim != 2 or X_ref.shape[1] != X_targets.shape[1]:
        _refuse("reference and target profiles have incompatible shapes")
    if X_targets.shape[0] != donor_indices.shape[0]:
        _refuse("donor-index length differs from target rows")
    if (donor_indices < 0).any() or (donor_indices >= X_ref.shape[0]).any():
        _refuse("donor-index contains an out-of-range reference index")
    K = len(sizes)
    m = X_targets.shape[0]
    n = X_ref.shape[0]
    indicator = _group_indicator(labels, K)
    group_sums = indicator @ X_ref

    raw_weights = np.zeros((m, K), dtype=np.float64)
    normalized_weights = np.full((m, K), math.nan, dtype=np.float64)
    S_values = np.zeros(m, dtype=np.float64)
    residual_raw = np.full(m, math.nan, dtype=np.float64)
    residual_norm = np.full(m, math.nan, dtype=np.float64)
    ranks = np.zeros(m, dtype=np.int64)
    conditions = np.full(m, math.inf, dtype=np.float64)
    target_valid = np.zeros(m, dtype=bool)
    hashes: list[str] | None = [] if compute_basis_hash else None

    for target_index in range(m):
        donor_index = int(donor_indices[target_index])
        self_index = int(self_indices[target_index])
        remaining = np.ones(n, dtype=bool)
        remaining[donor_index] = False
        basis = np.zeros((K, n - 1), dtype=np.float64)
        for group in range(K):
            available = int(sizes[group])
            column = group_sums[group].copy()
            own = self_index >= 0 and int(labels[self_index]) == group
            if own:
                available -= 1
                column = column - X_ref[self_index]
            if donor_index != self_index and int(labels[donor_index]) == group:
                available -= 1
                column = column - X_ref[donor_index]
            if available <= 0:
                continue
            column = column[remaining]
            column_sum = float(column.sum())
            if column_sum > 0.0:
                basis[group] = column / column_sum
        if hashes is not None:
            hashes.append(_basis_hash(basis))
        target = X_targets[target_index][remaining]
        target_sum = float(target.sum())
        valid = bool(np.isfinite(target).all() and target_sum > 0.0)
        target_valid[target_index] = valid
        rank, condition = _basis_rank_condition(basis)
        ranks[target_index] = rank
        conditions[target_index] = condition
        if not valid:
            continue
        target = target / target_sum
        try:
            raw, _ = nnls(basis.T, target, maxiter=1000)
        except RuntimeError as exc:
            _refuse(f"NNLS did not converge for donor-removal target {target_index}: {exc}")
        raw = np.asarray(raw, dtype=np.float64)
        if (raw < 0.0).any() or not np.isfinite(raw).all():
            _refuse("NNLS returned a negative or non-finite weight")
        raw_weights[target_index] = raw
        S_values[target_index] = float(raw.sum())
        residual_raw[target_index] = float(np.linalg.norm(basis.T @ raw - target))
        if S_values[target_index] > 0.0:
            p = raw / S_values[target_index]
            normalized_weights[target_index] = p
            residual_norm[target_index] = float(
                np.linalg.norm(basis.T @ p - target)
            )
    return FitBatch(
        raw_weights=raw_weights,
        normalized_weights=normalized_weights,
        S=S_values,
        residual_raw=residual_raw,
        residual_norm=residual_norm,
        rank=ranks,
        condition=conditions,
        target_valid=target_valid,
        basis_hash=tuple(hashes) if hashes is not None else None,
    )


def select_max_donors(raw_target_rows: np.ndarray) -> np.ndarray:
    matrix = np.asarray(raw_target_rows, dtype=np.float64)
    if matrix.ndim != 2 or not np.isfinite(matrix).all():
        _refuse("target count matrix for max-donor selection is invalid")
    if (matrix < 0.0).any():
        _refuse("target count matrix for max-donor selection has negative values")
    return np.argmax(matrix, axis=1).astype(np.int64)


def fit_leave_one_chromosome(
    partitions: Mapping[str, Partition],
    lr_total: np.ndarray,
    lr_chromosomes: Sequence[np.ndarray],
    cl_total: np.ndarray | None,
    cl_chromosomes: Sequence[np.ndarray] | None,
) -> dict[str, list[FitBatch]]:
    """Recompute both reference and targets for each held-out chromosome.

    This deliberately starts again from the remaining counts.  It does not
    delete a column from an already-fitted basis or reuse earlier weights.
    """
    lr_total = np.asarray(lr_total, dtype=np.float64)
    lr_chromosomes = [np.asarray(item, dtype=np.float64) for item in lr_chromosomes]
    if len(lr_chromosomes) != N_CHROMOSOMES:
        _refuse("LR chromosome list must contain exactly seven matrices")
    for matrix in lr_chromosomes:
        if matrix.shape != lr_total.shape:
            _refuse("LR chromosome matrix shape differs from the combined matrix")
    if cl_total is not None:
        cl_total = np.asarray(cl_total, dtype=np.float64)
        if cl_chromosomes is None or len(cl_chromosomes) != N_CHROMOSOMES:
            _refuse("CL chromosome list must contain exactly seven matrices")
        cl_chromosomes = [np.asarray(item, dtype=np.float64) for item in cl_chromosomes]
        for matrix in cl_chromosomes:
            if matrix.shape != cl_total.shape:
                _refuse("CL chromosome matrix shape differs from the CL total")
    elif cl_chromosomes is not None:
        _refuse("CL chromosome matrices supplied without a CL total")

    n_lr = lr_total.shape[0]
    result: dict[str, list[FitBatch]] = {}
    for mode in ("strict", "raw"):
        if mode not in partitions:
            _refuse(f"missing {mode} partition")
        partition = partitions[mode]
        batches: list[FitBatch] = []
        for heldout in range(N_CHROMOSOMES):
            remaining_lr = lr_total - lr_chromosomes[heldout]
            X_lr, _ = _normalize_counts(
                remaining_lr,
                f"LR leave-{mode}-chr{heldout + 1}",
                allow_zero_rows=True,
                allow_tiny_negative=True,
            )
            pieces = [X_lr]
            if cl_total is not None:
                remaining_cl = cl_total - cl_chromosomes[heldout]
                X_cl, _ = _normalize_counts(
                    remaining_cl,
                    f"CL leave-{mode}-chr{heldout + 1}",
                    allow_zero_rows=True,
                    allow_tiny_negative=True,
                )
                pieces.append(X_cl)
            X_targets = np.vstack(pieces)
            self_indices = np.full(X_targets.shape[0], -1, dtype=np.int64)
            self_indices[:n_lr] = np.arange(n_lr, dtype=np.int64)
            batches.append(
                fit_projection_batch(
                    X_lr,
                    X_targets,
                    partition.labels,
                    partition.sizes,
                    self_indices,
                    compute_basis_hash=False,
                )
            )
        result[mode] = batches
    return result


def _finite_minmax(array: np.ndarray, axis: int = 0) -> tuple[np.ndarray, np.ndarray]:
    finite = np.isfinite(array)
    any_finite = finite.any(axis=axis)
    minimum = np.where(finite, array, np.inf).min(axis=axis)
    maximum = np.where(finite, array, -np.inf).max(axis=axis)
    minimum = np.where(any_finite, minimum, np.nan)
    maximum = np.where(any_finite, maximum, np.nan)
    return minimum, maximum


def compute_holdout_ranges(batches: Sequence[FitBatch]) -> HoldoutRanges:
    if not batches:
        _refuse("cannot compute holdout ranges without batches")
    raw_stack = np.stack([batch.raw_weights for batch in batches])
    norm_stack = np.stack([batch.normalized_weights for batch in batches])
    valid_stack = np.stack([batch.target_valid for batch in batches])
    n_valid = valid_stack.sum(axis=0).astype(np.int64)
    raw_stack = np.where(valid_stack[..., None], raw_stack, np.nan)
    raw_min, raw_max = _finite_minmax(raw_stack)
    norm_min, norm_max = _finite_minmax(norm_stack)
    S_stack = np.stack(
        [np.where(batch.target_valid, batch.S, np.nan) for batch in batches]
    )
    raw_res_stack = np.stack(
        [np.where(batch.target_valid, batch.residual_raw, np.nan) for batch in batches]
    )
    norm_res_stack = np.stack(
        [np.where(batch.target_valid, batch.residual_norm, np.nan) for batch in batches]
    )
    S_min, S_max = _finite_minmax(S_stack)
    raw_res_min, raw_res_max = _finite_minmax(raw_res_stack)
    norm_res_min, norm_res_max = _finite_minmax(norm_res_stack)
    return HoldoutRanges(
        n_valid=n_valid,
        raw_min=raw_min,
        raw_max=raw_max,
        raw_range=raw_max - raw_min,
        norm_min=norm_min,
        norm_max=norm_max,
        norm_range=norm_max - norm_min,
        S_min=S_min,
        S_max=S_max,
        res_raw_min=raw_res_min,
        res_raw_max=raw_res_max,
        res_norm_min=norm_res_min,
        res_norm_max=norm_res_max,
    )


def _rank_against(reference: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    reference = np.asarray(reference, dtype=np.float64)
    values = np.asarray(values, dtype=np.float64)
    if not np.isfinite(reference).all():
        _refuse("LR residual reference contains a non-finite value")
    sorted_ref = np.sort(reference)
    ranks = np.full(values.shape, -1, dtype=np.int64)
    percentiles = np.full(values.shape, math.nan, dtype=np.float64)
    finite = np.isfinite(values)
    good_values = values[finite]
    ranks[finite] = np.searchsorted(sorted_ref, good_values, side="left") + 1
    percentiles[finite] = np.searchsorted(
        sorted_ref, good_values, side="right"
    ) / float(len(sorted_ref))
    return ranks, percentiles


def annotate_residuals(
    res_raw: np.ndarray,
    res_norm: np.ndarray,
    lr_res_raw: np.ndarray,
    lr_res_norm: np.ndarray,
) -> ResidualAnnotation:
    lr_raw = np.asarray(lr_res_raw, dtype=np.float64)
    lr_norm = np.asarray(lr_res_norm, dtype=np.float64)
    if len(lr_raw) == 0 or len(lr_norm) == 0:
        _refuse("LR residual reference is empty")
    if not np.isfinite(lr_raw).all() or not np.isfinite(lr_norm).all():
        _refuse("LR residual reference contains a non-finite value")
    threshold_raw = float(np.quantile(lr_raw, 0.95))
    threshold_norm = float(np.quantile(lr_norm, 0.95))
    rank_raw, percentile_raw = _rank_against(lr_raw, res_raw)
    rank_norm, percentile_norm = _rank_against(lr_norm, res_norm)
    finite_raw = np.isfinite(res_raw)
    finite_norm = np.isfinite(res_norm)
    above_raw = finite_raw & (np.asarray(res_raw) > threshold_raw)
    above_norm = finite_norm & (np.asarray(res_norm) > threshold_norm)
    return ResidualAnnotation(
        threshold_raw=threshold_raw,
        threshold_norm=threshold_norm,
        rank_raw=rank_raw,
        percentile_raw=percentile_raw,
        rank_norm=rank_norm,
        percentile_norm=percentile_norm,
        above_raw=above_raw,
        above_norm=above_norm,
    )


def classify_targets(
    batch: FitBatch,
    annotation: ResidualAnnotation,
    K: int,
) -> tuple[list[str], np.ndarray]:
    states: list[str] = []
    admissible = np.zeros(len(batch.S), dtype=bool)
    high = annotation.above_raw | annotation.above_norm
    for index in range(len(batch.S)):
        if not bool(batch.target_valid[index]):
            state = "invalid_target"
        elif float(batch.S[index]) <= PROB_EPS:
            state = "zero_fit"
        elif int(batch.rank[index]) < K:
            state = "rank_deficient"
        elif bool(high[index]):
            state = "high_residual"
        else:
            state = "ok"
        states.append(state)
        admissible[index] = (
            state == "ok"
            and int(batch.rank[index]) == K
            and bool(batch.target_valid[index])
            and float(batch.S[index]) > PROB_EPS
        )
    return states, admissible


def parse_network_summary_bytes(data: bytes) -> dict[str, Any]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _refuse(f"network summary is not UTF-8: {exc}")
    reader = csv.reader(io.StringIO(text), delimiter="\t")
    try:
        header = next(reader)
    except StopIteration:
        _refuse("network summary is empty")
    if not header or len(set(header)) != len(header):
        _refuse("network summary header is empty or duplicated")
    required = {
        "sg",
        "mode",
        "representative_seed",
        "representative_selection_match",
        "K",
        "top1_size",
        "n_nodes",
        "nonisolated_nodes",
        "edge_count_t0.01",
    }
    missing = required.difference(header)
    if missing:
        _refuse(f"network summary lacks columns: {sorted(missing)}")
    rows: list[dict[str, str]] = []
    for line_number, row in enumerate(reader, 2):
        if len(row) != len(header):
            _refuse(f"network summary line {line_number} has the wrong width")
        rows.append(dict(zip(header, row)))
    return {"header": header, "rows": rows}


def parse_membership_bytes(
    data: bytes,
    run_ids: Sequence[str],
    expected_samples: Sequence[str],
) -> dict[str, dict[str, str]]:
    try:
        decompressed = gzip.decompress(data)
    except (OSError, EOFError) as exc:
        _refuse(f"membership gzip cannot be decompressed: {exc}")
    try:
        text = decompressed.decode("utf-8")
    except UnicodeDecodeError as exc:
        _refuse(f"membership is not UTF-8: {exc}")
    reader = csv.reader(io.StringIO(text), delimiter="\t")
    try:
        header = next(reader)
    except StopIteration:
        _refuse("membership table is empty")
    if header != ["run_id", "sample", "community"]:
        _refuse(f"membership header is not run_id/sample/community: {header}")
    wanted = set(run_ids)
    expected = set(expected_samples)
    selected: dict[str, dict[str, str]] = {run_id: {} for run_id in wanted}
    for line_number, row in enumerate(reader, 2):
        if len(row) != 3:
            _refuse(f"membership line {line_number} has the wrong width")
        run_id, sample, community = row
        if run_id not in wanted:
            continue
        if not sample or not community:
            _refuse(f"membership line {line_number} has an empty required field")
        target = selected[run_id]
        if sample in target:
            _refuse(
                f"membership run {run_id} duplicates sample {sample!r} "
                f"at line {line_number}"
            )
        target[sample] = community
    for run_id in wanted:
        target = selected[run_id]
        if set(target) != expected:
            missing = sorted(expected.difference(target))
            extra = sorted(set(target).difference(expected))
            _refuse(
                f"membership run {run_id} does not cover the cohort exactly: "
                f"missing={missing[:3]} extra={extra[:3]}"
            )
    return selected


def _community_sort_key(value: str) -> tuple[int, Any]:
    try:
        return (0, int(value))
    except ValueError:
        return (1, value)


def parse_representative_bytes(data: bytes) -> dict[str, dict[str, str]]:
    """Return the official selected representative setting for each mode."""
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _refuse(f"network representative table is not UTF-8: {exc}")
    reader = csv.reader(io.StringIO(text), delimiter="\t")
    try:
        header = next(reader)
    except StopIteration:
        _refuse("network representative table is empty")
    required = {"mode", "threshold", "resolution", "seed", "selected"}
    missing = required.difference(header)
    if missing or len(set(header)) != len(header):
        _refuse(
            f"network representative table lacks unique columns: {sorted(missing)}"
        )
    selected: dict[str, dict[str, str]] = {}
    for line_number, row in enumerate(reader, 2):
        if len(row) != len(header):
            _refuse(
                f"network representative line {line_number} has the wrong width"
            )
        record = dict(zip(header, row))
        mode = record.get("mode")
        if mode not in ("strict", "raw"):
            continue
        selected_flag = _truthy(
            record.get("selected"),
            f"network representative selected flag for line {line_number}",
        )
        if not selected_flag:
            continue
        if mode in selected:
            _refuse(f"network representative table selects mode {mode} more than once")
        for field in ("threshold", "resolution", "seed"):
            value = record.get(field)
            if not value:
                _refuse(
                    f"network representative {mode} lacks {field} at line {line_number}"
                )
        threshold = _as_positive_float(
            record["threshold"], f"network representative {mode} threshold"
        )
        resolution = _as_positive_float(
            record["resolution"], f"network representative {mode} resolution"
        )
        if not math.isclose(threshold, NETWORK_THRESHOLD, rel_tol=0.0, abs_tol=1e-12):
            _refuse(
                f"network representative {mode} threshold must be "
                f"{NETWORK_THRESHOLD:g}, got {record['threshold']!r}"
            )
        if not math.isclose(resolution, NETWORK_RESOLUTION, rel_tol=0.0, abs_tol=1e-12):
            _refuse(
                f"network representative {mode} resolution must be "
                f"{NETWORK_RESOLUTION:g}, got {record['resolution']!r}"
            )
        selected[mode] = record
    for mode in ("strict", "raw"):
        if mode not in selected:
            _refuse(f"network representative table has no selected {mode} row")
    return selected


def build_network_partitions(
    sg: str,
    summary_data: bytes,
    representative_data: bytes,
    membership_data: bytes,
    expected_samples: Sequence[str],
    membership_sha256: str,
) -> dict[str, Partition]:
    parsed = parse_network_summary_bytes(summary_data)
    rows = parsed["rows"]
    selected_representatives = parse_representative_bytes(representative_data)
    by_mode: dict[str, dict[str, str]] = {}
    for mode in ("strict", "raw"):
        matches = [row for row in rows if row["sg"] == sg and row["mode"] == mode]
        if len(matches) != 1:
            _refuse(
                f"network summary must contain exactly one {sg}/{mode} row; "
                f"found {len(matches)}"
            )
        by_mode[mode] = matches[0]
    run_ids: dict[str, tuple[str, int, int, int]] = {}
    for mode in ("strict", "raw"):
        row = by_mode[mode]
        representative = selected_representatives[mode]
        if not _truthy(
            row["representative_selection_match"],
            f"network representative selection for {sg}/{mode}",
        ):
            _refuse(f"network representative selection is not matched for {sg}/{mode}")
        seed = _as_int(
            row["representative_seed"],
            f"network representative_seed for {sg}/{mode}",
        )
        representative_seed = _as_int(
            representative["seed"],
            f"network representative {mode} seed",
        )
        if seed != representative_seed:
            _refuse(
                f"network summary representative seed {seed} differs from "
                f"official representative table seed {representative_seed} for {sg}/{mode}"
            )
        K = _as_int(row["K"], f"network K for {sg}/{mode}")
        if seed <= 0 or K <= 0:
            _refuse(f"network seed/K must be positive for {sg}/{mode}")
        n_nodes = _as_int(row["n_nodes"], f"network n_nodes for {sg}/{mode}")
        if n_nodes != len(expected_samples):
            _refuse(
                f"network n_nodes {n_nodes} != LR cohort size "
                f"{len(expected_samples)} for {sg}/{mode}"
            )
        edge_count = _as_int(
            row["edge_count_t0.01"], f"network edge_count_t0.01 for {sg}/{mode}"
        )
        nonisolated = _as_int(
            row["nonisolated_nodes"], f"network nonisolated_nodes for {sg}/{mode}"
        )
        if edge_count <= 0 or nonisolated <= 0:
            _refuse(f"network representative graph is empty for {sg}/{mode}")
        if K < 2 or K >= n_nodes:
            _refuse(
                f"network representative partition is degenerate for {sg}/{mode}: "
                f"K={K}, n={n_nodes}"
            )
        run_id = (
            f"{mode}_t{NETWORK_THRESHOLD:g}_r{NETWORK_RESOLUTION:g}_"
            f"s{representative_seed}"
        )
        top1 = _as_int(row["top1_size"], f"network top1_size for {sg}/{mode}")
        run_ids[mode] = (run_id, seed, K, top1)
    selected = parse_membership_bytes(
        membership_data,
        [run_ids["strict"][0], run_ids["raw"][0]],
        expected_samples,
    )
    partitions: dict[str, Partition] = {}
    for mode in ("strict", "raw"):
        run_id, seed, K, top1 = run_ids[mode]
        labels_map = selected[run_id]
        groups = tuple(
            sorted(set(labels_map.values()), key=_community_sort_key)
        )
        if len(groups) != K:
            _refuse(
                f"membership {run_id} has {len(groups)} groups but summary K={K}"
            )
        labels = np.asarray(
            [groups.index(labels_map[sample]) for sample in expected_samples],
            dtype=np.int64,
        )
        sizes = _group_sizes(labels, K)
        if (sizes <= 0).any():
            _refuse(f"membership {run_id} has an empty community")
        if int(sizes.max()) != top1:
            _refuse(
                f"membership {run_id} largest group {int(sizes.max())} "
                f"!= summary top1_size {top1}"
            )
        if top1 >= len(expected_samples):
            _refuse(f"membership {run_id} is degenerate: one group covers the cohort")
        partitions[mode] = Partition(
            mode=mode,
            run_id=run_id,
            seed=seed,
            K=K,
            groups=groups,
            group_keys=tuple(f"{run_id}:{group}" for group in groups),
            labels=labels,
            sizes=sizes,
            membership_sha256=membership_sha256,
        )
    return partitions


def _expected_merges(
    plan: Mapping[str, Any], sg: str, chroms: Sequence[str], n_individuals: int
) -> list[dict[str, Any]]:
    subgenomes = _require_dict(plan.get("subgenomes"), "combine plan subgenomes")
    if set(subgenomes) != {sg}:
        _refuse(
            f"combine plan subgenomes must be exactly {[sg]}; "
            f"got {sorted(subgenomes)}"
        )
    sg_plan = _require_dict(subgenomes[sg], f"combine plan subgenomes.{sg}")
    if tuple(sg_plan.get("chromosomes", ())) != tuple(chroms):
        _refuse("combine plan subgenome chromosome order differs")
    merges = sg_plan.get("merge")
    if not isinstance(merges, list) or len(merges) != len(chroms):
        _refuse("combine plan must have exactly seven merge records")
    result: list[dict[str, Any]] = []
    seen_chroms: set[str] = set()
    for entry in merges:
        merge = _require_dict(entry, "combine plan merge record")
        chrom = merge.get("chromosome")
        if chrom not in chroms or chrom in seen_chroms:
            _refuse(f"combine plan merge chromosome is invalid/duplicated: {chrom!r}")
        seen_chroms.add(chrom)
        if merge.get("rows") != n_individuals or merge.get("columns") != n_individuals:
            _refuse(f"combine plan merge {chrom} dimensions differ from {n_individuals}")
        files = _require_dict(merge.get("files"), f"combine plan merge {chrom} files")
        chunkcounts = files.get("chunkcounts.out")
        if not isinstance(chunkcounts, str) or not Path(chunkcounts).is_absolute():
            _refuse(f"combine plan merge {chrom} lacks an absolute chunkcounts path")
        shards = merge.get("shards")
        if not isinstance(shards, list) or not shards:
            _refuse(f"combine plan merge {chrom} lacks source shards")
        result.append(merge)
    if [entry["chromosome"] for entry in result] != list(chroms):
        _refuse("combine plan merge record order differs from chromosome order")
    return result


def validate_source_status_documents(
    plan: Mapping[str, Any],
    sg: str,
    documents: Mapping[str, tuple[dict[str, Any], str]],
    *,
    n_individuals: int | None = None,
) -> dict[str, Any]:
    if n_individuals is None:
        n_individuals = N_LR
    chroms = _chromosomes(sg)
    merges = _expected_merges(plan, sg, chroms, n_individuals)
    expected_paths: set[str] = set()
    checked = 0
    for merge in merges:
        chrom = merge["chromosome"]
        shards = merge["shards"]
        shard_tags: set[str] = set()
        ranges: list[tuple[int, int]] = []
        for shard_entry in shards:
            shard = _require_dict(
                shard_entry, f"source shard in combine plan {chrom}"
            )
            tag = shard.get("tag")
            if not isinstance(tag, str) or not tag or tag in shard_tags:
                _refuse(f"combine plan {chrom} has an invalid/duplicated shard tag")
            shard_tags.add(tag)
            if shard.get("chromosome") != chrom:
                _refuse(f"combine plan shard {tag} chromosome differs")
            status_file = shard.get("status_file")
            status_sha = _require_sha(
                shard.get("status_sha256"), f"source shard {tag} status SHA-256"
            )
            if not isinstance(status_file, str) or not Path(status_file).is_absolute():
                _refuse(f"source shard {tag} status_file must be absolute")
            expected_paths.add(status_file)
            if status_file not in documents:
                _refuse(f"missing source status document: {status_file}")
            document, actual_sha = documents[status_file]
            if actual_sha != status_sha:
                _refuse(f"source status SHA-256 mismatch for {status_file}")
            doc = _require_dict(document, f"source status {status_file}")
            if doc.get("schema") != SHARD_STATUS_SCHEMA:
                _refuse(f"source status {status_file} schema differs")
            if doc.get("stage") != SOURCE_STAGE:
                _refuse(f"source status {status_file} stage differs")
            if doc.get("status") != "complete" or doc.get("validated") is not True:
                _refuse(f"source status {status_file} is not complete/validated")
            if doc.get("dry_run") is not False or doc.get("error") is not None:
                _refuse(f"source status {status_file} is not a real successful run")
            if doc.get("launch_error") is not None or doc.get("launch_skipped") is not False:
                _refuse(f"source status {status_file} reports a launch problem")
            if doc.get("timed_out") is not False:
                _refuse(f"source status {status_file} timed out")
            if doc.get("input_unchanged_after_run") is not True:
                _refuse(f"source status {status_file} reports changed inputs")
            if doc.get("runtime_verified") is not True:
                _refuse(f"source status {status_file} runtime is not verified")
            if doc.get("self_exclusion_runtime_verified") is not True:
                _refuse(f"source status {status_file} self-exclusion is not verified")
            if doc.get("empar_runtime_verified") is not True:
                _refuse(f"source status {status_file} EM/par runtime is not verified")
            recipient_range = doc.get("recipient_range")
            if (
                not isinstance(recipient_range, list)
                or len(recipient_range) != 2
                or recipient_range != shard.get("recipient_range")
            ):
                _refuse(f"source status {status_file} recipient_range differs")
            start, end = recipient_range
            if not isinstance(start, int) or not isinstance(end, int) or start > end:
                _refuse(f"source status {status_file} has an invalid range")
            if doc.get("recipient_count") != end - start + 1:
                _refuse(f"source status {status_file} recipient_count differs")
            ranges.append((start, end))
            if doc.get("chromosome") != chrom:
                _refuse(f"source status {status_file} chromosome differs")
            if doc.get("parameters_sha256") != shard.get("parameters_sha256"):
                _refuse(f"source status {status_file} parameters differ")
            if doc.get("input_provenance_sha256") != shard.get("input_provenance_sha256"):
                _refuse(f"source status {status_file} input provenance differs")
            if doc.get("output_prefix") != shard.get("output_prefix"):
                _refuse(f"source status {status_file} output_prefix differs")
            output_hashes = _require_dict(
                doc.get("output_sha256"), f"source status {status_file} output_sha256"
            )
            declared = _require_dict(
                shard.get("declared_sha256"),
                f"source shard {tag} declared_sha256",
            )
            for suffix in COMBINE_INPUT_SUFFIXES:
                key = f"cp.{suffix}"
                if output_hashes.get(key) != declared.get(suffix):
                    _refuse(
                        f"source status {status_file} {key} hash differs from plan"
                    )
            checked += 1
        ranges.sort()
        if ranges[0][0] != 1 or ranges[-1][1] != n_individuals:
            _refuse(
                f"source shards for {chrom} do not cover 1..{n_individuals}"
            )
        previous_end = 0
        for start, end in ranges:
            if start != previous_end + 1:
                _refuse(f"source shards for {chrom} have a gap or overlap")
            previous_end = end
    if set(documents) != expected_paths:
        _refuse("source status documents contain unexpected files")
    return {
        "source_status_files": len(expected_paths),
        "source_shards": checked,
        "chromosomes": len(chroms),
        "recipient_range": [1, n_individuals],
    }


def load_source_status_documents(
    plan: Mapping[str, Any], sg: str
) -> dict[str, tuple[dict[str, Any], str]]:
    merges = _expected_merges(plan, sg, _chromosomes(sg), N_LR)
    # N_LR is resolved at call time; tests may patch the module constants.
    documents: dict[str, tuple[dict[str, Any], str]] = {}
    for merge in merges:
        for shard_entry in merge["shards"]:
            shard = _require_dict(shard_entry, "source shard")
            path = shard["status_file"]
            expected_sha = shard["status_sha256"]
            document, _ = _load_json_file(path, expected_sha, f"source status {path}")
            documents[path] = (document, expected_sha)
    return documents


def validate_combine_status_and_plan(
    status: Mapping[str, Any],
    plan: Mapping[str, Any],
    *,
    sg: str,
    plan_path: str | Path,
    plan_sha256: str,
    lr_chrom_specs: Sequence[ChromSpec],
    lr_combined_path: str | Path,
    lr_combined_cfactor: float | None = None,
    n_individuals: int | None = None,
) -> dict[str, Any]:
    if n_individuals is None:
        n_individuals = N_LR
    chroms = _chromosomes(sg)
    if not isinstance(status, dict) or not isinstance(plan, dict):
        _refuse("combine status/plan must be JSON objects")
    if status.get("schema") != COMBINE_STATUS_SCHEMA:
        _refuse("combine status schema differs")
    if plan.get("schema") != COMBINE_PLAN_SCHEMA:
        _refuse("combine plan schema differs")
    if status.get("stage") != COMBINE_STAGE:
        _refuse("combine status stage differs")
    if plan.get("stage") != PLAN_STAGE:
        _refuse("combine plan stage differs")
    if status.get("status") != "complete" or status.get("validated") is not True:
        _refuse("combine status is not complete/validated")
    if status.get("tool_exit_code") != 0:
        _refuse("combine status tool_exit_code is not zero")
    if status.get("legacy_24_c_used") is not False or status.get(
        "legacy_24_c_usable_for_1964"
    ) is not False:
        _refuse("combine status uses/declares legacy 24-individual c")
    if status.get("plan_sha256") != plan_sha256:
        _refuse("combine status plan SHA-256 differs from supplied plan")
    if not _same_path(status.get("plan_file"), plan_path):
        _refuse("combine status plan_file differs from supplied plan path")
    plan_sha_binding = _require_dict(plan.get("sha_binding"), "combine plan sha_binding")
    if plan_sha_binding.get("verified") is not True:
        _refuse("combine plan SHA binding is not verified")
    status_sha_binding = _require_dict(
        status.get("sha_binding"), "combine status sha_binding"
    )
    if status_sha_binding.get("verified") is not True:
        _refuse("combine status SHA binding is not verified")
    if not _same_path(status.get("run_dir"), plan.get("run_dir")):
        _refuse("combine status run_dir differs from plan run_dir")
    status_shard = _require_dict(status.get("shard_plan"), "status shard_plan")
    plan_shard = _require_dict(plan.get("shard_plan"), "plan shard_plan")
    for key in ("path", "sha256"):
        if status_shard.get(key) != plan_shard.get(key):
            _refuse(f"combine status/plan shard_plan {key} differs")

    expected_cohort = {
        "chromosomes": list(chroms),
        "donor_columns": n_individuals,
        "individuals": n_individuals,
        "recipient_rows": n_individuals,
        "subgenomes": [sg],
    }
    for label, value in (("status", status), ("plan", plan)):
        cohort = _require_dict(value.get("cohort"), f"combine {label} cohort")
        for key, expected in expected_cohort.items():
            if cohort.get(key) != expected:
                _refuse(f"combine {label} cohort.{key} differs")
    if tuple(plan.get("target_chromosomes", ())) != chroms:
        _refuse("combine plan target chromosome order differs")
    if list(plan.get("target_subgenomes", ())) != [sg]:
        _refuse("combine plan target subgenomes differ")
    c_factors = _require_dict(status.get("c_factors"), "combine status c_factors")
    if set(c_factors) != {sg}:
        _refuse("combine status c_factors must contain exactly the selected subgenome")
    c_factor = _as_positive_float(c_factors[sg], f"combine status c_factors.{sg}")

    merges = _expected_merges(plan, sg, chroms, n_individuals)
    plan_by_chrom = {entry["chromosome"]: entry for entry in merges}
    for spec in lr_chrom_specs:
        planned = Path(plan_by_chrom[spec.chromosome]["files"]["chunkcounts.out"])
        if not _same_path(spec.path, planned):
            _refuse(
                f"LR merged {spec.chromosome} path differs from the official combine plan"
            )
    sg_plan = _require_dict(plan["subgenomes"][sg], "combine plan subgenome")
    combine_plan = _require_dict(sg_plan.get("combine"), "combine plan combine")
    outputs = _require_dict(combine_plan.get("outputs"), "combine plan outputs")
    if not _same_path(outputs.get("chunkcounts.out"), lr_combined_path):
        _refuse("LR combined path differs from the official combine plan")
    planned_roots = combine_plan.get("roots")
    if planned_roots != [entry["root"] for entry in merges]:
        _refuse("combine plan roots differ from the seven merge records")
    if lr_combined_cfactor is not None:
        _close_float(
            float(lr_combined_cfactor),
            c_factor,
            "LR combined matrix/status c factor",
        )
    return {
        "c_factor": c_factor,
        "merge_paths": {
            entry["chromosome"]: entry["files"]["chunkcounts.out"]
            for entry in merges
        },
        "combined_path": outputs["chunkcounts.out"],
        "target_chromosomes": list(chroms),
    }


def _parse_tsv_rows(
    data: bytes, label: str, expected_header: Sequence[str]
) -> list[dict[str, str]]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _refuse(f"{label} is not UTF-8: {exc}")
    reader = csv.reader(io.StringIO(text), delimiter="\t")
    try:
        header = next(reader)
    except StopIteration:
        _refuse(f"{label} is empty")
    if tuple(header) != tuple(expected_header):
        _refuse(f"{label} header differs from the official layout")
    rows: list[dict[str, str]] = []
    for line_number, row in enumerate(reader, 2):
        if len(row) != len(expected_header):
            _refuse(f"{label} line {line_number} has the wrong width")
        rows.append(dict(zip(expected_header, row)))
    return rows


def _official_script_sha256(filename: str) -> str:
    path = Path(__file__).resolve().with_name(filename)
    if os.path.realpath(str(path)) != str(path):
        _refuse(f"official CL script {filename} is not a canonical path")
    try:
        data = path.read_bytes()
    except OSError as exc:
        _refuse(f"official CL script {filename} cannot be read: {exc}")
    return _sha256_bytes(data)


def _require_absolute_text(value: Any, label: str) -> Path:
    if not isinstance(value, str):
        _refuse(f"{label} must be an absolute path string")
    path = Path(value)
    if not path.is_absolute():
        _refuse(f"{label} must be absolute: {value}")
    return path


def validate_cl_combine_status(
    status: Mapping[str, Any],
    *,
    sg: str,
    status_path: str | Path,
    status_sha256: str,
    cl_chrom_specs: Sequence[ChromSpec],
    cl_manifest_path: str | Path,
    cl_manifest_sha256: str,
    cl_sources_path: str | Path,
    cl_sources_sha256: str,
    cl_ids_path: str | Path,
    cl_ids_sha256: str,
    lr_ids_path: str | Path,
    lr_ids_sha256: str,
    cl_ids: Sequence[str],
    lr_ids: Sequence[str],
    n_targets: int | None = None,
    n_donors: int | None = None,
    expected_shards: int | None = None,
    chunk_size: int | None = None,
    final_size: int | None = None,
) -> dict[str, Any]:
    """Bind the official CL combine output, sources, manifest and shard order."""
    if n_targets is None:
        n_targets = N_CL
    if n_donors is None:
        n_donors = N_LR
    if expected_shards is None:
        expected_shards = CL_EXPECTED_SHARDS
    if chunk_size is None:
        chunk_size = CL_CHUNK_SIZE
    if final_size is None:
        final_size = CL_FINAL_SHARD_SIZE
    if n_targets <= 0 or n_donors <= 0:
        _refuse("CL/LR cohort sizes must be positive")
    if expected_shards <= 0 or chunk_size <= 0 or final_size <= 0:
        _refuse("CL shard partition parameters must be positive")
    if expected_shards * chunk_size - (chunk_size - final_size) != n_targets:
        _refuse("CL frozen shard partition does not match the CL ID count")

    cl_ids = tuple(cl_ids)
    lr_ids = tuple(lr_ids)
    if len(cl_ids) != n_targets or len(lr_ids) != n_donors:
        _refuse("CL/LR ID counts differ from the validated cohort sizes")
    if len(set(cl_ids)) != len(cl_ids) or len(set(lr_ids)) != len(lr_ids):
        _refuse("LR/CL ID sets must each be unique")
    overlap = sorted(set(cl_ids).intersection(lr_ids))
    if overlap:
        _refuse(f"LR/CL ID sets overlap; first shared ID={overlap[0]!r}")

    status_sha256 = _require_sha(status_sha256, "CL combine status external SHA-256")
    cl_manifest_sha256 = _require_sha(
        cl_manifest_sha256, "CL manifest external SHA-256"
    )
    cl_sources_sha256 = _require_sha(
        cl_sources_sha256, "CL sources external SHA-256"
    )
    cl_ids_sha256 = _require_sha(cl_ids_sha256, "CL IDs external SHA-256")
    lr_ids_sha256 = _require_sha(lr_ids_sha256, "LR IDs external SHA-256")
    if cl_ids_sha256 != CL_IDS_SHA256:
        _refuse(
            "CL IDs SHA-256 differs from the frozen official cl1576_cp value: "
            f"{cl_ids_sha256} != {CL_IDS_SHA256}"
        )

    status = _require_dict(status, "CL combine status")
    if status.get("schema") != CL_COMBINE_STATUS_SCHEMA:
        _refuse(
            f"CL combine status schema must be {CL_COMBINE_STATUS_SCHEMA}; "
            f"got {status.get('schema')!r}"
        )
    if status.get("status") != "complete":
        _refuse(f"CL combine status is not complete: {status.get('status')!r}")
    if status.get("formal_ancestry") is not False:
        _refuse("CL combine status must state formal_ancestry=false")
    nonformal = _require_dict(status.get("nonformal"), "CL combine nonformal")
    if nonformal.get("formal_ancestry") is not False:
        _refuse("CL combine nonformal block must state formal_ancestry=false")

    output_dir = _require_absolute_text(status.get("output_dir"), "CL output_dir")
    if os.path.normpath(str(output_dir)) != str(output_dir):
        _refuse(f"CL output_dir is not canonical: {output_dir}")
    status_path = Path(status_path)
    if not _same_path(status_path, output_dir / "combine_status.json"):
        _refuse(
            "CL combine status path must be exactly "
            f"{output_dir / 'combine_status.json'}"
        )
    cl_entry = _require_dict(status.get("cl_ids"), "CL combine cl_ids")
    lr_entry = _require_dict(status.get("lr_ids"), "CL combine lr_ids")
    if not _same_path(cl_ids_path, cl_entry.get("path")):
        _refuse("CL IDs path differs from the official combine status")
    if not _same_path(lr_ids_path, lr_entry.get("path")):
        _refuse("LR IDs path differs from the official CL combine status")
    if _require_sha(cl_entry.get("sha256"), "CL combine cl_ids SHA-256") != cl_ids_sha256:
        _refuse("CL IDs SHA-256 differs from the official CL combine status")
    if _as_int(cl_entry.get("count"), "CL combine cl_ids count") != n_targets:
        _refuse("CL IDs count differs from the official CL combine status")
    if _require_sha(lr_entry.get("sha256"), "CL combine lr_ids SHA-256") != lr_ids_sha256:
        _refuse("LR IDs SHA-256 differs from the official CL combine status")
    if _as_int(lr_entry.get("count"), "CL combine lr_ids count") != n_donors:
        _refuse("LR IDs count differs from the official CL combine status")

    expected_combiner = _official_script_sha256("cl1576_combine.py")
    if _require_sha(status.get("combiner_sha256"), "CL combiner SHA-256") != expected_combiner:
        _refuse("CL combine status was not produced by the actual cl1576_combine.py")
    expected_driver = _official_script_sha256("cl1576_cp.py")
    if _require_sha(status.get("cl1576_cp_sha256"), "CL driver SHA-256") != expected_driver:
        _refuse("CL combine status does not bind the actual cl1576_cp.py")

    shard_count = _as_int(status.get("shard_count"), "CL combine shard_count")
    expected_total_shards = expected_shards * N_CHROMOSOMES * len(SUBGENOMES)
    if shard_count != expected_total_shards:
        _refuse(
            f"CL combine shard_count {shard_count} != expected "
            f"{expected_total_shards}"
        )

    top_parameters_sha = _require_sha(
        status.get("parameters_sha256"), "CL combine parameters SHA-256"
    )
    top_cp_binary_sha = _require_sha(
        status.get("cp_binary_sha256"), "CL combine CP binary SHA-256"
    )
    batches = status.get("batches")
    if not isinstance(batches, list) or not batches:
        _refuse("CL combine status lacks a nonempty batches list")
    batch_runner_shas: set[str] = set()
    batch_jobs = 0
    for batch_index, raw_batch in enumerate(batches, 1):
        batch = _require_dict(raw_batch, f"CL combine batch {batch_index}")
        for field in ("summary_file", "dispatch_file"):
            path = _require_absolute_text(
                batch.get(field), f"CL combine batch {batch_index} {field}"
            )
            if os.path.normpath(str(path)) != str(path):
                _refuse(
                    f"CL combine batch {batch_index} {field} is not canonical"
                )
        for field in (
            "summary_sha256",
            "dispatch_sha256",
            "runner_sha256",
            "parameters_sha256",
            "cp_binary_sha256",
        ):
            _require_sha(
                batch.get(field), f"CL combine batch {batch_index} {field}"
            )
        batch_runner_shas.add(str(batch["runner_sha256"]))
        if batch.get("parameters_sha256") != top_parameters_sha:
            _refuse(f"CL combine batch {batch_index} parameters SHA differs")
        if batch.get("cp_binary_sha256") != top_cp_binary_sha:
            _refuse(f"CL combine batch {batch_index} CP binary SHA differs")
        jobs = _as_int(batch.get("job_count"), f"CL combine batch {batch_index} job_count")
        if jobs <= 0:
            _refuse(f"CL combine batch {batch_index} job_count must be positive")
        batch_jobs += jobs
    if batch_jobs != shard_count:
        _refuse("CL combine batch job_count sum differs from shard_count")

    matrix_info = _require_dict(status.get("matrix_info"), "CL combine matrix_info")
    expected_matrix_keys = set(SUBGENOMES) | {
        f"{subgenome}/{chrom}"
        for subgenome in SUBGENOMES
        for chrom in _chromosomes(subgenome)
    }
    if set(matrix_info) != expected_matrix_keys:
        _refuse(
            "CL combine matrix_info must contain exactly A/B/D total groups and "
            "their 21 chromosome records"
        )
    subgenome_totals = _require_dict(
        status.get("subgenome_totals"), "CL combine subgenome_totals"
    )
    if set(subgenome_totals) != set(SUBGENOMES):
        _refuse("CL combine subgenome_totals must cover exactly A/B/D")

    matrix_records: dict[tuple[str, str], dict[str, Any]] = {}
    total_records: dict[str, dict[str, Any]] = {}
    fs_records: dict[str, dict[str, Any]] = {}
    chromosome_files: dict[str, list[str]] = {}
    for subgenome in SUBGENOMES:
        sg_info = _require_dict(
            matrix_info.get(subgenome), f"CL matrix_info.{subgenome}"
        )
        chrom_info = _require_dict(
            sg_info.get("chromosomes"), f"CL matrix_info.{subgenome}.chromosomes"
        )
        expected_chroms = _chromosomes(subgenome)
        if set(chrom_info) != set(expected_chroms):
            _refuse(f"CL matrix_info.{subgenome} chromosomes differ from seven")
        chromosome_files[subgenome] = []
        for chrom in expected_chroms:
            record = _require_dict(
                chrom_info.get(chrom),
                f"CL matrix_info.{subgenome}.chromosomes.{chrom}",
            )
            relative = f"matrices/{subgenome}/{chrom}.chunkcounts.tsv"
            if record.get("file") != relative:
                _refuse(
                    f"CL matrix_info {subgenome}/{chrom} file must be {relative}"
                )
            sha = _require_sha(
                record.get("sha256"), f"CL matrix_info {subgenome}/{chrom} sha256"
            )
            byte_count = _as_int(
                record.get("bytes"), f"CL matrix_info {subgenome}/{chrom} bytes"
            )
            if byte_count <= 0:
                _refuse(f"CL matrix_info {subgenome}/{chrom} bytes must be positive")
            expected_arg = f"{chrom}={output_dir / relative}={sha}"
            if record.get("nnls_arg") != expected_arg:
                _refuse(
                    f"CL matrix_info {subgenome}/{chrom} nnls_arg is inconsistent"
                )
            flat_record = _require_dict(
                matrix_info.get(f"{subgenome}/{chrom}"),
                f"CL matrix_info.{subgenome}/{chrom}",
            )
            if (
                flat_record.get("file") != relative
                or _require_sha(
                    flat_record.get("sha256"),
                    f"CL matrix_info.{subgenome}/{chrom} flat sha256",
                )
                != sha
                or _as_int(
                    flat_record.get("bytes"),
                    f"CL matrix_info.{subgenome}/{chrom} flat bytes",
                )
                != byte_count
            ):
                _refuse(
                    f"CL matrix_info flat record {subgenome}/{chrom} differs from "
                    "the nested record"
                )
            matrix_records[(subgenome, chrom)] = {
                "file": relative,
                "sha256": sha,
                "bytes": byte_count,
            }
            chromosome_files[subgenome].append(relative)

        total_record = _require_dict(
            sg_info.get("total"), f"CL matrix_info.{subgenome}.total"
        )
        total_file = f"matrices/{subgenome}/{subgenome}.total.chunkcounts.tsv"
        if total_record.get("file") != total_file:
            _refuse(f"CL matrix_info.{subgenome}.total file is inconsistent")
        total_sha = _require_sha(
            total_record.get("sha256"), f"CL matrix_info.{subgenome}.total sha256"
        )
        total_bytes = _as_int(
            total_record.get("bytes"), f"CL matrix_info.{subgenome}.total bytes"
        )
        if total_bytes <= 0:
            _refuse(f"CL matrix_info.{subgenome}.total bytes must be positive")
        if total_record.get("sum_of_seven") is not True:
            _refuse(f"CL matrix_info.{subgenome}.total must be sum_of_seven=true")
        stated_total = _require_dict(
            subgenome_totals.get(subgenome),
            f"CL subgenome_totals.{subgenome}",
        )
        if stated_total.get("file") != total_file or stated_total.get("sha256") != total_sha:
            _refuse(
                f"CL subgenome_totals.{subgenome} differs from matrix_info total"
            )
        total_records[subgenome] = {
            "file": total_file,
            "sha256": total_sha,
            "bytes": total_bytes,
        }

        fs_record = _require_dict(
            sg_info.get("fs_shares"), f"CL matrix_info.{subgenome}.fs_shares"
        )
        fs_file = f"fs_shares/{subgenome}.chain_cluster_shares.tsv.gz"
        if fs_record.get("file") != fs_file:
            _refuse(f"CL matrix_info.{subgenome}.fs_shares file is inconsistent")
        fs_sha = _require_sha(
            fs_record.get("sha256"), f"CL matrix_info.{subgenome}.fs_shares sha256"
        )
        fs_bytes = _as_int(
            fs_record.get("bytes"), f"CL matrix_info.{subgenome}.fs_shares bytes"
        )
        fs_rows = _as_int(
            fs_record.get("rows"), f"CL matrix_info.{subgenome}.fs_shares rows"
        )
        chains = fs_record.get("chains")
        if not isinstance(chains, list):
            _refuse(f"CL matrix_info.{subgenome}.fs_shares chains is not a list")
        chain_count = _as_int(
            fs_record.get("chain_count"),
            f"CL matrix_info.{subgenome}.fs_shares chain_count",
        )
        if fs_bytes <= 0 or fs_rows <= 0 or chain_count <= 0 or len(chains) != chain_count:
            _refuse(f"CL matrix_info.{subgenome}.fs_shares metadata is malformed")
        fs_records[subgenome] = {
            "file": fs_file,
            "sha256": fs_sha,
            "bytes": fs_bytes,
            "rows": fs_rows,
        }

    selected_specs = tuple(cl_chrom_specs)
    expected_chroms = _chromosomes(sg)
    if tuple(spec.chromosome for spec in selected_specs) != expected_chroms:
        _refuse(f"CL chromosome specs must be the seven {sg} chromosomes in order")
    for spec in selected_specs:
        record = matrix_records[(sg, spec.chromosome)]
        expected_path = output_dir / record["file"]
        if not _same_path(spec.path, expected_path):
            _refuse(
                f"CL matrix {spec.chromosome} path differs from the official combine output"
            )
        if spec.sha256 != record["sha256"]:
            _refuse(
                f"CL matrix {spec.chromosome} SHA-256 differs from the official combine status"
            )

    manifest_entry = _require_dict(status.get("manifest"), "CL combine manifest")
    if manifest_entry.get("file") != "manifest.tsv":
        _refuse("CL combine manifest file name must be manifest.tsv")
    manifest_status_sha = _require_sha(
        manifest_entry.get("sha256"), "CL combine manifest status SHA-256"
    )
    if cl_manifest_sha256 != manifest_status_sha:
        _refuse("CL manifest external SHA-256 differs from the combine status")
    expected_manifest_path = output_dir / "manifest.tsv"
    if not _same_path(cl_manifest_path, expected_manifest_path):
        _refuse("CL manifest path differs from the official combine output")
    manifest_bytes, _ = _read_bytes(
        cl_manifest_path, "CL manifest", cl_manifest_sha256
    )
    manifest_rows = _parse_tsv_rows(
        manifest_bytes, "CL manifest", CL_MANIFEST_HEADER
    )
    if len(manifest_rows) != 3 * N_CHROMOSOMES + 2 * len(SUBGENOMES):
        _refuse("CL manifest must contain 21 chromosome, 3 total and 3 FS rows")
    manifest_by_key: dict[tuple[str, str, str], dict[str, str]] = {}
    manifest_files: set[str] = set()
    for row in manifest_rows:
        key = (row["kind"], row["sg"], row["chromosome"])
        if key in manifest_by_key:
            _refuse(f"CL manifest has a duplicate row {key}")
        manifest_by_key[key] = row
        if not row["file"] or row["file"] in manifest_files:
            _refuse("CL manifest file paths must be nonempty and unique")
        manifest_files.add(row["file"])

    for subgenome in SUBGENOMES:
        total_record = total_records[subgenome]
        for chrom in _chromosomes(subgenome):
            record = matrix_records[(subgenome, chrom)]
            row = manifest_by_key.get(("chromosome_matrix", subgenome, chrom))
            if row is None:
                _refuse(f"CL manifest lacks matrix row {subgenome}/{chrom}")
            if (
                row["file"] != record["file"]
                or _require_sha(row["sha256"], "CL manifest matrix SHA-256")
                != record["sha256"]
                or _as_int(row["bytes"], "CL manifest matrix bytes") != record["bytes"]
                or _as_int(row["rows"], "CL manifest matrix rows") != n_targets
                or _as_int(row["donor_columns"], "CL manifest donor columns") != n_donors
                or row["recompute_from"] != ""
            ):
                _refuse(f"CL manifest matrix row {subgenome}/{chrom} is inconsistent")
            for field in ("row_sum_min", "row_sum_max"):
                _as_nonnegative_float(row[field], f"CL manifest {field} for {chrom}")
        total_row = manifest_by_key.get(("sg_total_matrix", subgenome, ""))
        if total_row is None:
            _refuse(f"CL manifest lacks total row for {subgenome}")
        if (
            total_row["file"] != total_record["file"]
            or _require_sha(total_row["sha256"], "CL manifest total SHA-256")
            != total_record["sha256"]
            or _as_int(total_row["bytes"], "CL manifest total bytes")
            != total_record["bytes"]
            or _as_int(total_row["rows"], "CL manifest total rows") != n_targets
            or _as_int(total_row["donor_columns"], "CL manifest total donors")
            != n_donors
            or total_row["recompute_from"]
            != ";".join(chromosome_files[subgenome])
        ):
            _refuse(f"CL manifest total row for {subgenome} is inconsistent")
        for field in ("row_sum_min", "row_sum_max"):
            _as_nonnegative_float(total_row[field], f"CL manifest total {field}")
        fs_record = fs_records[subgenome]
        fs_row = manifest_by_key.get(("fs_chain_cluster_shares", subgenome, ""))
        if fs_row is None:
            _refuse(f"CL manifest lacks FS shares row for {subgenome}")
        if (
            fs_row["file"] != fs_record["file"]
            or _require_sha(fs_row["sha256"], "CL manifest FS SHA-256")
            != fs_record["sha256"]
            or _as_int(fs_row["bytes"], "CL manifest FS bytes") != fs_record["bytes"]
            or _as_int(fs_row["rows"], "CL manifest FS rows") != fs_record["rows"]
            or fs_row["donor_columns"] != ""
            or fs_row["row_sum_min"] != ""
            or fs_row["row_sum_max"] != ""
            or fs_row["recompute_from"] != total_record["file"]
        ):
            _refuse(f"CL manifest FS row for {subgenome} is inconsistent")

    sources_entry = _require_dict(status.get("sources"), "CL combine sources")
    if sources_entry.get("file") != "sources.tsv":
        _refuse("CL combine sources file name must be sources.tsv")
    sources_status_sha = _require_sha(
        sources_entry.get("sha256"), "CL combine sources status SHA-256"
    )
    if cl_sources_sha256 != sources_status_sha:
        _refuse("CL sources external SHA-256 differs from the combine status")
    expected_sources_path = output_dir / "sources.tsv"
    if not _same_path(cl_sources_path, expected_sources_path):
        _refuse("CL sources path differs from the official combine output")
    sources_bytes, _ = _read_bytes(
        cl_sources_path, "CL sources", cl_sources_sha256
    )
    source_rows = _parse_tsv_rows(
        sources_bytes, "CL sources", CL_SOURCES_HEADER
    )
    if len(source_rows) != shard_count:
        _refuse(
            f"CL sources row count {len(source_rows)} != shard_count {shard_count}"
        )

    expected_shard_names = {
        (subgenome, chrom)
        for subgenome in SUBGENOMES
        for chrom in _chromosomes(subgenome)
    }
    rows_by_chrom: dict[str, list[dict[str, str]]] = {
        chrom: [] for _, chrom in sorted(expected_shard_names)
    }
    for row in source_rows:
        chrom = row["chromosome"]
        if chrom not in rows_by_chrom or row["sg"] != chrom[-1]:
            _refuse(f"CL sources row has inconsistent sg/chromosome: {row['sg']}/{chrom}")
        if not row["shard_id"]:
            _refuse(f"CL sources row for {chrom} has an empty shard_id")
        rows_by_chrom[chrom].append(row)
    for chrom, rows in rows_by_chrom.items():
        if len(rows) != expected_shards:
            _refuse(
                f"CL sources {chrom} has {len(rows)} shards; expected "
                f"{expected_shards}"
            )
        seen_ids: set[str] = set()
        for row in rows:
            if row["shard_id"] in seen_ids:
                _refuse(f"CL sources {chrom} duplicates shard_id {row['shard_id']}")
            seen_ids.add(row["shard_id"])
            for field in (
                "status_sha256",
                "provenance_sha256",
                "log_sha256",
                "chunkcounts_sha256",
                "parameters_sha256",
                "runner_sha256",
                "cp_binary_sha256",
            ):
                _require_sha(row[field], f"CL sources {field} for {chrom}")

    expected_blocks: list[tuple[int, tuple[str, ...]]] = []
    start = 0
    remaining_final = final_size
    for index in range(expected_shards):
        size = chunk_size if index < expected_shards - 1 else remaining_final
        block = tuple(cl_ids[start : start + size])
        if len(block) != size:
            _refuse("CL recipient block exceeds the CL ID list")
        expected_blocks.append((start, block))
        start += size
    if start != n_targets:
        _refuse("CL recipient blocks do not cover the frozen CL IDs")
    block_index_by_ids = {
        block: index for index, (_, block) in enumerate(expected_blocks)
    }

    block_hits: dict[str, set[int]] = {
        chrom: set() for _, chrom in expected_shard_names
    }
    source_status_files = 0
    for row in source_rows:
        chrom = row["chromosome"]
        if row["sg"] != chrom[-1]:
            _refuse("CL source row sg/chromosome changed during validation")
        status_path = _require_absolute_text(
            row["status_file"], f"CL source {chrom}/{row['shard_id']} status_file"
        )
        provenance_path = _require_absolute_text(
            row["provenance_file"],
            f"CL source {chrom}/{row['shard_id']} provenance_file",
        )
        log_path = _require_absolute_text(
            row["log_file"], f"CL source {chrom}/{row['shard_id']} log_file"
        )
        chunk_path = _require_absolute_text(
            row["chunkcounts_file"],
            f"CL source {chrom}/{row['shard_id']} chunkcounts_file",
        )
        status_bytes, _ = _read_bytes(
            status_path,
            f"CL source status {chrom}/{row['shard_id']}",
            row["status_sha256"],
        )
        source_status = _require_dict(
            _parse_json_bytes(
                status_bytes, f"CL source status {chrom}/{row['shard_id']}"
            ),
            f"CL source status {chrom}/{row['shard_id']}",
        )
        source_status_files += 1
        if source_status.get("schema") != CL_SHARD_STATUS_SCHEMA:
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} schema is inconsistent"
            )
        if source_status.get("stage") != CL_SHARD_STAGE:
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} stage is inconsistent"
            )
        if source_status.get("status") != "complete":
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} is not complete"
            )
        for field in (
            "validated",
            "runtime_verified",
            "empar_runtime_verified",
            "fold_requested",
            "fold_used",
            "fold_runtime_verified",
            "input_unchanged_after_run",
        ):
            if source_status.get(field) is not True:
                _refuse(
                    f"CL source status {chrom}/{row['shard_id']} field {field} "
                    "is not true"
                )
        if source_status.get("dry_run") is not False:
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} dry_run is not false"
            )
        if (
            source_status.get("exit_code") != 0
            or source_status.get("launch_error") is not None
            or source_status.get("launch_skipped") is not False
            or source_status.get("timed_out") is not False
            or source_status.get("disk_reserve_hit") is not False
            or source_status.get("error") is not None
        ):
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} reports a failed run"
            )
        if source_status.get("chromosome") != chrom:
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} chromosome differs"
            )
        if source_status.get("shard_id") != row["shard_id"]:
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} shard_id differs"
            )
        recipient_ids = source_status.get("recipient_ids")
        if not isinstance(recipient_ids, list) or not all(
            isinstance(ident, str) and ident for ident in recipient_ids
        ):
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} recipient_ids is malformed"
            )
        recipients_tuple = tuple(recipient_ids)
        recipient_count = _as_int(
            source_status.get("recipient_count"),
            f"CL source status {chrom}/{row['shard_id']} recipient_count",
        )
        if (
            recipient_count != len(recipients_tuple)
            or recipient_count != _as_int(
                row["recipient_count"], f"CL sources recipient_count for {chrom}"
            )
        ):
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} recipient count differs"
            )
        if tuple(source_status.get("recipient_ids", [])) != recipients_tuple:
            _refuse("CL source recipient_ids changed during validation")
        block_index = block_index_by_ids.get(recipients_tuple)
        if block_index is None:
            _refuse(
                f"CL source {chrom}/{row['shard_id']} recipient order/contiguity "
                "does not match the frozen CL ID chunks"
            )
        if block_index in block_hits[chrom]:
            _refuse(f"CL source {chrom}/{row['shard_id']} duplicates a recipient block")
        block_hits[chrom].add(block_index)

        source_output_dir = _require_absolute_text(
            source_status.get("output_dir"),
            f"CL source status {chrom}/{row['shard_id']} output_dir",
        )
        if os.path.normpath(str(source_output_dir)) != str(source_output_dir):
            _refuse(
                f"CL source status {chrom}/{row['shard_id']} output_dir is not canonical"
            )
        if not _same_path(status_path, source_output_dir / "status.json"):
            _refuse(
                f"CL source {chrom}/{row['shard_id']} status_file differs from its "
                "completed output directory"
            )
        _require_sha(
            source_status.get("manifest_sha256"),
            f"CL source status {chrom}/{row['shard_id']} manifest_sha256",
        )
        cp_binary = _require_dict(
            source_status.get("cp_binary"),
            f"CL source status {chrom}/{row['shard_id']} cp_binary",
        )
        if (
            not _same_path(chunk_path, source_output_dir / "cp.chunkcounts.out")
            or not _same_path(
                provenance_path, source_output_dir / "provenance.json"
            )
            or not _same_path(log_path, source_output_dir / "cp.stdout")
        ):
            _refuse(
                f"CL source {chrom}/{row['shard_id']} output paths differ from its status"
            )
        if (
            source_status.get("provenance_manifest") != str(provenance_path)
            or source_status.get("provenance_manifest_sha256")
            != row["provenance_sha256"]
        ):
            _refuse(
                f"CL source {chrom}/{row['shard_id']} provenance binding differs"
            )
        if (
            source_status.get("log_file") != str(log_path)
            or source_status.get("log_sha256") != row["log_sha256"]
        ):
            _refuse(f"CL source {chrom}/{row['shard_id']} log binding differs")
        output_hashes = _require_dict(
            source_status.get("output_sha256"),
            f"CL source status {chrom}/{row['shard_id']} output_sha256",
        )
        if (
            output_hashes.get("cp.chunkcounts.out")
            != row["chunkcounts_sha256"]
        ):
            _refuse(
                f"CL source {chrom}/{row['shard_id']} chunkcounts hash differs"
            )
        if (
            source_status.get("parameters_sha256") != row["parameters_sha256"]
            or row["parameters_sha256"] != top_parameters_sha
        ):
            _refuse(
                f"CL source {chrom}/{row['shard_id']} parameters SHA differs"
            )
        if (
            cp_binary.get("sha256") != row["cp_binary_sha256"]
            or row["cp_binary_sha256"] != top_cp_binary_sha
        ):
            _refuse(f"CL source {chrom}/{row['shard_id']} CP binary SHA differs")
        if (
            source_status.get("runner_sha256") != row["runner_sha256"]
            or row["runner_sha256"] not in batch_runner_shas
        ):
            _refuse(f"CL source {chrom}/{row['shard_id']} runner SHA differs")
        if (
            _as_int(source_status.get("donor_count"), "CL source donor_count")
            != n_donors
        ):
            _refuse(f"CL source {chrom}/{row['shard_id']} donor_count differs")
        expected = _require_dict(
            source_status.get("expected"),
            f"CL source status {chrom}/{row['shard_id']} expected",
        )
        if (
            _as_int(expected.get("donor_populations"), "CL source donor_populations")
            != n_donors
            or _as_int(
                expected.get("recipient_count"), "CL source expected recipient_count"
            )
            != recipient_count
        ):
            _refuse(f"CL source {chrom}/{row['shard_id']} expected counts differ")

    for chrom, hits in block_hits.items():
        if len(hits) != expected_shards:
            _refuse(
                f"CL source recipient blocks for {chrom} do not cover exactly "
                f"{expected_shards} contiguous chunks"
            )

    return {
        "schema": CL_COMBINE_STATUS_SCHEMA,
        "combine_status_sha256": status_sha256,
        "combiner_sha256": status["combiner_sha256"],
        "cl1576_cp_sha256": status["cl1576_cp_sha256"],
        "shard_count": shard_count,
        "source_status_files": source_status_files,
        "manifest_sha256": cl_manifest_sha256,
        "sources_sha256": cl_sources_sha256,
        "recipient_block_sizes": [len(block) for _, block in expected_blocks],
        "selected_matrix_bytes": {
            chrom: int(matrix_records[(sg, chrom)]["bytes"])
            for chrom in expected_chroms
        },
        "selected_matrix_sha256": {
            chrom: matrix_records[(sg, chrom)]["sha256"]
            for chrom in expected_chroms
        },
        "input_order": "CL rows in cohort_v1/cl.ids order; donors in lr.ids order",
    }


def validate_lr_matrices(
    combined: np.ndarray,
    chromosome_matrices: Sequence[np.ndarray],
    *,
    combined_cfactor: float | None,
    chromosome_cfactors: Sequence[float | None],
    n_individuals: int | None = None,
) -> dict[str, Any]:
    if n_individuals is None:
        n_individuals = N_LR
    if combined.shape != (n_individuals, n_individuals):
        _refuse(f"LR combined matrix must be {n_individuals}x{n_individuals}")
    if combined_cfactor is None:
        _refuse("LR combined matrix must have a #Cfactor line")
    if len(chromosome_matrices) != N_CHROMOSOMES:
        _refuse("LR chromosome matrices must be exactly seven")
    if len(chromosome_cfactors) != N_CHROMOSOMES:
        _refuse("LR chromosome Cfactor list must have seven entries")
    for index, matrix in enumerate(chromosome_matrices):
        if matrix.shape != combined.shape:
            _refuse(f"LR chromosome matrix {index + 1} shape differs")
        if not np.isfinite(matrix).all() or (matrix < 0.0).any():
            _refuse(f"LR chromosome matrix {index + 1} has invalid counts")
    if not np.isfinite(combined).all() or (combined < 0.0).any():
        _refuse("LR combined matrix has invalid counts")
    present = [value for value in chromosome_cfactors if value is not None]
    if present and len(present) != len(chromosome_cfactors):
        _refuse("LR chromosome Cfactor lines are present for only some chromosomes")
    for index, value in enumerate(chromosome_cfactors):
        if value is not None:
            _close_float(
                float(value),
                float(combined_cfactor),
                f"LR chromosome {index + 1} c factor",
            )
    diagonal_max = float(np.max(np.abs(np.diag(combined)))) if n_individuals else 0.0
    if diagonal_max > 1e-12:
        _refuse(f"LR combined diagonal is non-zero (max abs={diagonal_max})")
    row_sums = combined.sum(axis=1)
    if (row_sums <= 0.0).any():
        bad = int(np.flatnonzero(row_sums <= 0.0)[0])
        _refuse(f"LR combined row {bad + 1} has zero total")
    summed = np.zeros_like(combined)
    for matrix in chromosome_matrices:
        summed += matrix
    max_abs = float(np.max(np.abs(summed - combined))) if combined.size else 0.0
    if not np.allclose(summed, combined, rtol=SUM_RTOL, atol=SUM_ATOL):
        _refuse(
            "LR seven chromosome matrices do not sum to the combined matrix "
            f"(max abs={max_abs})"
        )
    return {
        "rows": n_individuals,
        "columns": n_individuals,
        "chromosomes": N_CHROMOSOMES,
        "sum_max_abs_difference": max_abs,
        "diagonal_max_abs": diagonal_max,
        "c_factor": float(combined_cfactor),
    }


def validate_cl_matrices(
    total: np.ndarray,
    chromosome_matrices: Sequence[np.ndarray],
    *,
    chromosome_cfactors: Sequence[float | None],
    n_targets: int | None = None,
    n_donors: int | None = None,
) -> dict[str, Any]:
    if n_targets is None:
        n_targets = N_CL
    if n_donors is None:
        n_donors = N_LR
    if total.shape != (n_targets, n_donors):
        _refuse(f"CL total matrix must be {n_targets}x{n_donors}")
    if len(chromosome_matrices) != N_CHROMOSOMES:
        _refuse("CL chromosome matrices must be exactly seven")
    if len(chromosome_cfactors) != N_CHROMOSOMES:
        _refuse("CL chromosome Cfactor list must have seven entries")
    for index, matrix in enumerate(chromosome_matrices):
        if matrix.shape != total.shape:
            _refuse(f"CL chromosome matrix {index + 1} shape differs")
        if not np.isfinite(matrix).all() or (matrix < 0.0).any():
            _refuse(f"CL chromosome matrix {index + 1} has invalid counts")
    if not np.isfinite(total).all() or (total < 0.0).any():
        _refuse("CL total matrix has invalid counts")
    present = [value for value in chromosome_cfactors if value is not None]
    if present and len(present) != len(chromosome_cfactors):
        _refuse("CL chromosome Cfactor lines are present for only some chromosomes")
    c_factor: float | None = None
    if present:
        c_factor = float(present[0])
        for index, value in enumerate(chromosome_cfactors):
            if value is not None:
                _close_float(float(value), c_factor, f"CL chromosome {index + 1} c factor")
    row_sums = total.sum(axis=1)
    if (row_sums <= 0.0).any():
        bad = int(np.flatnonzero(row_sums <= 0.0)[0])
        _refuse(f"CL target row {bad + 1} has zero total")
    return {
        "rows": n_targets,
        "donor_columns": n_donors,
        "chromosomes": N_CHROMOSOMES,
        "c_factor": c_factor,
        "minimum_target_total": float(row_sums.min()),
    }


def _read_lr_inputs(
    *,
    lr_chrom_specs: Sequence[ChromSpec],
    lr_combined_path: Path,
    lr_combined_sha256: str,
    lr_ids: Sequence[str],
) -> tuple[np.ndarray, list[np.ndarray], dict[str, Any]]:
    combined, cfactor = _load_matrix_file(
        ChromSpec("combined", lr_combined_path, lr_combined_sha256),
        lr_ids,
        lr_ids,
        "LR combined matrix",
        require_cfactor=True,
    )
    chromosome_matrices: list[np.ndarray] = []
    c_factors: list[float | None] = []
    for spec in lr_chrom_specs:
        matrix, chrom_c = _load_matrix_file(
            spec,
            lr_ids,
            lr_ids,
            f"LR merged matrix {spec.chromosome}",
            require_cfactor=False,
        )
        chromosome_matrices.append(matrix)
        c_factors.append(chrom_c)
    checks = validate_lr_matrices(
        combined,
        chromosome_matrices,
        combined_cfactor=cfactor,
        chromosome_cfactors=c_factors,
    )
    return combined, chromosome_matrices, checks


def _read_cl_inputs(
    *,
    cl_chrom_specs: Sequence[ChromSpec],
    cl_ids: Sequence[str],
    lr_ids: Sequence[str],
    expected_matrix_bytes: Sequence[int] | None = None,
) -> tuple[np.ndarray, list[np.ndarray], dict[str, Any]]:
    if expected_matrix_bytes is not None and len(expected_matrix_bytes) != len(cl_chrom_specs):
        _refuse("CL expected matrix byte counts do not match the seven matrices")
    chromosome_matrices: list[np.ndarray] = []
    c_factors: list[float | None] = []
    for index, spec in enumerate(cl_chrom_specs):
        matrix, chrom_c = _load_matrix_file(
            spec,
            cl_ids,
            lr_ids,
            f"CL matrix {spec.chromosome}",
            require_cfactor=False,
            expected_bytes=(
                None if expected_matrix_bytes is None else expected_matrix_bytes[index]
            ),
        )
        chromosome_matrices.append(matrix)
        c_factors.append(chrom_c)
    total = np.zeros_like(chromosome_matrices[0], dtype=np.float64)
    for matrix in chromosome_matrices:
        total += matrix
    checks = validate_cl_matrices(
        total,
        chromosome_matrices,
        chromosome_cfactors=c_factors,
    )
    return total, chromosome_matrices, checks


def _summarize_residuals(values: np.ndarray) -> dict[str, float | None]:
    finite = np.asarray(values, dtype=np.float64)
    finite = finite[np.isfinite(finite)]
    if len(finite) == 0:
        return {"p50": None, "p95": None, "max": None}
    return {
        "p50": float(np.quantile(finite, 0.50)),
        "p95": float(np.quantile(finite, 0.95)),
        "max": float(np.max(finite)),
    }


def _summarize_S(values: np.ndarray) -> dict[str, float | None]:
    finite = np.asarray(values, dtype=np.float64)
    finite = finite[np.isfinite(finite)]
    if len(finite) == 0:
        return {"p05": None, "p50": None, "p95": None}
    return {
        "p05": float(np.quantile(finite, 0.05)),
        "p50": float(np.quantile(finite, 0.50)),
        "p95": float(np.quantile(finite, 0.95)),
    }


def _nanmax_or_none(values: np.ndarray) -> float | None:
    finite = np.asarray(values, dtype=np.float64)
    finite = finite[np.isfinite(finite)]
    return float(np.max(finite)) if len(finite) else None


def _finish_partition_run(
    partition: Partition,
    batch: FitBatch,
    annotation: ResidualAnnotation,
    states: list[str],
    admissible: np.ndarray,
    direct_shares: np.ndarray,
    donor_indices: np.ndarray,
    donor_counts: np.ndarray,
    donor_group_keys: tuple[str, ...],
    removed: FitBatch,
    holdout_batches: list[FitBatch],
) -> PartitionRun:
    return PartitionRun(
        partition=partition,
        batch=batch,
        direct_shares=direct_shares,
        annotation=annotation,
        states=states,
        admissible=admissible,
        holdout_batches=holdout_batches,
        holdout_ranges=compute_holdout_ranges(holdout_batches),
        removed_batch=removed,
        donor_indices=donor_indices,
        donor_counts=donor_counts,
        donor_group_keys=donor_group_keys,
    )


def run_analysis(
    sg: str,
    lr_ids: tuple[str, ...],
    cl_ids: tuple[str, ...] | None,
    lr_total: np.ndarray,
    lr_chromosomes: list[np.ndarray],
    cl_total: np.ndarray | None,
    cl_chromosomes: list[np.ndarray] | None,
    partitions: dict[str, Partition],
    validation: dict[str, Any],
    inputs: dict[str, Any],
    lr_cfactor: float,
    cl_cfactor: float | None,
) -> RunResult:
    n_lr = len(lr_ids)
    n_cl = len(cl_ids) if cl_ids is not None else 0
    X_lr, _ = _normalize_counts(lr_total, "LR combined total")
    pieces = [X_lr]
    raw_pieces = [lr_total]
    if cl_total is not None:
        X_cl, _ = _normalize_counts(cl_total, "CL total")
        pieces.append(X_cl)
        raw_pieces.append(cl_total)
    X_targets = np.vstack(pieces)
    raw_targets = np.vstack(raw_pieces)
    self_indices = np.full(X_targets.shape[0], -1, dtype=np.int64)
    self_indices[:n_lr] = np.arange(n_lr, dtype=np.int64)
    target_ids = tuple(lr_ids) + (tuple(cl_ids) if cl_ids is not None else ())
    target_kinds = tuple(["LR"] * n_lr + ["CL"] * n_cl)

    main_by_mode: dict[str, dict[str, Any]] = {}
    for mode in ("strict", "raw"):
        partition = partitions[mode]
        batch = fit_projection_batch(
            X_lr,
            X_targets,
            partition.labels,
            partition.sizes,
            self_indices,
            compute_basis_hash=True,
        )
        annotation = annotate_residuals(
            batch.residual_raw,
            batch.residual_norm,
            batch.residual_raw[:n_lr],
            batch.residual_norm[:n_lr],
        )
        states, admissible = classify_targets(batch, annotation, partition.K)
        indicator = _group_indicator(partition.labels, partition.K)
        direct = X_targets @ indicator.T
        donor_indices = select_max_donors(raw_targets)
        donor_group_keys = tuple(
            partition.group_keys[int(partition.labels[int(donor)])]
            for donor in donor_indices
        )
        donor_counts = raw_targets[
            np.arange(len(donor_indices)), donor_indices
        ]
        removed = fit_remove_max_donor_batch(
            X_lr,
            X_targets,
            partition.labels,
            partition.sizes,
            self_indices,
            donor_indices,
            compute_basis_hash=True,
        )
        main_by_mode[mode] = {
            "batch": batch,
            "annotation": annotation,
            "states": states,
            "admissible": admissible,
            "direct": direct,
            "donor_indices": donor_indices,
            "donor_counts": donor_counts,
            "donor_group_keys": donor_group_keys,
            "removed": removed,
        }

    holdout_by_mode = fit_leave_one_chromosome(
        partitions,
        lr_total,
        lr_chromosomes,
        cl_total,
        cl_chromosomes,
    )
    runs: dict[str, PartitionRun] = {}
    for mode in ("strict", "raw"):
        main = main_by_mode[mode]
        runs[mode] = _finish_partition_run(
            partitions[mode],
            main["batch"],
            main["annotation"],
            main["states"],
            main["admissible"],
            main["direct"],
            main["donor_indices"],
            main["donor_counts"],
            main["donor_group_keys"],
            main["removed"],
            holdout_by_mode[mode],
        )
    return RunResult(
        sg=sg,
        lr_only=cl_ids is None,
        lr_ids=tuple(lr_ids),
        cl_ids=tuple(cl_ids) if cl_ids is not None else None,
        target_ids=target_ids,
        target_kinds=target_kinds,
        partitions=partitions,
        runs=runs,
        validation=validation,
        inputs=inputs,
        lr_cfactor=lr_cfactor,
        cl_cfactor=cl_cfactor,
    )


def _fmt(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        number = float(value)
        if math.isnan(number):
            return "NA"
        if math.isinf(number):
            return "inf" if number > 0 else "-inf"
        return format(number, ".17g")
    return str(value)


def _json_line(value: Any) -> str:
    return json.dumps(value, ensure_ascii=True, sort_keys=True, allow_nan=False)


def summary_payload(
    result: RunResult,
    *,
    mode: str,
    outputs: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    partitions_payload: list[dict[str, Any]] = []
    n_lr = len(result.lr_ids)
    for mode_name in ("strict", "raw"):
        run = result.runs[mode_name]
        partition = run.partition
        batch = run.batch
        lr_states = run.states[:n_lr]
        all_states = run.states
        state_counts: dict[str, int] = {}
        for state in all_states:
            state_counts[state] = state_counts.get(state, 0) + 1
        mean_abs = float(
            np.mean(np.abs(batch.normalized_weights - run.direct_shares))
        )
        partitions_payload.append(
            {
                "mode": mode_name,
                "run_id": partition.run_id,
                "representative_seed": partition.seed,
                "K": partition.K,
                "groups": list(partition.groups),
                "group_keys": list(partition.group_keys),
                "group_sizes": [int(value) for value in partition.sizes],
                "membership_sha256": partition.membership_sha256,
                "lr95_residual_raw": run.annotation.threshold_raw,
                "lr95_residual_norm": run.annotation.threshold_norm,
                "lr95_reference_scope": "all_LR_targets_including_each_target_itself",
                "lr95_reference_n": n_lr,
                "lr95_reference_includes_self": LR95_REFERENCE_INCLUDES_SELF,
                "condition_policy": CONDITION_POLICY,
                "condition_used_for_fit_state": False,
                "fit_state_counts_all_targets": state_counts,
                "fit_state_counts_lr_targets": {
                    state: lr_states.count(state) for state in sorted(set(lr_states))
                },
                "admissible_fraction_all_targets": float(
                    np.mean(run.admissible)
                ) if len(run.admissible) else None,
                "admissible_fraction_lr_targets": float(
                    np.mean(run.admissible[:n_lr])
                ),
                "residual_norm_summary": _summarize_residuals(
                    batch.residual_norm
                ),
                "residual_raw_summary": _summarize_residuals(batch.residual_raw),
                "S_summary": _summarize_S(batch.S),
                "mean_abs_p_minus_direct_q": mean_abs,
                "leave_one_chrom_max_abs_weight_range": _nanmax_or_none(
                    run.holdout_ranges.raw_range
                ),
                "leave_one_chrom_max_abs_normalized_weight_range": _nanmax_or_none(
                    run.holdout_ranges.norm_range
                ),
                "leave_one_chrom_targets_with_invalid_holdout": int(
                    (run.holdout_ranges.n_valid < N_CHROMOSOMES).sum()
                ),
                "remove_max_donor_invalid_targets": int(
                    (~run.removed_batch.target_valid).sum()
                ),
                "remove_max_donor_max_abs_p_delta": _nanmax_or_none(
                    np.abs(
                        run.removed_batch.normalized_weights
                        - run.batch.normalized_weights
                    )
                ),
                "remove_max_donor_max_abs_raw_weight_delta": _nanmax_or_none(
                    np.abs(
                        run.removed_batch.raw_weights
                        - run.batch.raw_weights
                    )
                ),
            }
        )
    return {
        "schema": SUMMARY_SCHEMA,
        "status": "written_read_only_inputs" if mode == "execute" else "dry_run_read_only",
        "computed_utc": datetime.now(timezone.utc)
        .isoformat(timespec="seconds")
        .replace("+00:00", "Z"),
        "sg": result.sg,
        "lr_only": result.lr_only,
        "cl_loaded": result.cl_ids is not None,
        "lr_cfactor": result.lr_cfactor,
        "cl_cfactor": result.cl_cfactor,
        "target_counts": {
            "LR": n_lr,
            "CL": len(result.cl_ids) if result.cl_ids is not None else 0,
        },
        "inputs": result.inputs,
        "validation": result.validation,
        "interpretation_notes": {
            "lr95_reference_scope": (
                "The empirical LR95 residual threshold uses all LR target "
                "residuals from the self-excluded LR fit; the reference set "
                "includes each LR target's own residual."
            ),
            "lr95_reference_includes_self": LR95_REFERENCE_INCLUDES_SELF,
            "condition_policy": CONDITION_POLICY,
            "condition_used_for_fit_state": False,
            "condition_note": (
                "SVD condition numbers are reported as diagnostics only; "
                "fit-state refusal uses target validity, full-rank, zero-fit "
                "and LR95 residual flags, never condition."
            ),
        },
        "partitions": partitions_payload,
        "outputs": outputs or [],
    }


def _target_group_key(result: RunResult, run: PartitionRun, target: int) -> str:
    if result.target_kinds[target] != "LR":
        return ""
    return run.partition.group_keys[int(run.partition.labels[target])]


def _basis_available_n(
    result: RunResult, run: PartitionRun, target: int, group: int
) -> int:
    size = int(run.partition.sizes[group])
    if result.target_kinds[target] == "LR" and int(run.partition.labels[target]) == group:
        return size - 1
    return size


def _projection_rows(result: RunResult, mode_name: str) -> tuple[list[str], list[list[str]]]:
    run = result.runs[mode_name]
    header = [
        "sg",
        "partition",
        "run_id",
        "target_kind",
        "target_id",
        "target_group_key",
        "self_excluded",
        "S",
        "raw_residual_l2",
        "normalized_residual_l2",
        "lr95_residual_raw",
        "lr95_residual_norm",
        "lr95_reference_includes_self",
        "above_lr95_raw",
        "above_lr95_norm",
        "high_residual",
        "rank",
        "condition",
        "condition_report_only",
        "K",
        "residual_rank_lr_raw",
        "residual_percentile_lr_raw",
        "residual_rank_lr_norm",
        "residual_percentile_lr_norm",
        "direct_share_sum",
        "fit_state",
        "admissible",
        "basis_hash",
    ]
    rows: list[list[str]] = []
    batch = run.batch
    annotation = run.annotation
    for target, target_id in enumerate(result.target_ids):
        kind = result.target_kinds[target]
        high = bool(
            annotation.above_raw[target] or annotation.above_norm[target]
        )
        rows.append(
            [
                result.sg,
                mode_name,
                run.partition.run_id,
                kind,
                target_id,
                _target_group_key(result, run, target),
                _fmt(kind == "LR"),
                _fmt(batch.S[target]),
                _fmt(batch.residual_raw[target]),
                _fmt(batch.residual_norm[target]),
                _fmt(annotation.threshold_raw),
                _fmt(annotation.threshold_norm),
                _fmt(LR95_REFERENCE_INCLUDES_SELF),
                _fmt(annotation.above_raw[target]),
                _fmt(annotation.above_norm[target]),
                _fmt(high),
                _fmt(batch.rank[target]),
                _fmt(batch.condition[target]),
                _fmt(True),
                str(run.partition.K),
                _fmt(annotation.rank_raw[target]),
                _fmt(annotation.percentile_raw[target]),
                _fmt(annotation.rank_norm[target]),
                _fmt(annotation.percentile_norm[target]),
                _fmt(float(run.direct_shares[target].sum())),
                run.states[target],
                _fmt(run.admissible[target]),
                batch.basis_hash[target] if batch.basis_hash is not None else "",
            ]
        )
    return header, rows


def _weight_rows(result: RunResult, mode_name: str) -> tuple[list[str], list[list[str]]]:
    run = result.runs[mode_name]
    header = [
        "sg",
        "partition",
        "run_id",
        "target_kind",
        "target_id",
        "target_group_key",
        "group_index",
        "group_key",
        "group_label",
        "group_size",
        "own_group",
        "basis_available_n",
        "raw_weight",
        "total_S",
        "normalized_p",
        "direct_share_q",
        "p_minus_q",
    ]
    rows: list[list[str]] = []
    batch = run.batch
    for target, target_id in enumerate(result.target_ids):
        kind = result.target_kinds[target]
        for group in range(run.partition.K):
            own = bool(
                kind == "LR" and int(run.partition.labels[target]) == group
            )
            p = batch.normalized_weights[target, group]
            q = run.direct_shares[target, group]
            rows.append(
                [
                    result.sg,
                    mode_name,
                    run.partition.run_id,
                    kind,
                    target_id,
                    _target_group_key(result, run, target),
                    str(group),
                    run.partition.group_keys[group],
                    run.partition.groups[group],
                    str(int(run.partition.sizes[group])),
                    _fmt(own),
                    str(
                        _basis_available_n(result, run, target, group)
                    ),
                    _fmt(batch.raw_weights[target, group]),
                    _fmt(batch.S[target]),
                    _fmt(p),
                    _fmt(q),
                    _fmt(p - q),
                ]
            )
    return header, rows


def _holdout_weight_rows(
    result: RunResult, mode_name: str
) -> tuple[list[str], list[list[str]]]:
    run = result.runs[mode_name]
    header = [
        "sg",
        "partition",
        "run_id",
        "target_kind",
        "target_id",
        "heldout_chromosome",
        "group_index",
        "group_key",
        "group_label",
        "raw_weight",
        "total_S",
        "normalized_p",
        "raw_residual_l2",
        "normalized_residual_l2",
        "rank",
        "condition",
        "target_valid",
    ]
    rows: list[list[str]] = []
    chroms = _chromosomes(result.sg)
    for heldout, batch in enumerate(run.holdout_batches):
        for target, target_id in enumerate(result.target_ids):
            kind = result.target_kinds[target]
            for group in range(run.partition.K):
                rows.append(
                    [
                        result.sg,
                        mode_name,
                        run.partition.run_id,
                        kind,
                        target_id,
                        chroms[heldout],
                        str(group),
                        run.partition.group_keys[group],
                        run.partition.groups[group],
                        _fmt(batch.raw_weights[target, group]),
                        _fmt(batch.S[target]),
                        _fmt(batch.normalized_weights[target, group]),
                        _fmt(batch.residual_raw[target]),
                        _fmt(batch.residual_norm[target]),
                        _fmt(batch.rank[target]),
                        _fmt(batch.condition[target]),
                        _fmt(batch.target_valid[target]),
                    ]
                )
    return header, rows


def _holdout_range_rows(
    result: RunResult, mode_name: str
) -> tuple[list[str], list[list[str]]]:
    run = result.runs[mode_name]
    ranges = run.holdout_ranges
    header = [
        "sg",
        "partition",
        "run_id",
        "target_kind",
        "target_id",
        "group_index",
        "group_key",
        "group_label",
        "raw_weight_min",
        "raw_weight_max",
        "raw_weight_range",
        "normalized_p_min",
        "normalized_p_max",
        "normalized_p_range",
        "n_valid_holdouts",
        "total_S_min",
        "total_S_max",
        "raw_residual_min",
        "raw_residual_max",
        "normalized_residual_min",
        "normalized_residual_max",
    ]
    rows: list[list[str]] = []
    for target, target_id in enumerate(result.target_ids):
        kind = result.target_kinds[target]
        for group in range(run.partition.K):
            rows.append(
                [
                    result.sg,
                    mode_name,
                    run.partition.run_id,
                    kind,
                    target_id,
                    str(group),
                    run.partition.group_keys[group],
                    run.partition.groups[group],
                    _fmt(ranges.raw_min[target, group]),
                    _fmt(ranges.raw_max[target, group]),
                    _fmt(ranges.raw_range[target, group]),
                    _fmt(ranges.norm_min[target, group]),
                    _fmt(ranges.norm_max[target, group]),
                    _fmt(ranges.norm_range[target, group]),
                    str(int(ranges.n_valid[target])),
                    _fmt(ranges.S_min[target]),
                    _fmt(ranges.S_max[target]),
                    _fmt(ranges.res_raw_min[target]),
                    _fmt(ranges.res_raw_max[target]),
                    _fmt(ranges.res_norm_min[target]),
                    _fmt(ranges.res_norm_max[target]),
                ]
            )
    return header, rows


def _donor_target_rows(
    result: RunResult, mode_name: str
) -> tuple[list[str], list[list[str]]]:
    run = result.runs[mode_name]
    header = [
        "sg",
        "partition",
        "run_id",
        "target_kind",
        "target_id",
        "donor_removed_id",
        "donor_removed_index",
        "donor_removed_count",
        "donor_removed_group_key",
        "removed_donor_dimension",
        "S",
        "raw_residual_l2",
        "normalized_residual_l2",
        "rank",
        "condition",
        "target_valid",
        "max_abs_p_delta",
        "max_abs_raw_weight_delta",
        "basis_hash",
    ]
    rows: list[list[str]] = []
    batch = run.removed_batch
    for target, target_id in enumerate(result.target_ids):
        donor = int(run.donor_indices[target])
        p_delta = np.abs(
            batch.normalized_weights[target] - run.batch.normalized_weights[target]
        )
        w_delta = np.abs(
            batch.raw_weights[target] - run.batch.raw_weights[target]
        )
        removed_count = float(run.donor_counts[target])
        rows.append(
            [
                result.sg,
                mode_name,
                run.partition.run_id,
                result.target_kinds[target],
                target_id,
                result.lr_ids[donor],
                str(donor),
                _fmt(removed_count),
                run.donor_group_keys[target],
                str(len(result.lr_ids) - 1),
                _fmt(batch.S[target]),
                _fmt(batch.residual_raw[target]),
                _fmt(batch.residual_norm[target]),
                _fmt(batch.rank[target]),
                _fmt(batch.condition[target]),
                _fmt(batch.target_valid[target]),
                _fmt(_nanmax_or_none(p_delta)),
                _fmt(_nanmax_or_none(w_delta)),
                batch.basis_hash[target] if batch.basis_hash is not None else "",
            ]
        )
    return header, rows


def _donor_weight_rows(
    result: RunResult, mode_name: str
) -> tuple[list[str], list[list[str]]]:
    run = result.runs[mode_name]
    header = [
        "sg",
        "partition",
        "run_id",
        "target_kind",
        "target_id",
        "donor_removed_id",
        "group_index",
        "group_key",
        "group_label",
        "main_raw_weight",
        "sensitivity_raw_weight",
        "raw_weight_delta",
        "main_normalized_p",
        "sensitivity_normalized_p",
        "normalized_p_delta",
    ]
    rows: list[list[str]] = []
    removed = run.removed_batch
    main = run.batch
    for target, target_id in enumerate(result.target_ids):
        donor = int(run.donor_indices[target])
        for group in range(run.partition.K):
            rows.append(
                [
                    result.sg,
                    mode_name,
                    run.partition.run_id,
                    result.target_kinds[target],
                    target_id,
                    result.lr_ids[donor],
                    str(group),
                    run.partition.group_keys[group],
                    run.partition.groups[group],
                    _fmt(main.raw_weights[target, group]),
                    _fmt(removed.raw_weights[target, group]),
                    _fmt(removed.raw_weights[target, group] - main.raw_weights[target, group]),
                    _fmt(main.normalized_weights[target, group]),
                    _fmt(removed.normalized_weights[target, group]),
                    _fmt(removed.normalized_weights[target, group] - main.normalized_weights[target, group]),
                ]
            )
    return header, rows


def _labels_rows(
    result: RunResult, mode_name: str
) -> tuple[list[str], list[list[str]]]:
    part = result.partitions[mode_name]
    header = [
        "sample",
        "run_id",
        "partition",
        "group_index",
        "group_key",
        "group_label",
    ]
    rows = [
        [
            sample,
            part.run_id,
            mode_name,
            str(int(part.labels[index])),
            part.group_keys[int(part.labels[index])],
            part.groups[int(part.labels[index])],
        ]
        for index, sample in enumerate(result.lr_ids)
    ]
    return header, rows


def _group_rows(result: RunResult) -> tuple[list[str], list[list[str]]]:
    header = [
        "sg",
        "partition",
        "run_id",
        "representative_seed",
        "K",
        "group_index",
        "group_key",
        "group_label",
        "group_size",
    ]
    rows: list[list[str]] = []
    for mode_name in ("strict", "raw"):
        part = result.partitions[mode_name]
        for group in range(part.K):
            rows.append(
                [
                    result.sg,
                    mode_name,
                    part.run_id,
                    str(part.seed),
                    str(part.K),
                    str(group),
                    part.group_keys[group],
                    part.groups[group],
                    str(int(part.sizes[group])),
                ]
            )
    return header, rows


def _write_tsv_exclusive(
    path: Path, header: Sequence[str], rows: Sequence[Sequence[str]]
) -> tuple[str, int]:
    try:
        with path.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
    except FileExistsError:
        _refuse(f"refusing to overwrite existing output: {path}")
    data = path.read_bytes()
    return _sha256_bytes(data), len(data)


def _write_npz_exclusive(path: Path, **arrays: np.ndarray) -> tuple[str, int]:
    try:
        with path.open("xb") as handle:
            np.savez_compressed(handle, **arrays)
    except FileExistsError:
        _refuse(f"refusing to overwrite existing output: {path}")
    data = path.read_bytes()
    return _sha256_bytes(data), len(data)


def _create_new_output_dir(output_dir: str | Path) -> Path:
    candidate = Path(output_dir)
    if not candidate.is_absolute():
        _refuse(f"output directory must be absolute: {candidate}")
    if candidate.exists() or candidate.is_symlink():
        _refuse(f"output directory already exists: {candidate}")
    parent = candidate.parent
    if not parent.exists() or os.path.realpath(str(parent)) != str(parent):
        _refuse(f"output parent is not a real existing directory: {parent}")
    if not stat.S_ISDIR(parent.lstat().st_mode):
        _refuse(f"output parent is not a directory: {parent}")
    try:
        candidate.mkdir(mode=0o700, parents=False, exist_ok=False)
    except FileExistsError:
        _refuse(f"output directory already exists: {candidate}")
    except OSError as exc:
        _refuse(f"cannot create output directory {candidate}: {exc}")
    if os.path.realpath(str(candidate)) != str(candidate) or candidate.is_symlink():
        _refuse(f"output directory is not canonical: {candidate}")
    return candidate


def write_outputs(result: RunResult, output_dir: str | Path) -> list[dict[str, Any]]:
    directory = _create_new_output_dir(output_dir)
    outputs: list[dict[str, Any]] = []

    def record(name: str, sha: str, size: int) -> None:
        outputs.append(
            {
                "path": str(directory / name),
                "sha256": sha,
                "bytes": size,
            }
        )

    for mode_name in ("strict", "raw"):
        name = f"{mode_name}_labels.tsv"
        header, rows = _labels_rows(result, mode_name)
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)
    header, rows = _group_rows(result)
    sha, size = _write_tsv_exclusive(directory / "groups.tsv", header, rows)
    record("groups.tsv", sha, size)

    for mode_name in ("strict", "raw"):
        header, rows = _projection_rows(result, mode_name)
        name = f"projection_{mode_name}.tsv"
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)
        header, rows = _weight_rows(result, mode_name)
        name = f"weights_{mode_name}.tsv"
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)
        header, rows = _holdout_weight_rows(result, mode_name)
        name = f"leave_one_chrom_weights_{mode_name}.tsv"
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)
        header, rows = _holdout_range_rows(result, mode_name)
        name = f"leave_one_chrom_ranges_{mode_name}.tsv"
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)
        header, rows = _donor_target_rows(result, mode_name)
        name = f"remove_max_donor_targets_{mode_name}.tsv"
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)
        header, rows = _donor_weight_rows(result, mode_name)
        name = f"remove_max_donor_weights_{mode_name}.tsv"
        sha, size = _write_tsv_exclusive(directory / name, header, rows)
        record(name, sha, size)

    basis_arrays = {
        f"{mode_name}_group_means": result.runs[mode_name].batch.full_basis
        for mode_name in ("strict", "raw")
    }
    sha, size = _write_npz_exclusive(directory / "basis_means.npz", **basis_arrays)
    record("basis_means.npz", sha, size)

    summary = summary_payload(result, mode="execute", outputs=outputs)
    summary_bytes = (
        json.dumps(
            summary,
            ensure_ascii=True,
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")
    try:
        with (directory / "summary.json").open("xb") as handle:
            handle.write(summary_bytes)
    except FileExistsError:
        _refuse("refusing to overwrite existing output: summary.json")
    summary_sha = _sha256_bytes(summary_bytes)
    outputs.append(
        {
            "path": str(directory / "summary.json"),
            "sha256": summary_sha,
            "bytes": len(summary_bytes),
        }
    )
    manifest_lines = [
        f"{item['sha256']}  {Path(item['path']).name}\n"
        for item in sorted(outputs, key=lambda item: Path(item["path"]).name)
    ]
    manifest = "".join(manifest_lines).encode("utf-8")
    try:
        with (directory / "SHA256SUMS").open("xb") as handle:
            handle.write(manifest)
    except FileExistsError:
        _refuse("refusing to overwrite existing output: SHA256SUMS")
    outputs.append(
        {
            "path": str(directory / "SHA256SUMS"),
            "sha256": _sha256_bytes(manifest),
            "bytes": len(manifest),
        }
    )
    return outputs


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "CL1576 NNLS projection onto frozen strict-IBD and raw LR "
            "representative community group means"
        )
    )
    parser.add_argument("--sg", choices=SUBGENOMES, required=True)
    parser.add_argument(
        "--lr-only",
        action="store_true",
        help="run only the LR cohort; forbid all CL arguments",
    )
    parser.add_argument(
        "--lr-ids",
        required=True,
        help="1964-line LR recipient/donor order file",
    )
    parser.add_argument("--lr-ids-sha256", required=True)
    parser.add_argument("--lr-combined", required=True)
    parser.add_argument("--lr-combined-sha256", required=True)
    parser.add_argument(
        "--lr-chrom",
        action="append",
        default=[],
        metavar="CHROM=PATH=SHA256",
        help="one of the seven official LR merged chunkcounts matrices",
    )
    parser.add_argument("--lr-combine-status", required=True)
    parser.add_argument("--lr-combine-status-sha256", required=True)
    parser.add_argument(
        "--lr-combine-plan",
        required=True,
        help=(
            "official combine plan carrying merged paths and the source "
            "shard status paths/SHA bindings"
        ),
    )
    parser.add_argument("--lr-combine-plan-sha256", required=True)
    parser.add_argument("--network-summary", required=True)
    parser.add_argument("--network-summary-sha256", required=True)
    parser.add_argument(
        "--network-representative",
        required=True,
        help="official leiden_representative.tsv selecting the representative setting",
    )
    parser.add_argument("--network-representative-sha256", required=True)
    parser.add_argument("--network-membership", required=True)
    parser.add_argument("--network-membership-sha256", required=True)
    parser.add_argument("--cl-ids")
    parser.add_argument("--cl-ids-sha256")
    parser.add_argument(
        "--cl-chrom",
        action="append",
        default=[],
        metavar="CHROM=PATH=SHA256",
        help="one of the seven official CL combine chromosome matrices",
    )
    parser.add_argument(
        "--cl-combine-status",
        help="official cl1576_combine.py combine_status.json (CL mode only)",
    )
    parser.add_argument("--cl-combine-status-sha256")
    parser.add_argument(
        "--cl-manifest",
        help="official CL combine output manifest.tsv (CL mode only)",
    )
    parser.add_argument("--cl-manifest-sha256")
    parser.add_argument(
        "--cl-sources",
        help="official CL combine output sources.tsv (CL mode only)",
    )
    parser.add_argument("--cl-sources-sha256")
    parser.add_argument(
        "--execute",
        action="store_true",
        help="create new outputs; default is a read-only stdout trial",
    )
    parser.add_argument("--output-dir")
    return parser


def _run_from_args(args: argparse.Namespace) -> tuple[RunResult, list[dict[str, Any]]]:
    sg = args.sg
    if args.lr_only:
        if any(
            value
            for value in (
                args.cl_ids,
                args.cl_ids_sha256,
                args.cl_chrom,
                args.cl_combine_status,
                args.cl_combine_status_sha256,
                args.cl_manifest,
                args.cl_manifest_sha256,
                args.cl_sources,
                args.cl_sources_sha256,
            )
        ):
            _refuse("--lr-only forbids all CL arguments")
    else:
        for option in (
            "cl_ids",
            "cl_ids_sha256",
            "cl_combine_status",
            "cl_combine_status_sha256",
            "cl_manifest",
            "cl_manifest_sha256",
            "cl_sources",
            "cl_sources_sha256",
        ):
            if not getattr(args, option):
                _refuse(f"CL mode requires --{option.replace('_', '-')}")
        if len(args.cl_chrom) != N_CHROMOSOMES:
            _refuse("CL mode requires exactly seven --cl-chrom arguments")
    if bool(args.execute) != bool(args.output_dir):
        _refuse("--execute and --output-dir must be supplied together")
    if args.execute and args.output_dir:
        candidate = Path(args.output_dir)
        if candidate.exists() or candidate.is_symlink():
            _refuse(f"output directory already exists: {candidate}")

    chroms = _chromosomes(sg)
    lr_ids = _read_ids_file(
        args.lr_ids, args.lr_ids_sha256, N_LR, "LR IDs"
    )
    if len(args.lr_chrom) != N_CHROMOSOMES:
        _refuse("exactly seven --lr-chrom arguments are required")
    lr_chrom_specs = _parse_chrom_specs(
        args.lr_chrom, chroms, "LR merged matrix"
    )
    combined_path = Path(args.lr_combined)
    if not combined_path.is_absolute():
        _refuse("LR combined path must be absolute")
    _assert_real_file(combined_path, "LR combined matrix")
    _require_sha(args.lr_combined_sha256, "LR combined SHA-256")

    plan_path = Path(args.lr_combine_plan)
    status_data, _ = _read_bytes(
        args.lr_combine_status,
        "LR combine status",
        args.lr_combine_status_sha256,
    )
    status = _require_dict(
        _parse_json_bytes(status_data, "LR combine status"),
        "LR combine status",
    )
    plan, _ = _load_json_file(
        args.lr_combine_plan,
        args.lr_combine_plan_sha256,
        "LR combine plan",
    )
    plan = _require_dict(plan, "LR combine plan")
    provenance = validate_combine_status_and_plan(
        status,
        plan,
        sg=sg,
        plan_path=plan_path,
        plan_sha256=args.lr_combine_plan_sha256,
        lr_chrom_specs=lr_chrom_specs,
        lr_combined_path=combined_path,
    )
    source_documents = load_source_status_documents(plan, sg)
    source_checks = validate_source_status_documents(
        plan, sg, source_documents
    )

    summary_data, _ = _read_bytes(
        args.network_summary,
        "network summary",
        args.network_summary_sha256,
    )
    representative_data, _ = _read_bytes(
        args.network_representative,
        "network representative table",
        args.network_representative_sha256,
    )
    membership_data, _ = _read_bytes(
        args.network_membership,
        "network membership",
        args.network_membership_sha256,
    )
    partitions = build_network_partitions(
        sg,
        summary_data,
        representative_data,
        membership_data,
        lr_ids,
        args.network_membership_sha256,
    )

    lr_total, lr_chromosomes, lr_checks = _read_lr_inputs(
        lr_chrom_specs=lr_chrom_specs,
        lr_combined_path=combined_path,
        lr_combined_sha256=args.lr_combined_sha256,
        lr_ids=lr_ids,
    )
    _close_float(
        float(lr_checks["c_factor"]),
        float(provenance["c_factor"]),
        "LR combined matrix/status c factor",
    )

    cl_ids: tuple[str, ...] | None = None
    cl_total: np.ndarray | None = None
    cl_chromosomes: list[np.ndarray] | None = None
    cl_checks: dict[str, Any] | None = None
    cl_chrom_specs: tuple[ChromSpec, ...] | None = None
    cl_provenance: dict[str, Any] | None = None
    if not args.lr_only:
        cl_chrom_specs = _parse_chrom_specs(
            args.cl_chrom, chroms, "CL matrix"
        )
        if args.cl_ids_sha256 != CL_IDS_SHA256:
            _refuse(
                "CL IDs SHA-256 differs from the frozen official cl1576_cp "
                "value"
            )
        cl_ids = _read_ids_file(
            args.cl_ids, args.cl_ids_sha256, N_CL, "CL IDs"
        )
        cl_status_data, _ = _read_bytes(
            args.cl_combine_status,
            "CL combine status",
            args.cl_combine_status_sha256,
        )
        cl_status = _require_dict(
            _parse_json_bytes(cl_status_data, "CL combine status"),
            "CL combine status",
        )
        cl_provenance = validate_cl_combine_status(
            cl_status,
            sg=sg,
            status_path=Path(args.cl_combine_status),
            status_sha256=args.cl_combine_status_sha256,
            cl_chrom_specs=cl_chrom_specs,
            cl_manifest_path=Path(args.cl_manifest),
            cl_manifest_sha256=args.cl_manifest_sha256,
            cl_sources_path=Path(args.cl_sources),
            cl_sources_sha256=args.cl_sources_sha256,
            cl_ids_path=Path(args.cl_ids),
            cl_ids_sha256=args.cl_ids_sha256,
            lr_ids_path=Path(args.lr_ids),
            lr_ids_sha256=args.lr_ids_sha256,
            cl_ids=cl_ids,
            lr_ids=lr_ids,
        )
        cl_total, cl_chromosomes, cl_checks = _read_cl_inputs(
            cl_chrom_specs=cl_chrom_specs,
            cl_ids=cl_ids,
            lr_ids=lr_ids,
            expected_matrix_bytes=[
                cl_provenance["selected_matrix_bytes"][spec.chromosome]
                for spec in cl_chrom_specs
            ],
        )

    inputs = {
        "lr_ids": {
            "path": str(Path(args.lr_ids)),
            "sha256": args.lr_ids_sha256,
        },
        "lr_combined": {
            "path": str(combined_path),
            "sha256": args.lr_combined_sha256,
        },
        "lr_chrom": [
            {
                "chromosome": spec.chromosome,
                "path": str(spec.path),
                "sha256": spec.sha256,
            }
            for spec in lr_chrom_specs
        ],
        "lr_combine_status": {
            "path": str(Path(args.lr_combine_status)),
            "sha256": args.lr_combine_status_sha256,
        },
        "lr_combine_plan": {
            "path": str(plan_path),
            "sha256": args.lr_combine_plan_sha256,
        },
        "network_summary": {
            "path": str(Path(args.network_summary)),
            "sha256": args.network_summary_sha256,
        },
        "network_representative": {
            "path": str(Path(args.network_representative)),
            "sha256": args.network_representative_sha256,
        },
        "network_membership": {
            "path": str(Path(args.network_membership)),
            "sha256": args.network_membership_sha256,
        },
    }
    if cl_ids is not None:
        inputs["cl_ids"] = {
            "path": str(Path(args.cl_ids)),
            "sha256": args.cl_ids_sha256,
        }
        inputs["cl_chrom"] = [
            {
                "chromosome": spec.chromosome,
                "path": str(spec.path),
                "sha256": spec.sha256,
            }
            for spec in cl_chrom_specs
        ]
        inputs["cl_combine_status"] = {
            "path": str(Path(args.cl_combine_status)),
            "sha256": args.cl_combine_status_sha256,
        }
        inputs["cl_manifest"] = {
            "path": str(Path(args.cl_manifest)),
            "sha256": args.cl_manifest_sha256,
        }
        inputs["cl_sources"] = {
            "path": str(Path(args.cl_sources)),
            "sha256": args.cl_sources_sha256,
        }
    validation = {
        "lr": lr_checks,
        "cl": cl_checks,
        "cl_combine": cl_provenance,
        "combine": provenance,
        "source_status": source_checks,
    }
    result = run_analysis(
        sg,
        lr_ids,
        cl_ids,
        lr_total,
        lr_chromosomes,
        cl_total,
        cl_chromosomes,
        partitions,
        validation,
        inputs,
        float(lr_checks["c_factor"]),
        None if cl_checks is None else cl_checks.get("c_factor"),
    )
    outputs = write_outputs(result, args.output_dir) if args.execute else []
    return result, outputs


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)
    try:
        result, outputs = _run_from_args(args)
        payload = summary_payload(
            result,
            mode="execute" if args.execute else "dry-run",
            outputs=outputs,
        )
        print(
            json.dumps(
                payload,
                ensure_ascii=True,
                indent=2,
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 0
    except NNLSRefusal as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
