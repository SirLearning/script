#!/usr/bin/env python3
"""Combine completed CL1576 ChromoPainter shards and describe FS chain shares.

This module consumes metadata produced by ``cl1576_cp.py``.  It never reads
CL genotypes, never runs ChromoPainter, and never mutates an existing file.
All source shards must be complete; the 1576 CL rows are reordered to the
``cohort_v1/cl.ids`` order and the 1964 donor columns must equal the
``cohort_v1/lr.ids`` order.  Each subgenome gets seven TSV chunkcounts
matrices plus one independently checked total.

FS cluster shares are descriptive, per chain, and are NOT formal ancestry.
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

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

import cl1576_cp as cp  # noqa: E402
import lr1964_fs as lr_fs  # noqa: E402


N_CL = cp.EXPECTED_CL_INDIVIDUALS
N_LR = cp.EXPECTED_LR_INDIVIDUALS
SUBGENOMES = ("A", "B", "D")
CHUNK_SIZE = 48
EXPECTED_SHARDS = 33
FINAL_SHARD_SIZE = 40
CHROMOSOMES = tuple(f"chr{i}{sg}" for sg in SUBGENOMES for i in range(1, 8))
STATUS_SCHEMA = "wheat_cp_cl1576_combine_status_v1"
FS_SHARE_SCHEMA = "wheat_cp_cl1576_fs_chain_cluster_shares_v1"
FS_SUMMARY_SCHEMA = "wheat_lr1964_fs_extended_metrics_v1"
FS_SEEDS_BY_MODE = {
    "balanced": (4201, 4202, 4203),
    "one": (4204, 4205, 4206),
}
FS_CHAIN_SPECS = {
    sg: tuple(
        (f"{sg}_{mode}_s{seed}", seed, mode)
        for mode in ("balanced", "one")
        for seed in FS_SEEDS_BY_MODE[mode]
    )
    for sg in SUBGENOMES
}
FS_CHAIN_SPEC_BY_ID = {
    chain_id: (sg, seed, start_mode)
    for sg, specs in FS_CHAIN_SPECS.items()
    for chain_id, seed, start_mode in specs
}
FS_EXPECTED_DESIGN = {
    "burnin": 50000,
    "samples": 10000,
    "thin": 100,
    "expected_chains": 18,
    "expected_individuals": 1964,
    "expected_xml_iterations": 101,
    "subgenomes": ["A", "B", "D"],
    "seeds_by_mode": {
        "balanced": [4201, 4202, 4203],
        "one": [4204, 4205, 4206],
    },
}
FS_LONG_HEADER = (
    "sg", "chain_id", "seed", "start_mode", "individual_index",
    "individual", "maxstate_label",
)
FS_REQUIRED_OUTPUTS = ("chain_metrics.tsv", "maxstate_labels.tsv")
FS_TIMING_ONLY_CLASS = "timing_only"
_DIRECT_NOTE = (
    "direct_share is normalized copy mass; it is influenced by cluster size "
    "(larger donor clusters can accumulate more mass)."
)
_BALANCED_NOTE = (
    "balanced_share averages each cluster's normalized copy mass by its donor "
    "count, then renormalizes across clusters of that same chain."
)
_README_TEXT = """FS chain-cluster shares for CL1576
=================================
These are NONFORMAL descriptive summaries, not formal ancestry inference.
Each subgenome file keeps its six chains separate; no representative chain is
selected and no cross-chain consensus is formed.

direct_share: sum of the SG-total chunkcounts over donors in a cluster, divided
by the recipient's SG-total row sum.  It is influenced by cluster size.

balanced_share: per-cluster raw mean (cluster copy mass / donor count), then a
row normalization across that chain's clusters.  All donor counts use the
1964 cohort LR individuals, including zero-copy donors.

The companion combine_status.json records all input SHA-256 values and the
explicit nonformal scope.
"""


class CombineError(Exception):
    """Raised when a combine contract is violated."""


def _fail(message: str) -> None:
    raise CombineError(message)


def _is_hex64(value: Any, label: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{64}", value):
        _fail(f"{label} is not a lowercase SHA-256 hex digest")
    return value


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(_read_real_file(path, str(path)))


def _read_real_file(path: Path, label: str) -> bytes:
    path = Path(path)
    if not path.is_absolute():
        _fail(f"{label}: path must be absolute")
    try:
        info = os.lstat(path)
    except OSError as exc:
        _fail(f"{label}: cannot stat file: {exc}")
    if not stat.S_ISREG(info.st_mode):
        _fail(f"{label}: not a regular file")
    try:
        resolved = path.resolve(strict=True)
    except OSError as exc:
        _fail(f"{label}: cannot resolve file: {exc}")
    if resolved != path:
        _fail(f"{label}: path traverses a symlink or noncanonical component")
    try:
        return path.read_bytes()
    except OSError as exc:
        _fail(f"{label}: cannot read file: {exc}")


def _require_real_dir(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_absolute():
        _fail(f"{label}: path must be absolute")
    try:
        info = os.lstat(path)
    except OSError as exc:
        _fail(f"{label}: cannot stat directory: {exc}")
    if not stat.S_ISDIR(info.st_mode):
        _fail(f"{label}: not a directory")
    try:
        resolved = path.resolve(strict=True)
    except OSError as exc:
        _fail(f"{label}: cannot resolve directory: {exc}")
    if resolved != path:
        _fail(f"{label}: path traverses a symlink or noncanonical component")
    return path


def _validate_json_mapping(data: bytes, label: str) -> dict[str, Any]:
    try:
        value = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"{label}: invalid JSON: {exc}")
    if not isinstance(value, dict):
        _fail(f"{label}: JSON root must be an object")
    return value


@dataclass(frozen=True)
class ShardRef:
    chromosome: str
    shard_id: str
    recipient_ids: tuple[str, ...]
    chunk_index: int | None = None


@dataclass(frozen=True)
class ChunkRows:
    recipient_ids: tuple[str, ...]
    matrix: np.ndarray


@dataclass(frozen=True)
class ChainSpec:
    chain_id: str
    labels: tuple[str, ...]
    representative: bool = False


@dataclass(frozen=True)
class BatchRecord:
    summary_path: Path
    summary_sha256: str
    dispatch_path: Path
    dispatch_sha256: str
    runner_sha256: str
    parameters_sha256: str
    parameters: Mapping[str, Any]
    cp_binary_sha256: str
    jobs: tuple[cp.Job, ...]


@dataclass(frozen=True)
class ShardRecord:
    job: cp.Job
    batch: BatchRecord
    status_path: Path
    status_sha256: str
    status: Mapping[str, Any]
    provenance_path: Path
    provenance_sha256: str
    log_path: Path
    log_sha256: str
    matrix_path: Path
    matrix_sha256: str


@dataclass(frozen=True)
class FsChainBinding:
    sg: str
    chain_id: str
    chain_dir: Path
    seed: int
    start_mode: str
    representative: bool
    timing_only: bool
    maxstate_k: int
    status_path: Path
    status_sha256: str
    raw_maxstate_path: Path
    raw_maxstate_sha256: str
    labels_sha256: str


@dataclass(frozen=True)
class FsInputs:
    directory: Path
    summary_path: Path
    summary_sha256: str
    summary_outputs_sha256: Mapping[str, str]
    chain_metrics_path: Path
    chain_metrics_sha256: str
    long_labels_path: Path
    long_labels_sha256: str
    raw_root: Path
    design: Mapping[str, Any]
    wide_paths: Mapping[str, Path]
    wide_sha256: Mapping[str, str]
    chains: Mapping[str, tuple[ChainSpec, ...]]
    representatives: Mapping[str, str]
    bindings: Mapping[str, tuple[FsChainBinding, ...]]


def parse_ids_bytes(data: bytes, expected_count: int, label: str) -> tuple[str, ...]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"{label} is not UTF-8: {exc}")
    lines = text.splitlines()
    if len(lines) != expected_count:
        _fail(f"{label}: expected {expected_count} one-column IDs; got {len(lines)}")
    seen: set[str] = set()
    for number, ident in enumerate(lines, 1):
        if not ident or ident != ident.strip() or any(c.isspace() for c in ident):
            _fail(f"{label} line {number}: expected one nonempty ID without whitespace")
        if ident in seen:
            _fail(f"{label} duplicates {ident!r}")
        seen.add(ident)
    return tuple(lines)


def format_chunkcounts_tsv(
    recipients: Sequence[str], donors: Sequence[str], matrix: np.ndarray
) -> bytes:
    recipients = tuple(recipients)
    donors = tuple(donors)
    if len(set(recipients)) != len(recipients) or len(set(donors)) != len(donors):
        _fail("chunkcounts IDs must be unique")
    validate_matrix_values(matrix, label="chunkcounts")
    if matrix.shape != (len(recipients), len(donors)):
        _fail("chunkcounts matrix shape differs from recipient/donor IDs")
    lines = ["Recipient\t" + "\t".join(donors)]
    for ident, row in zip(recipients, matrix):
        lines.append(ident + "\t" + "\t".join(format(float(x), ".17g") for x in row))
    return ("\n".join(lines) + "\n").encode("utf-8")


def validate_matrix_values(matrix: np.ndarray, *, label: str) -> None:
    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2:
        _fail(f"{label}: matrix must be two-dimensional")
    if matrix.size == 0:
        _fail(f"{label}: matrix is empty")
    if not np.isfinite(matrix).all():
        _fail(f"{label}: matrix contains a non-finite value")
    if (matrix < 0).any():
        _fail(f"{label}: matrix contains a negative value")
    row_sums = matrix.sum(axis=1)
    if not np.isfinite(row_sums).all() or (row_sums <= 0).any():
        _fail(f"{label}: every row must have a positive finite sum")


def parse_chunkcounts_bytes(
    data: bytes,
    expected_rows: Sequence[str],
    expected_donors: Sequence[str],
    label: str,
) -> np.ndarray:
    expected_rows = tuple(expected_rows)
    expected_donors = tuple(expected_donors)
    if len(set(expected_rows)) != len(expected_rows):
        _fail(f"{label}: expected recipients are not unique")
    if len(set(expected_donors)) != len(expected_donors):
        _fail(f"{label}: expected donors are not unique")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"{label}: not UTF-8: {exc}")
    lines = text.splitlines()
    if not lines:
        _fail(f"{label}: empty")
    header = lines[0].split()
    if len(header) != len(expected_donors) + 1 or header[0] != "Recipient":
        _fail(f"{label}: header must be Recipient plus the exact donor columns")
    if tuple(header[1:]) != expected_donors:
        _fail(f"{label}: donor column order differs from lr.ids")
    if len(lines) - 1 != len(expected_rows):
        _fail(f"{label}: row count differs from completed shard recipient count")
    matrix = np.empty((len(expected_rows), len(expected_donors)), dtype=float)
    for row_number, (ident, expected_ident) in enumerate(zip(lines[1:], expected_rows), 1):
        parts = ident.split()
        if len(parts) != len(expected_donors) + 1 or parts[0] != expected_ident:
            _fail(f"{label}: row {row_number} recipient/order differs from the shard")
        try:
            values = np.asarray(parts[1:], dtype=float)
        except ValueError:
            _fail(f"{label}: row {row_number} is not numeric")
        if not np.isfinite(values).all() or (values < 0).any():
            _fail(f"{label}: row {row_number} is non-finite or negative")
        matrix[row_number - 1] = values
    validate_matrix_values(matrix, label=label)
    return matrix


def compose_chromosome(
    shards: Sequence[ChunkRows],
    cl_ids: Sequence[str],
    lr_ids: Sequence[str],
) -> np.ndarray:
    cl_ids = tuple(cl_ids)
    lr_ids = tuple(lr_ids)
    if len(set(cl_ids)) != len(cl_ids):
        _fail("cl.ids contains duplicates")
    positions = {ident: i for i, ident in enumerate(cl_ids)}
    rows: dict[str, np.ndarray] = {}
    for shard in shards:
        if len(set(shard.recipient_ids)) != len(shard.recipient_ids):
            _fail("a shard has duplicate recipients")
        if shard.matrix.ndim != 2 or shard.matrix.shape[1] != len(lr_ids):
            _fail("a shard has the wrong donor-column count")
        if shard.matrix.shape[0] != len(shard.recipient_ids):
            _fail("a shard matrix row count differs from its recipients")
        for ident, row in zip(shard.recipient_ids, shard.matrix):
            if ident in rows:
                _fail(f"recipient {ident!r} appears in more than one shard")
            rows[ident] = np.asarray(row, dtype=float)
    if set(rows) != set(positions):
        missing = sorted(set(cl_ids) - set(rows))
        extra = sorted(set(rows) - set(cl_ids))
        _fail(f"chromosome rows do not match cl.ids; missing={missing[:5]} extra={extra[:5]}")
    matrix = np.vstack([rows[ident] for ident in cl_ids])
    validate_matrix_values(matrix, label="combined chromosome")
    return matrix


def validate_recipient_partition(
    refs: Sequence[ShardRef],
    cl_ids: Sequence[str],
    *,
    expected_shards: int = EXPECTED_SHARDS,
    chunk_size: int = CHUNK_SIZE,
    final_size: int = FINAL_SHARD_SIZE,
) -> tuple[ShardRef, ...]:
    cl_ids = tuple(cl_ids)
    if len(set(cl_ids)) != len(cl_ids):
        _fail("cl.ids contains duplicates")
    if len(cl_ids) != expected_shards * chunk_size - (chunk_size - final_size):
        _fail("cl.ids length does not match the fixed chunk partition")
    if len(refs) != expected_shards:
        _fail(f"expected exactly {expected_shards} completed shards; got {len(refs)}")
    chromosomes = {ref.chromosome for ref in refs}
    if len(chromosomes) != 1:
        _fail("shard partition must cover exactly one chromosome at a time")
    positions = {ident: i for i, ident in enumerate(cl_ids)}
    seen_shard_ids: set[str] = set()
    seen_recipients: set[str] = set()
    ordered: list[tuple[int, ShardRef]] = []
    for ref in refs:
        if ref.shard_id in seen_shard_ids:
            _fail(f"duplicate shard_id {ref.shard_id!r}")
        seen_shard_ids.add(ref.shard_id)
        if len(ref.recipient_ids) not in (chunk_size, final_size):
            _fail(f"shard {ref.shard_id} has an invalid recipient count")
        if len(set(ref.recipient_ids)) != len(ref.recipient_ids):
            _fail(f"shard {ref.shard_id} has duplicate recipients")
        if any(ident not in positions for ident in ref.recipient_ids):
            _fail(f"shard {ref.shard_id} contains an ID outside cl.ids")
        overlap = seen_recipients.intersection(ref.recipient_ids)
        if overlap:
            _fail(f"recipient {sorted(overlap)[0]!r} occurs in multiple shards")
        seen_recipients.update(ref.recipient_ids)
        ordered.append((min(positions[ident] for ident in ref.recipient_ids), ref))
    if seen_recipients != set(cl_ids):
        _fail("shard recipients do not exactly cover cl.ids")
    ordered.sort(key=lambda item: item[0])
    start = 0
    for number, (_, ref) in enumerate(ordered, 1):
        size = chunk_size if number < expected_shards else final_size
        expected = set(cl_ids[start : start + size])
        if set(ref.recipient_ids) != expected:
            _fail(f"shard {ref.shard_id} is not the contiguous CL chunk at position {number}")
        start += size
    return tuple(ref for _, ref in ordered)


def validate_global_job_set(
    jobs: Sequence[cp.Job], cl_ids: Sequence[str]
) -> Mapping[str, tuple[ShardRef, ...]]:
    cl_ids = tuple(cl_ids)
    if not jobs:
        _fail("at least one completed job is required")
    keys = [(job.chromosome, job.shard_id) for job in jobs]
    if len(set(keys)) != len(keys):
        _fail("completed jobs repeat a chromosome/shard_id")
    chromosomes = {job.chromosome for job in jobs}
    if chromosomes != set(CHROMOSOMES):
        missing = sorted(set(CHROMOSOMES) - chromosomes)
        extra = sorted(chromosomes - set(CHROMOSOMES))
        _fail(f"completed jobs do not cover exactly the 21 chromosomes; missing={missing} extra={extra}")
    grouped: dict[str, list[ShardRef]] = {chrom: [] for chrom in CHROMOSOMES}
    for job in jobs:
        grouped[job.chromosome].append(
            ShardRef(
                chromosome=job.chromosome,
                shard_id=job.shard_id,
                recipient_ids=tuple(job.recipient_ids),
                chunk_index=job.chunk_index,
            )
        )
    ordered: dict[str, tuple[ShardRef, ...]] = {}
    for chrom in CHROMOSOMES:
        ordered[chrom] = validate_recipient_partition(grouped[chrom], cl_ids)
    if sum(len(refs) for refs in ordered.values()) != len(CHROMOSOMES) * EXPECTED_SHARDS:
        _fail("completed job count does not equal 21 x 33")
    return ordered


def sum_sg_matrices(matrices: Sequence[np.ndarray]) -> np.ndarray:
    if len(matrices) != 7:
        _fail(f"SG total requires exactly 7 chromosome matrices; got {len(matrices)}")
    shapes = {np.asarray(matrix).shape for matrix in matrices}
    if len(shapes) != 1:
        _fail("the seven chromosome matrices have different shapes")
    for matrix in matrices:
        validate_matrix_values(matrix, label="chromosome matrix")
    total = np.sum([np.asarray(matrix, dtype=float) for matrix in matrices], axis=0)
    validate_matrix_values(total, label="SG total")
    return total


def _label_key(label: str) -> tuple[int, Any]:
    if re.fullmatch(r"-?\d+", label):
        return (0, int(label))
    return (1, label)


def cluster_profile(
    row: np.ndarray, labels: Sequence[str]
) -> tuple[tuple[str, ...], np.ndarray, np.ndarray, np.ndarray]:
    row = np.asarray(row, dtype=float)
    labels = tuple(str(label) for label in labels)
    if row.ndim != 1 or len(row) != len(labels):
        _fail("cluster labels do not align with the donor row")
    if not labels or any(not label for label in labels):
        _fail("cluster labels must be nonempty")
    if not np.isfinite(row).all() or (row < 0).any() or float(row.sum()) <= 0.0:
        _fail("cluster share input row must be finite, nonnegative, and positive-sum")
    labels_out = tuple(sorted(set(labels), key=_label_key))
    index = {label: i for i, label in enumerate(labels_out)}
    ids = np.fromiter((index[label] for label in labels), dtype=np.int64)
    sizes = np.bincount(ids, minlength=len(labels_out)).astype(np.int64)
    sums = np.bincount(ids, weights=row, minlength=len(labels_out))
    direct = sums / float(row.sum())
    raw = sums / sizes.astype(float)
    denominator = float(raw.sum())
    if not math.isfinite(denominator) or denominator <= 0.0:
        _fail("balanced share normalization denominator is not positive")
    balanced = raw / denominator
    if not np.isfinite(direct).all() or not np.isfinite(balanced).all():
        _fail("cluster share is not finite")
    if abs(float(direct.sum()) - 1.0) > 1e-9 or abs(float(balanced.sum()) - 1.0) > 1e-9:
        _fail("cluster shares do not normalize to one")
    return labels_out, sizes, direct, balanced


def fs_share_note() -> str:
    return (
        "Nonformal descriptive shares; each chain is separate. "
        "direct_share is influenced by cluster size. "
        + _BALANCED_NOTE
    )


def fs_share_metadata(sg: str, chains: Sequence[ChainSpec]) -> dict[str, Any]:
    return {
        "schema": FS_SHARE_SCHEMA,
        "sg": sg,
        "formal_ancestry": False,
        "chains_separate": True,
        "representative_chain_aggregated": False,
        "chain_count": len(chains),
        "chains": [
            {"chain_id": chain.chain_id, "representative": chain.representative}
            for chain in chains
        ],
        "direct_share_note": _DIRECT_NOTE,
        "balanced_share_note": _BALANCED_NOTE,
        "scope_note": fs_share_note(),
    }


def render_fs_share_tsv(
    sg: str,
    row_ids: Sequence[str],
    matrix: np.ndarray,
    chains: Sequence[ChainSpec],
) -> bytes:
    row_ids = tuple(row_ids)
    matrix = np.asarray(matrix, dtype=float)
    if matrix.shape != (len(row_ids), len(chains[0].labels) if chains else 0):
        _fail("FS share matrix rows differ from CL roster or donor labels")
    validate_matrix_values(matrix, label=f"FS share SG {sg}")
    lines = [
        "cl_id\tchain_id\tcluster_label\tcluster_size\tdirect_share\t"
        "balanced_share\trepresentative_chain"
    ]
    for ident, row in zip(row_ids, matrix):
        for chain in chains:
            labels_out, sizes, direct, balanced = cluster_profile(row, chain.labels)
            for label, size, direct_value, balanced_value in zip(
                labels_out, sizes, direct, balanced
            ):
                lines.append(
                    f"{ident}\t{chain.chain_id}\t{label}\t{int(size)}\t"
                    f"{format(float(direct_value), '.17g')}\t"
                    f"{format(float(balanced_value), '.17g')}\t"
                    f"{1 if chain.representative else 0}"
                )
    return ("\n".join(lines) + "\n").encode("utf-8")


def compress_tsv(data: bytes) -> bytes:
    return gzip.compress(data, mtime=0)


def parse_fs_wide_bytes(
    sg: str, data: bytes, expected_lr_ids: Sequence[str]
) -> tuple[ChainSpec, ...]:
    expected_lr_ids = tuple(expected_lr_ids)
    try:
        lines = data.decode("utf-8").splitlines()
    except UnicodeDecodeError as exc:
        _fail(f"FS wide {sg}: not UTF-8: {exc}")
    if not lines:
        _fail(f"FS wide {sg}: empty")
    header = lines[0].split("\t")
    if not header or header[0] != "ID":
        _fail(f"FS wide {sg}: first header field must be ID")
    chains: list[ChainSpec] = []
    seen: set[str] = set()
    for raw_name in header[1:]:
        name = raw_name.strip()
        representative = name.endswith("[representative]")
        chain_id = name[: -len("[representative]")] if representative else name
        if not chain_id or chain_id in seen:
            _fail(f"FS wide {sg}: missing or duplicate chain column {raw_name!r}")
        seen.add(chain_id)
        chains.append(ChainSpec(chain_id, (), representative))
    if not chains:
        _fail(f"FS wide {sg}: no chain columns")
    if len(lines) - 1 != len(expected_lr_ids):
        _fail(f"FS wide {sg}: row count differs from lr.ids")
    labels_by_chain: list[list[str]] = [[] for _ in chains]
    for row_number, line in enumerate(lines[1:], 1):
        parts = line.split("\t")
        if len(parts) != len(chains) + 1 or parts[0] != expected_lr_ids[row_number - 1]:
            _fail(f"FS wide {sg}: row {row_number} ID/width differs from lr.ids order")
        for i, value in enumerate(parts[1:]):
            label = value.strip()
            if not label:
                _fail(f"FS wide {sg}: empty label at row {row_number}, chain {chains[i].chain_id}")
            labels_by_chain[i].append(label)
    return tuple(
        ChainSpec(chain.chain_id, tuple(labels), chain.representative)
        for chain, labels in zip(chains, labels_by_chain)
    )


def _tag_sha(value: Any, label: str) -> str:
    return _is_hex64(value, label)


def _real_json_file(path: Path, label: str) -> tuple[bytes, dict[str, Any]]:
    data = _read_real_file(path, label)
    return data, _validate_json_mapping(data, label)


def validate_batch_objects(
    summary: Mapping[str, Any],
    dispatch: Mapping[str, Any],
    dispatch_sha: str,
) -> tuple[str, str, Mapping[str, Any], str, tuple[cp.Job, ...]]:
    if summary.get("schema") != cp.BATCH_SUMMARY_SCHEMA:
        _fail("batch summary schema differs from cl1576_cp")
    if summary.get("status") != "complete" or summary.get("failed") not in ([], None):
        _fail("batch summary is not a completed batch")
    if not isinstance(summary.get("dispatch_manifest"), str):
        _fail("batch summary lacks dispatch_manifest")
    if dispatch_sha != _tag_sha(summary.get("dispatch_manifest_sha256"), "dispatch SHA-256"):
        _fail("dispatch.json SHA-256 differs from batch summary")
    if dispatch.get("schema") != cp.BATCH_SCHEMA:
        _fail("dispatch schema differs from cl1576_cp")
    if summary.get("job_count") != dispatch.get("job_count"):
        _fail("batch summary job_count differs from dispatch")
    if summary.get("runner_sha256") != dispatch.get("runner_sha256"):
        _fail("batch summary runner SHA-256 differs from dispatch")
    parameters = dispatch.get("parameters")
    if not isinstance(parameters, dict):
        _fail("dispatch parameters object is malformed")
    if parameters != cp.default_parameters().as_dict():
        _fail("dispatch parameters differ from the current fixed cl1576_cp parameters")
    parameters_sha = _tag_sha(dispatch.get("parameters_sha256"), "parameters SHA-256")
    if parameters_sha != cp.default_parameters().sha256():
        _fail("dispatch parameters SHA-256 differs from the fixed parameters")
    if dispatch.get("cp_binary_sha256") != cp.CP_BINARY_SHA256:
        _fail("dispatch CP binary SHA-256 differs from the pinned official binary")
    cp_binary = dispatch.get("cp_binary")
    if not isinstance(cp_binary, dict) or cp_binary.get("sha256") != cp.CP_BINARY_SHA256:
        _fail("dispatch cp_binary object differs from the pinned binary")
    runner_sha = _tag_sha(dispatch.get("runner_sha256"), "runner SHA-256")
    raw_jobs = dispatch.get("jobs")
    if not isinstance(raw_jobs, list) or not raw_jobs:
        _fail("dispatch jobs must be a nonempty list")
    if dispatch.get("job_count") != len(raw_jobs):
        _fail("dispatch job_count differs from its jobs list")
    jobs = tuple(_job_from_dict(raw_job) for raw_job in raw_jobs)
    if len({job.index for job in jobs}) != len(jobs):
        _fail("dispatch has duplicate job indexes")
    if summary.get("output_root") != dispatch.get("output_root"):
        _fail("batch summary output_root differs from dispatch")
    if summary.get("dispatch_dir") != dispatch.get("dispatch_dir"):
        _fail("batch summary dispatch_dir differs from dispatch")
    accepted = summary.get("accepted")
    if not isinstance(accepted, list) or set(accepted) != {job.index for job in jobs}:
        _fail("batch summary accepted indexes do not equal dispatch jobs")
    if summary.get("failed") not in ([], None):
        _fail("batch summary has failed job indexes")
    return runner_sha, parameters_sha, parameters, cp.CP_BINARY_SHA256, jobs


def _load_batch(summary_path: Path) -> BatchRecord:
    summary_data, summary = _real_json_file(summary_path, "batch summary")
    dispatch_value = summary.get("dispatch_manifest")
    if not isinstance(dispatch_value, str):
        _fail("batch summary lacks dispatch_manifest")
    dispatch_path = Path(dispatch_value)
    dispatch_data = _read_real_file(dispatch_path, "dispatch.json")
    dispatch_sha = sha256_bytes(dispatch_data)
    dispatch = _validate_json_mapping(dispatch_data, "dispatch.json")
    runner_sha, parameters_sha, parameters, cp_binary_sha, jobs = validate_batch_objects(
        summary, dispatch, dispatch_sha
    )
    return BatchRecord(
        summary_path=summary_path,
        summary_sha256=sha256_bytes(summary_data),
        dispatch_path=dispatch_path,
        dispatch_sha256=dispatch_sha,
        runner_sha256=runner_sha,
        parameters_sha256=parameters_sha,
        parameters=parameters,
        cp_binary_sha256=cp_binary_sha,
        jobs=jobs,
    )


def _job_from_dict(raw: Any) -> cp.Job:
    if not isinstance(raw, dict):
        _fail("dispatch job is not an object")
    required = {
        "index", "manifest_path", "manifest_sha256", "chunk_index", "chromosome",
        "shard_id", "recipient_count", "recipient_ids", "output_dir", "cpu",
    }
    missing = required - set(raw)
    if missing:
        _fail(f"dispatch job is missing keys {sorted(missing)}")
    if not isinstance(raw["index"], int) or raw["index"] < 0:
        _fail("dispatch job index is invalid")
    if not isinstance(raw["cpu"], int) or raw["cpu"] < 0:
        _fail("dispatch job cpu is invalid")
    recipients = raw["recipient_ids"]
    if not isinstance(recipients, list) or not all(isinstance(x, str) for x in recipients):
        _fail("dispatch job recipient_ids are malformed")
    if raw["recipient_count"] != len(recipients):
        _fail("dispatch job recipient_count differs")
    manifest_path = Path(str(raw["manifest_path"]))
    output_dir = Path(str(raw["output_dir"]))
    if not manifest_path.is_absolute() or not output_dir.is_absolute():
        _fail("dispatch job paths must be absolute")
    chunk_index = raw["chunk_index"]
    if chunk_index is not None and (not isinstance(chunk_index, int) or chunk_index < 0):
        _fail("dispatch job chunk_index is invalid")
    return cp.Job(
        index=raw["index"],
        manifest_path=manifest_path,
        manifest_sha256=_tag_sha(raw["manifest_sha256"], "job manifest SHA-256"),
        chromosome=str(raw["chromosome"]),
        shard_id=str(raw["shard_id"]),
        recipient_ids=tuple(recipients),
        output_dir=output_dir,
        cpu=raw["cpu"],
        chunk_index=chunk_index,
    )


def _under_output_dir(path: Path, output_dir: Path, label: str, expected_name: str | None = None) -> Path:
    if not path.is_absolute() or path.resolve().parent != output_dir.resolve():
        _fail(f"{label} is not a direct child of its completed job output dir")
    if expected_name is not None and path.name != expected_name:
        _fail(f"{label} has unexpected filename")
    return path


def validate_completed_status_for_job(
    status: Mapping[str, Any], job: cp.Job, batch: BatchRecord
) -> None:
    if not isinstance(status, Mapping):
        _fail("shard status must be a JSON object")
    try:
        cp.validate_completed_status(
            status,
            job=job,
            runner_sha256=batch.runner_sha256,
            parameters_sha256=batch.parameters_sha256,
        )
    except Exception as exc:
        if isinstance(exc, CombineError):
            raise
        _fail(f"shard {job.chromosome}/{job.shard_id} status rejected: {exc}")


def _load_shard_record(job: cp.Job, batch: BatchRecord) -> ShardRecord:
    status_path = job.output_dir / "status.json"
    status_data = _read_real_file(status_path, f"shard {job.chromosome}/{job.shard_id} status")
    status = _validate_json_mapping(status_data, "shard status.json")
    validate_completed_status_for_job(status, job, batch)
    provenance_path = _under_output_dir(
        Path(str(status.get("provenance_manifest", ""))),
        job.output_dir,
        "provenance manifest",
        "provenance.json",
    )
    provenance_data = _read_real_file(provenance_path, "provenance.json")
    provenance_sha = sha256_bytes(provenance_data)
    if provenance_sha != _tag_sha(status.get("provenance_manifest_sha256"), "provenance SHA-256"):
        _fail("provenance.json SHA-256 differs from completed status")
    log_value = status.get("log_file")
    if not isinstance(log_value, str):
        _fail("completed status lacks log_file")
    log_path = _under_output_dir(Path(log_value), job.output_dir, "job log", "cp.stdout")
    log_data = _read_real_file(log_path, "cp.stdout")
    log_sha = sha256_bytes(log_data)
    if log_sha != _tag_sha(status.get("log_sha256"), "log SHA-256"):
        _fail("CP log SHA-256 differs from completed status")
    matrix_path = job.output_dir / "cp.chunkcounts.out"
    outputs = status.get("output_sha256")
    if not isinstance(outputs, dict) or "cp.chunkcounts.out" not in outputs:
        _fail("completed status lacks cp.chunkcounts.out digest")
    matrix_sha = _tag_sha(outputs["cp.chunkcounts.out"], "chunkcounts SHA-256")
    return ShardRecord(
        job=job,
        batch=batch,
        status_path=status_path,
        status_sha256=sha256_bytes(status_data),
        status=status,
        provenance_path=provenance_path,
        provenance_sha256=provenance_sha,
        log_path=log_path,
        log_sha256=log_sha,
        matrix_path=matrix_path,
        matrix_sha256=matrix_sha,
    )


def _load_ids(
    path: Path, expected_sha: str, expected_count: int, label: str
) -> tuple[tuple[str, ...], str]:
    expected_sha = _tag_sha(expected_sha, f"{label} expected SHA-256")
    data = _read_real_file(path, label)
    actual_sha = sha256_bytes(data)
    if actual_sha != expected_sha:
        _fail(f"{label} SHA-256 differs from --{label}-sha256")
    return parse_ids_bytes(data, expected_count, label), actual_sha


def _parse_chain_metrics(data: bytes, label: str) -> tuple[list[dict[str, str]], str]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"{label}: not UTF-8: {exc}")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    required = {
        "sg", "chain_id", "seed", "start_mode", "status", "timing_only",
        "representative", "iterations", "maxstate_k", "maxstate_labels_sha256",
        "status_sha256",
    }
    if reader.fieldnames is None or not required.issubset(reader.fieldnames):
        missing = sorted(required - set(reader.fieldnames or ()))
        _fail(f"{label}: required columns missing: {missing}")
    rows = list(reader)
    if len(rows) != 18:
        _fail(f"{label}: expected 18 chains; got {len(rows)}")
    return rows, sha256_bytes(data)


def _parse_bool_text(value: Any, label: str) -> bool:
    text = str(value).strip().lower()
    if text == "true":
        return True
    if text == "false":
        return False
    _fail(f"{label}: expected true/false")
    return False


def _parse_int_text(value: Any, label: str) -> int:
    text = str(value).strip()
    try:
        number = int(text)
    except ValueError as exc:
        _fail(f"{label}: expected an integer, got {value!r}")
    if str(number) != text:
        _fail(f"{label}: expected a canonical integer, got {value!r}")
    return number


def fs_label_hash(labels: Sequence[Any]) -> str:
    return sha256_bytes(",".join(str(label) for label in labels).encode("utf-8"))


def validate_fs_chain_metrics(
    rows: Sequence[Mapping[str, Any]],
) -> tuple[Mapping[str, Mapping[str, Mapping[str, str]]], Mapping[str, str]]:
    if len(rows) != 18:
        _fail(f"chain_metrics.tsv must contain 18 chains; got {len(rows)}")
    by_sg: dict[str, dict[str, dict[str, str]]] = {sg: {} for sg in SUBGENOMES}
    for row in rows:
        sg = str(row.get("sg", ""))
        chain_id = str(row.get("chain_id", ""))
        spec = FS_CHAIN_SPEC_BY_ID.get(chain_id)
        if spec is None or sg not in by_sg:
            _fail(f"chain_metrics.tsv contains an unknown subgenome/chain: {sg}/{chain_id}")
        expected_sg, expected_seed, expected_mode = spec
        if sg != expected_sg:
            _fail(f"chain_metrics.tsv chain {chain_id} has wrong subgenome")
        if chain_id in by_sg[sg]:
            _fail(f"chain_metrics.tsv duplicates chain {chain_id}")
        if row.get("status") != "complete":
            _fail(f"chain_metrics.tsv chain {chain_id} is not complete")
        if not _parse_bool_text(row.get("timing_only"), f"chain {chain_id} timing_only"):
            _fail(f"chain_metrics.tsv chain {chain_id} is not timing_only")
        if _parse_int_text(row.get("seed"), f"chain {chain_id} seed") != expected_seed:
            _fail(f"chain_metrics.tsv chain {chain_id} has wrong seed")
        if row.get("start_mode") != expected_mode:
            _fail(f"chain_metrics.tsv chain {chain_id} has wrong start_mode")
        if _parse_int_text(row.get("iterations"), f"chain {chain_id} iterations") != FS_EXPECTED_DESIGN["expected_xml_iterations"]:
            _fail(f"chain_metrics.tsv chain {chain_id} has wrong iterations")
        maxstate_k = _parse_int_text(row.get("maxstate_k"), f"chain {chain_id} maxstate_k")
        if maxstate_k <= 0:
            _fail(f"chain_metrics.tsv chain {chain_id} has invalid maxstate_k")
        _is_hex64(row.get("maxstate_labels_sha256"), f"chain {chain_id} maxstate_labels_sha256")
        _is_hex64(row.get("status_sha256"), f"chain {chain_id} status_sha256")
        _parse_bool_text(row.get("representative"), f"chain {chain_id} representative")
        by_sg[sg][chain_id] = dict(row)
    representatives: dict[str, str] = {}
    for sg in SUBGENOMES:
        expected_ids = {chain_id for chain_id, _, _ in FS_CHAIN_SPECS[sg]}
        if set(by_sg[sg]) != expected_ids:
            missing = sorted(expected_ids - set(by_sg[sg]))
            extra = sorted(set(by_sg[sg]) - expected_ids)
            _fail(f"chain_metrics.tsv SG {sg} must contain the fixed six chains; missing={missing} extra={extra}")
        reps = [
            chain_id
            for chain_id, row in by_sg[sg].items()
            if _parse_bool_text(row.get("representative"), f"chain {chain_id} representative")
        ]
        if len(reps) != 1:
            _fail(f"chain_metrics.tsv SG {sg} must have exactly one representative; got {reps}")
        representatives[sg] = reps[0]
    return by_sg, representatives


def validate_fs_representative_markers(
    sg: str,
    specs: Sequence[ChainSpec],
    metrics_by_chain: Mapping[str, Mapping[str, str]],
) -> str:
    expected_ids = {chain_id for chain_id, _, _ in FS_CHAIN_SPECS[sg]}
    found_ids = [spec.chain_id for spec in specs]
    if len(specs) != 6 or set(found_ids) != expected_ids:
        _fail(f"FS wide {sg}: expected the fixed six chain columns")
    reps = [spec.chain_id for spec in specs if spec.representative]
    if len(reps) != 1:
        _fail(f"FS wide {sg}: must mark exactly one representative; got {reps}")
    metric_reps = [
        chain_id
        for chain_id, row in metrics_by_chain.items()
        if _parse_bool_text(row.get("representative"), f"chain {chain_id} representative")
    ]
    if len(metric_reps) != 1 or metric_reps[0] != reps[0]:
        _fail(f"FS wide {sg}: representative marker differs from chain_metrics.tsv")
    return reps[0]


def validate_fs_label_binding(
    chain_id: str,
    wide_labels: Sequence[Any],
    long_labels: Sequence[Any],
    raw_labels: Sequence[Any],
    expected_sha256: Any,
    expected_count: int,
) -> str:
    wide = tuple(str(label) for label in wide_labels)
    long = tuple(str(label) for label in long_labels)
    raw = tuple(str(label) for label in raw_labels)
    expected_sha256 = _is_hex64(expected_sha256, f"chain {chain_id} maxstate_labels_sha256")
    if expected_count <= 0:
        _fail(f"chain {chain_id} has invalid expected label count")
    if len(wide) != expected_count or len(long) != expected_count or len(raw) != expected_count:
        _fail(f"chain {chain_id} label counts differ from lr.ids")
    if wide != long:
        _fail(f"chain {chain_id} wide labels differ from maxstate_labels.tsv")
    if wide != raw:
        _fail(f"chain {chain_id} wide labels differ from raw maxstate labels")
    actual = fs_label_hash(raw)
    if actual != expected_sha256:
        _fail(f"chain {chain_id} maxstate labels SHA-256 differs from chain_metrics.tsv")
    return actual


def parse_fs_long_labels_bytes(
    data: bytes,
    lr_ids: Sequence[str],
    chain_specs_by_id: Mapping[str, tuple[str, int, str]],
) -> Mapping[str, tuple[str, ...]]:
    lr_ids = tuple(lr_ids)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"maxstate_labels.tsv is not UTF-8: {exc}")
    lines = text.splitlines()
    if not lines:
        _fail("maxstate_labels.tsv is empty")
    if tuple(lines[0].split("\t")) != FS_LONG_HEADER:
        _fail("maxstate_labels.tsv header differs from the fixed long schema")
    labels_by_chain: dict[str, list[str]] = {
        chain_id: [] for chain_id in chain_specs_by_id
    }
    row_count = 0
    for row_number, line in enumerate(lines[1:], 2):
        parts = line.split("\t")
        if len(parts) != len(FS_LONG_HEADER):
            _fail(f"maxstate_labels.tsv row {row_number} has wrong width")
        sg, chain_id, seed_text, start_mode, index_text, individual, label = parts
        spec = chain_specs_by_id.get(chain_id)
        if spec is None:
            _fail(f"maxstate_labels.tsv row {row_number} has unknown chain {chain_id}")
        expected_sg, expected_seed, expected_mode = spec
        if sg != expected_sg or start_mode != expected_mode:
            _fail(f"maxstate_labels.tsv row {row_number} has wrong sg/start_mode")
        if _parse_int_text(seed_text, f"maxstate_labels.tsv row {row_number} seed") != expected_seed:
            _fail(f"maxstate_labels.tsv row {row_number} has wrong seed")
        index = _parse_int_text(index_text, f"maxstate_labels.tsv row {row_number} individual_index")
        expected_index = len(labels_by_chain[chain_id])
        if index != expected_index or index >= len(lr_ids):
            _fail(f"maxstate_labels.tsv row {row_number} has non-contiguous index")
        if individual != lr_ids[index]:
            _fail(f"maxstate_labels.tsv row {row_number} individual differs from lr.ids order")
        if not label:
            _fail(f"maxstate_labels.tsv row {row_number} has empty maxstate_label")
        labels_by_chain[chain_id].append(label)
        row_count += 1
    if row_count != len(lr_ids) * len(chain_specs_by_id):
        _fail("maxstate_labels.tsv row count differs from lr.ids x 18 chains")
    for chain_id, labels in labels_by_chain.items():
        if len(labels) != len(lr_ids):
            _fail(f"maxstate_labels.tsv chain {chain_id} has wrong label count")
    return {chain_id: tuple(labels) for chain_id, labels in labels_by_chain.items()}


def _validate_fs_summary(
    summary: Mapping[str, Any],
    fs_dir: Path,
    lr_ids_path: Path,
    lr_ids_sha: str,
) -> tuple[Path, Mapping[str, Mapping[str, Any]], Mapping[str, str]]:
    if summary.get("schema") != FS_SUMMARY_SCHEMA:
        _fail("summary.json schema differs from the fixed FS metrics schema")
    if summary.get("status") != "complete":
        _fail("FS summary is not complete")
    if summary.get("output_dir") != str(fs_dir):
        _fail("FS summary output_dir differs from --fs-long-metrics")
    if summary.get("design") != FS_EXPECTED_DESIGN:
        _fail("FS summary six-chain design differs from this round's fixed parameters")
    for field in (
        "formal_result", "formal_eligible", "formal_convergence_supported",
        "consensus_partition_produced",
    ):
        if summary.get(field) is not False:
            _fail(f"FS summary {field} must be false for this nonformal round")
    for field in ("maxstate_labels_retained", "all_source_ids_retained"):
        if summary.get(field) is not True:
            _fail(f"FS summary {field} must be true")
    inputs = summary.get("inputs")
    if not isinstance(inputs, dict):
        _fail("FS summary inputs object is malformed")
    if inputs.get("ids_path") != str(lr_ids_path):
        _fail("FS summary inputs.ids_path differs from --lr-ids")
    if inputs.get("ids_sha256") != lr_ids_sha:
        _fail("FS summary inputs.ids_sha256 differs from --lr-ids-sha256")
    run_root = _require_real_dir(Path(str(inputs.get("run_root", ""))), "FS raw run root")
    raw_chains = summary.get("chains")
    if not isinstance(raw_chains, list) or len(raw_chains) != 18:
        _fail("FS summary must list exactly 18 chains")
    chain_by_id: dict[str, Mapping[str, Any]] = {}
    for raw_chain in raw_chains:
        if not isinstance(raw_chain, dict):
            _fail("FS summary chain entry is not an object")
        chain_id = str(raw_chain.get("chain_id", ""))
        spec = FS_CHAIN_SPEC_BY_ID.get(chain_id)
        if spec is None or chain_id in chain_by_id:
            _fail(f"FS summary has unknown or duplicate chain {chain_id}")
        sg, seed, start_mode = spec
        if raw_chain.get("subgenome") != sg:
            _fail(f"FS summary chain {chain_id} has wrong subgenome")
        if raw_chain.get("seed") != seed:
            _fail(f"FS summary chain {chain_id} has wrong seed")
        if raw_chain.get("start_mode") != start_mode:
            _fail(f"FS summary chain {chain_id} has wrong start_mode")
        if raw_chain.get("timing_only") is not True:
            _fail(f"FS summary chain {chain_id} is not timing_only")
        if raw_chain.get("status_result_class") != FS_TIMING_ONLY_CLASS:
            _fail(f"FS summary chain {chain_id} is not a timing_only result")
        if _parse_int_text(raw_chain.get("maxstate_k"), f"summary chain {chain_id} maxstate_k") <= 0:
            _fail(f"FS summary chain {chain_id} has invalid maxstate_k")
        _is_hex64(raw_chain.get("status_sha256"), f"summary chain {chain_id} status_sha256")
        _is_hex64(raw_chain.get("runtime_fs_sha256"), f"summary chain {chain_id} runtime_fs_sha256")
        if raw_chain.get("source_ids_sha256") != lr_ids_sha:
            _fail(f"FS summary chain {chain_id} source_ids_sha256 differs from lr.ids")
        chain_dir = Path(str(raw_chain.get("chain_dir", "")))
        if not chain_dir.is_absolute():
            _fail(f"FS summary chain {chain_id} chain_dir must be absolute")
        chain_by_id[chain_id] = raw_chain
    expected_ids = set(FS_CHAIN_SPEC_BY_ID)
    if set(chain_by_id) != expected_ids:
        _fail("FS summary chain IDs differ from the fixed 18 chains")
    representatives: dict[str, str] = {}
    per_sg = summary.get("per_subgenome")
    if not isinstance(per_sg, dict):
        _fail("FS summary per_subgenome object is malformed")
    for sg in SUBGENOMES:
        entry = per_sg.get(sg)
        if not isinstance(entry, dict):
            _fail(f"FS summary lacks per_subgenome entry for {sg}")
        if entry.get("chain_count") != 6 or entry.get("complete") is not True:
            _fail(f"FS summary SG {sg} does not record six complete chains")
        representative = entry.get("representative")
        if not isinstance(representative, dict) or representative.get("formal") is not False:
            _fail(f"FS summary SG {sg} representative is malformed or formal")
        rep_id = representative.get("chain_id")
        if not isinstance(rep_id, str) or rep_id not in {
            chain_id for chain_id, _, _ in FS_CHAIN_SPECS[sg]
        }:
            _fail(f"FS summary SG {sg} representative chain is invalid")
        representatives[sg] = rep_id
    return run_root, chain_by_id, representatives


def _verify_fs_summary_outputs(
    summary: Mapping[str, Any], fs_dir: Path
) -> tuple[Mapping[str, bytes], Mapping[str, str]]:
    raw_outputs = summary.get("outputs")
    if not isinstance(raw_outputs, list) or not raw_outputs:
        _fail("FS summary outputs must be a nonempty list")
    files: dict[str, bytes] = {}
    hashes: dict[str, str] = {}
    for raw_record in raw_outputs:
        if not isinstance(raw_record, dict):
            _fail("FS summary output record is not an object")
        name = raw_record.get("name")
        if not isinstance(name, str) or not name or "/" in name or name in files:
            _fail(f"FS summary has invalid or duplicate output name {name!r}")
        path = Path(str(raw_record.get("path", "")))
        if path != fs_dir / name:
            _fail(f"FS summary output {name} path is not its direct file")
        data = _read_real_file(path, f"FS output {name}")
        digest = _is_hex64(raw_record.get("sha256"), f"FS output {name} SHA-256")
        if sha256_bytes(data) != digest:
            _fail(f"FS summary output {name} SHA-256 differs from the file")
        if raw_record.get("bytes") != len(data):
            _fail(f"FS summary output {name} byte count differs from the file")
        files[name] = data
        hashes[name] = digest
    missing = [name for name in FS_REQUIRED_OUTPUTS if name not in files]
    if missing:
        _fail(f"FS summary lacks required output records: {missing}")
    return files, hashes


def _validate_fs_chain_status(
    status: Mapping[str, Any],
    *,
    sg: str,
    chain_id: str,
    seed: int,
    start_mode: str,
    chain_dir: Path,
    raw_path: Path,
    raw_sha256: str,
    raw_bytes: int,
) -> None:
    if status.get("status") != "complete":
        _fail(f"FS chain {chain_id} status is not complete")
    if status.get("timing_only") is not True or status.get("result_class") != FS_TIMING_ONLY_CLASS:
        _fail(f"FS chain {chain_id} is not a timing_only result")
    if status.get("subgenome") != sg or status.get("seed") != seed:
        _fail(f"FS chain {chain_id} status has wrong subgenome/seed")
    if status.get("formal_result") is not False or status.get("formal_eligible") is not False:
        _fail(f"FS chain {chain_id} status is formal or lacks a nonformal result")
    if status.get("output_dir") != str(chain_dir):
        _fail(f"FS chain {chain_id} status output_dir differs from chain_dir")
    start = status.get("start")
    if not isinstance(start, dict) or start.get("mode") != start_mode:
        _fail(f"FS chain {chain_id} status start mode differs from the fixed design")
    parameters = status.get("parameters")
    expected_parameters = {
        "burnin": FS_EXPECTED_DESIGN["burnin"],
        "samples": FS_EXPECTED_DESIGN["samples"],
        "thin": FS_EXPECTED_DESIGN["thin"],
        "seed": seed,
        "start_mode": start_mode,
        "initial_state": start_mode,
    }
    if not isinstance(parameters, dict) or any(
        parameters.get(key) != value for key, value in expected_parameters.items()
    ):
        _fail(f"FS chain {chain_id} status parameters differ from this round's fixed design")
    outputs = status.get("outputs")
    maxstate = outputs.get("maxstate") if isinstance(outputs, dict) else None
    if not isinstance(maxstate, dict):
        _fail(f"FS chain {chain_id} status lacks maxstate output binding")
    if Path(str(maxstate.get("path", ""))) != raw_path:
        _fail(f"FS chain {chain_id} maxstate status path differs from chain_dir/maxstate.txt")
    if maxstate.get("sha256") != raw_sha256 or maxstate.get("bytes") != raw_bytes:
        _fail(f"FS chain {chain_id} raw maxstate SHA-256/bytes differs from completed status")


def _load_fs_inputs(
    fs_dir: Path,
    lr_ids: Sequence[str],
    lr_ids_path: Path,
    lr_ids_sha: str,
) -> FsInputs:
    fs_dir = _require_real_dir(Path(fs_dir), "FS directory")
    summary_path = fs_dir / "summary.json"
    summary_data, summary = _real_json_file(summary_path, "FS summary.json")
    summary_sha = sha256_bytes(summary_data)
    run_root, summary_chains, summary_reps = _validate_fs_summary(
        summary, fs_dir, Path(lr_ids_path), lr_ids_sha
    )
    output_data, output_hashes = _verify_fs_summary_outputs(summary, fs_dir)
    metrics_data = output_data["chain_metrics.tsv"]
    long_data = output_data["maxstate_labels.tsv"]
    rows, metrics_sha = _parse_chain_metrics(metrics_data, "chain_metrics.tsv")
    by_sg, metrics_reps = validate_fs_chain_metrics(rows)
    if metrics_sha != output_hashes["chain_metrics.tsv"]:
        _fail("chain_metrics.tsv SHA-256 differs from summary.json outputs")
    long_by_chain = parse_fs_long_labels_bytes(
        long_data, lr_ids, FS_CHAIN_SPEC_BY_ID
    )
    if output_hashes["maxstate_labels.tsv"] != sha256_bytes(long_data):
        _fail("maxstate_labels.tsv SHA-256 differs from summary.json outputs")
    wide_paths: dict[str, Path] = {}
    wide_sha: dict[str, str] = {}
    wide_chains: dict[str, tuple[ChainSpec, ...]] = {}
    wide_labels: dict[str, tuple[str, ...]] = {}
    for sg in SUBGENOMES:
        if summary_reps[sg] != metrics_reps[sg]:
            _fail(f"FS SG {sg} summary representative differs from chain_metrics.tsv")
        path = fs_dir / f"{sg}_maxstate_labels_wide.tsv"
        data = _read_real_file(path, f"FS wide {sg}")
        specs = parse_fs_wide_bytes(sg, data, lr_ids)
        rep = validate_fs_representative_markers(sg, specs, by_sg[sg])
        if rep != summary_reps[sg]:
            _fail(f"FS SG {sg} wide representative differs from summary.json")
        wide_paths[sg] = path
        wide_sha[sg] = sha256_bytes(data)
        wide_chains[sg] = specs
        for spec in specs:
            wide_labels[spec.chain_id] = spec.labels
    bindings: dict[str, list[FsChainBinding]] = {sg: [] for sg in SUBGENOMES}
    for sg in SUBGENOMES:
        for chain_id, seed, start_mode in FS_CHAIN_SPECS[sg]:
            summary_chain = summary_chains[chain_id]
            metrics_row = by_sg[sg][chain_id]
            chain_dir = Path(str(summary_chain["chain_dir"]))
            chain_dir = _require_real_dir(chain_dir, f"FS chain {chain_id} directory")
            try:
                chain_dir.relative_to(run_root)
            except ValueError:
                _fail(f"FS chain {chain_id} chain_dir is outside summary inputs.run_root")
            if chain_dir == run_root:
                _fail(f"FS chain {chain_id} chain_dir cannot equal run_root")
            status_path = chain_dir / "status.json"
            status_data, status = _real_json_file(status_path, f"FS chain {chain_id} status.json")
            status_sha = sha256_bytes(status_data)
            _is_hex64(summary_chain.get("status_sha256"), f"summary chain {chain_id} status_sha256")
            _is_hex64(metrics_row.get("status_sha256"), f"chain {chain_id} status_sha256")
            if status_sha != summary_chain.get("status_sha256"):
                _fail(f"FS chain {chain_id} status.json SHA-256 differs from summary.json")
            if status_sha != metrics_row.get("status_sha256"):
                _fail(f"FS chain {chain_id} status.json SHA-256 differs from chain_metrics.tsv")
            raw_path = chain_dir / "maxstate.txt"
            raw_data = _read_real_file(raw_path, f"FS chain {chain_id} raw maxstate.txt")
            raw_sha = sha256_bytes(raw_data)
            _validate_fs_chain_status(
                status,
                sg=sg,
                chain_id=chain_id,
                seed=seed,
                start_mode=start_mode,
                chain_dir=chain_dir,
                raw_path=raw_path,
                raw_sha256=raw_sha,
                raw_bytes=len(raw_data),
            )
            try:
                parsed = lr_fs.parse_maxstate(raw_path, lr_ids)
            except lr_fs.FSRefusal as exc:
                _fail(f"FS chain {chain_id} raw maxstate.txt rejected: {exc}")
            raw_labels = tuple(str(label) for label in parsed["labels"])
            cluster_count = int(parsed["cluster_count"])
            if cluster_count != _parse_int_text(metrics_row.get("maxstate_k"), f"chain {chain_id} maxstate_k"):
                _fail(f"FS chain {chain_id} raw maxstate cluster count differs from chain_metrics.tsv")
            if cluster_count != _parse_int_text(summary_chain.get("maxstate_k"), f"summary chain {chain_id} maxstate_k"):
                _fail(f"FS chain {chain_id} raw maxstate cluster count differs from summary.json")
            labels_sha = validate_fs_label_binding(
                chain_id,
                wide_labels[chain_id],
                long_by_chain[chain_id],
                raw_labels,
                metrics_row.get("maxstate_labels_sha256"),
                len(lr_ids),
            )
            bindings[sg].append(
                FsChainBinding(
                    sg=sg,
                    chain_id=chain_id,
                    chain_dir=chain_dir,
                    seed=seed,
                    start_mode=start_mode,
                    representative=_parse_bool_text(
                        metrics_row.get("representative"),
                        f"chain {chain_id} representative",
                    ),
                    timing_only=True,
                    maxstate_k=cluster_count,
                    status_path=status_path,
                    status_sha256=status_sha,
                    raw_maxstate_path=raw_path,
                    raw_maxstate_sha256=raw_sha,
                    labels_sha256=labels_sha,
                )
            )
    return FsInputs(
        directory=fs_dir,
        summary_path=summary_path,
        summary_sha256=summary_sha,
        summary_outputs_sha256=output_hashes,
        chain_metrics_path=fs_dir / "chain_metrics.tsv",
        chain_metrics_sha256=metrics_sha,
        long_labels_path=fs_dir / "maxstate_labels.tsv",
        long_labels_sha256=output_hashes["maxstate_labels.tsv"],
        raw_root=run_root,
        design=summary["design"],
        wide_paths=wide_paths,
        wide_sha256=wide_sha,
        chains=wide_chains,
        representatives=summary_reps,
        bindings={sg: tuple(entries) for sg, entries in bindings.items()},
    )


def _load_all_batches(summary_paths: Sequence[Path]) -> tuple[list[BatchRecord], list[tuple[BatchRecord, cp.Job]]]:
    if not summary_paths:
        _fail("at least one --batch-summary is required")
    batches = [_load_batch(Path(path)) for path in summary_paths]
    signatures = {
        (batch.parameters_sha256, batch.cp_binary_sha256, batch.runner_sha256)
        for batch in batches
    }
    if len(signatures) != 1:
        _fail("all batch summaries must share parameters, runner, and CP binary")
    jobs_with_batches = [(batch, job) for batch in batches for job in batch.jobs]
    return batches, jobs_with_batches


def _read_chromosome_matrix(record: ShardRecord, lr_ids: Sequence[str]) -> np.ndarray:
    data = _read_real_file(record.matrix_path, f"chunkcounts {record.job.chromosome}/{record.job.shard_id}")
    if sha256_bytes(data) != record.matrix_sha256:
        _fail(f"chunkcounts SHA-256 differs from completed status for {record.job.shard_id}")
    return parse_chunkcounts_bytes(
        data,
        record.job.recipient_ids,
        lr_ids,
        label=f"{record.job.chromosome}/{record.job.shard_id} chunkcounts",
    )


def _validate_output_target(output_dir: Path) -> Path:
    output_dir = Path(output_dir)
    if not output_dir.is_absolute():
        _fail("--output-dir must be an absolute path")
    if os.path.lexists(output_dir):
        _fail("--output-dir already exists; refusing to overwrite or reuse it")
    parent = output_dir.parent
    if not parent.is_absolute() or not parent.exists() or not parent.is_dir():
        _fail("--output-dir parent must be an existing real directory")
    if parent.resolve(strict=True) != parent:
        _fail("--output-dir parent traverses a symlink")
    return output_dir


def _write_exclusive(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
    except Exception:
        try:
            os.close(fd)
        except OSError:
            pass
        raise


def _write_artifacts(output_dir: Path, files: Mapping[str, bytes]) -> None:
    output_dir.mkdir(parents=True, mode=0o700)
    for relative, data in sorted(files.items()):
        _write_exclusive(output_dir / relative, data)


def _sha256sums(files: Mapping[str, bytes]) -> bytes:
    lines = [f"{sha256_bytes(data)}  {relative}" for relative, data in sorted(files.items())]
    return ("\n".join(lines) + "\n").encode("utf-8")


def _build_artifacts(
    *,
    output_dir: Path,
    cl_ids_path: Path,
    cl_ids: tuple[str, ...],
    cl_ids_sha: str,
    lr_ids_path: Path,
    lr_ids: tuple[str, ...],
    lr_ids_sha: str,
    batches: Sequence[BatchRecord],
    records: Sequence[ShardRecord],
    chrom_matrices: Mapping[str, np.ndarray],
    sg_totals: Mapping[str, np.ndarray],
    fs_inputs: FsInputs,
) -> dict[str, bytes]:
    files: dict[str, bytes] = {}
    manifest_rows: list[list[str]] = []
    manifest_header = (
        "kind\tsg\tchromosome\tfile\tbytes\tsha256\trows\tdonor_columns\t"
        "row_sum_min\trow_sum_max\trecompute_from"
    )
    fs_metadata: dict[str, Any] = {}
    matrix_outputs: dict[str, Any] = {}
    for sg in SUBGENOMES:
        chrom_paths: list[str] = []
        sg_meta: dict[str, Any] = {"chromosomes": {}, "total": {}, "fs_shares": {}}
        for number in range(1, 8):
            chrom = f"chr{number}{sg}"
            relative = f"matrices/{sg}/{chrom}.chunkcounts.tsv"
            data = format_chunkcounts_tsv(cl_ids, lr_ids, chrom_matrices[chrom])
            files[relative] = data
            path_sha = sha256_bytes(data)
            rows_sum = chrom_matrices[chrom].sum(axis=1)
            manifest_rows.append([
                "chromosome_matrix", sg, chrom, relative, str(len(data)), path_sha,
                str(len(cl_ids)), str(len(lr_ids)),
                format(float(rows_sum.min()), ".17g"), format(float(rows_sum.max()), ".17g"), "",
            ])
            chrom_paths.append(relative)
            sg_meta["chromosomes"][chrom] = {
                "file": relative, "sha256": path_sha, "bytes": len(data),
                "nnls_arg": f"{chrom}={output_dir / relative}={path_sha}",
            }
            matrix_outputs[f"{sg}/{chrom}"] = {
                "file": relative, "sha256": path_sha, "bytes": len(data),
            }
        total_file = f"matrices/{sg}/{sg}.total.chunkcounts.tsv"
        total_data = format_chunkcounts_tsv(cl_ids, lr_ids, sg_totals[sg])
        files[total_file] = total_data
        total_sha = sha256_bytes(total_data)
        total_sums = sg_totals[sg].sum(axis=1)
        manifest_rows.append([
            "sg_total_matrix", sg, "", total_file, str(len(total_data)), total_sha,
            str(len(cl_ids)), str(len(lr_ids)),
            format(float(total_sums.min()), ".17g"), format(float(total_sums.max()), ".17g"),
            ";".join(chrom_paths),
        ])
        sg_meta["total"] = {
            "file": total_file, "sha256": total_sha, "bytes": len(total_data),
            "sum_of_seven": True,
        }
        fs_file = f"fs_shares/{sg}.chain_cluster_shares.tsv.gz"
        fs_tsv = render_fs_share_tsv(sg, cl_ids, sg_totals[sg], fs_inputs.chains[sg])
        fs_data = compress_tsv(fs_tsv)
        files[fs_file] = fs_data
        fs_sha = sha256_bytes(fs_data)
        fs_rows = fs_tsv.count(b"\n") - 1
        manifest_rows.append([
            "fs_chain_cluster_shares", sg, "", fs_file, str(len(fs_data)), fs_sha,
            str(fs_rows), "", "", "", total_file,
        ])
        sg_meta["fs_shares"] = {
            "file": fs_file,
            "sha256": fs_sha,
            "bytes": len(fs_data),
            "uncompressed_bytes": len(fs_tsv),
            "rows": fs_rows,
            "chain_count": len(fs_inputs.chains[sg]),
            "chains": [
                {"chain_id": chain.chain_id, "representative": chain.representative}
                for chain in fs_inputs.chains[sg]
            ],
        }
        fs_meta = fs_share_metadata(sg, fs_inputs.chains[sg])
        fs_meta["direct_share_influenced_by_cluster_size"] = True
        fs_meta["total_matrix"] = total_file
        fs_metadata[sg] = fs_meta
        matrix_outputs[sg] = {
            "chromosomes": sg_meta["chromosomes"],
            "total": sg_meta["total"],
            "fs_shares": sg_meta["fs_shares"],
        }
    readme_file = "fs_shares/README.txt"
    files[readme_file] = _README_TEXT.encode("utf-8")
    readme_sha = sha256_bytes(files[readme_file])
    manifest_header += ""
    files["manifest.tsv"] = (manifest_header + "\n" + "\n".join("\t".join(row) for row in manifest_rows) + "\n").encode("utf-8")
    manifest_sha = sha256_bytes(files["manifest.tsv"])
    source_header = (
        "sg\tchromosome\tshard_id\tstatus_file\tstatus_sha256\tprovenance_file\t"
        "provenance_sha256\tlog_file\tlog_sha256\tchunkcounts_file\tchunkcounts_sha256\t"
        "parameters_sha256\trunner_sha256\tcp_binary_sha256\trecipient_count"
    )
    source_rows = []
    for record in sorted(records, key=lambda item: (item.job.chromosome, item.job.shard_id)):
        sg = record.job.chromosome[-1]
        source_rows.append("\t".join([
            sg, record.job.chromosome, record.job.shard_id, str(record.status_path),
            record.status_sha256, str(record.provenance_path), record.provenance_sha256,
            str(record.log_path), record.log_sha256, str(record.matrix_path),
            record.matrix_sha256, str(record.status["parameters_sha256"]),
            str(record.status["runner_sha256"]), str(record.status["cp_binary"]["sha256"]),
            str(len(record.job.recipient_ids)),
        ]))
    files["sources.tsv"] = (source_header + "\n" + "\n".join(source_rows) + "\n").encode("utf-8")
    sources_sha = sha256_bytes(files["sources.tsv"])
    code_sha = sha256_file(Path(__file__))
    driver_sha = sha256_file(Path(cp.__file__))
    status = {
        "schema": STATUS_SCHEMA,
        "status": "complete",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "formal_ancestry": False,
        "scope": "CL1576 shard combine; FS shares are descriptive and nonformal",
        "cl_ids": {"path": str(cl_ids_path), "sha256": cl_ids_sha, "count": len(cl_ids)},
        "lr_ids": {"path": str(lr_ids_path), "sha256": lr_ids_sha, "count": len(lr_ids)},
        "output_dir": str(output_dir),
        "combiner_sha256": code_sha,
        "cl1576_cp_sha256": driver_sha,
        "batches": [
            {
                "summary_file": str(batch.summary_path),
                "summary_sha256": batch.summary_sha256,
                "dispatch_file": str(batch.dispatch_path),
                "dispatch_sha256": batch.dispatch_sha256,
                "runner_sha256": batch.runner_sha256,
                "parameters_sha256": batch.parameters_sha256,
                "cp_binary_sha256": batch.cp_binary_sha256,
                "job_count": len(batch.jobs),
            }
            for batch in batches
        ],
        "shard_count": len(records),
        "parameters": batches[0].parameters,
        "parameters_sha256": batches[0].parameters_sha256,
        "cp_binary_sha256": batches[0].cp_binary_sha256,
        "matrix_info": matrix_outputs,
        "subgenome_totals": {
            sg: {"file": f"matrices/{sg}/{sg}.total.chunkcounts.tsv", "sha256": sha256_bytes(files[f"matrices/{sg}/{sg}.total.chunkcounts.tsv"])}
            for sg in SUBGENOMES
        },
        "fs_inputs": {
            "directory": str(fs_inputs.directory),
            "summary": {
                "file": str(fs_inputs.summary_path),
                "sha256": fs_inputs.summary_sha256,
            },
            "summary_outputs": dict(fs_inputs.summary_outputs_sha256),
            "chain_metrics": {
                "file": str(fs_inputs.chain_metrics_path),
                "sha256": fs_inputs.chain_metrics_sha256,
            },
            "maxstate_labels": {
                "file": str(fs_inputs.long_labels_path),
                "sha256": fs_inputs.long_labels_sha256,
            },
            "raw_root": str(fs_inputs.raw_root),
            "design": dict(fs_inputs.design),
            "representatives": dict(fs_inputs.representatives),
            "bindings": {
                sg: [
                    {
                        "chain_id": binding.chain_id,
                        "chain_dir": str(binding.chain_dir),
                        "seed": binding.seed,
                        "start_mode": binding.start_mode,
                        "representative": binding.representative,
                        "timing_only": binding.timing_only,
                        "maxstate_k": binding.maxstate_k,
                        "status_file": str(binding.status_path),
                        "status_sha256": binding.status_sha256,
                        "raw_maxstate_file": str(binding.raw_maxstate_path),
                        "raw_maxstate_sha256": binding.raw_maxstate_sha256,
                        "labels_sha256": binding.labels_sha256,
                    }
                    for binding in fs_inputs.bindings[sg]
                ]
                for sg in SUBGENOMES
            },
            "wide": {
                sg: {"file": str(fs_inputs.wide_paths[sg]), "sha256": fs_inputs.wide_sha256[sg]}
                for sg in SUBGENOMES
            },
            "metadata": fs_metadata,
        },
        "manifest": {"file": "manifest.tsv", "sha256": manifest_sha},
        "sources": {"file": "sources.tsv", "sha256": sources_sha},
        "fs_readme": {"file": readme_file, "sha256": readme_sha},
        "recompute": {
            "sg_total": "columnwise sum of the seven matrices in recompute_from",
            "fs_direct": "row-normalize SG total, then sum donor mass by cluster label",
            "fs_balanced": "cluster mass / donor count, then renormalize across clusters of one chain",
        },
        "nonformal": {
            "formal_ancestry": False,
            "chains_separate": True,
            "representative_chain_aggregated": False,
            "note": fs_share_note(),
        },
    }
    status_bytes = (json.dumps(status, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")
    files["combine_status.json"] = status_bytes
    files["SHA256SUMS"] = _sha256sums(files)
    return files


def preflight_fs_long_metrics(
    fs_long_metrics: Path,
    lr_ids_path: Path,
    lr_ids_sha: str,
) -> dict[str, Any]:
    """Read-only validation of the 18-chain FS wide/long/raw label bindings."""
    lr_ids, actual_lr_sha = _load_ids(
        Path(lr_ids_path), lr_ids_sha, N_LR, "lr.ids"
    )
    fs_inputs = _load_fs_inputs(
        Path(fs_long_metrics), lr_ids, Path(lr_ids_path), actual_lr_sha
    )
    return {
        "status": "ok",
        "scope": "read_only_fs_18_chain_preflight",
        "fs_long_metrics": str(fs_inputs.directory),
        "summary_sha256": fs_inputs.summary_sha256,
        "chain_metrics_sha256": fs_inputs.chain_metrics_sha256,
        "maxstate_labels_sha256": fs_inputs.long_labels_sha256,
        "raw_root": str(fs_inputs.raw_root),
        "representatives": dict(fs_inputs.representatives),
        "wide_sha256": dict(fs_inputs.wide_sha256),
        "chain_count": sum(len(entries) for entries in fs_inputs.bindings.values()),
        "chains": {
            sg: [
                {
                    "chain_id": binding.chain_id,
                    "chain_dir": str(binding.chain_dir),
                    "seed": binding.seed,
                    "start_mode": binding.start_mode,
                    "representative": binding.representative,
                    "timing_only": binding.timing_only,
                    "maxstate_k": binding.maxstate_k,
                    "status_sha256": binding.status_sha256,
                    "raw_maxstate_sha256": binding.raw_maxstate_sha256,
                    "labels_sha256": binding.labels_sha256,
                }
                for binding in fs_inputs.bindings[sg]
            ]
            for sg in SUBGENOMES
        },
    }


def combine(
    *,
    summary_paths: Sequence[Path],
    cl_ids_path: Path,
    cl_ids_sha: str,
    lr_ids_path: Path,
    lr_ids_sha: str,
    fs_long_metrics: Path,
    output_dir: Path,
) -> dict[str, Any]:
    cl_ids, actual_cl_sha = _load_ids(cl_ids_path, cl_ids_sha, N_CL, "cl.ids")
    lr_ids, actual_lr_sha = _load_ids(lr_ids_path, lr_ids_sha, N_LR, "lr.ids")
    if set(cl_ids) & set(lr_ids):
        _fail("cl.ids and lr.ids overlap")
    batches, jobs_with_batches = _load_all_batches([Path(p) for p in summary_paths])
    ordered_refs = validate_global_job_set([job for _, job in jobs_with_batches], cl_ids)
    records: list[ShardRecord] = []
    grouped: dict[str, list[cp.Job]] = {chrom: [] for chrom in CHROMOSOMES}
    for batch, job in jobs_with_batches:
        grouped[job.chromosome].append(job)
    for batch, job in jobs_with_batches:
        record = _load_shard_record(job, batch)
        records.append(record)
    chrom_matrices: dict[str, np.ndarray] = {}
    for sg in SUBGENOMES:
        for number in range(1, 8):
            chrom = f"chr{number}{sg}"
            refs = ordered_refs[chrom]
            by_shard = {record.job.shard_id: record for record in records if record.job.chromosome == chrom}
            chunk_rows = []
            for ref in refs:
                record = by_shard[ref.shard_id]
                chunk_rows.append(ChunkRows(record.job.recipient_ids, _read_chromosome_matrix(record, lr_ids)))
            chrom_matrices[chrom] = compose_chromosome(chunk_rows, cl_ids, lr_ids)
    sg_totals = {
        sg: sum_sg_matrices([chrom_matrices[f"chr{i}{sg}"] for i in range(1, 8)])
        for sg in SUBGENOMES
    }
    fs_inputs = _load_fs_inputs(
        fs_long_metrics, lr_ids, Path(lr_ids_path), actual_lr_sha
    )
    target = _validate_output_target(output_dir)
    files = _build_artifacts(
        output_dir=target,
        cl_ids_path=Path(cl_ids_path),
        cl_ids=cl_ids,
        cl_ids_sha=actual_cl_sha,
        lr_ids_path=Path(lr_ids_path),
        lr_ids=lr_ids,
        lr_ids_sha=actual_lr_sha,
        batches=batches,
        records=records,
        chrom_matrices=chrom_matrices,
        sg_totals=sg_totals,
        fs_inputs=fs_inputs,
    )
    _write_artifacts(target, files)
    return {
        "status": "complete",
        "schema": STATUS_SCHEMA,
        "output_dir": str(target),
        "shard_count": len(records),
        "matrix_count": 21 + 3,
        "fs_share_files": 3,
        "sha256sums_sha256": sha256_bytes(files["SHA256SUMS"]),
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-summary", action="append", required=True, help="completed cl1576_cp batch summary.json; repeatable")
    parser.add_argument("--cl-ids", required=True, help="absolute path to cohort_v1/cl.ids")
    parser.add_argument("--cl-ids-sha256", required=True, help="SHA-256 of --cl-ids")
    parser.add_argument("--lr-ids", required=True, help="absolute path to cohort_v1/lr.ids")
    parser.add_argument("--lr-ids-sha256", required=True, help="SHA-256 of --lr-ids")
    parser.add_argument("--fs-long-metrics", required=True, help="absolute fs_long_metrics_v1 directory")
    parser.add_argument("--output-dir", required=True, help="new absolute output directory")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        result = combine(
            summary_paths=[Path(x) for x in args.batch_summary],
            cl_ids_path=Path(args.cl_ids),
            cl_ids_sha=args.cl_ids_sha256,
            lr_ids_path=Path(args.lr_ids),
            lr_ids_sha=args.lr_ids_sha256,
            fs_long_metrics=Path(args.fs_long_metrics),
            output_dir=Path(args.output_dir),
        )
    except CombineError as exc:
        print(f"cl1576_combine: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
