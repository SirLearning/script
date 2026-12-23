#!/usr/bin/env python3
"""CL1576 ChromoPainter donor-list preflight/run layer.

The 1964 LR individuals from cp_input_v2 are the only donors.  A separately
prepared CL-only recipient shard supplies -Rg recipient.phase and -Rt
recipient.ids.  The official CP parser needs ``-f donors.list 0 0``; the two
zeroes are recipient-range arguments, not an all-vs-all switch.  The donor
file contains only ``D`` rows (one per LR individual, in lr.ids order), so
the 48 CL recipients come exclusively from -Rg/-Rt and no LR recipient is
painted.

This module is deliberately independent of the real CL genotype files.  It
accepts either (a) the CL prepare tool's chromosome-level
``cl1576_phase_v1/cp_input/<chrom>/manifest.json`` plus a 1-based
``--chunk-index`` selecting one ``chunk_XXXX`` shard, or (b) a per-shard
manifest in the handoff schema ``wheat_cp_cl1576_recipient_manifest_v1``.
The prepare manifests are accepted only for the fixed 48-sample partition of
1576 CL samples; the last chunk has 40 samples.

Batch input is a JSON list of per-shard manifest paths, or objects
``{"manifest": "<absolute path>", "chunk_index": N}`` for prepare chunks, or
the same list under ``{"manifests": [...]}``.

Read-only preflight never creates an output or launches CP.  Execution never
deletes or overwrites an existing file and never retries a failed job.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import inventory
import lr1964_cp_input as cp_input
import lr1964_cp_shard as lr_sh

# Shared error type: LR validation and the CL layer must fail closed together.
ClError = lr_sh.ShardError

RUN_ROOT = lr_sh.RUN_ROOT
OUTPUT_BASE = RUN_ROOT / "cl1576_cp_v1"
COHORT_BASELINE = RUN_ROOT / "cohort_v1" / "cohort_baseline.tsv"
COHORT_BASELINE_SHA256 = "1cbca6126a73c2c2ccbfac194855757f4bb9bd5f63123e8528b6c155dcd29c17"
CP_BINARY_SHA256 = lr_sh.CP_BINARY_SHA256

RECIPIENT_MANIFEST_SCHEMA = "wheat_cp_cl1576_recipient_manifest_v1"
PREPARE_MANIFEST_SCHEMA = "wheat_cl1576_prepare_cp_input.v1"
PREPARE_ACCEPT_SCHEMA = "wheat_cl1576_prepare_cp_input_accept.v1"
PREPARE_OUTPUT_NAME = "cl1576_phase_v1"
PARAMETERS_SCHEMA = "wheat_cp_cl1576_cp_parameters_v1"
PROVENANCE_SCHEMA = "wheat_cp_cl1576_shard_provenance_v1"
STATUS_SCHEMA = "wheat_cp_cl1576_shard_v1"
BATCH_SCHEMA = "wheat_cp_cl1576_batch_v1"
BATCH_SUMMARY_SCHEMA = "wheat_cp_cl1576_batch_summary_v1"

EXPECTED_CL_INDIVIDUALS = 1576
EXPECTED_LR_INDIVIDUALS = 1964
EXPECTED_LR_HAPLOTYPES = 3928
EXPECTED_CP_MARKERS_TOTAL = 89237
EXPECTED_CL_IDS_SHA256 = "44a2a33c8d9a1578de3f84d3a8b43574a64f1c450440760e5c037cab80dddd33"
EXPECTED_LR_IDS_SHA256 = "3770d5f8e08238123b46ef51a62996c68da71da6c630b52895c066a06ca87eeb"
PREPARE_CHUNK_SIZE = 48
MAX_RECIPIENTS_PER_SHARD = 48
RECIPIENT_MANIFEST_STATUS = "prepared_not_run"
DONOR_LIST_FILENAME = "donors.list"
CP_OUTPUT_PREFIX = "cp"
DEFAULT_MAX_ACTIVE = 32
DEFAULT_PILOT_COUNT = 1
DEFAULT_CPU = 0
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
SHARD_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_WS_RE = re.compile(r"\s")
_ID_ALPHABET = frozenset("ACGT")


def _fail(message: str) -> None:
    raise ClError(message)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _require_hex64(value: Any, label: str) -> str:
    if not isinstance(value, str) or HEX64_RE.fullmatch(value) is None:
        _fail(f"{label} must be a lowercase 64-character SHA-256")
    return value


def _require_abs_path(value: Any, label: str) -> Path:
    if isinstance(value, (str, bytes, os.PathLike)):
        path = Path(value)
    else:
        _fail(f"{label} must be a path")
    if not path.is_absolute():
        _fail(f"{label} must be absolute: {value!r}")
    return path


def _is_under(path: Path, root: Path) -> bool:
    return path == root or root in path.parents


def _nearest_existing_parent(path: Path) -> Path:
    current = path
    while not os.path.lexists(current):
        if current == current.parent:
            _fail(f"Cannot find an existing parent for {path}")
        current = current.parent
    return current


def validate_cl_output_target(path: str | Path, label: str = "CL output directory") -> Path:
    target = _require_abs_path(path, label)
    lr_sh._require_lr_directory(RUN_ROOT, "run root")
    if target == OUTPUT_BASE or not _is_under(target, OUTPUT_BASE):
        _fail(f"{label} must be below {OUTPUT_BASE}: {target}")
    if os.path.lexists(target):
        _fail(f"{label} already exists: {target}")
    resolved = target.resolve(strict=False)
    if resolved != target:
        _fail(f"{label} has a symlinked path component: {target} -> {resolved}")
    if os.path.lexists(OUTPUT_BASE):
        lr_sh._require_lr_directory(OUTPUT_BASE, "cl1576_cp_v1 output base")
    nearest = _nearest_existing_parent(target.parent)
    lr_sh._require_lr_directory(nearest, f"{label} existing parent")
    return target


def create_cl_output_directory(path: str | Path, label: str = "CL output directory") -> Path:
    target = validate_cl_output_target(path, label)
    missing: list[Path] = []
    current = target
    while not os.path.lexists(current):
        missing.append(current)
        current = current.parent
    lr_sh._require_lr_directory(current, f"{label} parent")
    for directory in reversed(missing):
        if os.path.lexists(directory):
            _fail(f"{label} component appeared concurrently: {directory}")
        try:
            directory.mkdir(mode=0o700)
        except OSError as exc:
            _fail(f"Cannot create {label} component {directory}: {exc}")
        lr_sh._require_lr_directory(directory, f"{label} component")
    lr_sh._require_lr_directory(target, label)
    if target.resolve(strict=True) != target:
        _fail(f"{label} has a symlinked path component: {target}")
    return target


def _cp_number(value: float) -> str:
    value = float(value)
    if value == int(value):
        return str(int(value))
    return repr(value)


@dataclass(frozen=True)
class Parameters:
    ne: float = 10.0
    mutation: float = 0.002
    region_chunks: float = 2.0
    seed: int = 20261219
    fold: bool = True

    def __post_init__(self) -> None:
        lr_sh.validate_parameters(
            self.ne, self.mutation, self.region_chunks, self.seed, self.fold
        )
        object.__setattr__(self, "ne", float(self.ne))
        object.__setattr__(self, "mutation", float(self.mutation))
        object.__setattr__(self, "region_chunks", float(self.region_chunks))
        if not self.fold:
            _fail("This CL1576 CP layer requires -fold; dense mode is not used")

    def as_dict(self) -> dict[str, Any]:
        return {
            "schema": PARAMETERS_SCHEMA,
            "ne": self.ne,
            "mutation": self.mutation,
            "expected_chunks_per_region": self.region_chunks,
            "seed": self.seed,
            "fold": True,
            "cp_binary_sha256": CP_BINARY_SHA256,
            "fixed": {
                "em_runs": 0,
                "samples": 0,
                "recipient_source": "-Rg recipient.phase -Rt recipient.ids",
                "donor_source": "-f donors.list 0 0 (1964 D rows)",
                "all_vs_all": False,
                "donor_file": True,
                "haploid": False,
                "unlinked": False,
                "fold": "-fold",
                "recipient_range_style": "donor-file readers take -f FILE 0 0",
            },
        }

    def sha256(self) -> str:
        return lr_sh._json_sha256(self.as_dict())

    def cp_option_values(self) -> dict[str, str]:
        return {
            "-i": "0",
            "-n": _cp_number(self.ne),
            "-M": _cp_number(self.mutation),
            "-k": _cp_number(self.region_chunks),
            "-s": "0",
            "-S": str(self.seed),
        }


def default_parameters() -> Parameters:
    return Parameters()


@dataclass(frozen=True)
class CohortInfo:
    lr_ids: tuple[str, ...]
    cl_ids: tuple[str, ...]
    other_ids: tuple[str, ...]
    counts: dict[str, int]
    total: int
    path: Path | None = None
    sha256: str | None = None


def parse_cohort_text(text: str, *, label: str) -> CohortInfo:
    if not isinstance(text, str):
        _fail(f"{label} must be text")
    lines = text.splitlines()
    if not lines:
        _fail(f"{label} is empty")
    header = lines[0].split("\t")
    if "sample" not in header or "type" not in header:
        _fail(f"{label} header must contain sample and type columns")
    if header.count("sample") != 1 or header.count("type") != 1:
        _fail(f"{label} has duplicate sample/type columns")
    sample_i = header.index("sample")
    type_i = header.index("type")
    known = {"LR", "CL", "Other"}
    buckets: dict[str, list[str]] = {key: [] for key in known}
    counts: dict[str, int] = {key: 0 for key in known}
    seen: set[str] = set()
    for line_number, line in enumerate(lines[1:], 2):
        fields = line.split("\t")
        if len(fields) != len(header):
            _fail(f"{label} line {line_number} has {len(fields)} fields; expected {len(header)}")
        sample = fields[sample_i]
        cohort = fields[type_i]
        if not sample or _WS_RE.search(sample):
            _fail(f"{label} line {line_number} has an invalid sample ID")
        if cohort not in known:
            _fail(f"{label} line {line_number} has an unknown source type {cohort!r}")
        if sample in seen:
            _fail(f"{label} contains duplicate sample {sample!r}")
        seen.add(sample)
        buckets[cohort].append(sample)
        counts[cohort] += 1
    expected = {"LR": EXPECTED_LR_INDIVIDUALS, "CL": EXPECTED_CL_INDIVIDUALS, "Other": 2164}
    if counts != expected:
        _fail(f"{label} counts differ: {counts} != {expected}")
    return CohortInfo(
        lr_ids=tuple(buckets["LR"]),
        cl_ids=tuple(buckets["CL"]),
        other_ids=tuple(buckets["Other"]),
        counts=counts,
        total=sum(counts.values()),
    )


def load_cohort_baseline() -> CohortInfo:
    lr_sh._require_lr_file(COHORT_BASELINE, "cohort baseline")
    data = COHORT_BASELINE.read_bytes()
    actual = _sha256_bytes(data)
    if actual != COHORT_BASELINE_SHA256:
        _fail(
            "cohort_baseline.tsv SHA-256 differs from the pinned metadata: "
            f"{actual} != {COHORT_BASELINE_SHA256}"
        )
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"cohort_baseline.tsv is not UTF-8: {exc}")
    info = parse_cohort_text(text, label="cohort baseline")
    return replace(info, path=COHORT_BASELINE, sha256=actual)


@dataclass(frozen=True)
class ManifestFile:
    path: Path
    sha256: str
    bytes: int | None = None


@dataclass(frozen=True)
class RecipientManifest:
    manifest_path: Path
    manifest_sha256: str
    schema: str
    chromosome: str
    status: str
    shard_id: str
    source_cohort: str
    source_total_individuals: int
    recipient_count: int
    phase: ManifestFile
    ids: ManifestFile
    markers: ManifestFile
    chunk_index: int | None = None
    prepare_inputs: Mapping[str, Any] | None = None
    prepare_chunking: Mapping[str, Any] | None = None
    prepare_chunk: Mapping[str, Any] | None = None
    prepare_projection: Mapping[str, Any] | None = None
    prepare_accepted: Mapping[str, Any] | None = None


def _parse_manifest_file(value: Any, label: str) -> ManifestFile:
    if not isinstance(value, dict):
        _fail(f"{label} must be an object")
    path = _require_abs_path(value.get("path"), f"{label}.path")
    sha = _require_hex64(value.get("sha256"), f"{label}.sha256")
    byte_count = value.get("bytes")
    if byte_count is not None:
        if isinstance(byte_count, bool) or not isinstance(byte_count, int) or byte_count < 0:
            _fail(f"{label}.bytes must be a nonnegative integer or absent")
    return ManifestFile(path=path, sha256=sha, bytes=byte_count)


def parse_recipient_manifest_bytes(
    data: bytes,
    *,
    manifest_path: Path,
    manifest_sha256: str,
) -> RecipientManifest:
    if not isinstance(data, bytes):
        _fail("recipient manifest must be bytes")
    _require_hex64(manifest_sha256, "recipient manifest SHA-256")
    actual_sha = _sha256_bytes(data)
    if actual_sha != manifest_sha256:
        _fail(
            "recipient manifest bytes differ from the supplied SHA-256: "
            f"{actual_sha} != {manifest_sha256}"
        )
    try:
        value = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"recipient manifest is not valid UTF-8 JSON: {exc}")
    if not isinstance(value, dict):
        _fail("recipient manifest must be a JSON object")
    required = {
        "schema",
        "chromosome",
        "status",
        "shard_id",
        "source_cohort",
        "source_total_individuals",
        "recipient_count",
        "files",
    }
    missing = sorted(required - set(value))
    if missing:
        _fail(f"recipient manifest is missing required keys: {missing}")
    if value["schema"] != RECIPIENT_MANIFEST_SCHEMA:
        _fail(f"recipient manifest schema is {value['schema']!r}")
    chrom = value["chromosome"]
    if not isinstance(chrom, str) or chrom not in cp_input.CHROMS:
        _fail(f"recipient manifest chromosome is invalid: {chrom!r}")
    if value["status"] != RECIPIENT_MANIFEST_STATUS:
        _fail(
            "recipient manifest status must be "
            f"{RECIPIENT_MANIFEST_STATUS!r}, got {value['status']!r}"
        )
    shard_id = value["shard_id"]
    if not isinstance(shard_id, str) or SHARD_ID_RE.fullmatch(shard_id) is None:
        _fail(f"recipient manifest shard_id is invalid: {shard_id!r}")
    if value["source_cohort"] != "CL":
        _fail("recipient manifest source_cohort must be 'CL'")
    source_total = value["source_total_individuals"]
    if (
        isinstance(source_total, bool)
        or not isinstance(source_total, int)
        or source_total != EXPECTED_CL_INDIVIDUALS
    ):
        _fail(
            "recipient manifest source_total_individuals must be "
            f"{EXPECTED_CL_INDIVIDUALS}"
        )
    recipient_count = value["recipient_count"]
    if (
        isinstance(recipient_count, bool)
        or not isinstance(recipient_count, int)
        or not (1 <= recipient_count <= MAX_RECIPIENTS_PER_SHARD)
    ):
        _fail(
            "recipient_count must be an integer in 1.."
            f"{MAX_RECIPIENTS_PER_SHARD}"
        )
    files = value["files"]
    if not isinstance(files, dict) or set(files) != {"phase", "ids", "markers"}:
        _fail("recipient manifest files must be exactly phase, ids and markers")
    manifest_path = _require_abs_path(manifest_path, "recipient manifest path")
    return RecipientManifest(
        manifest_path=manifest_path,
        manifest_sha256=manifest_sha256,
        schema=value["schema"],
        chromosome=chrom,
        status=value["status"],
        shard_id=shard_id,
        source_cohort=value["source_cohort"],
        source_total_individuals=source_total,
        recipient_count=recipient_count,
        phase=_parse_manifest_file(files["phase"], "recipient phase"),
        ids=_parse_manifest_file(files["ids"], "recipient ids"),
        markers=_parse_manifest_file(files["markers"], "recipient markers"),
    )


def _require_int(value: Any, label: str, *, minimum: int | None = None, maximum: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        _fail(f"{label} must be an integer")
    if minimum is not None and value < minimum:
        _fail(f"{label} must be >= {minimum}")
    if maximum is not None and value > maximum:
        _fail(f"{label} must be <= {maximum}")
    return value


def _parse_id_file_entry(value: Any, label: str, *, expected_count: int, expected_sha256: str) -> tuple[ManifestFile, int]:
    if not isinstance(value, dict):
        _fail(f"{label} must be an object")
    path = _require_abs_path(value.get("path"), f"{label}.path")
    sha = _require_hex64(value.get("sha256"), f"{label}.sha256")
    if sha != expected_sha256:
        _fail(f"{label} SHA-256 differs from the pinned cohort ID list")
    count = _require_int(value.get("samples"), f"{label}.samples")
    if count != expected_count:
        _fail(f"{label} samples must be {expected_count}")
    return ManifestFile(path=path, sha256=sha), count


def _validate_prepare_chunk_entry(
    value: Any,
    *,
    label: str,
    manifest_parent: Path,
    index: int,
    chunk_size: int,
    total_samples: int,
) -> tuple[dict[str, Any], ManifestFile, ManifestFile, Path]:
    if not isinstance(value, dict):
        _fail(f"{label} must be an object")
    chunk_index = _require_int(value.get("index"), f"{label}.index", minimum=1)
    if chunk_index != index:
        _fail(f"{label}.index must be {index}")
    directory = _require_abs_path(value.get("directory"), f"{label}.directory")
    if directory.parent != manifest_parent:
        _fail(f"{label}.directory must be directly below the prepare manifest")
    expected_name = f"chunk_{index:04d}"
    if directory.name != expected_name:
        _fail(f"{label}.directory name must be {expected_name}")
    start = _require_int(value.get("start"), f"{label}.start", minimum=0)
    end = _require_int(value.get("end"), f"{label}.end", minimum=0)
    samples = _require_int(value.get("samples"), f"{label}.samples", minimum=1, maximum=MAX_RECIPIENTS_PER_SHARD)
    expected_start = (index - 1) * chunk_size
    expected_end = min(index * chunk_size, total_samples)
    if start != expected_start or end != expected_end or samples != end - start:
        _fail(
            f"{label} bounds differ from the fixed {chunk_size}-sample partition: "
            f"{start}:{end}:{samples} != {expected_start}:{expected_end}:{expected_end - expected_start}"
        )
    phase = _parse_manifest_file(value.get("phase"), f"{label}.phase")
    ids = _parse_manifest_file(value.get("ids"), f"{label}.ids")
    if phase.bytes is None or ids.bytes is None:
        _fail(f"{label} phase/ids entries must include byte counts")
    if phase.path.parent != directory or phase.path.name != "cl.phase":
        _fail(f"{label}.phase must be {directory / 'cl.phase'}")
    if ids.path.parent != directory or ids.path.name != "cl.ids":
        _fail(f"{label}.ids must be {directory / 'cl.ids'}")
    return value, phase, ids, directory


def parse_prepare_manifest_bytes(
    data: bytes,
    *,
    manifest_path: Path,
    manifest_sha256: str,
    chunk_index: int,
) -> RecipientManifest:
    if not isinstance(data, bytes):
        _fail("prepare manifest must be bytes")
    _require_hex64(manifest_sha256, "prepare manifest SHA-256")
    actual_sha = _sha256_bytes(data)
    if actual_sha != manifest_sha256:
        _fail(
            "prepare manifest bytes differ from the supplied SHA-256: "
            f"{actual_sha} != {manifest_sha256}"
        )
    try:
        value = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"prepare manifest is not valid UTF-8 JSON: {exc}")
    if not isinstance(value, dict):
        _fail("prepare manifest must be a JSON object")
    if value.get("schema") != PREPARE_MANIFEST_SCHEMA:
        _fail("prepare manifest schema is not the CL1576 prepare CP-input schema")
    if value.get("status") != "complete":
        _fail("prepare manifest must have status 'complete'")
    if value.get("mode") != "execute":
        _fail("prepare manifest must have mode 'execute'")
    chrom = value.get("chrom")
    if not isinstance(chrom, str) or chrom not in cp_input.CHROMS:
        _fail(f"prepare manifest chromosome is invalid: {chrom!r}")
    inputs = value.get("inputs")
    if not isinstance(inputs, dict):
        _fail("prepare manifest inputs must be an object")
    for name in ("cp_markers", "cp_rec", "cp_phase_projection", "cl_ids", "lr_ids"):
        if name not in inputs:
            _fail(f"prepare manifest inputs is missing {name}")
    cp_markers = _parse_manifest_file(inputs["cp_markers"], "prepare cp_markers")
    cp_rec = _parse_manifest_file(inputs["cp_rec"], "prepare cp_rec")
    cp_phase_projection = _parse_manifest_file(
        inputs["cp_phase_projection"], "prepare cp_phase_projection"
    )
    cl_ids_entry, cl_count = _parse_id_file_entry(
        inputs["cl_ids"],
        "prepare cl_ids",
        expected_count=EXPECTED_CL_INDIVIDUALS,
        expected_sha256=EXPECTED_CL_IDS_SHA256,
    )
    lr_ids_entry, lr_count = _parse_id_file_entry(
        inputs["lr_ids"],
        "prepare lr_ids",
        expected_count=EXPECTED_LR_INDIVIDUALS,
        expected_sha256=EXPECTED_LR_IDS_SHA256,
    )
    projection = value.get("projection")
    if not isinstance(projection, dict):
        _fail("prepare manifest projection must be an object")
    projection_marker_count = _require_int(
        projection.get("projection_marker_count"),
        "prepare projection_marker_count",
        minimum=2,
    )
    chunking = value.get("chunking")
    if not isinstance(chunking, dict):
        _fail("prepare manifest chunking must be an object")
    chunk_size = _require_int(
        chunking.get("chunk_size"),
        "prepare chunk_size",
        minimum=MAX_RECIPIENTS_PER_SHARD,
        maximum=MAX_RECIPIENTS_PER_SHARD,
    )
    n_chunks = _require_int(
        chunking.get("n_chunks"),
        "prepare n_chunks",
        minimum=1,
    )
    chunks = chunking.get("chunks")
    if not isinstance(chunks, list) or not chunks:
        _fail("prepare chunking.chunks must be a nonempty list")
    if len(chunks) != n_chunks:
        _fail("prepare chunking.n_chunks differs from the chunk list")
    expected_chunk_count = (cl_count + chunk_size - 1) // chunk_size
    if n_chunks != expected_chunk_count:
        _fail(
            "prepare n_chunks differs from the fixed 48-sample partition: "
            f"{n_chunks} != {expected_chunk_count}"
        )
    manifest_path = _require_abs_path(manifest_path, "prepare manifest path")
    parsed_chunks: list[tuple[dict[str, Any], ManifestFile, ManifestFile, Path]] = []
    for expected_index, chunk in enumerate(chunks, 1):
        parsed_chunks.append(
            _validate_prepare_chunk_entry(
                chunk,
                label=f"prepare chunk {expected_index}",
                manifest_parent=manifest_path.parent,
                index=expected_index,
                chunk_size=chunk_size,
                total_samples=cl_count,
            )
        )
    if isinstance(chunk_index, bool) or not isinstance(chunk_index, int):
        _fail("prepare chunk_index must be an integer")
    if not (1 <= chunk_index <= n_chunks):
        _fail(f"prepare chunk_index must be in 1..{n_chunks}")
    chunk_entry, phase, ids, directory = parsed_chunks[chunk_index - 1]
    shard_id = directory.name
    if SHARD_ID_RE.fullmatch(shard_id) is None:
        _fail(f"prepare chunk directory name is not a safe shard ID: {shard_id!r}")
    return RecipientManifest(
        manifest_path=manifest_path,
        manifest_sha256=manifest_sha256,
        schema=PREPARE_MANIFEST_SCHEMA,
        chromosome=chrom,
        status=value["status"],
        shard_id=shard_id,
        source_cohort="CL",
        source_total_individuals=cl_count,
        recipient_count=int(chunk_entry["samples"]),
        phase=phase,
        ids=ids,
        markers=cp_markers,
        chunk_index=chunk_index,
        prepare_inputs=inputs,
        prepare_chunking=chunking,
        prepare_chunk=chunk_entry,
        prepare_projection=projection,
    )


@dataclass(frozen=True)
class DonorContext:
    chromosome: str
    provenance: lr_sh.InputProvenance
    donor_ids: tuple[str, ...]
    positions: tuple[int, ...]
    markers: tuple[tuple[str, ...], ...]
    cohort: CohortInfo

    @property
    def marker_count(self) -> int:
        return len(self.markers)

    @property
    def marker_sha256(self) -> str:
        return self.provenance.file_sha256["markers.tsv"]


@dataclass(frozen=True)
class RecipientShard:
    manifest_path: Path
    manifest_sha256: str
    chromosome: str
    shard_id: str
    status: str
    source_cohort: str
    source_total_individuals: int
    recipient_count: int
    phase_path: Path
    ids_path: Path
    markers_path: Path
    phase_sha256: str
    ids_sha256: str
    markers_sha256: str
    recipient_ids: tuple[str, ...]
    recipient_populations: tuple[str, ...]
    positions: tuple[int, ...]
    marker_rows: tuple[tuple[str, ...], ...]
    chunk_index: int | None = None
    manifest_schema: str | None = None
    prepare_accepted: Mapping[str, Any] | None = None

    def as_dict(self) -> dict[str, Any]:
        ids_payload = ("\n".join(self.recipient_ids) + "\n").encode("utf-8")
        return {
            "path": str(self.manifest_path),
            "sha256": self.manifest_sha256,
            "schema": self.manifest_schema,
            "chromosome": self.chromosome,
            "shard_id": self.shard_id,
            "chunk_index": self.chunk_index,
            "status": self.status,
            "prepare_accepted": self.prepare_accepted,
            "source_cohort": self.source_cohort,
            "source_total_individuals": self.source_total_individuals,
            "recipient_count": self.recipient_count,
            "recipient_ids": list(self.recipient_ids),
            "recipient_ids_sha256": _sha256_bytes(ids_payload),
            "files": {
                "phase": {
                    "path": str(self.phase_path),
                    "sha256": self.phase_sha256,
                    "sites": len(self.positions),
                    "haplotypes": self.recipient_count * cp_input.HAPS_PER_INDIVIDUAL,
                },
                "ids": {
                    "path": str(self.ids_path),
                    "sha256": self.ids_sha256,
                    "rows": len(self.recipient_ids),
                },
                "markers": {
                    "path": str(self.markers_path),
                    "sha256": self.markers_sha256,
                    "rows": len(self.marker_rows),
                },
            },
        }


def _decode_ascii(data: bytes, label: str) -> str:
    try:
        return data.decode("ascii")
    except UnicodeDecodeError as exc:
        _fail(f"{label} is not ASCII: {exc}")
    raise AssertionError("unreachable")


def _parse_marker_rows(text: str, *, label: str, expected_chrom: str) -> tuple[tuple[str, ...], ...]:
    if not text.endswith("\n"):
        _fail(f"{label} is not newline terminated")
    if "\r" in text:
        _fail(f"{label} contains CR characters")
    lines = text.splitlines()
    if not lines:
        _fail(f"{label} is empty")
    expected_header = "chrom\tpos\tid\tref\talt"
    if lines[0] != expected_header:
        _fail(f"{label} header differs from {expected_header!r}")
    rows: list[tuple[str, ...]] = []
    seen_positions: set[int] = set()
    seen_ids: set[str] = set()
    last = -1
    for line_number, line in enumerate(lines[1:], 2):
        fields = line.split("\t")
        if len(fields) != 5:
            _fail(f"{label} line {line_number} does not have five tab-separated fields")
        chrom, pos_text, marker_id, ref, alt = fields
        if chrom != expected_chrom:
            _fail(f"{label} line {line_number} chromosome {chrom!r} != {expected_chrom!r}")
        if not pos_text.isdigit():
            _fail(f"{label} line {line_number} position is not a positive integer")
        pos = int(pos_text)
        if pos <= 0:
            _fail(f"{label} line {line_number} position is not positive")
        if pos <= last:
            _fail(f"{label} positions are not strictly increasing")
        last = pos
        if pos in seen_positions:
            _fail(f"{label} contains a duplicate position")
        seen_positions.add(pos)
        if not marker_id or _WS_RE.search(marker_id):
            _fail(f"{label} line {line_number} has an invalid marker ID")
        if marker_id in seen_ids:
            _fail(f"{label} contains a duplicate marker ID")
        seen_ids.add(marker_id)
        if len(ref) != 1 or len(alt) != 1 or ref not in _ID_ALPHABET or alt not in _ID_ALPHABET:
            _fail(f"{label} line {line_number} has a non-ACGT allele")
        if ref == alt:
            _fail(f"{label} line {line_number} has identical ref/alt")
        rows.append((chrom, pos_text, marker_id, ref, alt))
    if not rows:
        _fail(f"{label} has no marker rows")
    return tuple(rows)


def _parse_phase_positions_line(line: bytes, *, expected_sites: int, label: str) -> tuple[int, ...]:
    if not line.endswith(b"\n"):
        _fail(f"{label} P line is not newline terminated")
    try:
        text = line[:-1].decode("ascii")
    except UnicodeDecodeError as exc:
        _fail(f"{label} P line is not ASCII: {exc}")
    if not text.startswith("P "):
        _fail(f"{label} P line does not start with 'P '")
    tokens = text[2:].split(" ")
    if len(tokens) != expected_sites:
        _fail(
            f"{label} P line has {len(tokens)} positions; expected {expected_sites}"
        )
    positions: list[int] = []
    for token in tokens:
        if not token.isdigit() or int(token) <= 0:
            _fail(f"{label} P line has a nonpositive/non-integer position")
        positions.append(int(token))
    if any(a >= b for a, b in zip(positions, positions[1:])):
        _fail(f"{label} P line positions are not strictly increasing")
    return tuple(positions)


def _parse_recipient_phase_bytes(
    data: bytes,
    *,
    label: str,
    expected_haplotypes: int,
    expected_sites: int,
) -> tuple[int, ...]:
    if not data.endswith(b"\n"):
        _fail(f"{label} is not newline terminated")
    if b"\r" in data:
        _fail(f"{label} contains CR characters")
    lines = data.split(b"\n")
    if lines[-1] != b"":
        _fail(f"{label} has an unexpected trailing line")
    lines = lines[:-1]
    if len(lines) < 3:
        _fail(f"{label} has no complete three-line header")
    if len(lines) != 3 + expected_haplotypes:
        _fail(
            f"{label} has {len(lines)} lines; expected 3 header + "
            f"{expected_haplotypes} haplotype rows"
        )
    first = lines[0]
    second = lines[1]
    if first != str(expected_haplotypes).encode() or second != str(expected_sites).encode():
        _fail(f"{label} header counts differ from the expected haplotype/site counts")
    positions = _parse_phase_positions_line(
        lines[2] + b"\n", expected_sites=expected_sites, label=label
    )
    for row_number, row in enumerate(lines[3:], 4):
        if len(row) != expected_sites:
            _fail(
                f"{label} row {row_number} has {len(row)} alleles; expected {expected_sites}"
            )
        if any(byte not in (48, 49) for byte in row):
            _fail(f"{label} row {row_number} contains an allele outside 0/1")
    return positions


def _parse_recipient_ids_bytes(data: bytes, *, expected_count: int, label: str) -> tuple[tuple[str, ...], tuple[str, ...]]:
    text = _decode_ascii(data, label)
    if not text.endswith("\n"):
        _fail(f"{label} is not newline terminated")
    lines = text.splitlines()
    if len(lines) != expected_count:
        _fail(f"{label} has {len(lines)} rows; expected {expected_count}")
    ids: list[str] = []
    populations: list[str] = []
    seen: set[str] = set()
    for line_number, line in enumerate(lines, 1):
        fields = line.split("\t")
        if len(fields) != 3:
            _fail(f"{label} line {line_number} must have id, population and include")
        sample, population, include = fields
        if not sample or _WS_RE.search(sample):
            _fail(f"{label} line {line_number} has an invalid sample ID")
        if not population or _WS_RE.search(population):
            _fail(f"{label} line {line_number} has an invalid population label")
        if include != "1":
            _fail(f"{label} line {line_number} include field is not 1")
        if sample in seen:
            _fail(f"{label} contains duplicate recipient {sample!r}")
        seen.add(sample)
        ids.append(sample)
        populations.append(population)
    return tuple(ids), tuple(populations)


def _validate_declared_file(entry: ManifestFile, actual: bytes, label: str) -> None:
    actual_sha = _sha256_bytes(actual)
    if actual_sha != entry.sha256:
        _fail(
            f"{label} SHA-256 differs from the manifest: {actual_sha} != {entry.sha256}"
        )
    if entry.bytes is not None and len(actual) != entry.bytes:
        _fail(
            f"{label} byte count differs from the manifest: {len(actual)} != {entry.bytes}"
        )


def validate_recipient_documents(
    manifest: RecipientManifest,
    phase_bytes: bytes,
    ids_bytes: bytes,
    markers_bytes: bytes,
    *,
    donor_ids: Sequence[str],
    donor_positions: Sequence[int],
    donor_markers: Sequence[Sequence[str]],
    cohort: CohortInfo,
) -> RecipientShard:
    _validate_declared_file(manifest.phase, phase_bytes, "recipient phase")
    _validate_declared_file(manifest.ids, ids_bytes, "recipient ids")
    _validate_declared_file(manifest.markers, markers_bytes, "recipient markers")

    donor_ids = tuple(donor_ids)
    donor_positions = tuple(int(position) for position in donor_positions)
    donor_markers = tuple(tuple(row) for row in donor_markers)
    if len(donor_ids) != EXPECTED_LR_INDIVIDUALS:
        _fail(
            f"LR donor count is {len(donor_ids)}; expected {EXPECTED_LR_INDIVIDUALS}"
        )
    if len(set(donor_ids)) != len(donor_ids):
        _fail("LR donor IDs are not unique")
    if set(donor_ids) != set(cohort.lr_ids):
        _fail("LR donor IDs differ from the CL/cohort baseline LR membership")
    if len(donor_positions) != len(donor_markers):
        _fail("Donor phase positions and markers.tsv rows differ in count")
    if len(donor_positions) < 2:
        _fail("Donor marker set is too small")
    if any(a >= b for a, b in zip(donor_positions, donor_positions[1:])):
        _fail("Donor phase positions are not strictly increasing")
    if tuple(int(row[1]) for row in donor_markers) != donor_positions:
        _fail("Donor markers.tsv positions differ from the donor phase header")
    for row in donor_markers:
        if len(row) != 5 or row[0] != manifest.chromosome:
            _fail("Donor marker row has a wrong shape or chromosome")
        if row[3] not in _ID_ALPHABET or row[4] not in _ID_ALPHABET or row[3] == row[4]:
            _fail("Donor marker row has an invalid allele")

    recipient_ids, recipient_populations = _parse_recipient_ids_bytes(
        ids_bytes,
        expected_count=manifest.recipient_count,
        label="recipient ids",
    )
    if len(recipient_ids) > MAX_RECIPIENTS_PER_SHARD:
        _fail(
            f"Recipient shard has {len(recipient_ids)} recipients; max is "
            f"{MAX_RECIPIENTS_PER_SHARD}"
        )
    cl_set = set(cohort.cl_ids)
    donor_set = set(donor_ids)
    for recipient in recipient_ids:
        if recipient not in cl_set:
            _fail(f"Recipient {recipient!r} is not a CL source-cohort sample")
        if recipient in donor_set:
            _fail(f"Recipient {recipient!r} overlaps an LR donor")
    if manifest.source_total_individuals != len(cohort.cl_ids):
        _fail(
            "Manifest source_total_individuals differs from the CL baseline count: "
            f"{manifest.source_total_individuals} != {len(cohort.cl_ids)}"
        )

    sites = len(donor_positions)
    positions = _parse_recipient_phase_bytes(
        phase_bytes,
        label="recipient phase",
        expected_haplotypes=len(recipient_ids) * cp_input.HAPS_PER_INDIVIDUAL,
        expected_sites=sites,
    )
    if positions != donor_positions:
        _fail("Recipient phase positions differ from donor phase positions")
    marker_text = _decode_ascii(markers_bytes, "recipient markers")
    marker_rows = _parse_marker_rows(
        marker_text,
        label="recipient markers",
        expected_chrom=manifest.chromosome,
    )
    if marker_rows != donor_markers:
        _fail("Recipient markers.tsv rows differ from donor markers")
    if len(marker_rows) != sites:
        _fail("Recipient marker count differs from the donor site count")

    return RecipientShard(
        manifest_path=manifest.manifest_path,
        manifest_sha256=manifest.manifest_sha256,
        chromosome=manifest.chromosome,
        shard_id=manifest.shard_id,
        status=manifest.status,
        source_cohort=manifest.source_cohort,
        source_total_individuals=manifest.source_total_individuals,
        recipient_count=len(recipient_ids),
        phase_path=manifest.phase.path,
        ids_path=manifest.ids.path,
        markers_path=manifest.markers.path,
        phase_sha256=_sha256_bytes(phase_bytes),
        ids_sha256=_sha256_bytes(ids_bytes),
        markers_sha256=_sha256_bytes(markers_bytes),
        recipient_ids=recipient_ids,
        recipient_populations=recipient_populations,
        positions=positions,
        marker_rows=marker_rows,
        chunk_index=manifest.chunk_index,
        manifest_schema=manifest.schema,
        prepare_accepted=manifest.prepare_accepted,
    )


def _load_prepare_accepted(
    manifest: RecipientManifest, manifest_data: bytes
) -> dict[str, Any]:
    accepted_path = manifest.manifest_path.parent / "ACCEPTED.json"
    lr_sh._require_lr_file(accepted_path, "CL prepare ACCEPTED.json")
    raw = accepted_path.read_bytes()
    try:
        accepted = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"CL prepare ACCEPTED.json is not valid UTF-8 JSON: {exc}")
    if not isinstance(accepted, dict):
        _fail("CL prepare ACCEPTED.json must be an object")
    if accepted.get("schema") != PREPARE_ACCEPT_SCHEMA:
        _fail("CL prepare ACCEPTED.json schema is wrong")
    if accepted.get("status") != "complete":
        _fail("CL prepare ACCEPTED.json is not status complete")
    if accepted.get("chrom") != manifest.chromosome:
        _fail("CL prepare ACCEPTED.json chromosome differs")
    accepted_manifest = accepted.get("manifest")
    if not isinstance(accepted_manifest, dict):
        _fail("CL prepare ACCEPTED.json manifest entry is missing")
    relative = accepted_manifest.get("path")
    if not isinstance(relative, str):
        _fail("CL prepare ACCEPTED.json manifest path is missing")
    candidate = accepted_path.parent / relative
    if candidate != manifest.manifest_path:
        _fail("CL prepare ACCEPTED.json names a different manifest path")
    if accepted_manifest.get("sha256") != manifest.manifest_sha256:
        _fail("CL prepare ACCEPTED.json manifest SHA-256 differs")
    if accepted_manifest.get("bytes") != len(manifest_data):
        _fail("CL prepare ACCEPTED.json manifest byte count differs")
    n_chunks = accepted.get("n_chunks")
    if (
        isinstance(n_chunks, bool)
        or not isinstance(n_chunks, int)
        or not isinstance(manifest.prepare_chunking, Mapping)
        or n_chunks != manifest.prepare_chunking.get("n_chunks")
    ):
        _fail("CL prepare ACCEPTED.json n_chunks differs")
    projection_count = accepted.get("projection_marker_count")
    if (
        isinstance(projection_count, bool)
        or not isinstance(projection_count, int)
        or not isinstance(manifest.prepare_projection, Mapping)
        or projection_count != manifest.prepare_projection.get("projection_marker_count")
    ):
        _fail("CL prepare ACCEPTED.json projection_marker_count differs")
    stored = dict(accepted)
    stored["file"] = {
        "path": str(accepted_path),
        "sha256": _sha256_bytes(raw),
        "bytes": len(raw),
    }
    return stored


def _verify_id_list_file(
    path: Path,
    *,
    expected_sha256: str,
    expected_count: int,
    expected_ids: set[str],
    label: str,
) -> tuple[str, ...]:
    lr_sh._require_lr_file(path, label)
    actual = _sha256_file(path)
    if actual != expected_sha256:
        _fail(f"{label} SHA-256 differs from the pinned cohort ID list")
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"{label} is not UTF-8: {exc}")
    lines = text.splitlines()
    if len(lines) != expected_count:
        _fail(f"{label} has {len(lines)} IDs; expected {expected_count}")
    if any(not line or _WS_RE.search(line) for line in lines):
        _fail(f"{label} has empty or padded IDs")
    if lines and (lines[0].startswith("#") or lines[0].strip().lower() in {"iid", "sample", "id"}):
        _fail(f"{label} must be headerless, one ID per line")
    if len(set(lines)) != len(lines):
        _fail(f"{label} contains duplicate IDs")
    if set(lines) != expected_ids:
        _fail(f"{label} ID set differs from the cohort baseline")
    return tuple(lines)


def _validate_prepare_manifest_against_donor(
    manifest: RecipientManifest, donor: DonorContext, cohort: CohortInfo
) -> tuple[str, ...] | None:
    inputs = manifest.prepare_inputs
    if not isinstance(inputs, Mapping):
        _fail("prepare manifest has no inputs mapping")
    donor_dir = donor.provenance.input_dir
    comparisons = (
        ("cp_markers", donor_dir / "markers.tsv", "markers.tsv"),
        ("cp_rec", donor_dir / "lr.rec", "lr.rec"),
        ("cp_phase_projection", donor_dir / "lr.phase", "lr.phase"),
    )
    for name, expected_path, provenance_key in comparisons:
        entry = inputs[name]
        if not isinstance(entry, Mapping):
            _fail(f"prepare input {name} is malformed")
        if Path(entry.get("path", "")) != expected_path:
            _fail(f"prepare input {name} path differs from the LR CP input")
        if entry.get("sha256") != donor.provenance.file_sha256[provenance_key]:
            _fail(f"prepare input {name} SHA-256 differs from the LR CP input")
    projection = manifest.prepare_projection
    if not isinstance(projection, Mapping):
        _fail("prepare projection metadata is missing")
    if projection.get("projection_marker_count") != donor.provenance.selected_markers:
        _fail("prepare projection marker count differs from the LR CP input")
    cl_ids_entry = inputs["cl_ids"]
    lr_ids_entry = inputs["lr_ids"]
    if not isinstance(cl_ids_entry, Mapping) or not isinstance(lr_ids_entry, Mapping):
        _fail("prepare cohort ID entries are malformed")
    expected_cl_ids_path = RUN_ROOT / "cohort_v1" / "cl.ids"
    expected_lr_ids_path = RUN_ROOT / "cohort_v1" / "lr.ids"
    if Path(cl_ids_entry.get("path", "")) != expected_cl_ids_path:
        _fail("prepare cl_ids path is not cohort_v1/cl.ids")
    if Path(lr_ids_entry.get("path", "")) != expected_lr_ids_path:
        _fail("prepare lr_ids path is not cohort_v1/lr.ids")
    _verify_id_list_file(
        expected_lr_ids_path,
        expected_sha256=EXPECTED_LR_IDS_SHA256,
        expected_count=EXPECTED_LR_INDIVIDUALS,
        expected_ids=set(cohort.lr_ids),
        label="cohort_v1/lr.ids",
    )
    if set(cohort.lr_ids) != set(donor.donor_ids):
        _fail("cohort LR IDs differ from the donor LR IDs")
    chunk = manifest.prepare_chunk
    if not isinstance(chunk, Mapping):
        _fail("prepare selected chunk metadata is missing")
    start = _require_int(chunk.get("start"), "prepare selected chunk start", minimum=0)
    end = _require_int(chunk.get("end"), "prepare selected chunk end", minimum=0)
    cl_order = _verify_id_list_file(
        expected_cl_ids_path,
        expected_sha256=EXPECTED_CL_IDS_SHA256,
        expected_count=EXPECTED_CL_INDIVIDUALS,
        expected_ids=set(cohort.cl_ids),
        label="cohort_v1/cl.ids",
    )
    return cl_order[start:end]


def load_recipient_manifest(
    manifest_path: str | Path, *, chunk_index: int | None = None
) -> RecipientManifest:
    path = _require_abs_path(manifest_path, "recipient manifest")
    lr_sh._require_lr_file(path, "recipient manifest")
    data = path.read_bytes()
    actual_sha = _sha256_bytes(data)
    try:
        value = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"recipient manifest is not valid UTF-8 JSON: {exc}")
    if not isinstance(value, dict):
        _fail("recipient manifest must be a JSON object")
    if value.get("schema") == PREPARE_MANIFEST_SCHEMA:
        if chunk_index is None:
            _fail("prepare manifest requires an explicit chunk index")
        if not _is_under(path, RUN_ROOT):
            _fail("prepare manifest must be under the shared run root")
        manifest = parse_prepare_manifest_bytes(
            data,
            manifest_path=path,
            manifest_sha256=actual_sha,
            chunk_index=chunk_index,
        )
        accepted = _load_prepare_accepted(manifest, data)
        return replace(manifest, prepare_accepted=accepted)
    if chunk_index is not None:
        _fail("chunk index was supplied for a non-prepare recipient manifest")
    return parse_recipient_manifest_bytes(
        data,
        manifest_path=path,
        manifest_sha256=actual_sha,
    )


def load_recipient_shard(
    manifest_path: str | Path,
    *,
    donor: DonorContext,
    cohort: CohortInfo,
    chunk_index: int | None = None,
) -> RecipientShard:
    manifest = load_recipient_manifest(manifest_path, chunk_index=chunk_index)
    expected_chunk_ids: tuple[str, ...] | None = None
    if manifest.prepare_inputs is not None:
        expected_chunk_ids = _validate_prepare_manifest_against_donor(
            manifest, donor, cohort
        )
    for label, entry in (
        ("recipient phase", manifest.phase),
        ("recipient ids", manifest.ids),
        ("recipient markers", manifest.markers),
    ):
        lr_sh._require_lr_file(entry.path, label)
    shard = validate_recipient_documents(
        manifest,
        manifest.phase.path.read_bytes(),
        manifest.ids.path.read_bytes(),
        manifest.markers.path.read_bytes(),
        donor_ids=donor.donor_ids,
        donor_positions=donor.positions,
        donor_markers=donor.markers,
        cohort=cohort,
    )
    if expected_chunk_ids is not None and shard.recipient_ids != expected_chunk_ids:
        _fail("Recipient chunk IDs/order differ from the accepted CL roster slice")
    return shard


def read_phase_header_lines(path: Path) -> list[bytes]:
    with path.open("rb") as handle:
        return [handle.readline(), handle.readline(), handle.readline()]


def load_donor_context(
    chrom: str,
    *,
    cohort: CohortInfo | None = None,
) -> DonorContext:
    cp_input.validate_chrom(chrom)
    if cohort is None:
        cohort = load_cohort_baseline()
    prov = lr_sh.load_cp_input(chrom)
    if len(prov.ids) != EXPECTED_LR_INDIVIDUALS:
        _fail(
            f"LR input {chrom} has {len(prov.ids)} IDs; expected {EXPECTED_LR_INDIVIDUALS}"
        )
    if set(prov.ids) != set(cohort.lr_ids):
        _fail("LR input IDs differ from the cohort baseline LR membership")
    phase_path = prov.input_dir / "lr.phase"
    markers_path = prov.input_dir / "markers.tsv"
    lr_sh._require_lr_file(phase_path, "donor phase")
    lr_sh._require_lr_file(markers_path, "donor markers")
    phase_size = phase_path.stat().st_size
    header = read_phase_header_lines(phase_path)
    lr_sh.validate_phase_header(header, phase_size, prov.selected_markers)
    positions = _parse_phase_positions_line(
        header[2], expected_sites=prov.selected_markers, label="donor phase"
    )
    marker_text = markers_path.read_text(encoding="utf-8")
    markers = _parse_marker_rows(
        marker_text, label="donor markers", expected_chrom=chrom
    )
    if len(markers) != prov.selected_markers:
        _fail("Donor markers.tsv row count differs from the LR summary")
    if tuple(int(row[1]) for row in markers) != positions:
        _fail("Donor markers.tsv positions differ from lr.phase P positions")
    return DonorContext(
        chromosome=chrom,
        provenance=prov,
        donor_ids=prov.ids,
        positions=positions,
        markers=markers,
        cohort=cohort,
    )


def build_donor_list_bytes(donor_ids: Sequence[str]) -> bytes:
    donor_ids = tuple(donor_ids)
    if len(donor_ids) != EXPECTED_LR_INDIVIDUALS:
        _fail(
            f"Cannot build donor list with {len(donor_ids)} donors; expected "
            f"{EXPECTED_LR_INDIVIDUALS}"
        )
    if len(set(donor_ids)) != len(donor_ids):
        _fail("Donor IDs are not unique")
    for donor in donor_ids:
        if not donor or _WS_RE.search(donor):
            _fail(f"Invalid donor ID in donor list: {donor!r}")
    return "".join(f"{donor}\tD\n" for donor in donor_ids).encode("utf-8")


def build_cp_argv(
    chrom: str,
    donor_input_dir: str | Path,
    recipient_phase: str | Path,
    recipient_ids: str | Path,
    donor_list_path: str | Path,
    output_prefix: str | Path,
    parameters: Parameters | None = None,
) -> list[str]:
    cp_input.validate_chrom(chrom)
    if parameters is None:
        parameters = default_parameters()
    donor_input_dir = _require_abs_path(donor_input_dir, "LR donor input directory")
    recipient_phase = _require_abs_path(recipient_phase, "recipient phase")
    recipient_ids = _require_abs_path(recipient_ids, "recipient ids")
    donor_list_path = _require_abs_path(donor_list_path, "donor list")
    output_prefix = _require_abs_path(output_prefix, "output prefix")
    if donor_input_dir != cp_input.OUTPUT_BASE / chrom:
        _fail(
            f"LR donor input directory is not cp_input_v2/{chrom}: {donor_input_dir}"
        )
    if _is_under(output_prefix, donor_input_dir):
        _fail("CP output prefix must not be inside the LR donor input directory")
    if not parameters.fold:
        _fail("CL1576 CP command must use -fold")
    argv = [
        str(cp_input.CP_BIN),
        "cp",
        "-f",
        str(donor_list_path),
        "0",
        "0",
        "-Rg",
        str(recipient_phase),
        "-Rt",
        str(recipient_ids),
        "-i",
        "0",
        "-n",
        _cp_number(parameters.ne),
        "-M",
        _cp_number(parameters.mutation),
        "-k",
        _cp_number(parameters.region_chunks),
        "-s",
        "0",
        "-S",
        str(parameters.seed),
        "-fold",
        "-g",
        str(donor_input_dir / "lr.phase"),
        "-t",
        str(donor_input_dir / "lr.ids"),
        "-r",
        str(donor_input_dir / "lr.rec"),
        "-o",
        str(output_prefix),
    ]
    for forbidden in ("-a", "-j", "-u", "-foldU"):
        if forbidden in argv:
            _fail(f"CL1576 command contains forbidden flag {forbidden}")
    return argv


@dataclass(frozen=True)
class ShardPreflight:
    shard: RecipientShard
    donor: DonorContext
    cohort: CohortInfo
    binary: dict[str, Any]
    tooling: dict[str, str]
    parameters: Parameters
    resources: Any
    cpu: int
    output_dir: Path
    donor_list_path: Path
    donor_list_bytes: bytes
    donor_list_sha256: str
    cp_argv: tuple[str, ...]
    command: tuple[str, ...]
    runner_sha256: str
    chunk_index: int | None = None


def _check_output_area_isolation(
    output_dir: Path,
    manifest_path: Path,
    shard: RecipientShard,
    donor: DonorContext,
) -> None:
    for label, path in (
        ("recipient manifest", manifest_path),
        ("recipient phase", shard.phase_path),
        ("recipient ids", shard.ids_path),
        ("recipient markers", shard.markers_path),
        ("LR donor input directory", donor.provenance.input_dir),
    ):
        if _is_under(path, OUTPUT_BASE):
            _fail(f"{label} must not be inside the CL output base: {path}")
    if _is_under(output_dir, donor.provenance.input_dir):
        _fail("CL output directory must not be inside the LR donor input directory")
    if output_dir == donor.provenance.input_dir:
        _fail("CL output directory equals the LR donor input directory")


def preflight_shard(
    manifest_path: str | Path,
    output_dir: str | Path,
    *,
    cpu: int = DEFAULT_CPU,
    resources: Any | None = None,
    parameters: Parameters | None = None,
    cohort: CohortInfo | None = None,
    donor: DonorContext | None = None,
    binary: dict[str, Any] | None = None,
    chunk_index: int | None = None,
) -> ShardPreflight:
    cpu = lr_sh.validate_cpu(cpu)
    if resources is None:
        resources = lr_sh.ResourceOptions()
    if parameters is None:
        parameters = default_parameters()
    if cohort is None:
        cohort = load_cohort_baseline()
    if cohort.sha256 != COHORT_BASELINE_SHA256:
        _fail("Cohort baseline SHA-256 provenance is not the pinned metadata")
    if binary is None:
        binary = lr_sh.load_cp_binary()
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("CP binary SHA-256 is not the pinned official binary")
    if not binary.get("fold_supported"):
        _fail("The pinned CP binary does not advertise the -fold path")
    # Select the donor context only after the recipient manifest names its
    # chromosome; a supplied context must describe the same chromosome.
    parsed_manifest = load_recipient_manifest(
        manifest_path, chunk_index=chunk_index
    )
    if donor is None:
        donor = load_donor_context(parsed_manifest.chromosome, cohort=cohort)
    elif donor.chromosome != parsed_manifest.chromosome:
        _fail(
            "Supplied donor context chromosome differs from the recipient manifest: "
            f"{donor.chromosome} != {parsed_manifest.chromosome}"
        )
    output_dir = validate_cl_output_target(output_dir, "CL shard output directory")
    shard = load_recipient_shard(
        manifest_path, donor=donor, cohort=cohort, chunk_index=chunk_index
    )
    if shard.chromosome != donor.chromosome:
        _fail("Recipient chromosome differs from the selected donor chromosome")
    _check_output_area_isolation(output_dir, shard.manifest_path, shard, donor)
    tooling = lr_sh.load_tooling()
    donor_list_bytes = build_donor_list_bytes(donor.donor_ids)
    donor_list_path = output_dir / DONOR_LIST_FILENAME
    donor_list_sha256 = _sha256_bytes(donor_list_bytes)
    output_prefix = output_dir / CP_OUTPUT_PREFIX
    cp_argv = tuple(
        build_cp_argv(
            donor.chromosome,
            donor.provenance.input_dir,
            shard.phase_path,
            shard.ids_path,
            donor_list_path,
            output_prefix,
            parameters,
        )
    )
    command = tuple(lr_sh.full_command(cp_argv, cpu=cpu))
    selected_cpu = lr_sh.validate_runtime_command(command, cp_argv, cpu=cpu)
    runner_sha256 = _sha256_file(Path(__file__).resolve())
    return ShardPreflight(
        shard=shard,
        donor=donor,
        cohort=cohort,
        binary=binary,
        tooling=tooling,
        parameters=parameters,
        resources=resources,
        cpu=selected_cpu,
        output_dir=output_dir,
        donor_list_path=donor_list_path,
        donor_list_bytes=donor_list_bytes,
        donor_list_sha256=donor_list_sha256,
        cp_argv=cp_argv,
        command=command,
        runner_sha256=runner_sha256,
        chunk_index=chunk_index,
    )


def _core_payload(preflight: ShardPreflight) -> dict[str, Any]:
    shard = preflight.shard
    donor = preflight.donor
    expected = {
        "donor_populations": EXPECTED_LR_INDIVIDUALS,
        "donor_haplotypes": EXPECTED_LR_HAPLOTYPES,
        "donor_individuals_per_recipient": EXPECTED_LR_INDIVIDUALS,
        "donor_haplotypes_per_recipient": EXPECTED_LR_HAPLOTYPES,
        "recipient_count": shard.recipient_count,
        "recipient_haplotypes": shard.recipient_count * cp_input.HAPS_PER_INDIVIDUAL,
        "empar_headers_per_recipient": 1,
        "empar_iteration_rows_per_recipient": 1,
        "diploid_haplotypes_per_recipient": cp_input.HAPS_PER_INDIVIDUAL,
        "output_donor_columns": EXPECTED_LR_INDIVIDUALS,
    }
    return {
        "chromosome": shard.chromosome,
        "shard_id": shard.shard_id,
        "chunk_index": preflight.chunk_index,
        "manifest_sha256": shard.manifest_sha256,
        "recipient": shard.as_dict(),
        "recipient_count": shard.recipient_count,
        "recipient_ids": list(shard.recipient_ids),
        "donor_count": EXPECTED_LR_INDIVIDUALS,
        "donor_haplotypes": EXPECTED_LR_HAPLOTYPES,
        "input_dir": str(donor.provenance.input_dir),
        "input_provenance": donor.provenance.as_dict(),
        "input_provenance_sha256": donor.provenance.provenance_sha256,
        "donor_markers_sha256": donor.marker_sha256,
        "donor_selected_markers": donor.provenance.selected_markers,
        "cohort_baseline": {
            "path": str(preflight.cohort.path),
            "sha256": preflight.cohort.sha256,
            "counts": dict(preflight.cohort.counts),
            "total": preflight.cohort.total,
        },
        "parameters": preflight.parameters.as_dict(),
        "parameters_sha256": preflight.parameters.sha256(),
        "cp_binary": preflight.binary,
        "tooling": preflight.tooling,
        "runner": {
            "path": str(Path(__file__).resolve()),
            "sha256": preflight.runner_sha256,
        },
        "runner_sha256": preflight.runner_sha256,
        "output_dir": str(preflight.output_dir),
        "output_prefix": str(preflight.output_dir / CP_OUTPUT_PREFIX),
        "cp_argv": list(preflight.cp_argv),
        "command": list(preflight.command),
        "command_sha256": lr_sh._json_sha256(list(preflight.command)),
        "cpu": preflight.cpu,
        "resources": preflight.resources.as_dict(),
        "donor_list": {
            "path": str(preflight.donor_list_path),
            "sha256": preflight.donor_list_sha256,
            "rows": EXPECTED_LR_INDIVIDUALS,
            "all_D": True,
            "order_equals_lr_ids": True,
        },
        "expected": expected,
        "all_vs_all": False,
        "haploid_flag": False,
        "donor_file": True,
        "unlinked_flag": False,
        "fold_requested": True,
        "fold_used": False,
        "fold_runtime_verified": False,
        "fold_log_line": None,
        "recipient_donor_overlap": False,
    }


def preflight_payload(preflight: ShardPreflight) -> dict[str, Any]:
    payload = {
        "schema": STATUS_SCHEMA,
        "stage": "single_cl_shard",
        "status": "preflight",
        "dry_run": True,
        "validated": True,
        "runtime_verified": False,
        "empar_runtime_verified": False,
        "checks": {
            "recipient_manifest_sha256_verified": True,
            "recipient_file_sha256_verified": True,
            "recipient_ids_all_cl": True,
            "recipient_ids_disjoint_from_donors": True,
            "recipient_positions_equal_donor": True,
            "recipient_markers_equal_donor": True,
            "donor_phase_and_markers_sha256_verified": True,
            "cohort_baseline_sha256_verified": True,
            "cp_binary_sha256_verified": True,
            "fold_supported_static": True,
            "output_target_absent": True,
        },
    }
    payload.update(_core_payload(preflight))
    return payload


def validate_cp_log(
    text: str,
    *,
    cp_argv: Sequence[str],
    parameters: Parameters,
    recipient_ids: Sequence[str],
) -> dict[str, Any]:
    lines = text.splitlines()
    if not lines:
        _fail("CP log is empty")
    if "Running in cp mode" not in lines:
        _fail("CP log is missing 'Running in cp mode'")
    if "Assigning parameters from command line" not in lines:
        _fail("CP log is missing parameter assignment")
    if "ChromoPainter completed successfully." not in lines:
        _fail("CP log does not report successful completion")
    if "Assuming all inds are haploid" in text:
        _fail("CP log reports the forbidden haploid -j path")
    if "Assuming sites are unlinked" in text:
        _fail("CP log reports the forbidden unlinked -u path")
    if "Will condition each individual" in text:
        _fail("CP log reports an all-vs-all path; CL1576 must use -f donors 0 0")
    tokens = [str(token) for token in cp_argv[1:]]
    for required_flag in ("-f", "-Rg", "-Rt", "-fold", "-g", "-t", "-r", "-o"):
        if required_flag not in tokens:
            _fail(f"Recorded CL1576 cp_argv is missing {required_flag}")
    for forbidden in ("-a", "-j", "-u", "-foldU"):
        if forbidden in tokens:
            _fail(f"Recorded CL1576 cp_argv contains forbidden flag {forbidden}")
    if tokens[tokens.index("-f") + 2:tokens.index("-f") + 4] != ["0", "0"]:
        _fail("Recorded -f donor-list call does not explicitly pass the 0 0 range")
    donor_list = tokens[tokens.index("-f") + 1]
    phase_path = tokens[tokens.index("-Rg") + 1]
    ids_path = tokens[tokens.index("-Rt") + 1]
    start_index = lines.index("Running in cp mode")
    try:
        end_index = lines.index("Assigning parameters from command line", start_index)
    except ValueError as exc:
        raise ClError("Cannot locate parameter assignment after CP mode line") from exc
    log_tokens = lines[start_index + 1:end_index]
    if log_tokens != tokens:
        _fail(
            "CP reported a different command from the recorded cp_argv: "
            f"{log_tokens!r} != {tokens!r}"
        )
    required_lines = [
        f"Will use donors and recipients specified in {donor_list}...",
        f"Will use additional recipients specified in {phase_path}...",
        f"Will name additional recipients from file {ids_path}...",
    ]
    for line in required_lines:
        if line not in lines:
            _fail(f"CP log is missing donor-mode line: {line}")
    fold_lines = [
        line for line in lines
        if line.startswith("Using exact block-fold (-fold, Ustar=")
    ]
    if len(fold_lines) != 1:
        _fail(
            "CP log does not contain exactly one exact block-fold use line "
            "for the requested -fold run"
        )
    numeric_patterns = {
        "n": (r"^\s*N_e value =\s*([-+0-9.eE]+)\s*$", parameters.ne, "N_e value"),
        "M": (
            r"^\s*Global mutation value =\s*([-+0-9.eE]+)\s*$",
            parameters.mutation,
            "Global mutation value",
        ),
        "k": (
            r"^\s*Region size =\s*([-+0-9.eE]+)\s*$",
            parameters.region_chunks,
            "Region size",
        ),
    }
    for key, (pattern, expected, label) in numeric_patterns.items():
        found = [m for line in lines if (m := re.match(pattern, line))]
        if len(found) != 1:
            _fail(f"CP log does not contain exactly one {label}")
        actual = float(found[0].group(1))
        if not math.isclose(actual, float(expected), rel_tol=1e-9, abs_tol=1e-9):
            _fail(f"CP log {label} {actual} != parameter {expected}")
    if not any(re.match(r"^\s*Number of EM-runs = 0\s*$", line) for line in lines):
        _fail("CP log does not report i=0")
    if not any(re.match(r"^\s*Number of samples = 0\s*$", line) for line in lines):
        _fail("CP log does not report s=0")
    if not any(
        re.match(r"^\s*num donor pops = 1964\s*$", line) for line in lines
    ):
        _fail("CP log does not report 1964 donor populations")
    using_line = f" Using individuals [1 - {len(recipient_ids)}] as recipients"
    if using_line not in text:
        _fail(f"CP log does not report {using_line!r}")
    processing: list[tuple[int, str]] = []
    for line in lines:
        match = re.match(r"^Processing Recipient number (\d+), named (.+)$", line)
        if match:
            processing.append((int(match.group(1)), match.group(2)))
    if len(processing) != len(recipient_ids):
        _fail(
            f"CP log has {len(processing)} Processing Recipient lines; "
            f"expected {len(recipient_ids)}"
        )
    for offset, (number, name) in enumerate(processing):
        if number != offset + 1 or name != recipient_ids[offset]:
            _fail(
                "CP Processing Recipient order differs: "
                f"{number}:{name} != {offset + 1}:{recipient_ids[offset]}"
            )
    return {
        "num_donor_pops": EXPECTED_LR_INDIVIDUALS,
        "recipient_numbers": [1, len(recipient_ids)],
        "processing_recipient_rows": len(processing),
        "em_runs_printed": 0,
        "em_runs_executed_at_i0": 1,
        "samples_printed": 0,
        "haploid_line_present": False,
        "donor_mode_line_present": True,
        "all_vs_all_line_present": False,
        "fold_line_present": True,
        "fold_runtime_verified": True,
        "fold_log_line": fold_lines[0],
    }


def validate_count_matrix(
    text: str,
    donor_ids: Sequence[str],
    recipient_ids: Sequence[str],
    *,
    label: str,
    extra_column: str | None = None,
    zero_row_policy: str | None = None,
) -> dict[str, Any]:
    if zero_row_policy is None:
        if label == "mutationprobs":
            zero_row_policy = "allow_all_zero"
        elif label in ("regionchunkcounts", "regionsquaredchunkcounts"):
            zero_row_policy = "region_num_regions"
        else:
            zero_row_policy = "require_positive"
    if zero_row_policy not in {
        "require_positive",
        "allow_all_zero",
        "region_num_regions",
    }:
        _fail(f"Unknown zero-row policy: {zero_row_policy!r}")
    if zero_row_policy == "region_num_regions" and extra_column is None:
        _fail("region_num_regions zero-row policy requires an extra column")
    donor_ids = tuple(donor_ids)
    recipient_ids = tuple(recipient_ids)
    if len(set(donor_ids)) != len(donor_ids):
        _fail("Donor IDs are not unique")
    if len(set(recipient_ids)) != len(recipient_ids):
        _fail("Recipient IDs are not unique")
    overlap = set(donor_ids) & set(recipient_ids)
    if overlap:
        _fail(
            f"{label} has CL recipients in the LR donor columns: {sorted(overlap)[:3]}"
        )
    lines = text.splitlines()
    if not lines:
        _fail(f"{label} is empty")
    if extra_column is None:
        expected_header = ["Recipient", *donor_ids]
        value_offset = 1
    else:
        expected_header = ["Recipient", extra_column, *donor_ids]
        value_offset = 2
    header = lines[0].split()
    if header != expected_header:
        _fail(f"{label} header donor order/columns differ from lr.ids")
    if len(lines) - 1 != len(recipient_ids):
        _fail(f"{label} has {len(lines) - 1} rows; expected {len(recipient_ids)}")
    checked = 0
    positive = 0
    zero_row_numbers: list[int] = []
    allowed_zero_row_numbers: list[int] = []
    extra_values: list[float] = []
    for row_number, line in enumerate(lines[1:], 1):
        fields = line.split()
        if len(fields) != len(expected_header):
            _fail(
                f"{label} row {row_number} has {len(fields)} fields; "
                f"expected {len(expected_header)}"
            )
        recipient = fields[0]
        if recipient != recipient_ids[row_number - 1]:
            _fail(f"{label} recipient row {row_number} is out of order")
        extra: float | None = None
        if extra_column is not None:
            try:
                extra = float(fields[1])
            except ValueError as exc:
                raise ClError(
                    f"{label} row {row_number} has a malformed {extra_column}"
                ) from exc
            if not math.isfinite(extra) or extra < 0:
                _fail(
                    f"{label} row {row_number} has a negative/non-finite "
                    f"{extra_column}"
                )
            extra_values.append(extra)
        values = []
        for raw in fields[value_offset:]:
            try:
                value = float(raw)
            except ValueError as exc:
                raise ClError(f"{label} row {row_number} has a malformed numeric value") from exc
            if not math.isfinite(value) or value < 0:
                _fail(f"{label} row {row_number} has a negative/non-finite value")
            values.append(value)
        if len(values) != len(donor_ids):
            _fail(f"{label} row {row_number} donor column count is wrong")
        row_sum = sum(values)
        if row_sum > 0:
            if zero_row_policy == "region_num_regions" and extra == 0:
                _fail(
                    f"{label} row {row_number} has positive donor values "
                    "with num.regions=0"
                )
            positive += 1
        elif row_sum == 0:
            zero_row_numbers.append(row_number)
            if zero_row_policy == "require_positive":
                _fail(f"{label} row {row_number} has no positive row sum")
            if zero_row_policy == "allow_all_zero":
                allowed_zero_row_numbers.append(row_number)
            else:
                if extra is None or extra != 0:
                    _fail(
                        f"{label} row {row_number} has no positive row sum "
                        f"with num.regions={extra:g}"
                    )
                allowed_zero_row_numbers.append(row_number)
        else:
            _fail(f"{label} row {row_number} has a negative row sum")
        checked += 1
    return {
        "matrix": label,
        "rows": checked,
        "donor_columns": len(donor_ids),
        "self_zero_rows": 0,
        "self_zero_required": False,
        "extra_column": extra_column,
        "extra_values": extra_values,
        "positive_row_sums": positive,
        "zero_row_sums": len(zero_row_numbers),
        "zero_row_numbers": zero_row_numbers,
        "has_allowed_zero_rows": bool(allowed_zero_row_numbers),
        "allowed_zero_row_numbers": allowed_zero_row_numbers,
        "zero_row_policy": zero_row_policy,
        "nonnegative": True,
    }


def validate_cp_outputs(
    texts: dict[str, str],
    *,
    donor_ids: Sequence[str],
    recipient_ids: Sequence[str],
    parameters: Parameters,
    samples_gzip_header: str | None = None,
) -> dict[str, Any]:
    donor_ids = tuple(donor_ids)
    recipient_ids = tuple(recipient_ids)
    if len(donor_ids) != EXPECTED_LR_INDIVIDUALS:
        _fail(
            f"Expected {EXPECTED_LR_INDIVIDUALS} LR donor columns, got {len(donor_ids)}"
        )
    if not (1 <= len(recipient_ids) <= MAX_RECIPIENTS_PER_SHARD):
        _fail("CL recipient count must be in 1..48")
    expected_keys = set(lr_sh.CP_TEXT_SUFFIXES)
    if set(texts) != expected_keys:
        _fail(f"CP output text set differs: {sorted(texts)} != {sorted(expected_keys)}")
    checks: dict[str, Any] = {}
    checks["chunkcounts"] = validate_count_matrix(
        texts["chunkcounts.out"], donor_ids, recipient_ids, label="chunkcounts"
    )
    checks["chunklengths"] = validate_count_matrix(
        texts["chunklengths.out"], donor_ids, recipient_ids, label="chunklengths"
    )
    for name in ("prop.out", "mutationprobs.out"):
        checks[name.removesuffix(".out")] = validate_count_matrix(
            texts[name],
            donor_ids,
            recipient_ids,
            label=name.removesuffix(".out"),
            zero_row_policy=(
                "allow_all_zero" if name == "mutationprobs.out" else "require_positive"
            ),
        )
    for name in ("regionchunkcounts.out", "regionsquaredchunkcounts.out"):
        checks[name.removesuffix(".out")] = validate_count_matrix(
            texts[name],
            donor_ids,
            recipient_ids,
            label=name.removesuffix(".out"),
            extra_column="num.regions",
            zero_row_policy="region_num_regions",
        )
    if (
        checks["regionchunkcounts"]["extra_values"]
        != checks["regionsquaredchunkcounts"]["extra_values"]
    ):
        _fail(
            "regionchunkcounts and regionsquaredchunkcounts "
            "num.regions counts differ"
        )
    checks["EMprobs"] = lr_sh.validate_empar(
        texts["EMprobs.out"], recipient_ids, parameters=parameters
    )
    if samples_gzip_header is not None:
        if "EM_iter = 0" not in samples_gzip_header:
            _fail("samples.out.gz header does not report EM_iter = 0")
        if "nsamples = 0" not in samples_gzip_header:
            _fail("samples.out.gz header does not report nsamples = 0")
    matrix_names = (
        "chunkcounts",
        "chunklengths",
        "prop",
        "mutationprobs",
        "regionchunkcounts",
        "regionsquaredchunkcounts",
    )
    positive_required = all(
        checks[name]["positive_row_sums"]
        == checks[name]["rows"] - len(checks[name]["allowed_zero_row_numbers"])
        for name in matrix_names
    )
    strict_positive = all(
        checks[name]["positive_row_sums"] == checks[name]["rows"]
        for name in matrix_names
    )
    return {
        "matrices": checks,
        "expected_donor_columns": EXPECTED_LR_INDIVIDUALS,
        "expected_recipient_rows": len(recipient_ids),
        "self_excluded_all_rows": False,
        "self_exclusion_not_applicable": True,
        "recipient_donor_overlap": False,
        "nonnegative_all_counts": True,
        "positive_row_sums_all_matrices": positive_required,
        "positive_row_sums_strict_all_rows": strict_positive,
        "zero_row_numbers_by_matrix": {
            name: checks[name]["zero_row_numbers"] for name in matrix_names
        },
        "allowed_zero_row_numbers_by_matrix": {
            name: checks[name]["allowed_zero_row_numbers"] for name in matrix_names
        },
        "zero_row_policy_by_matrix": {
            name: checks[name]["zero_row_policy"] for name in matrix_names
        },
        "region_num_regions_counts_match": True,
        "donor_order_equals_lr_ids": True,
        "recipient_order_validated": True,
        "empar": checks["EMprobs"],
    }


def _verify_recipient_unchanged(shard: RecipientShard) -> None:
    lr_sh._require_lr_file(shard.manifest_path, "recipient manifest")
    if _sha256_file(shard.manifest_path) != shard.manifest_sha256:
        _fail("Recipient manifest changed after preflight")
    if isinstance(shard.prepare_accepted, Mapping):
        accepted_file = shard.prepare_accepted.get("file")
        if not isinstance(accepted_file, Mapping):
            _fail("CL prepare ACCEPTED.json file metadata is missing")
        accepted_path = _require_abs_path(
            accepted_file.get("path"), "CL prepare ACCEPTED.json path"
        )
        lr_sh._require_lr_file(accepted_path, "CL prepare ACCEPTED.json")
        if _sha256_file(accepted_path) != accepted_file.get("sha256"):
            _fail("CL prepare ACCEPTED.json changed after preflight")
    for label, path, expected in (
        ("recipient phase", shard.phase_path, shard.phase_sha256),
        ("recipient ids", shard.ids_path, shard.ids_sha256),
        ("recipient markers", shard.markers_path, shard.markers_sha256),
    ):
        lr_sh._require_lr_file(path, label)
        if _sha256_file(path) != expected:
            _fail(f"{label} changed after preflight")


def _verify_execution_inputs(
    preflight: ShardPreflight,
    *,
    donor_list_path: Path,
) -> None:
    lr_sh.verify_inputs_unchanged(preflight.donor.provenance)
    _verify_recipient_unchanged(preflight.shard)
    if preflight.shard.prepare_accepted is not None:
        _verify_id_list_file(
            RUN_ROOT / "cohort_v1" / "cl.ids",
            expected_sha256=EXPECTED_CL_IDS_SHA256,
            expected_count=EXPECTED_CL_INDIVIDUALS,
            expected_ids=set(preflight.cohort.cl_ids),
            label="cohort_v1/cl.ids",
        )
        _verify_id_list_file(
            RUN_ROOT / "cohort_v1" / "lr.ids",
            expected_sha256=EXPECTED_LR_IDS_SHA256,
            expected_count=EXPECTED_LR_INDIVIDUALS,
            expected_ids=set(preflight.cohort.lr_ids),
            label="cohort_v1/lr.ids",
        )
    lr_sh._require_lr_file(COHORT_BASELINE, "cohort baseline")
    if _sha256_file(COHORT_BASELINE) != COHORT_BASELINE_SHA256:
        _fail("cohort_baseline.tsv changed after preflight")
    if _sha256_file(donor_list_path) != preflight.donor_list_sha256:
        _fail("donors.list changed after launch")
    # load_cp_binary() stores the binary path as a JSON string; the strict
    # real-file check requires a Path object.
    binary_path = Path(preflight.binary["path"])
    lr_sh._require_lr_file(binary_path, "CP binary")
    if _sha256_file(binary_path) != CP_BINARY_SHA256:
        _fail("CP binary changed after preflight")
    if _sha256_file(Path(__file__).resolve()) != preflight.runner_sha256:
        _fail("CL1576 runner changed after preflight")


def execute_shard(
    manifest_path: str | Path,
    output_dir: str | Path,
    *,
    cpu: int = DEFAULT_CPU,
    resources: Any | None = None,
    parameters: Parameters | None = None,
    chunk_index: int | None = None,
) -> dict[str, Any]:
    preflight = preflight_shard(
        manifest_path,
        output_dir,
        cpu=cpu,
        resources=resources,
        parameters=parameters,
        chunk_index=chunk_index,
    )
    if resources is None:
        resources = preflight.resources
    output_dir = create_cl_output_directory(
        preflight.output_dir, "CL shard output directory"
    )
    donor_list_path = output_dir / DONOR_LIST_FILENAME
    lr_sh._write_exclusive_bytes(donor_list_path, preflight.donor_list_bytes)
    if _sha256_file(donor_list_path) != preflight.donor_list_sha256:
        _fail("Generated donors.list SHA-256 differs from the preflight value")
    provenance_value = {
        "schema": PROVENANCE_SCHEMA,
        "created_utc": lr_sh._utc_now(),
        **_core_payload(preflight),
    }
    provenance_path = output_dir / "provenance.json"
    provenance_sha = lr_sh._write_json_exclusive(provenance_path, provenance_value)
    status: dict[str, Any] = {
        "schema": STATUS_SCHEMA,
        "stage": "single_cl_shard",
        "status": "running",
        "dry_run": False,
        "validated": False,
        "runtime_verified": False,
        "empar_runtime_verified": False,
        "provenance_manifest": str(provenance_path),
        "provenance_manifest_sha256": provenance_sha,
        **_core_payload(preflight),
    }
    metrics: dict[str, Any] = {}
    checks: dict[str, Any] = {}
    error: str | None = None
    log_text: str | None = None
    try:
        metrics = lr_sh._run_process(
            preflight.command,
            output_dir=output_dir,
            log_path=output_dir / "cp.stdout",
            resources=resources,
        )
        status.update(
            {
                "exit_code": metrics.get("exit_code"),
                "timed_out": metrics.get("timed_out"),
                "disk_reserve_hit": metrics.get("disk_reserve_hit"),
                "wallclock_seconds": metrics.get("wallclock_seconds"),
                "disk_free_before_bytes": metrics.get("disk_free_before_bytes"),
                "disk_free_after_bytes": metrics.get("disk_free_after_bytes"),
                "launch_skipped": metrics.get("launch_skipped"),
                "launch_error": metrics.get("launch_error"),
            }
        )
        log_path = output_dir / "cp.stdout"
        if log_path.exists():
            log_text = log_path.read_text(encoding="utf-8")
            status["log_file"] = str(log_path)
            status["log_sha256"] = inventory.sha256(log_path)
            time_stats = lr_sh._parse_time_v(log_text)
            status["time_stats"] = time_stats
            if time_stats["max_rss_bytes"] is not None:
                status["max_rss_bytes"] = time_stats["max_rss_bytes"]
        if metrics.get("launch_error"):
            error = str(metrics["launch_error"])
        elif metrics.get("launch_skipped"):
            error = "CP launch was skipped by the space reserve check"
        elif metrics.get("timed_out"):
            error = f"CP exceeded timeout of {resources.timeout_seconds} seconds"
        elif metrics.get("disk_reserve_hit"):
            error = "CP run violated the free-space reserve"
        elif metrics.get("exit_code") != 0:
            error = f"CP exited with status {metrics.get('exit_code')}"
        else:
            if log_text is None:
                _fail("CP stdout log is missing after a successful exit")
            processing = validate_cp_log(
                log_text,
                cp_argv=preflight.cp_argv,
                parameters=preflight.parameters,
                recipient_ids=preflight.shard.recipient_ids,
            )
            if not processing["fold_runtime_verified"]:
                _fail("CP log does not prove the requested -fold run")
            if processing["recipient_numbers"] != [1, preflight.shard.recipient_count]:
                _fail("CP recipient range differs from the CL shard")
            if status["time_stats"].get("max_rss_bytes") is None:
                _fail("GNU time did not record maximum RSS")
            if status["time_stats"].get("wall_seconds_from_time") is None:
                _fail("GNU time did not record elapsed wall time")
            for suffix in lr_sh.CP_ALL_SUFFIXES:
                lr_sh._require_lr_file(
                    output_dir / f"cp.{suffix}", f"CP output {suffix}"
                )
            texts = {
                suffix: (output_dir / f"cp.{suffix}").read_text(encoding="utf-8")
                for suffix in lr_sh.CP_TEXT_SUFFIXES
            }
            samples_path = output_dir / "cp.samples.out.gz"
            with gzip.open(samples_path, "rt", encoding="utf-8") as samples_handle:
                samples_header = samples_handle.readline()
            checks = validate_cp_outputs(
                texts,
                donor_ids=preflight.donor.donor_ids,
                recipient_ids=preflight.shard.recipient_ids,
                parameters=preflight.parameters,
                samples_gzip_header=samples_header,
            )
            checks["log"] = processing
            checks["recipient_phase"] = preflight.shard.as_dict()
            _verify_execution_inputs(
                preflight, donor_list_path=donor_list_path
            )
            status["checks"] = checks
            status["input_unchanged_after_run"] = True
            status["runtime_verified"] = True
            status["empar_runtime_verified"] = True
            status["fold_used"] = True
            status["fold_runtime_verified"] = True
            status["fold_log_line"] = processing.get("fold_log_line")
            status["validated"] = True
            status["status"] = "complete"
    except Exception as exc:  # noqa: BLE001 - record every CP/validation failure
        error = error or str(exc)
        status["validated"] = False
        status["status"] = "failed"
        status["error"] = error
    if error is not None:
        status["validated"] = False
        status["status"] = "failed"
        status["error"] = error
    if not status.get("status"):
        status["status"] = "failed"
    output_hashes: dict[str, str] = {}
    for suffix in lr_sh.CP_ALL_SUFFIXES:
        path = output_dir / f"cp.{suffix}"
        if path.exists() and not path.is_symlink():
            output_hashes[f"cp.{suffix}"] = inventory.sha256(path)
    status["output_sha256"] = output_hashes
    status["output_dir_bytes_before_status"] = lr_sh._dir_bytes(output_dir)
    status["error"] = error
    status["done_utc"] = lr_sh._utc_now()
    if output_hashes:
        status["cp_output_file_count"] = len(output_hashes)
    status_path = output_dir / "status.json"
    lr_sh._write_json_exclusive(status_path, status)
    sha_lines: list[str] = []
    for name in [
        "donors.list",
        "provenance.json",
        "cp.stdout",
        "status.json",
        *(f"cp.{suffix}" for suffix in lr_sh.CP_ALL_SUFFIXES),
    ]:
        path = output_dir / name
        if path.exists():
            sha_lines.append(f"{inventory.sha256(path)}  {name}\n")
    lr_sh._write_exclusive_bytes(
        output_dir / "SHA256SUMS", "".join(sha_lines).encode("utf-8")
    )
    if error is not None:
        raise ClError(error)
    status["status_file"] = str(status_path)
    return status


@dataclass(frozen=True)
class Job:
    index: int
    manifest_path: Path
    manifest_sha256: str
    chromosome: str
    shard_id: str
    recipient_ids: tuple[str, ...]
    output_dir: Path
    cpu: int
    chunk_index: int | None = None


@dataclass(frozen=True)
class BatchPlan:
    output_root: Path
    dispatch_dir: Path
    jobs: tuple[Job, ...]
    cpus: tuple[int, ...]
    max_active: int
    pilot_count: int
    parameters: Parameters
    resources: Any
    runner_sha256: str
    cp_binary_sha256: str
    cohort: CohortInfo
    binary: dict[str, Any]
    donor_provenance_by_chrom: Mapping[str, Any]
    manifests_source: Path | None = None
    manifests_source_sha256: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {
            "schema": BATCH_SCHEMA,
            "created_utc": lr_sh._utc_now(),
            "runner": {
                "path": str(Path(__file__).resolve()),
                "sha256": self.runner_sha256,
            },
            "runner_sha256": self.runner_sha256,
            "cp_binary": self.binary,
            "cp_binary_sha256": self.cp_binary_sha256,
            "cohort_baseline": {
                "path": str(self.cohort.path),
                "sha256": self.cohort.sha256,
                "counts": dict(self.cohort.counts),
            },
            "parameters": self.parameters.as_dict(),
            "parameters_sha256": self.parameters.sha256(),
            "resources": self.resources.as_dict(),
            "output_root": str(self.output_root),
            "dispatch_dir": str(self.dispatch_dir),
            "cpus": list(self.cpus),
            "max_active": self.max_active,
            "pilot_count": self.pilot_count,
            "job_count": len(self.jobs),
            "donor_provenance_by_chrom": dict(self.donor_provenance_by_chrom),
            "manifests_source": None if self.manifests_source is None else str(self.manifests_source),
            "manifests_source_sha256": self.manifests_source_sha256,
            "jobs": [
                {
                    "index": job.index,
                    "manifest_path": str(job.manifest_path),
                    "manifest_sha256": job.manifest_sha256,
                    "chunk_index": job.chunk_index,
                    "chromosome": job.chromosome,
                    "shard_id": job.shard_id,
                    "recipient_count": len(job.recipient_ids),
                    "recipient_ids": list(job.recipient_ids),
                    "output_dir": str(job.output_dir),
                    "cpu": job.cpu,
                }
                for job in self.jobs
            ],
        }


@dataclass(frozen=True)
class ManifestRef:
    manifest_path: Path
    chunk_index: int | None = None


def parse_manifest_refs_json_bytes(
    data: bytes, *, label: str
) -> tuple[ManifestRef, ...]:
    if not isinstance(data, bytes):
        _fail(f"{label} must be bytes")
    try:
        value = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"{label} is not valid UTF-8 JSON: {exc}")
    if isinstance(value, dict):
        value = value.get("manifests")
    if not isinstance(value, list) or not value:
        _fail(f"{label} must be a nonempty JSON list of manifest paths/refs")
    refs: list[ManifestRef] = []
    seen: set[tuple[Path, int | None]] = set()
    for item in value:
        if isinstance(item, (str, bytes, os.PathLike)):
            path = _require_abs_path(item, f"{label} entry")
            chunk = None
        elif isinstance(item, dict):
            if not {"manifest", "chunk_index", "chunk"} & set(item):
                _fail(f"{label} entry must name a manifest path")
            path = _require_abs_path(item.get("manifest"), f"{label} manifest")
            chunk = item.get("chunk_index", item.get("chunk"))
            if chunk is not None:
                chunk = _require_int(chunk, f"{label} chunk_index", minimum=1)
        else:
            _fail(f"{label} entry must be a manifest path or object")
        key = (path, chunk)
        if key in seen:
            _fail(f"{label} contains duplicate manifest reference: {path} chunk={chunk}")
        seen.add(key)
        refs.append(ManifestRef(manifest_path=path, chunk_index=chunk))
    return tuple(refs)


def parse_manifests_json_bytes(data: bytes, *, label: str) -> tuple[Path, ...]:
    refs = parse_manifest_refs_json_bytes(data, label=label)
    if any(ref.chunk_index is not None for ref in refs):
        _fail(f"{label} contains prepare-manifest chunk references; use the ref parser")
    return tuple(ref.manifest_path for ref in refs)


def select_batch_cpus(cpus: Sequence[int] | None, max_active: int) -> tuple[int, ...]:
    if isinstance(max_active, bool) or not isinstance(max_active, int) or not (1 <= max_active <= 32):
        _fail("max_active must be an integer in 1..32")
    if cpus is None:
        available = sorted(lr_sh._process_affinity())
        if len(available) < max_active:
            _fail(
                f"Only {len(available)} CPUs are in affinity; max_active is {max_active}"
            )
        return tuple(available[:max_active])
    selected = lr_sh.validate_cpu_list(cpus)
    if len(selected) < max_active:
        _fail(
            f"Batch needs at least max_active={max_active} distinct CPUs; got {len(selected)}"
        )
    return selected[:max_active]


def validate_batch_jobs(
    jobs: Sequence[Job],
    *,
    cpus: Sequence[int],
    max_active: int,
    pilot_count: int,
) -> None:
    jobs = tuple(jobs)
    if not jobs:
        _fail("Batch job list must not be empty")
    if isinstance(max_active, bool) or not isinstance(max_active, int) or not (1 <= max_active <= 32):
        _fail("max_active must be an integer in 1..32")
    selected = lr_sh.validate_cpu_list(cpus)
    if len(selected) < max_active:
        _fail("CPU list is shorter than max_active")
    if isinstance(pilot_count, bool) or not isinstance(pilot_count, int) or not (0 <= pilot_count <= len(jobs)):
        _fail("pilot_count must be in 0..job_count")
    seen_manifests: set[tuple[Path, int | None]] = set()
    manifest_modes: dict[Path, bool] = {}
    seen_outputs: set[Path] = set()
    seen_shards: set[tuple[str, str]] = set()
    seen_recipients: set[tuple[str, str]] = set()
    for expected_index, job in enumerate(jobs):
        if job.index != expected_index:
            _fail("Batch job indices are not consecutive from zero")
        _require_hex64(job.manifest_sha256, "job manifest SHA-256")
        if job.cpu not in selected:
            _fail(f"Job CPU {job.cpu} is not in selected CPUs")
        metadata_mode = job.chunk_index is not None
        if metadata_mode and (
            isinstance(job.chunk_index, bool)
            or not isinstance(job.chunk_index, int)
            or job.chunk_index < 1
        ):
            _fail("Job chunk_index must be a positive integer or None")
        if manifest_modes.setdefault(job.manifest_path, metadata_mode) != metadata_mode:
            _fail("The same manifest path is used both with and without a chunk index")
        manifest_key = (job.manifest_path, job.chunk_index)
        if manifest_key in seen_manifests:
            _fail(
                "Duplicate manifest reference: "
                f"{job.manifest_path} chunk={job.chunk_index}"
            )
        seen_manifests.add(manifest_key)
        if job.output_dir in seen_outputs:
            _fail(f"Duplicate output directory: {job.output_dir}")
        seen_outputs.add(job.output_dir)
        if (job.chromosome, job.shard_id) in seen_shards:
            _fail(f"Duplicate shard identifier: {job.chromosome}/{job.shard_id}")
        seen_shards.add((job.chromosome, job.shard_id))
        ids = tuple(job.recipient_ids)
        if not (1 <= len(ids) <= MAX_RECIPIENTS_PER_SHARD):
            _fail("Job recipient count must be in 1..48")
        if len(set(ids)) != len(ids):
            _fail(f"Job {job.index} recipient IDs are not unique")
        for recipient in ids:
            key = (job.chromosome, recipient)
            if key in seen_recipients:
                _fail(
                    f"Recipient {recipient!r} appears in more than one shard "
                    f"for {job.chromosome}"
                )
            seen_recipients.add(key)


def schedule_jobs(
    jobs: Sequence[Job],
    *,
    max_active: int,
    launch: Callable[[Job], Any],
    accept: Callable[[Job], None],
    poll_interval: float = 0.5,
    sleep: Callable[[float], None] | None = None,
) -> dict[str, Any]:
    if sleep is None:
        sleep = time.sleep
    if isinstance(max_active, bool) or not isinstance(max_active, int) or not (1 <= max_active <= 32):
        _fail("max_active must be an integer in 1..32")
    pending = list(jobs)
    active: dict[Any, Job] = {}
    active_cpus: set[int] = set()
    launched: list[int] = []
    accepted: list[int] = []
    failed: list[int] = []
    reasons: list[str] = []
    failure = False
    while pending or active:
        while pending and not failure and len(active) < max_active:
            selected_index: int | None = None
            for candidate_index, candidate in enumerate(pending):
                if candidate.cpu not in active_cpus:
                    selected_index = candidate_index
                    break
            if selected_index is None:
                break
            job = pending.pop(selected_index)
            try:
                handle = launch(job)
            except Exception as exc:  # noqa: BLE001 - fail-stop, no retry
                failed.append(job.index)
                reasons.append(f"launch {job.index}: {exc}")
                failure = True
                break
            if handle is None:
                failed.append(job.index)
                reasons.append(f"launch {job.index}: no process handle")
                failure = True
                break
            active[handle] = job
            active_cpus.add(job.cpu)
            launched.append(job.index)
        for handle, job in list(active.items()):
            try:
                exit_code = handle.poll()
            except Exception as exc:  # noqa: BLE001
                exit_code = None
                active.pop(handle, None)
                active_cpus.discard(job.cpu)
                failed.append(job.index)
                reasons.append(f"poll {job.index}: {exc}")
                failure = True
                continue
            if exit_code is None:
                continue
            active.pop(handle, None)
            active_cpus.discard(job.cpu)
            if exit_code != 0:
                failed.append(job.index)
                reasons.append(f"exit {job.index}: {exit_code}")
                failure = True
                continue
            try:
                accept(job)
            except Exception as exc:  # noqa: BLE001
                failed.append(job.index)
                reasons.append(f"accept {job.index}: {exc}")
                failure = True
            else:
                accepted.append(job.index)
        if not pending and not active:
            break
        if failure and not active:
            break
        sleep(0.0 if poll_interval <= 0 else float(poll_interval))
    return {
        "complete": not failure,
        "launched": launched,
        "accepted": accepted,
        "failed": failed,
        "reasons": reasons,
        "pending": [job.index for job in pending],
    }


def build_batch_plan(
    manifests_json_path: str | Path,
    output_root: str | Path,
    *,
    cpus: Sequence[int] | None = None,
    max_active: int = DEFAULT_MAX_ACTIVE,
    pilot_count: int = DEFAULT_PILOT_COUNT,
    resources: Any | None = None,
) -> BatchPlan:
    if resources is None:
        resources = lr_sh.ResourceOptions()
    params = default_parameters()
    selected_cpus = select_batch_cpus(cpus, max_active)
    output_root = validate_cl_output_target(output_root, "batch output root")
    manifests_path = _require_abs_path(manifests_json_path, "batch manifests JSON")
    lr_sh._require_lr_file(manifests_path, "batch manifests JSON")
    manifests_data = manifests_path.read_bytes()
    manifests_sha = _sha256_bytes(manifests_data)
    manifest_refs = parse_manifest_refs_json_bytes(
        manifests_data, label="batch manifests JSON"
    )
    cohort = load_cohort_baseline()
    binary = lr_sh.load_cp_binary()
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("CP binary SHA-256 is not the pinned official binary")
    donors: dict[str, DonorContext] = {}
    jobs: list[Job] = []
    for index, ref in enumerate(manifest_refs):
        manifest_path = ref.manifest_path
        parsed_manifest = load_recipient_manifest(
            manifest_path, chunk_index=ref.chunk_index
        )
        donor = donors.get(parsed_manifest.chromosome)
        if donor is None:
            donor = load_donor_context(parsed_manifest.chromosome, cohort=cohort)
            donors[parsed_manifest.chromosome] = donor
        output_dir = output_root / parsed_manifest.chromosome / parsed_manifest.shard_id
        preflight = preflight_shard(
            manifest_path,
            output_dir,
            cpu=selected_cpus[index % len(selected_cpus)],
            resources=resources,
            parameters=params,
            cohort=cohort,
            donor=donor,
            binary=binary,
            chunk_index=ref.chunk_index,
        )
        jobs.append(
            Job(
                index=index,
                manifest_path=manifest_path,
                manifest_sha256=preflight.shard.manifest_sha256,
                chromosome=preflight.shard.chromosome,
                shard_id=preflight.shard.shard_id,
                recipient_ids=preflight.shard.recipient_ids,
                output_dir=output_dir,
                cpu=selected_cpus[index % len(selected_cpus)],
                chunk_index=ref.chunk_index,
            )
        )
    validate_batch_jobs(
        jobs,
        cpus=selected_cpus,
        max_active=max_active,
        pilot_count=pilot_count,
    )
    donor_by_chrom = {
        chrom: {
            "input_dir": str(donor.provenance.input_dir),
            "input_provenance_sha256": donor.provenance.provenance_sha256,
            "file_sha256": dict(donor.provenance.file_sha256),
            "selected_markers": donor.provenance.selected_markers,
            "donor_count": len(donor.donor_ids),
        }
        for chrom, donor in donors.items()
    }
    return BatchPlan(
        output_root=output_root,
        dispatch_dir=output_root / "_dispatch",
        jobs=tuple(jobs),
        cpus=selected_cpus,
        max_active=max_active,
        pilot_count=pilot_count,
        parameters=params,
        resources=resources,
        runner_sha256=_sha256_file(Path(__file__).resolve()),
        cp_binary_sha256=binary["sha256"],
        cohort=cohort,
        binary=binary,
        donor_provenance_by_chrom=donor_by_chrom,
        manifests_source=manifests_path,
        manifests_source_sha256=manifests_sha,
    )


def validate_completed_status(
    status: Mapping[str, Any],
    *,
    job: Job,
    runner_sha256: str,
    parameters_sha256: str,
) -> None:
    if not isinstance(status, Mapping):
        _fail("Job status must be an object")
    required = {
        "schema",
        "status",
        "validated",
        "runtime_verified",
        "empar_runtime_verified",
        "dry_run",
        "chromosome",
        "shard_id",
        "chunk_index",
        "manifest_sha256",
        "output_dir",
        "cpu",
        "recipient_ids",
        "recipient_count",
        "donor_count",
        "parameters_sha256",
        "runner_sha256",
        "cp_binary",
        "exit_code",
        "launch_error",
        "timed_out",
        "disk_reserve_hit",
        "fold_requested",
        "fold_used",
        "fold_runtime_verified",
        "expected",
        "input_unchanged_after_run",
        "output_sha256",
        "provenance_manifest_sha256",
        "log_sha256",
        "error",
    }
    missing = sorted(required - set(status))
    if missing:
        _fail(f"Job status is missing required keys: {missing}")
    if status["schema"] != STATUS_SCHEMA:
        _fail(f"Job status schema is {status['schema']!r}")
    if status["status"] != "complete":
        _fail(f"Job status is {status['status']!r}, not 'complete'")
    for key in (
        "validated",
        "runtime_verified",
        "empar_runtime_verified",
        "fold_requested",
        "fold_used",
        "fold_runtime_verified",
        "input_unchanged_after_run",
    ):
        if status[key] is not True:
            _fail(f"Job status field {key} is not true")
    if status["dry_run"] is not False:
        _fail("Completed job status has dry_run != false")
    if status["exit_code"] != 0:
        _fail(f"Completed job exit code is {status['exit_code']!r}")
    if status["launch_error"] is not None:
        _fail("Completed job has a launch_error")
    if status["timed_out"] is not False or status["disk_reserve_hit"] is not False:
        _fail("Completed job reports timeout or disk reserve hit")
    if status["error"] is not None:
        _fail(f"Completed job has an error: {status['error']}")
    if status["chromosome"] != job.chromosome:
        _fail("Job status chromosome differs")
    if status["shard_id"] != job.shard_id:
        _fail("Job status shard differs")
    if status["chunk_index"] != job.chunk_index:
        _fail("Job status chunk index differs")
    if status["manifest_sha256"] != job.manifest_sha256:
        _fail("Job status manifest SHA-256 differs")
    if Path(status["output_dir"]) != job.output_dir:
        _fail("Job status output directory differs")
    if status["cpu"] != job.cpu:
        _fail("Job status CPU differs")
    if tuple(status["recipient_ids"]) != job.recipient_ids:
        _fail("Job status recipient IDs differ")
    if status["recipient_count"] != len(job.recipient_ids):
        _fail("Job status recipient count differs")
    if status["donor_count"] != EXPECTED_LR_INDIVIDUALS:
        _fail("Job status donor count differs")
    if status["parameters_sha256"] != parameters_sha256:
        _fail("Job status parameters SHA-256 differs")
    if status["runner_sha256"] != runner_sha256:
        _fail("Job status runner SHA-256 differs")
    cp_binary = status["cp_binary"]
    if not isinstance(cp_binary, Mapping) or cp_binary.get("sha256") != CP_BINARY_SHA256:
        _fail("Job status CP binary SHA-256 differs")
    expected = status["expected"]
    if not isinstance(expected, Mapping):
        _fail("Job status expected object is malformed")
    if expected.get("donor_populations") != EXPECTED_LR_INDIVIDUALS:
        _fail("Job status expected donor population count differs")
    if expected.get("recipient_count") != len(job.recipient_ids):
        _fail("Job status expected recipient count differs")
    outputs = status["output_sha256"]
    if not isinstance(outputs, Mapping):
        _fail("Job status output_sha256 must be an object")
    expected_keys = {f"cp.{suffix}" for suffix in lr_sh.CP_ALL_SUFFIXES}
    if set(outputs) != expected_keys:
        _fail("Job status output_sha256 does not cover all CP outputs")
    for key, value in outputs.items():
        _require_hex64(value, f"Job status output SHA-256 {key}")
    _require_hex64(status["provenance_manifest_sha256"], "Job provenance SHA-256")
    _require_hex64(status["log_sha256"], "Job log SHA-256")


def _load_completed_job_status(plan: BatchPlan, job: Job) -> None:
    path = job.output_dir / "status.json"
    lr_sh._require_lr_file(path, f"job {job.index} status")
    try:
        status = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        _fail(f"Job {job.index} status is unreadable: {exc}")
    validate_completed_status(
        status,
        job=job,
        runner_sha256=plan.runner_sha256,
        parameters_sha256=plan.parameters.sha256(),
    )


def _batch_launch(plan: BatchPlan, job: Job, log_path: Path) -> Any:
    child_command = [
        sys.executable,
        "-B",
        str(Path(__file__).resolve()),
        "run",
        "--recipient-manifest",
        str(job.manifest_path),
        "--output-dir",
        str(job.output_dir),
        "--cpu",
        str(job.cpu),
        "--timeout-seconds",
        str(plan.resources.timeout_seconds),
        "--min-free-gib",
        repr(plan.resources.min_free_bytes / 1024**3),
        "--max-address-space-gib",
        "0" if plan.resources.max_address_space_bytes is None else repr(plan.resources.max_address_space_bytes / 1024**3),
    ]
    if job.chunk_index is not None:
        child_command.extend(["--chunk-index", str(job.chunk_index)])
    env = os.environ.copy()
    env.update(
        {
            "PYTHONDONTWRITEBYTECODE": "1",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
        }
    )
    try:
        log_handle = log_path.open("xb")
    except FileExistsError as exc:
        raise ClError(f"Refusing to overwrite batch log: {log_path}") from exc
    try:
        process = subprocess.Popen(
            child_command,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            close_fds=True,
            start_new_session=True,
            env=env,
        )
    finally:
        log_handle.close()
    return process


def create_batch_chromosome_directories(
    output_root: Path, jobs: Sequence[Job]
) -> tuple[Path, ...]:
    """Create each unique <output-root>/<chrom> parent serially before dispatch."""
    directories: list[Path] = []
    seen: set[str] = set()
    for job in jobs:
        if job.chromosome in seen:
            continue
        seen.add(job.chromosome)
        directory = output_root / job.chromosome
        create_cl_output_directory(
            directory, f"batch chromosome directory for {job.chromosome}"
        )
        directories.append(directory)
    return tuple(directories)


def run_batch(plan: BatchPlan, *, poll_interval: float = 0.5) -> dict[str, Any]:
    if _sha256_file(Path(__file__).resolve()) != plan.runner_sha256:
        _fail("Runner changed after batch plan creation")
    output_root = create_cl_output_directory(plan.output_root, "batch output root")
    create_batch_chromosome_directories(output_root, plan.jobs)
    dispatch_dir = plan.dispatch_dir
    create_cl_output_directory(dispatch_dir, "batch dispatch directory")
    dispatch_path = dispatch_dir / "dispatch.json"
    dispatch_sha = lr_sh._write_json_exclusive(dispatch_path, plan.as_dict())
    logs_dir = dispatch_dir / "logs"
    create_cl_output_directory(logs_dir, "batch logs directory")
    launched: list[int] = []
    accepted: list[int] = []
    failed: list[int] = []
    reasons: list[str] = []
    pilot = list(plan.jobs[:plan.pilot_count])
    rest = list(plan.jobs[plan.pilot_count:])

    def launch(job: Job) -> Any:
        log_path = logs_dir / f"{job.index:04d}__{job.shard_id}.log"
        return _batch_launch(plan, job, log_path)

    def accept(job: Job) -> None:
        _load_completed_job_status(plan, job)

    pilot_ok = True
    if pilot:
        pilot_result = schedule_jobs(
            pilot,
            max_active=1,
            launch=launch,
            accept=accept,
            poll_interval=poll_interval,
        )
        launched.extend(pilot_result["launched"])
        accepted.extend(pilot_result["accepted"])
        failed.extend(pilot_result["failed"])
        reasons.extend(pilot_result["reasons"])
        pilot_ok = bool(pilot_result["complete"])
    if pilot_ok and rest:
        rest_result = schedule_jobs(
            rest,
            max_active=plan.max_active,
            launch=launch,
            accept=accept,
            poll_interval=poll_interval,
        )
        launched.extend(rest_result["launched"])
        accepted.extend(rest_result["accepted"])
        failed.extend(rest_result["failed"])
        reasons.extend(rest_result["reasons"])
    summary = {
        "schema": BATCH_SUMMARY_SCHEMA,
        "created_utc": lr_sh._utc_now(),
        "status": "complete" if not failed else "failed",
        "output_root": str(plan.output_root),
        "dispatch_dir": str(dispatch_dir),
        "dispatch_manifest": str(dispatch_path),
        "dispatch_manifest_sha256": dispatch_sha,
        "runner_sha256": plan.runner_sha256,
        "job_count": len(plan.jobs),
        "pilot_count": plan.pilot_count,
        "max_active": plan.max_active,
        "cpus": list(plan.cpus),
        "launched": launched,
        "accepted": accepted,
        "failed": failed,
        "reasons": reasons,
    }
    lr_sh._write_json_exclusive(dispatch_dir / "summary.json", summary)
    return summary


def _parse_cpu_list(value: str) -> tuple[int, ...]:
    if not isinstance(value, str) or not value.strip():
        _fail("--cpus must be a comma-separated integer list")
    parts = value.split(",")
    cpus: list[int] = []
    for part in parts:
        token = part.strip()
        if not token.isdigit():
            _fail(f"Invalid CPU token: {part!r}")
        cpus.append(int(token))
    return tuple(cpus)


def _resources_from_args(args: argparse.Namespace) -> Any:
    max_as = (
        None
        if args.max_address_space_gib == 0
        else int(args.max_address_space_gib * 1024**3)
    )
    return lr_sh.ResourceOptions(
        timeout_seconds=args.timeout_seconds,
        min_free_bytes=int(args.min_free_gib * 1024**3),
        max_address_space_bytes=max_as,
    )


def _add_resources(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--timeout-seconds", type=int, default=lr_sh.DEFAULT_TIMEOUT_SECONDS
    )
    parser.add_argument(
        "--min-free-gib", type=float, default=lr_sh.DEFAULT_MIN_FREE_GIB
    )
    parser.add_argument(
        "--max-address-space-gib", type=float, default=0.0
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "run"):
        p = sub.add_parser(name)
        p.add_argument("--recipient-manifest", required=True)
        p.add_argument("--chunk-index", type=int, default=None)
        p.add_argument("--output-dir", required=True)
        p.add_argument("--cpu", type=int, default=DEFAULT_CPU)
        _add_resources(p)
    batch = sub.add_parser("batch")
    batch.add_argument("--manifests-json", required=True)
    batch.add_argument("--output-root", required=True)
    batch.add_argument("--cpus", default=None)
    batch.add_argument("--max-active", type=int, default=DEFAULT_MAX_ACTIVE)
    batch.add_argument("--pilot-count", type=int, default=DEFAULT_PILOT_COUNT)
    batch.add_argument("--dry-run", action="store_true")
    _add_resources(batch)
    return parser


def _execute_cli(args: argparse.Namespace) -> int:
    resources = _resources_from_args(args)
    if args.command in ("preflight", "run"):
        if args.command == "preflight":
            preflight = preflight_shard(
                args.recipient_manifest,
                args.output_dir,
                cpu=args.cpu,
                resources=resources,
                chunk_index=args.chunk_index,
            )
            print(json.dumps(preflight_payload(preflight), indent=2, sort_keys=True, allow_nan=False))
            return 0
        status = execute_shard(
            args.recipient_manifest,
            args.output_dir,
            cpu=args.cpu,
            resources=resources,
            chunk_index=args.chunk_index,
        )
        print(
            json.dumps(
                {
                    "status": status["status"],
                    "output_dir": str(args.output_dir),
                    "recipient_count": status.get("recipient_count"),
                    "donor_count": status.get("donor_count"),
                    "status_file": status.get("status_file"),
                },
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 0
    if args.command == "batch":
        cpus = None if args.cpus is None else _parse_cpu_list(args.cpus)
        plan = build_batch_plan(
            args.manifests_json,
            args.output_root,
            cpus=cpus,
            max_active=args.max_active,
            pilot_count=args.pilot_count,
            resources=resources,
        )
        if args.dry_run:
            print(json.dumps(plan.as_dict(), indent=2, sort_keys=True, allow_nan=False))
            return 0
        summary = run_batch(plan)
        print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
        return 0 if summary["status"] == "complete" else 1
    _fail(f"Unknown command: {args.command!r}")
    return 1


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        return _execute_cli(args)
    except ClError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
