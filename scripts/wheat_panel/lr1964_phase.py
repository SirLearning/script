#!/usr/bin/env python3
"""Per-chromosome Beagle phasing and masked-genotype validation for the 1964 LR wheat cohort.

The run root contains cohort_v1/lr.ids (one ID per line, no header),
markers_v1/<chrom>/lr.vcf.gz (unphased, biallelic, 1964 samples), the
same-position markers_v1/<chrom>/lr.map, and H1964's completed
markers_v1/<chrom>/lr.manifest.json plus lr.resolution.tsv and lr.holes.tsv.
Input inspection verifies the H1964 manifest status, real VCF/map and new
diagnostic SHAs, LR ID provenance, and the chr3-only bed_fix_v1 BIM/BED route.
Two independent explicit modes use the official Beagle jar, a fixed seed and
the supplied map:

* mask: hide 2% of originally known GTs deterministically, run Beagle, verify
  output structure and known-site dosage, and score unordered genotype
  recovery by original missingness, MAF and worst-tail strata.  Masked results
  are never production and cannot validate phase correctness.
* full: run Beagle on the raw cohort VCF and write phase_v1/<chrom>/lr.vcf.gz
  for all-sample hap-IBD and ChromoPainter.  Only after every verification
  passes is phase_v1/<chrom>/ACCEPTED.json written as the final step; failures
  preserve the scene without a sentinel.  Mask mode never writes a sentinel.

`dry` is read-only and never invokes Java/Beagle.  Every task uses 8 threads,
a 32 GiB JVM heap and an explicit timeout; outputs are exclusive new paths.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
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
from array import array
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964")
CHROMS = tuple(f"chr{i}{sg}" for i in range(1, 8) for sg in "ABD")
EXPECTED_SAMPLES = 1964
SEED = 20261219
MASK_PERCENT = 2
THREADS = 8
HEAP_GIB = 32
DEFAULT_TIMEOUT_SECONDS = 43200
KILL_GRACE_SECONDS = 10
DEFAULT_JAVA = Path("/data/home/tusr1/miniconda3/envs/popstruct/bin/java")
DEFAULT_BEAGLE_JAR = Path(
    "/data/home/tusr1/miniconda3/envs/popstruct/share/beagle-5.4_22Jul22.46e-0/beagle.jar"
)
DEFAULT_BEAGLE_SHA256 = "57226e441f4da7104df139d022ed24ad9804fa72cf754e45d04f5658dcef242b"
H1964_MANIFEST_SCHEMA = "wheat_lr1964_markers.manifest.v1"
H1964_FIXED_BED_CHROMS = frozenset({"chr3A", "chr3B", "chr3D"})
H1964_REQUIRED_OUTPUTS = ("lr.vcf.gz", "lr.map", "lr.resolution.tsv", "lr.holes.tsv")
ACCEPTED_NAME = "ACCEPTED.json"

TRUTH_HEADER = [
    "chrom",
    "pos",
    "id",
    "sample",
    "original_gt",
    "site_missing_fraction",
    "sample_missing_fraction",
    "maf",
    "maf_bin",
    "site_missing_bin",
    "sample_missing_bin",
]
SCORE_HEADER = [
    "chrom",
    "dimension",
    "stratum",
    "masked",
    "scorable",
    "concordant",
    "concordance",
    "nonref_truth",
    "nonref_called_nonref",
    "nonref_recall",
    "alt_alleles_truth",
    "alt_alleles_recovered",
    "alt_allele_recall",
    "het_truth",
    "het_called_het",
    "het_recall",
    "pred_het",
    "pred_het_rate",
    "truth_het_rate",
    "wilson_low",
    "wilson_high",
]
DIMENSION_ORDER = [
    "overall",
    "truth_genotype",
    "site_missing",
    "sample_missing",
    "maf",
    "quality_tail",
]
LABEL_ORDER = {
    "overall": ["ALL"],
    "truth_genotype": ["0/0", "0/1", "1/1"],
    "site_missing": ["<0.1", "0.1-0.2", ">=0.2"],
    "sample_missing": ["<0.1", "0.1-0.2", ">=0.2"],
    "maf": ["<0.01", "0.01-0.05", "0.05-0.2", ">=0.2", "NA"],
    "quality_tail": ["high_site_missing_decile", "low_maf_decile"],
}


class Refusal(Exception):
    """An input, path, safety or verification refusal."""


@dataclass
class InputInfo:
    run_root: Path
    chrom: str
    ids_path: Path
    vcf_path: Path
    map_path: Path
    ids: list[str]
    sites: int
    missing_cells: int
    known_cells: int
    ids_sha256: str
    vcf_sha256: str
    map_sha256: str
    marker_manifest_path: Path
    marker_manifest_sha256: str
    marker_source_map_sha256: str
    marker_resolution_path: Path
    marker_resolution_sha256: str
    marker_holes_path: Path
    marker_holes_sha256: str
    marker_bed_source: str
    sample_missing_fraction: list[float]
    site_missing_tail_flags: bytearray
    maf_tail_flags: bytearray
    site_missing_tail_threshold: float | None
    maf_tail_threshold: float | None
    first_marker: list[str]
    last_marker: list[str]


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _absolute_normal(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_absolute():
        raise Refusal(f"{label} must be an absolute path: {path}")
    if os.path.normpath(str(path)) != str(path):
        raise Refusal(f"{label} must be normalized (no '.', '..' or repeated separators): {path}")
    return path


def _foreign_owner(status: os.stat_result, path: Path) -> bool:
    return status.st_uid != os.getuid()


def verify_run_root(run_root: Path) -> Path:
    path = _absolute_normal(run_root, "run root")
    if path.is_symlink():
        raise Refusal(f"run root is a symlink: {path}")
    if not path.exists():
        raise Refusal(f"run root does not exist: {path}")
    if os.path.realpath(path) != str(path):
        raise Refusal(f"run root path traverses a symlink: {path}")
    status = path.stat()
    if not stat.S_ISDIR(status.st_mode):
        raise Refusal(f"run root is not a directory: {path}")
    if _foreign_owner(status, path):
        raise Refusal(f"run root is not owned by the current user: {path}")
    return path


def _check_input_file(run_root: Path, path: Path) -> Path:
    path = _absolute_normal(path, "input")
    try:
        path.relative_to(run_root)
    except ValueError as exc:
        raise Refusal(f"input is outside the verified run root: {path}") from exc
    if path.is_symlink():
        raise Refusal(f"input is a symlink: {path}")
    if not path.exists():
        raise Refusal(f"missing input: {path}")
    if os.path.realpath(path) != str(path):
        raise Refusal(f"input path traverses a symlink: {path}")
    if not path.is_file():
        raise Refusal(f"input is not a regular file: {path}")
    if _foreign_owner(path.stat(), path):
        raise Refusal(f"input is not owned by the current user: {path}")
    return path


def _input_paths(run_root: Path, chrom: str) -> dict[str, Path]:
    markers = run_root / "markers_v1" / chrom
    return {
        "ids": run_root / "cohort_v1" / "lr.ids",
        "vcf": markers / "lr.vcf.gz",
        "map": markers / "lr.map",
    }


def _output_paths(run_root: Path, chrom: str, mode: str) -> dict[str, Path]:
    if mode == "mask":
        directory = run_root / "mask_v1" / chrom
        prefix = directory / "beagle"
        return {
            "top": run_root / "mask_v1",
            "dir": directory,
            "prefix": prefix,
            "masked_vcf": directory / "lr.masked.vcf.gz",
            "truth": directory / "lr.truth.tsv",
            "vcf": directory / "beagle.vcf.gz",
            "log": directory / "beagle.log",
            "stdout": directory / "beagle.stdout.log",
            "scores": directory / "scores.tsv",
            "verification": directory / "verification.json",
            "manifest": directory / "manifest.json",
        }
    if mode == "full":
        directory = run_root / "phase_v1" / chrom
        prefix = directory / "lr"
        return {
            "top": run_root / "phase_v1",
            "dir": directory,
            "prefix": prefix,
            "vcf": directory / "lr.vcf.gz",
            "log": directory / "lr.log",
            "stdout": directory / "beagle.stdout.log",
            "verification": directory / "verification.json",
            "manifest": directory / "manifest.json",
            "accepted": directory / ACCEPTED_NAME,
        }
    raise Refusal(f"unknown mode: {mode}")


def _toolchain(java: Path, jar: Path) -> dict[str, Any]:
    java = _absolute_normal(java, "java executable")
    jar = _absolute_normal(jar, "Beagle jar")
    if not java.exists() or not java.is_file():
        raise Refusal(f"java executable missing or not a file: {java}")
    if not os.access(java, os.X_OK):
        raise Refusal(f"java executable is not executable: {java}")
    if jar.is_symlink():
        raise Refusal(f"Beagle jar is a symlink: {jar}")
    if not jar.exists() or not jar.is_file():
        raise Refusal(f"Beagle jar missing or not a file: {jar}")
    if os.path.realpath(jar) != str(jar):
        raise Refusal(f"Beagle jar path traverses a symlink: {jar}")
    jar_sha = sha256_file(jar)
    pinned = str(jar) == str(DEFAULT_BEAGLE_JAR)
    if pinned and jar_sha != DEFAULT_BEAGLE_SHA256:
        raise Refusal(
            f"official Beagle jar SHA256 mismatch: {jar_sha} != {DEFAULT_BEAGLE_SHA256}"
        )
    if _foreign_owner(jar.stat(), jar):
        raise Refusal(f"Beagle jar is not owned by the current user: {jar}")
    return {
        "java": str(java),
        "java_realpath": os.path.realpath(java),
        "beagle_jar": str(jar),
        "beagle_jar_sha256": jar_sha,
        "official_jar_path_pinned": pinned,
    }


def _h1964_bed_dir(run_root: Path, chrom: str) -> Path:
    top = "bed_fix_v1" if chrom in H1964_FIXED_BED_CHROMS else "bed_v1"
    return run_root / top / chrom


def _inspect_h1964_manifest(
    run_root: Path,
    chrom: str,
    ids_path: Path,
    expected_samples: int,
    sites: int,
    ids_sha256: str,
    vcf_sha256: str,
    map_sha256: str,
) -> dict[str, Any]:
    """Fail-closed checks of H1964's marker manifest and its real outputs."""
    markers_dir = run_root / "markers_v1" / chrom
    manifest_path = _check_input_file(run_root, markers_dir / "lr.manifest.json")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise Refusal(f"cannot parse H1964 manifest {manifest_path}: {exc}") from exc
    if not isinstance(manifest, dict):
        raise Refusal(f"H1964 manifest is not a JSON object: {manifest_path}")
    if manifest.get("schema") != H1964_MANIFEST_SCHEMA:
        raise Refusal(f"H1964 manifest schema mismatch: {manifest.get('schema')!r}")
    if manifest.get("status") != "complete":
        raise Refusal(f"H1964 manifest status is not complete: {manifest.get('status')!r}")
    if manifest.get("mode") != "execute":
        raise Refusal(f"H1964 manifest mode is not execute: {manifest.get('mode')!r}")
    if manifest.get("chrom") != chrom:
        raise Refusal(f"H1964 manifest chrom mismatch: {manifest.get('chrom')!r} != {chrom!r}")
    if str(manifest.get("root")) != str(run_root):
        raise Refusal(f"H1964 manifest root mismatch: {manifest.get('root')!r}")
    if manifest.get("n_samples") != expected_samples:
        raise Refusal(
            f"H1964 manifest n_samples {manifest.get('n_samples')!r} != {expected_samples}"
        )
    if manifest.get("n_selected_markers") != sites:
        raise Refusal(
            f"H1964 manifest n_selected_markers {manifest.get('n_selected_markers')!r} "
            f"!= VCF sites {sites}"
        )
    if manifest.get("sample_order") != "cohort_v1/lr.ids":
        raise Refusal(
            f"H1964 manifest sample_order must be cohort_v1/lr.ids: {manifest.get('sample_order')!r}"
        )
    if manifest.get("alignment_key") != "chrom:bp (VCF ID and MAP ID)":
        raise Refusal(
            f"H1964 manifest alignment_key must be chrom:bp (VCF ID and MAP ID): "
            f"{manifest.get('alignment_key')!r}"
        )
    expected_bed_dir = _h1964_bed_dir(run_root, chrom)
    if manifest.get("bed_source") != str(expected_bed_dir):
        raise Refusal(
            f"H1964 manifest bed_source {manifest.get('bed_source')!r} "
            f"!= expected {expected_bed_dir}"
        )

    inputs = manifest.get("inputs")
    if not isinstance(inputs, dict):
        raise Refusal("H1964 manifest lacks inputs object")
    expected_inputs = {
        "bed": expected_bed_dir / "lr.bed",
        "bim": expected_bed_dir / "lr.bim",
        "fam": expected_bed_dir / "lr.fam",
        "log": expected_bed_dir / "lr.log",
        "ids": run_root / "cohort_v1" / "lr.ids",
        "map": run_root / "maps_v1" / f"{chrom}.map",
    }
    source_map_sha256: str | None = None
    for name, expected_path in expected_inputs.items():
        entry = inputs.get(name)
        if not isinstance(entry, dict):
            raise Refusal(f"H1964 manifest lacks input record: {name}")
        path_text = entry.get("path")
        if not isinstance(path_text, str) or Path(path_text) != expected_path:
            raise Refusal(
                f"H1964 manifest input {name} path must be {expected_path}, got {path_text!r}"
            )
        if name in {"bed", "bim"} and chrom in H1964_FIXED_BED_CHROMS:
            if "bed_fix_v1" not in expected_path.parts or "bed_v1" in expected_path.parts:
                raise Refusal(f"chr3 input {name} must route only through bed_fix_v1: {expected_path}")
        _check_input_file(run_root, expected_path)
        sha = entry.get("sha256")
        if not isinstance(sha, str) or not re.fullmatch(r"[0-9a-f]{64}", sha):
            raise Refusal(f"H1964 manifest input {name} has an invalid sha256")
        byte_value = entry.get("bytes")
        size = expected_path.stat().st_size
        if byte_value is not None and (not isinstance(byte_value, int) or byte_value != size):
            raise Refusal(
                f"H1964 manifest input {name} bytes {byte_value!r} != actual {size}"
            )
        if name == "ids":
            if sha != ids_sha256:
                raise Refusal(
                    f"H1964 manifest LR IDs sha256 {sha} != actual cohort_v1/lr.ids {ids_sha256}"
                )
        elif name == "map":
            source_map_sha256 = sha256_file(expected_path)
            if sha != source_map_sha256:
                raise Refusal(
                    f"H1964 manifest source map sha256 {sha} != actual {source_map_sha256}"
                )
    if source_map_sha256 is None:
        raise Refusal("H1964 manifest source map was not checked")

    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal("H1964 manifest lacks outputs object")
    for name in H1964_REQUIRED_OUTPUTS:
        if name not in outputs:
            raise Refusal(f"H1964 manifest lacks required output record: {name}")
    output_hashes: dict[str, str] = {}
    for name, entry in outputs.items():
        if not isinstance(entry, dict):
            raise Refusal(f"H1964 manifest output {name} is not an object")
        if Path(name).name != name or name in {"", ".", ".."}:
            raise Refusal(f"H1964 manifest output name is unsafe: {name!r}")
        expected_path = markers_dir / name
        if "path" in entry and entry.get("path") != str(expected_path):
            raise Refusal(
                f"H1964 manifest output {name} path must be {expected_path}: {entry.get('path')!r}"
            )
        _check_input_file(run_root, expected_path)
        expected_sha = entry.get("sha256")
        if not isinstance(expected_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", expected_sha):
            raise Refusal(f"H1964 manifest output {name} has an invalid sha256")
        if name == "lr.vcf.gz":
            actual_sha = vcf_sha256
        elif name == "lr.map":
            actual_sha = map_sha256
        else:
            actual_sha = sha256_file(expected_path)
        if actual_sha != expected_sha:
            raise Refusal(
                f"H1964 manifest output {name} sha256 {expected_sha} != actual {actual_sha}"
            )
        byte_value = entry.get("bytes")
        size = expected_path.stat().st_size
        if byte_value is not None and (not isinstance(byte_value, int) or byte_value != size):
            raise Refusal(
                f"H1964 manifest output {name} bytes {byte_value!r} != actual {size}"
            )
        output_hashes[name] = actual_sha

    resolution_path = markers_dir / "lr.resolution.tsv"
    holes_path = markers_dir / "lr.holes.tsv"
    return {
        "manifest_path": manifest_path,
        "manifest_sha256": sha256_file(manifest_path),
        "source_map_sha256": source_map_sha256,
        "resolution_path": resolution_path,
        "resolution_sha256": output_hashes["lr.resolution.tsv"],
        "holes_path": holes_path,
        "holes_sha256": output_hashes["lr.holes.tsv"],
        "bed_source": str(expected_bed_dir),
    }


def _read_ids(path: Path, expected_samples: int) -> list[str]:
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    if any(line == "" for line in lines):
        raise Refusal(f"lr.ids contains blank lines: {path}")
    if lines and (lines[0].startswith("#") or lines[0].strip().lower() in {"iid", "sample", "id"}):
        raise Refusal(f"lr.ids must be headerless, one ID per line: {path}")
    ids = [line for line in lines]
    if any(not value or any(ch.isspace() for ch in value) for value in ids):
        raise Refusal(f"lr.ids contains empty, padded or multi-column IDs: {path}")
    if len(ids) != expected_samples:
        raise Refusal(f"lr.ids has {len(ids)} IDs; expected {expected_samples}")
    if len(set(ids)) != len(ids):
        raise Refusal(f"lr.ids contains duplicate IDs: {path}")
    return ids


class VcfReader:
    """Streaming VCF reader that captures header lines and sample order."""

    def __init__(self, path: Path):
        self.path = path
        self._handle = gzip.open(path, "rt", encoding="utf-8", newline="")
        self.header_lines: list[str] = []
        self.header_fields: list[str] | None = None
        self.samples: list[str] | None = None
        found = False
        try:
            for line in self._handle:
                if line.startswith("##"):
                    self.header_lines.append(line)
                    continue
                if line.startswith("#CHROM"):
                    self.header_lines.append(line)
                    self.header_fields = line.rstrip("\r\n").split("\t")
                    self.samples = self.header_fields[9:]
                    found = True
                    break
                if line.startswith("#"):
                    raise Refusal(f"unexpected pre-#CHROM header line in {path}: {line.rstrip()}")
                raise Refusal(f"VCF records precede #CHROM header: {path}")
        except Exception:
            self.close()
            raise
        if not found:
            self.close()
            raise Refusal(f"missing #CHROM header: {path}")

    def __iter__(self):
        for line in self._handle:
            if line.startswith("#"):
                raise Refusal(f"header line after VCF records: {self.path}")
            stripped = line.rstrip("\r\n")
            if not stripped:
                raise Refusal(f"blank VCF line: {self.path}")
            yield stripped.split("\t")

    def close(self) -> None:
        try:
            self._handle.close()
        except Exception:
            pass

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False


def _map_rows(path: Path):
    with path.open("rt", encoding="utf-8") as handle:
        for lineno, line in enumerate(handle, 1):
            stripped = line.rstrip("\r\n")
            if not stripped:
                raise Refusal(f"blank map line {lineno}: {path}")
            fields = stripped.split()
            if len(fields) != 4:
                raise Refusal(f"map line {lineno} does not have 4 columns: {path}")
            chrom, map_id, cm_text, bp_text = fields
            try:
                cm = float(cm_text)
                bp = int(bp_text)
            except ValueError as exc:
                raise Refusal(f"invalid map cM/bp at line {lineno}: {path}") from exc
            if not math.isfinite(cm):
                raise Refusal(f"non-finite map cM at line {lineno}: {path}")
            if not chrom or not map_id:
                raise Refusal(f"empty map chromosome or ID at line {lineno}: {path}")
            yield chrom, map_id, cm, bp


def _missing_bin(value: float) -> str:
    if value < 0.1:
        return "<0.1"
    if value < 0.2:
        return "0.1-0.2"
    return ">=0.2"


def _maf_bin(value: float | None) -> str:
    if value is None or not math.isfinite(value):
        return "NA"
    if value < 0.01:
        return "<0.01"
    if value < 0.05:
        return "0.01-0.05"
    if value < 0.2:
        return "0.05-0.2"
    return ">=0.2"


def _truth_gt(gt: str) -> str:
    if gt == "0/0":
        return "0/0"
    if gt in ("0/1", "1/0"):
        return "0/1"
    if gt == "1/1":
        return "1/1"
    raise Refusal(f"unexpected known genotype: {gt}")


def _site_stats(genotypes: Sequence[str]) -> tuple[int, int, int, float | None]:
    missing = 0
    called = 0
    alt = 0
    for gt in genotypes:
        if gt == "./.":
            missing += 1
        elif gt == "0/0":
            called += 1
        elif gt == "1/1":
            called += 1
            alt += 2
        elif gt in ("0/1", "1/0"):
            called += 1
            alt += 1
        else:
            raise Refusal(f"unexpected genotype in validated VCF: {gt}")
    maf = None if called == 0 else min(alt, 2 * called - alt) / (2 * called)
    return missing, called, alt, maf


def inspect_inputs(
    run_root: Path, chrom: str, expected_samples: int = EXPECTED_SAMPLES
) -> InputInfo:
    ids_path = _check_input_file(run_root, _input_paths(run_root, chrom)["ids"])
    vcf_path = _check_input_file(run_root, _input_paths(run_root, chrom)["vcf"])
    map_path = _check_input_file(run_root, _input_paths(run_root, chrom)["map"])
    ids = _read_ids(ids_path, expected_samples)

    sample_missing = [0] * len(ids)
    site_missing_values: array = array("d")
    maf_values: array = array("d")
    sites = 0
    known_cells = 0
    missing_cells = 0
    first_marker: list[str] = []
    last_marker: list[str] = []
    seen_ids: set[str] = set()
    previous_pos: int | None = None
    previous_map_bp: int | None = None
    previous_map_cm: float | None = None

    reader = VcfReader(vcf_path)
    map_iter = _map_rows(map_path)
    try:
        header = reader.header_fields
        if header is None or header[:9] != [
            "#CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "QUAL",
            "FILTER",
            "INFO",
            "FORMAT",
        ]:
            raise Refusal(f"unexpected VCF header columns: {vcf_path}")
        if len(header) != 9 + len(ids) or header[8] != "FORMAT":
            raise Refusal(f"VCF header width does not match lr.ids: {vcf_path}")
        if reader.samples != ids:
            raise Refusal("lr.ids order differs from VCF sample order")
        for row in reader:
            if len(row) != 9 + len(ids):
                raise Refusal(
                    f"VCF record width {len(row)} != {9 + len(ids)} at {row[:3]}: {vcf_path}"
                )
            if row[0] != chrom:
                raise Refusal(f"VCF record chromosome {row[0]!r} != {chrom!r}: {vcf_path}")
            try:
                position = int(row[1])
            except ValueError as exc:
                raise Refusal(f"invalid VCF position {row[1]!r}: {vcf_path}") from exc
            if position <= 0 or (previous_pos is not None and position <= previous_pos):
                raise Refusal(f"VCF positions are not strictly increasing at {row[1]}: {vcf_path}")
            previous_pos = position
            marker_id = row[2]
            expected_marker_id = f"{chrom}:{position}"
            if marker_id != expected_marker_id:
                raise Refusal(
                    f"VCF marker ID must be {expected_marker_id!r} (chrom:bp), got {marker_id!r}: {vcf_path}"
                )
            if marker_id in seen_ids:
                raise Refusal(f"duplicate VCF marker ID {marker_id!r}: {vcf_path}")
            seen_ids.add(marker_id)
            ref, alt = row[3], row[4]
            if (
                len(ref) != 1
                or len(alt) != 1
                or ref not in "ACGT"
                or alt not in "ACGT"
                or ref == alt
            ):
                raise Refusal(f"non-biallelic ACGT marker at {row[1]}: {vcf_path}")
            if row[8] != "GT":
                raise Refusal(f"input FORMAT must be GT-only at {row[1]}: {vcf_path}")
            genotypes = row[9:]
            if any(gt not in {"0/0", "0/1", "1/0", "1/1", "./."} for gt in genotypes):
                raise Refusal(f"unphased/missing GT contract violated at {row[1]}: {vcf_path}")

            map_row = next(map_iter, None)
            if map_row is None:
                raise Refusal(f"map has fewer rows than VCF at position {row[1]}: {map_path}")
            map_chrom, _map_id, cm, map_bp = map_row
            if map_chrom != chrom or map_bp != position:
                raise Refusal(
                    f"map position mismatch at VCF {chrom}:{position} vs map {map_chrom}:{map_bp}"
                )
            if previous_map_bp is not None and map_bp <= previous_map_bp:
                raise Refusal(f"map bp positions are not strictly increasing at {map_bp}: {map_path}")
            if previous_map_cm is not None and cm < previous_map_cm:
                raise Refusal(f"map cM values decrease at {map_bp}: {map_path}")
            previous_map_bp = map_bp
            previous_map_cm = cm

            missing, called, _alt, maf = _site_stats(genotypes)
            for index, gt in enumerate(genotypes):
                if gt == "./.":
                    sample_missing[index] += 1
            site_missing_values.append(missing / len(ids))
            maf_values.append(math.nan if maf is None else maf)
            missing_cells += missing
            known_cells += called
            if not first_marker:
                first_marker = row[:5]
            last_marker = row[:5]
            sites += 1
        if next(map_iter, None) is not None:
            raise Refusal(f"map has more rows than VCF: {map_path}")
        if sites == 0:
            raise Refusal(f"VCF has no records: {vcf_path}")
    finally:
        reader.close()
        close_map = getattr(map_iter, "close", None)
        if close_map is not None:
            close_map()

    sample_missing_fraction = [count / sites for count in sample_missing]
    site_tail_count = max(1, math.ceil(0.10 * sites))
    site_tail_indices = sorted(
        range(sites), key=lambda index: (-site_missing_values[index], index)
    )[:site_tail_count]
    site_tail_flags = bytearray(sites)
    for index in site_tail_indices:
        site_tail_flags[index] = 1
    finite_maf_indices = [
        index for index, value in enumerate(maf_values) if math.isfinite(value)
    ]
    maf_tail_count = (
        max(1, math.ceil(0.10 * len(finite_maf_indices))) if finite_maf_indices else 0
    )
    maf_tail_indices = sorted(
        finite_maf_indices, key=lambda index: (maf_values[index], index)
    )[:maf_tail_count]
    maf_tail_flags = bytearray(sites)
    for index in maf_tail_indices:
        maf_tail_flags[index] = 1
    ids_sha256 = sha256_file(ids_path)
    vcf_sha256 = sha256_file(vcf_path)
    map_sha256 = sha256_file(map_path)
    marker = _inspect_h1964_manifest(
        run_root,
        chrom,
        ids_path,
        expected_samples,
        sites,
        ids_sha256,
        vcf_sha256,
        map_sha256,
    )
    return InputInfo(
        run_root=run_root,
        chrom=chrom,
        ids_path=ids_path,
        vcf_path=vcf_path,
        map_path=map_path,
        ids=ids,
        sites=sites,
        missing_cells=missing_cells,
        known_cells=known_cells,
        ids_sha256=ids_sha256,
        vcf_sha256=vcf_sha256,
        map_sha256=map_sha256,
        marker_manifest_path=marker["manifest_path"],
        marker_manifest_sha256=marker["manifest_sha256"],
        marker_source_map_sha256=marker["source_map_sha256"],
        marker_resolution_path=marker["resolution_path"],
        marker_resolution_sha256=marker["resolution_sha256"],
        marker_holes_path=marker["holes_path"],
        marker_holes_sha256=marker["holes_sha256"],
        marker_bed_source=marker["bed_source"],
        sample_missing_fraction=sample_missing_fraction,
        site_missing_tail_flags=site_tail_flags,
        maf_tail_flags=maf_tail_flags,
        site_missing_tail_threshold=(
            min(site_missing_values[index] for index in site_tail_indices)
            if site_tail_indices
            else None
        ),
        maf_tail_threshold=(
            max(maf_values[index] for index in maf_tail_indices) if maf_tail_indices else None
        ),
        first_marker=first_marker,
        last_marker=last_marker,
    )


def _mask_from_prefix(prefix: bytes, sample: bytes) -> bool:
    digest = hashlib.sha256(prefix + sample).digest()
    return int.from_bytes(digest[:8], "big") % 100 < MASK_PERCENT


def mask_decision(seed: int, chrom: str, pos: str, marker_id: str, sample: str) -> bool:
    prefix = f"{seed}:{chrom}:{pos}:{marker_id}:".encode()
    return _mask_from_prefix(prefix, sample.encode())


def create_mask(info: InputInfo, out: dict[str, Path], seed: int) -> dict[str, int]:
    masked_path = out["masked_vcf"]
    truth_path = out["truth"]
    if masked_path.exists() or masked_path.is_symlink():
        raise FileExistsError(f"masked VCF already exists: {masked_path}")
    if truth_path.exists() or truth_path.is_symlink():
        raise FileExistsError(f"truth TSV already exists: {truth_path}")
    counts = {"sites": 0, "observed": 0, "original_missing": 0, "masked": 0}
    sample_bytes = [sample.encode() for sample in info.ids]
    sample_fraction = info.sample_missing_fraction
    n = len(info.ids)
    reader = VcfReader(info.vcf_path)
    try:
        with gzip.open(masked_path, "xt", encoding="utf-8", newline="") as masked_handle:
            with truth_path.open("x", encoding="utf-8", newline="") as truth_handle:
                writer = csv.writer(truth_handle, delimiter="\t", lineterminator="\n")
                writer.writerow(TRUTH_HEADER)
                for line in reader.header_lines:
                    if line.startswith("##chrSet="):
                        continue
                    masked_handle.write(line)
                for row in reader:
                    if len(row) != 9 + n or row[8] != "GT":
                        raise Refusal(f"mask reader lost the validated VCF shape at {row[:3]}")
                    missing = 0
                    called = 0
                    alt = 0
                    for gt in row[9:]:
                        if gt == "./.":
                            missing += 1
                        elif gt == "0/0":
                            called += 1
                        elif gt == "1/1":
                            called += 1
                            alt += 2
                        elif gt in ("0/1", "1/0"):
                            called += 1
                            alt += 1
                        else:
                            raise Refusal(f"unexpected genotype while masking: {gt}")
                    site_missing_fraction = missing / n
                    maf = None if called == 0 else min(alt, 2 * called - alt) / (2 * called)
                    site_bin = _missing_bin(site_missing_fraction)
                    maf_bin = _maf_bin(maf)
                    masked_row = row[:]
                    masked_row[7] = "."  # Never expose source INFO summaries in masked input.
                    prefix = f"{seed}:{row[0]}:{row[1]}:{row[2]}:".encode()
                    for index, gt in enumerate(row[9:]):
                        if gt == "./.":
                            counts["original_missing"] += 1
                            continue
                        counts["observed"] += 1
                        if _mask_from_prefix(prefix, sample_bytes[index]):
                            masked_row[9 + index] = "./."
                            writer.writerow(
                                [
                                    row[0],
                                    row[1],
                                    row[2],
                                    info.ids[index],
                                    gt,
                                    f"{site_missing_fraction:.6f}",
                                    f"{sample_fraction[index]:.6f}",
                                    "NA" if maf is None else f"{maf:.6f}",
                                    maf_bin,
                                    site_bin,
                                    _missing_bin(sample_fraction[index]),
                                ]
                            )
                            counts["masked"] += 1
                    masked_handle.write("\t".join(masked_row) + "\n")
                    counts["sites"] += 1
    finally:
        reader.close()
    return counts


def beagle_argv(
    java: Path,
    jar: Path,
    input_vcf: Path,
    map_path: Path,
    prefix: Path,
    seed: int,
) -> list[str]:
    return [
        str(java),
        f"-Xmx{HEAP_GIB}g",
        f"-XX:ActiveProcessorCount={THREADS}",
        "-jar",
        str(jar),
        f"gt={input_vcf}",
        f"map={map_path}",
        f"out={prefix}",
        f"seed={seed}",
        f"nthreads={THREADS}",
    ]


def _argv_sha256(argv: Sequence[str]) -> str:
    return hashlib.sha256("\0".join(argv).encode()).hexdigest()


def run_beagle(
    argv: Sequence[str], stdout_log: Path, timeout_seconds: int
) -> dict[str, Any]:
    stdout_log = Path(stdout_log)
    if stdout_log.exists() or stdout_log.is_symlink():
        raise FileExistsError(f"Beagle stdout log already exists: {stdout_log}")
    argv = [str(value) for value in argv]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    started_at = _utcnow()
    process: subprocess.Popen | None = None
    start_error: str | None = None
    returncode: int | None = None
    timed_out = False
    with stdout_log.open("x", encoding="utf-8") as log:
        try:
            process = subprocess.Popen(
                argv,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True,
            )
        except OSError as exc:
            start_error = str(exc)
        if process is not None:
            try:
                returncode = process.wait(timeout=timeout_seconds)
            except subprocess.TimeoutExpired:
                timed_out = True
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    returncode = process.wait(timeout=KILL_GRACE_SECONDS)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    returncode = process.wait()
    elapsed = time.monotonic() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {
        "argv": argv,
        "argv_sha256": _argv_sha256(argv),
        "started_at_utc": started_at,
        "finished_at_utc": _utcnow(),
        "returncode": returncode,
        "timed_out": timed_out,
        "start_error": start_error,
        "elapsed_seconds": elapsed,
        "user_seconds": after.ru_utime - before.ru_utime,
        "system_seconds": after.ru_stime - before.ru_stime,
        "observed_max_rss_kb": after.ru_maxrss,
        "stdout_log": str(stdout_log),
        "timeout_seconds": timeout_seconds,
    }


def _check(name: str, passed: bool, detail: str | None = None, **counts: Any) -> dict[str, Any]:
    check: dict[str, Any] = {"name": name, "passed": bool(passed)}
    if detail:
        check["detail"] = detail
    if counts:
        check["counts"] = counts
    return check


def _file_status(path: Path) -> tuple[bool, str]:
    try:
        if path.is_symlink():
            return False, "symlink"
        if not path.exists():
            return False, "missing"
        if os.path.realpath(path) != str(path):
            return False, "path traverses a symlink"
        status = path.stat()
        if not stat.S_ISREG(status.st_mode):
            return False, "not a regular file"
        if _foreign_owner(status, path):
            return False, "not owned by current user"
        return True, ""
    except OSError as exc:
        return False, str(exc)


def _beagle_checks(
    beagle: dict[str, Any],
    expected_vcf: Path,
    expected_log: Path,
    expected_stdout: Path,
) -> list[dict[str, Any]]:
    exit_ok = (
        beagle.get("returncode") == 0
        and not beagle.get("timed_out")
        and beagle.get("start_error") is None
    )
    vcf_ok, vcf_detail = _file_status(expected_vcf)
    log_ok, log_detail = _file_status(expected_log)
    stdout_ok, stdout_detail = _file_status(expected_stdout)
    return [
        _check(
            "beagle_exit_zero",
            exit_ok,
            "timed out" if beagle.get("timed_out") else beagle.get("start_error"),
            returncode=beagle.get("returncode"),
            timed_out=beagle.get("timed_out"),
        ),
        _check("beagle_output_present", vcf_ok, vcf_detail or None, path=str(expected_vcf)),
        _check("beagle_log_present", log_ok, log_detail or None, path=str(expected_log)),
        _check(
            "beagle_stdout_log_present",
            stdout_ok,
            stdout_detail or None,
            path=str(expected_stdout),
        ),
    ]


def _finalize_verification(
    chrom: str,
    mode: str,
    checks: list[dict[str, Any]],
    counts: dict[str, Any],
    seed: int | None = None,
) -> dict[str, Any]:
    failed = [check["name"] for check in checks if not check["passed"]]
    verification: dict[str, Any] = {
        "schema": "lr1964_phase_verification_v1",
        "task": "PH1964",
        "chrom": chrom,
        "mode": mode,
        "checks": checks,
        "failed": failed,
        "passed": not failed,
        "counts": counts,
        "notes": [
            "All genotype comparisons are unordered (allele dosage); phase orientation and switch accuracy are not assessed.",
            "Input sample order is lr.ids order and must equal the input VCF header order; output must preserve it.",
            "nonref_recall is carrier/cell-level recall (truth genotype has >=1 ALT); alt_allele_recall is alt-copy recovery min(truth_alt, predicted_alt)/truth_alt.",
            "A failed check is reported in failed[]; no failed output is accepted as production.",
        ],
    }
    if mode == "mask":
        verification["mask_definition"] = {
            "seed": seed,
            "percent": MASK_PERCENT,
            "draw": "SHA256(seed:chrom:pos:id:sample), first 64 bits modulo 100 < 2, known GT only",
            "scored_truth": "masked known GTs; original missing GTs are not truth for masking",
            "not_phase_validation": True,
            "not_production": True,
        }
    return verification


def _wilson(success: int, total: int) -> tuple[float, float] | None:
    if not total:
        return None
    z = 1.959963984540054
    p = success / total
    denominator = 1 + z * z / total
    centre = (p + z * z / (2 * total)) / denominator
    delta = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / denominator
    return centre - delta, centre + delta


def _score_rows(chrom: str, groups: dict[tuple[str, str], list[int]]) -> list[list[Any]]:
    def order_key(key: tuple[str, str]) -> tuple[int, int, str]:
        dimension, label = key
        dim_index = DIMENSION_ORDER.index(dimension) if dimension in DIMENSION_ORDER else len(DIMENSION_ORDER)
        labels = LABEL_ORDER.get(dimension, [])
        label_index = labels.index(label) if label in labels else len(labels)
        return dim_index, label_index, label

    rows: list[list[Any]] = []
    for key in sorted(groups, key=order_key):
        dimension, label = key
        (
            masked,
            scorable,
            concordant,
            nonref_truth,
            nonref_called,
            het_truth,
            het_called,
            pred_het,
            alt_truth,
            alt_recovered,
        ) = groups[key]
        interval = _wilson(concordant, scorable)
        rows.append(
            [
                chrom,
                dimension,
                label,
                masked,
                scorable,
                concordant,
                "" if not scorable else f"{concordant / scorable:.6f}",
                nonref_truth,
                nonref_called,
                "" if not nonref_truth else f"{nonref_called / nonref_truth:.6f}",
                alt_truth,
                alt_recovered,
                "" if not alt_truth else f"{alt_recovered / alt_truth:.6f}",
                het_truth,
                het_called,
                "" if not het_truth else f"{het_called / het_truth:.6f}",
                pred_het,
                "" if not scorable else f"{pred_het / scorable:.6f}",
                "" if not masked else f"{het_truth / masked:.6f}",
                "" if interval is None else f"{interval[0]:.6f}",
                "" if interval is None else f"{interval[1]:.6f}",
            ]
        )
    return rows


def _write_tsv_exclusive(path: Path, header: Sequence[str], rows: Sequence[Sequence[Any]]) -> None:
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _write_json_exclusive(path: Path, payload: dict[str, Any]) -> None:
    with path.open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")


def verify_mask(
    info: InputInfo,
    out: dict[str, Path],
    mask_counts: dict[str, int],
    beagle: dict[str, Any],
    seed: int,
) -> tuple[list[dict[str, Any]], list[list[Any]], dict[str, Any]]:
    checks = _beagle_checks(beagle, out["vcf"], out["log"], out["stdout"])
    checks.extend(
        [
            _check(
                "output_path_rule",
                out["vcf"].parent == info.run_root / "mask_v1" / info.chrom
                and info.run_root / "phase_v1" not in out["vcf"].parents,
                "mask output must stay under mask_v1 and never phase_v1",
                path=str(out["vcf"]),
            ),
            _check("map_identity_order", True, "validated by inspect_inputs", rows=info.sites),
            _check(
                "h1964_manifest_contract",
                True,
                "H1964 manifest status, real VCF/map, LR ID provenance, BIM/BED routing, "
                "and resolution/holes SHAs validated by inspect_inputs",
                marker_manifest_sha256=info.marker_manifest_sha256,
                source_map_sha256=info.marker_source_map_sha256,
                resolution_sha256=info.marker_resolution_sha256,
                holes_sha256=info.marker_holes_sha256,
                bed_source=info.marker_bed_source,
            ),
        ]
    )
    for role, path in (
        ("masked_vcf", out["masked_vcf"]),
        ("truth_tsv", out["truth"]),
        ("beagle_vcf", out["vcf"]),
        ("beagle_log", out["log"]),
        ("beagle_stdout_log", out["stdout"]),
    ):
        ok, detail = _file_status(path)
        checks.append(_check("output_file:" + role, ok, detail or None, path=str(path)))

    counters: dict[str, Any] = {
        "sites_compared": 0,
        "masked_cells": 0,
        "known_unmasked_cells": 0,
        "known_dosage_mismatches": 0,
        "fully_phased_violations": 0,
        "marker_mismatches": 0,
        "sample_order_ok": False,
        "truth_mismatches": 0,
        "truth_rows_seen": 0,
        "truth_extra_rows": 0,
        "masked_changed_known": 0,
        "masked_changed_missing": 0,
        "masked_format_bad": 0,
        "pred_format_bad": 0,
        "record_count_mismatch": False,
        "stream_complete": False,
    }
    groups: dict[tuple[str, str], list[int]] = collections.defaultdict(
        lambda: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    )
    n = len(info.ids)
    original = masked = predicted = None
    truth_handle = None
    try:
        original = VcfReader(info.vcf_path)
        masked = VcfReader(out["masked_vcf"])
        predicted = VcfReader(out["vcf"])
        sample_order_ok = (
            original.samples == info.ids
            and masked.samples == info.ids
            and predicted.samples == info.ids
        )
        counters["sample_order_ok"] = sample_order_ok
        checks.append(
            _check(
                "sample_order",
                sample_order_ok,
                "input, masked and output VCF sample order must equal lr.ids order",
            )
        )
        checks.append(
            _check(
                "sample_count",
                all(reader.samples is not None and len(reader.samples) == n for reader in (original, masked, predicted)),
                "all VCFs must carry the full cohort",
                expected=n,
            )
        )
        truth_handle = out["truth"].open("rt", encoding="utf-8", newline="")
        truth_reader = csv.reader(truth_handle, delimiter="\t")
        truth_header = next(truth_reader, None)
        truth_header_ok = truth_header == TRUTH_HEADER
        checks.append(
            _check("mask_truth_header", truth_header_ok, "truth TSV header must exact-match")
        )
        truth_row = next(truth_reader, None)
        original_iter = iter(original)
        masked_iter = iter(masked)
        predicted_iter = iter(predicted)
        while True:
            original_row = next(original_iter, None)
            masked_row = next(masked_iter, None)
            predicted_row = next(predicted_iter, None)
            if original_row is None and masked_row is None and predicted_row is None:
                counters["stream_complete"] = True
                break
            if original_row is None or masked_row is None or predicted_row is None:
                counters["record_count_mismatch"] = True
                break
            if (
                len(original_row) != 9 + n
                or len(masked_row) != 9 + n
                or len(predicted_row) != 9 + n
            ):
                counters["record_count_mismatch"] = True
                break
            site_index = counters["sites_compared"]
            counters["sites_compared"] += 1
            if masked_row[:5] != original_row[:5] or predicted_row[:5] != original_row[:5]:
                counters["marker_mismatches"] += 1
            if masked_row[8] != "GT":
                counters["masked_format_bad"] += 1
            if predicted_row[8].split(":")[0] != "GT":
                counters["pred_format_bad"] += 1
            missing, called, _alt, maf = _site_stats(original_row[9:])
            site_missing_fraction = missing / n
            site_bin = _missing_bin(site_missing_fraction)
            maf_bin = _maf_bin(maf)
            high_missing_tail = bool(info.site_missing_tail_flags[site_index])
            low_maf_tail = bool(info.maf_tail_flags[site_index])
            for index in range(n):
                original_gt = original_row[9 + index]
                masked_gt = masked_row[9 + index]
                predicted_gt = predicted_row[9 + index].split(":")[0]
                sample = info.ids[index]
                sample_missing_fraction = info.sample_missing_fraction[index]
                is_masked = False
                if original_gt == "./.":
                    if masked_gt != "./.":
                        counters["masked_changed_missing"] += 1
                elif masked_gt == "./.":
                    is_masked = True
                    counters["masked_cells"] += 1
                elif masked_gt == original_gt:
                    counters["known_unmasked_cells"] += 1
                else:
                    counters["masked_changed_known"] += 1

                phased = bool(re.fullmatch(r"[01]\|[01]", predicted_gt))
                if not phased:
                    counters["fully_phased_violations"] += 1
                    predicted_unordered = None
                elif predicted_gt == "0|0":
                    predicted_unordered = "0/0"
                elif predicted_gt == "1|1":
                    predicted_unordered = "1/1"
                else:
                    predicted_unordered = "0/1"

                if original_gt != "./." and not is_masked and masked_gt == original_gt:
                    truth_unordered = _truth_gt(original_gt)
                    if predicted_unordered is None or predicted_unordered != truth_unordered:
                        counters["known_dosage_mismatches"] += 1

                if is_masked:
                    truth_unordered = _truth_gt(original_gt)
                    truth_match = False
                    if truth_row is not None:
                        truth_match = (
                            truth_row[:5] == [original_row[0], original_row[1], original_row[2], sample, original_gt]
                            and truth_row[5] == f"{site_missing_fraction:.6f}"
                            and truth_row[6] == f"{sample_missing_fraction:.6f}"
                            and truth_row[7] == ("NA" if maf is None else f"{maf:.6f}")
                            and truth_row[8] == maf_bin
                            and truth_row[9] == site_bin
                            and truth_row[10] == _missing_bin(sample_missing_fraction)
                        )
                        truth_row = next(truth_reader, None)
                        counters["truth_rows_seen"] += 1
                    if not truth_match:
                        counters["truth_mismatches"] += 1
                    alt_copies = {"0/0": 0, "0/1": 1, "1/1": 2}
                    truth_alt = alt_copies[truth_unordered]
                    predicted_alt = 0 if predicted_unordered is None else alt_copies[predicted_unordered]
                    deltas = [
                        1,
                        int(predicted_unordered is not None),
                        int(predicted_unordered is not None and predicted_unordered == truth_unordered),
                        int(truth_unordered != "0/0"),
                        int(truth_unordered != "0/0" and predicted_unordered is not None and predicted_unordered != "0/0"),
                        int(truth_unordered == "0/1"),
                        int(truth_unordered == "0/1" and predicted_unordered == "0/1"),
                        int(predicted_unordered == "0/1"),
                        truth_alt,
                        min(truth_alt, predicted_alt),
                    ]
                    keys = [
                        ("overall", "ALL"),
                        ("truth_genotype", truth_unordered),
                        ("site_missing", site_bin),
                        ("sample_missing", _missing_bin(sample_missing_fraction)),
                        ("maf", maf_bin),
                    ]
                    if high_missing_tail:
                        keys.append(("quality_tail", "high_site_missing_decile"))
                    if low_maf_tail:
                        keys.append(("quality_tail", "low_maf_decile"))
                    for key in keys:
                        values = groups[key]
                        for position in range(10):
                            values[position] += deltas[position]
        checks.append(
            _check(
                "verification_stream_complete",
                counters["stream_complete"],
                "all original, masked and predicted records and truth rows must be consumed together",
            )
        )
        if counters["stream_complete"]:
            counters["truth_extra_rows"] = int(truth_row is not None)
            try:
                extra = next(truth_reader, None)
            except StopIteration:
                extra = None
            if extra is not None:
                counters["truth_extra_rows"] += 1
        else:
            counters["truth_extra_rows"] = int(truth_row is not None)
        checks.extend(
            [
                _check(
                    "marker_identity_order",
                    counters["stream_complete"]
                    and counters["sites_compared"] == info.sites
                    and counters["marker_mismatches"] == 0
                    and counters["masked_format_bad"] == 0
                    and counters["pred_format_bad"] == 0,
                    "output and masked marker identity/order must equal the input VCF",
                    sites=counters["sites_compared"],
                    marker_mismatches=counters["marker_mismatches"],
                    masked_format_bad=counters["masked_format_bad"],
                    predicted_format_bad=counters["pred_format_bad"],
                ),
                _check(
                    "fully_phased_no_missing",
                    counters["fully_phased_violations"] == 0,
                    "every predicted GT must match [01]|[01]",
                    violations=counters["fully_phased_violations"],
                ),
                _check(
                    "known_site_dosage_concordance",
                    counters["known_unmasked_cells"] > 0
                    and counters["known_dosage_mismatches"] == 0,
                    "unmasked originally known GTs must keep the same unordered genotype",
                    known_unmasked_cells=counters["known_unmasked_cells"],
                    mismatches=counters["known_dosage_mismatches"],
                ),
                _check(
                    "mask_input_integrity",
                    counters["masked_format_bad"] == 0
                    and counters["masked_changed_known"] == 0
                    and counters["masked_changed_missing"] == 0
                    and counters["stream_complete"],
                    "masking may only replace originally known GTs with ./. and leave other cells unchanged",
                    changed_known=counters["masked_changed_known"],
                    changed_missing=counters["masked_changed_missing"],
                    masked_format_bad=counters["masked_format_bad"],
                ),
                _check(
                    "mask_truth_integrity",
                    truth_header_ok
                    and counters["truth_mismatches"] == 0
                    and counters["truth_rows_seen"] == counters["masked_cells"]
                    and counters["truth_extra_rows"] == 0
                    and counters["masked_cells"] == mask_counts["masked"],
                    "truth TSV must enumerate every and only masked known GTs in stream order",
                    masked_cells=counters["masked_cells"],
                    truth_rows_seen=counters["truth_rows_seen"],
                    mismatches=counters["truth_mismatches"],
                    extra_rows=counters["truth_extra_rows"],
                    created_masked=mask_counts["masked"],
                ),
            ]
        )
    except Exception as exc:
        checks.append(_check("verification_readable", False, str(exc)))
    finally:
        for reader in (original, masked, predicted):
            if reader is not None:
                reader.close()
        if truth_handle is not None:
            truth_handle.close()
    return checks, _score_rows(info.chrom, groups), counters


def verify_full(
    info: InputInfo,
    out: dict[str, Path],
    beagle: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    checks = _beagle_checks(beagle, out["vcf"], out["log"], out["stdout"])
    checks.extend(
        [
            _check(
                "output_path_rule",
                out["vcf"] == info.run_root / "phase_v1" / info.chrom / "lr.vcf.gz",
                "full mode must write the production phase_v1/<chrom>/lr.vcf.gz path",
                path=str(out["vcf"]),
            ),
            _check("map_identity_order", True, "validated by inspect_inputs", rows=info.sites),
            _check(
                "h1964_manifest_contract",
                True,
                "H1964 manifest status, real VCF/map, LR ID provenance, BIM/BED routing, "
                "and resolution/holes SHAs validated by inspect_inputs",
                marker_manifest_sha256=info.marker_manifest_sha256,
                source_map_sha256=info.marker_source_map_sha256,
                resolution_sha256=info.marker_resolution_sha256,
                holes_sha256=info.marker_holes_sha256,
                bed_source=info.marker_bed_source,
            ),
        ]
    )
    for role, path in (
        ("beagle_vcf", out["vcf"]),
        ("beagle_log", out["log"]),
        ("beagle_stdout_log", out["stdout"]),
    ):
        ok, detail = _file_status(path)
        checks.append(_check("output_file:" + role, ok, detail or None, path=str(path)))

    counters: dict[str, Any] = {
        "sites_compared": 0,
        "cells_checked": 0,
        "known_cells_checked": 0,
        "known_dosage_mismatches": 0,
        "fully_phased_violations": 0,
        "marker_mismatches": 0,
        "sample_order_ok": False,
        "record_count_mismatch": False,
        "stream_complete": False,
    }
    n = len(info.ids)
    original = predicted = None
    try:
        original = VcfReader(info.vcf_path)
        predicted = VcfReader(out["vcf"])
        sample_order_ok = original.samples == info.ids and predicted.samples == info.ids
        counters["sample_order_ok"] = sample_order_ok
        checks.append(
            _check(
                "sample_order",
                sample_order_ok,
                "input and output VCF sample order must equal lr.ids order",
            )
        )
        checks.append(
            _check(
                "sample_count",
                all(reader.samples is not None and len(reader.samples) == n for reader in (original, predicted)),
                "both VCFs must carry the full cohort",
                expected=n,
            )
        )
        original_iter = iter(original)
        predicted_iter = iter(predicted)
        while True:
            original_row = next(original_iter, None)
            predicted_row = next(predicted_iter, None)
            if original_row is None and predicted_row is None:
                counters["stream_complete"] = True
                break
            if original_row is None or predicted_row is None:
                counters["record_count_mismatch"] = True
                break
            if len(original_row) != 9 + n or len(predicted_row) != 9 + n:
                counters["record_count_mismatch"] = True
                break
            counters["sites_compared"] += 1
            if predicted_row[:5] != original_row[:5]:
                counters["marker_mismatches"] += 1
            if predicted_row[8].split(":")[0] != "GT":
                counters["record_count_mismatch"] = True
            for index in range(n):
                original_gt = original_row[9 + index]
                predicted_gt = predicted_row[9 + index].split(":")[0]
                counters["cells_checked"] += 1
                if not re.fullmatch(r"[01]\|[01]", predicted_gt):
                    counters["fully_phased_violations"] += 1
                    predicted_unordered = None
                else:
                    if predicted_gt == "0|0":
                        predicted_unordered = "0/0"
                    elif predicted_gt == "1|1":
                        predicted_unordered = "1/1"
                    else:
                        predicted_unordered = "0/1"
                if original_gt != "./.":
                    counters["known_cells_checked"] += 1
                    if predicted_unordered is None or predicted_unordered != _truth_gt(original_gt):
                        counters["known_dosage_mismatches"] += 1
        checks.extend(
            [
                _check(
                    "verification_stream_complete",
                    counters["stream_complete"],
                    "original and predicted VCF record streams must end together",
                ),
                _check(
                    "marker_identity_order",
                    counters["stream_complete"]
                    and counters["sites_compared"] == info.sites
                    and counters["marker_mismatches"] == 0
                    and not counters["record_count_mismatch"],
                    "output marker identity/order must equal the input VCF",
                    sites=counters["sites_compared"],
                    marker_mismatches=counters["marker_mismatches"],
                ),
                _check(
                    "fully_phased_no_missing",
                    counters["fully_phased_violations"] == 0 and counters["cells_checked"] > 0,
                    "every predicted GT must match [01]|[01]",
                    violations=counters["fully_phased_violations"],
                    cells=counters["cells_checked"],
                ),
                _check(
                    "known_site_dosage_concordance",
                    counters["known_cells_checked"] > 0
                    and counters["known_dosage_mismatches"] == 0,
                    "originally known GTs must keep the same unordered genotype",
                    known_cells=counters["known_cells_checked"],
                    mismatches=counters["known_dosage_mismatches"],
                ),
            ]
        )
    except Exception as exc:
        checks.append(_check("verification_readable", False, str(exc)))
    finally:
        for reader in (original, predicted):
            if reader is not None:
                reader.close()
    return checks, counters


def _prepare_new_chrom_dir(run_root: Path, top_name: str, chrom: str) -> Path:
    top = run_root / top_name
    if top.is_symlink():
        raise Refusal(f"output root is a symlink: {top}")
    if top.exists():
        if os.path.realpath(top) != str(top):
            raise Refusal(f"output root traverses a symlink: {top}")
        status = top.stat()
        if not stat.S_ISDIR(status.st_mode):
            raise Refusal(f"output root is not a directory: {top}")
        if _foreign_owner(status, top):
            raise Refusal(f"output root is not owned by the current user: {top}")
    else:
        top.mkdir()
        status = top.stat()
        if not stat.S_ISDIR(status.st_mode) or _foreign_owner(status, top):
            raise Refusal(f"new output root is not a current-user directory: {top}")
    target = top / chrom
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"exclusive output directory already exists: {target}")
    target.mkdir()
    if target.is_symlink() or os.path.realpath(target) != str(target):
        raise Refusal(f"new output directory is not a real path: {target}")
    if _foreign_owner(target.stat(), target):
        raise Refusal(f"new output directory is not owned by the current user: {target}")
    return target


def _resource_report(beagle: dict[str, Any], stdout_prefix: Path) -> dict[str, Any]:
    argv = beagle.get("argv", [])
    sha = _argv_sha256(argv) if argv else None
    return {
        "threads": THREADS,
        "heap_gib": HEAP_GIB,
        "timeout_seconds": beagle.get("timeout_seconds"),
        "kill_grace_seconds": KILL_GRACE_SECONDS,
        "timeout_scope": "Beagle child and descendants in its new process session",
        "command_sha256": sha,
        "heap_flag_present": f"-Xmx{HEAP_GIB}g" in argv,
        "active_processor_count_flag_present": f"-XX:ActiveProcessorCount={THREADS}" in argv,
        "beagle_nthreads_flag_present": f"nthreads={THREADS}" in argv,
        "observed_elapsed_seconds": beagle.get("elapsed_seconds"),
        "observed_user_seconds": beagle.get("user_seconds"),
        "observed_system_seconds": beagle.get("system_seconds"),
        "observed_max_rss_kb": beagle.get("observed_max_rss_kb"),
        "observed_max_rss_gib": None
        if beagle.get("observed_max_rss_kb") is None
        else beagle["observed_max_rss_kb"] / (1024 * 1024),
        "timed_out": beagle.get("timed_out"),
        "returncode": beagle.get("returncode"),
    }


def _manifest(
    info: InputInfo,
    out: dict[str, Path],
    mode: str,
    seed: int,
    beagle: dict[str, Any],
    verification: dict[str, Any],
    mask_counts: dict[str, int] | None,
    toolchain: dict[str, Any],
    status: str,
) -> dict[str, Any]:
    outputs: dict[str, Any] = {}
    roles = {
        "mask": (
            "masked_vcf",
            "truth",
            "vcf",
            "log",
            "stdout",
            "scores",
            "verification",
        ),
        "full": ("vcf", "log", "stdout", "verification"),
    }[mode]
    for role in roles:
        path = out.get(role)
        if path is None:
            continue
        ok, _detail = _file_status(path)
        outputs[role] = {
            "path": str(path),
            "exists": ok,
            "bytes": path.stat().st_size if ok else None,
            "sha256": sha256_file(path) if ok else None,
        }
    manifest: dict[str, Any] = {
        "schema": "lr1964_phase_manifest_v1",
        "task": "PH1964",
        "status": status,
        "mode": mode,
        "chrom": info.chrom,
        "run_root": str(info.run_root),
        "toolchain": toolchain,
        "inputs": {
            "ids": {
                "path": str(info.ids_path),
                "sha256": info.ids_sha256,
                "samples": len(info.ids),
            },
            "vcf": {
                "path": str(info.vcf_path),
                "sha256": info.vcf_sha256,
                "sites": info.sites,
                "known_cells": info.known_cells,
                "missing_cells": info.missing_cells,
                "first_marker": info.first_marker,
                "last_marker": info.last_marker,
            },
            "map": {
                "path": str(info.map_path),
                "sha256": info.map_sha256,
                "rows": info.sites,
                "site_missing_tail_sites": sum(info.site_missing_tail_flags),
                "maf_tail_sites": sum(info.maf_tail_flags),
                "site_missing_tail_threshold": info.site_missing_tail_threshold,
                "maf_tail_threshold": info.maf_tail_threshold,
                "quality_tail_definition": "exactly ceil(10%) of sites: highest original site missing fraction and lowest finite MAF, ties broken by marker order",
            },
        },
        "h1964": {
            "manifest": {
                "path": str(info.marker_manifest_path),
                "sha256": info.marker_manifest_sha256,
            },
            "source_map": {"sha256": info.marker_source_map_sha256},
            "bed_source": info.marker_bed_source,
            "lr.resolution.tsv": {
                "path": str(info.marker_resolution_path),
                "sha256": info.marker_resolution_sha256,
            },
            "lr.holes.tsv": {
                "path": str(info.marker_holes_path),
                "sha256": info.marker_holes_sha256,
            },
        },
        "outputs": outputs,
        "beagle": beagle,
        "resources": _resource_report(beagle, out["stdout"]),
        "verification": {
            "path": str(out["verification"]),
            "passed": verification["passed"],
            "failed": verification["failed"],
        },
        "limits": [
            "Statistical phasing and imputation; unordered genotype checks do not validate phase orientation or switch accuracy.",
            "Mask mode is transductive and evaluates only recovered allele dosage, not phase correctness.",
            "Mask outputs are never production; full mode output is a candidate for all-sample hap-IBD and ChromoPainter only after verification.",
            "Full-mode acceptance is signaled only by phase_v1/<chrom>/ACCEPTED.json, written last after all checks pass; mask mode never writes a sentinel.",
        ],
    }
    if mode == "mask":
        manifest["mask"] = {
            "seed": seed,
            "percent": MASK_PERCENT,
            "threshold": "SHA256(seed:chrom:pos:id:sample), first 64 bits modulo 100 < 2, observed GT only",
            "counts": mask_counts,
            "not_production": True,
        }
    return manifest


def _accepted_sentinel(info: InputInfo, vcf_sha256: str) -> dict[str, str]:
    return {
        "status": "complete",
        "chrom": info.chrom,
        "vcf_sha256": vcf_sha256,
        "map_sha256": info.map_sha256,
        "ids_sha256": info.ids_sha256,
        "marker_manifest_sha256": info.marker_manifest_sha256,
    }


def _run_mode(
    run_root: Path,
    chrom: str,
    mode: str,
    java: Path,
    jar: Path,
    seed: int,
    timeout_seconds: int,
) -> dict[str, Any]:
    toolchain = _toolchain(java, jar)
    info = inspect_inputs(run_root, chrom)
    out = _output_paths(run_root, chrom, mode)
    _prepare_new_chrom_dir(run_root, out["top"].name, chrom)
    if not out["dir"].is_dir():
        raise Refusal(f"exclusive output directory was not created: {out['dir']}")
    if mode == "mask":
        mask_counts = create_mask(info, out, seed)
        input_vcf = out["masked_vcf"]
    else:
        mask_counts = None
        input_vcf = info.vcf_path
    argv = beagle_argv(java, jar, input_vcf, info.map_path, out["prefix"], seed)
    beagle = run_beagle(argv, out["stdout"], timeout_seconds)
    if mode == "mask":
        if (
            beagle.get("returncode") == 0
            and not beagle.get("timed_out")
            and beagle.get("start_error") is None
            and _file_status(out["vcf"])[0]
        ):
            checks, score_rows, counters = verify_mask(info, out, mask_counts, beagle, seed)
            _write_tsv_exclusive(out["scores"], SCORE_HEADER, score_rows)
        else:
            checks = _beagle_checks(beagle, out["vcf"], out["log"], out["stdout"])
            checks.append(_check("verification_skipped_beagle_failed", False, "Beagle did not produce a verifiable output"))
            counters = {"verification_skipped": True}
            score_rows = []
        verification = _finalize_verification(chrom, mode, checks, counters, seed)
        status = "complete" if verification["passed"] else "failed_verification"
        if beagle.get("returncode") != 0 or beagle.get("timed_out") or beagle.get("start_error"):
            status = "failed_beagle"
        verification = {**verification, "status": status}
        _write_json_exclusive(out["verification"], verification)
        manifest = _manifest(info, out, mode, seed, beagle, verification, mask_counts, toolchain, status)
        _write_json_exclusive(out["manifest"], manifest)
        return {"status": status, "verification": verification["failed"], "manifest": str(out["manifest"])}
    if (
        beagle.get("returncode") == 0
        and not beagle.get("timed_out")
        and beagle.get("start_error") is None
        and _file_status(out["vcf"])[0]
    ):
        checks, counters = verify_full(info, out, beagle)
    else:
        checks = _beagle_checks(beagle, out["vcf"], out["log"], out["stdout"])
        checks.append(_check("verification_skipped_beagle_failed", False, "Beagle did not produce a verifiable output"))
        counters = {"verification_skipped": True}
    verification = _finalize_verification(chrom, mode, checks, counters)
    status = "complete" if verification["passed"] else "failed_verification"
    if beagle.get("returncode") != 0 or beagle.get("timed_out") or beagle.get("start_error"):
        status = "failed_beagle"
    verification = {**verification, "status": status}
    _write_json_exclusive(out["verification"], verification)
    manifest = _manifest(info, out, mode, seed, beagle, verification, None, toolchain, status)
    _write_json_exclusive(out["manifest"], manifest)
    accepted_written = False
    if status == "complete" and verification["passed"]:
        accepted = _accepted_sentinel(info, sha256_file(out["vcf"]))
        _write_json_exclusive(out["accepted"], accepted)
        accepted_written = True
    result = {
        "status": status,
        "verification": verification["failed"],
        "manifest": str(out["manifest"]),
    }
    result["accepted"] = str(out["accepted"]) if accepted_written else None
    return result


def _dry_plan(
    run_root: Path,
    chroms: Sequence[str],
    java: Path,
    jar: Path,
    seed: int,
    timeout_seconds: int,
) -> dict[str, Any]:
    report: dict[str, Any] = {
        "schema": "lr1964_phase_dry_v1",
        "task": "PH1964",
        "mode": "dry",
        "run_root": str(run_root),
        "caller_invoked": False,
        "writes": [],
        "checks": [],
        "plans": [],
        "notes": [
            "read-only preflight; no Java/Beagle call and no file or directory is created",
            "real mask and full modes are independent and require --execute and exclusive absent output paths",
            "mask outputs are never production; full mode writes phase_v1/<chrom>/lr.vcf.gz",
            "full mode writes phase_v1/<chrom>/ACCEPTED.json last, only after all verification passes; mask mode never writes a sentinel",
        ],
    }
    try:
        root = verify_run_root(run_root)
        report["run_root_checks"] = {
            "passed": True,
            "real_path": str(root),
            "no_symlink": True,
            "owner_uid": os.getuid(),
        }
    except Exception as exc:
        report["checks"].append(_check("run_root", False, str(exc)))
        report["ready"] = False
        return report
    try:
        toolchain = _toolchain(java, jar)
        report["checks"].append(_check("toolchain", True, None, **toolchain))
    except Exception as exc:
        report["checks"].append(_check("toolchain", False, str(exc)))
        toolchain = None

    for chrom in chroms:
        plan: dict[str, Any] = {"chrom": chrom, "modes": {}}
        missing_inputs: list[str] = []
        expected_paths = _input_paths(root, chrom)
        for role in ("ids", "vcf", "map"):
            try:
                _check_input_file(root, expected_paths[role])
            except Exception as exc:
                missing_inputs.append(f"{role}: {exc}")
        if missing_inputs:
            info = None
            input_error = "; ".join(missing_inputs)
            input_summary = None
        else:
            try:
                info = inspect_inputs(root, chrom)
                input_error = None
                input_summary = {
                    "ids": {"path": str(info.ids_path), "sha256": info.ids_sha256, "samples": len(info.ids)},
                    "vcf": {
                        "path": str(info.vcf_path),
                        "sha256": info.vcf_sha256,
                        "sites": info.sites,
                        "known_cells": info.known_cells,
                        "missing_cells": info.missing_cells,
                    },
                    "map": {"path": str(info.map_path), "sha256": info.map_sha256, "rows": info.sites},
                    "h1964": {
                        "manifest": {
                            "path": str(info.marker_manifest_path),
                            "sha256": info.marker_manifest_sha256,
                        },
                        "source_map_sha256": info.marker_source_map_sha256,
                        "bed_source": info.marker_bed_source,
                        "lr.resolution.tsv": {
                            "path": str(info.marker_resolution_path),
                            "sha256": info.marker_resolution_sha256,
                        },
                        "lr.holes.tsv": {
                            "path": str(info.marker_holes_path),
                            "sha256": info.marker_holes_sha256,
                        },
                    },
                }
            except Exception as exc:
                info = None
                input_error = str(exc)
                input_summary = None
        plan["input"] = input_summary
        if input_error:
            plan["input_error"] = input_error
        for mode in ("mask", "full"):
            mode_plan: dict[str, Any] = {"mode": mode}
            failures: list[str] = []
            if input_error:
                failures.append(input_error)
            if toolchain is None:
                failures.append("toolchain check failed")
            out = _output_paths(root, chrom, mode)
            for path in (out["dir"],):
                if path.exists() or path.is_symlink():
                    failures.append(f"exclusive output path already exists: {path}")
            top = out["top"]
            if top.exists() or top.is_symlink():
                if top.is_symlink() or not top.is_dir() or os.path.realpath(top) != str(top) or _foreign_owner(top.stat(), top):
                    failures.append(f"output parent is not a verified current-user directory: {top}")
            if mode == "mask":
                command_input = out["masked_vcf"]
            else:
                command_input = _input_paths(root, chrom)["vcf"]
            mode_plan["output_dir"] = str(out["dir"])
            mode_plan["output_vcf"] = str(out["vcf"])
            if mode == "full":
                mode_plan["accepted_sentinel"] = str(out["accepted"])
            mode_plan["resource_limits"] = {
                "threads": THREADS,
                "heap_gib": HEAP_GIB,
                "timeout_seconds": timeout_seconds,
                "kill_grace_seconds": KILL_GRACE_SECONDS,
            }
            mode_plan["beagle_command"] = beagle_argv(
                java, jar, command_input, _input_paths(root, chrom)["map"], out["prefix"], seed
            )
            mode_plan["cli_command"] = [
                sys.executable,
                "-B",
                str(Path(__file__).resolve()),
                mode,
                "--run-root",
                str(root),
                "--chrom",
                chrom,
                "--execute",
            ]
            mode_plan["failed_checks"] = failures
            mode_plan["ready"] = not failures
            plan["modes"][mode] = mode_plan
        report["plans"].append(plan)
    report["ready"] = bool(report["plans"]) and all(
        mode_plan["ready"] for plan in report["plans"] for mode_plan in plan["modes"].values()
    )
    return report


def _common_parser(description: str) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--run-root", type=Path, default=ROOT, help="verified real run root")
    parser.add_argument("--java", type=Path, default=DEFAULT_JAVA, help="absolute java executable")
    parser.add_argument("--beagle-jar", type=Path, default=DEFAULT_BEAGLE_JAR, help="absolute official Beagle jar")
    parser.add_argument("--seed", type=int, default=SEED, help="fixed Beagle/mask seed")
    parser.add_argument(
        "--timeout-seconds",
        type=int,
        default=DEFAULT_TIMEOUT_SECONDS,
        help="Beagle and descendant timeout in seconds",
    )
    return parser


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    common = _common_parser(__doc__ or "")
    dry = sub.add_parser("dry", parents=[common], help="read-only input/toolchain preflight and planned commands")
    dry.add_argument(
        "--chrom",
        choices=CHROMS,
        action="append",
        help="chromosome to plan; may be repeated; default all 21",
    )
    mask = sub.add_parser("mask", parents=[common], help="2% deterministic mask, Beagle run and recovery scoring")
    mask.add_argument("--chrom", choices=CHROMS, required=True)
    mask.add_argument("--execute", action="store_true", help="required explicit gate before creating paths/running Beagle")
    full = sub.add_parser("full", parents=[common], help="raw LR Beagle run into production phase_v1/<chrom>/lr.vcf.gz")
    full.add_argument("--chrom", choices=CHROMS, required=True)
    full.add_argument("--execute", action="store_true", help="required explicit gate before creating paths/running Beagle")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.seed < 0:
        parser.error("--seed must be non-negative")
    if args.timeout_seconds <= 0:
        parser.error("--timeout-seconds must be positive")
    try:
        if args.command == "dry":
            chroms = args.chrom if args.chrom else list(CHROMS)
            report = _dry_plan(
                args.run_root,
                chroms,
                args.java,
                args.beagle_jar,
                args.seed,
                args.timeout_seconds,
            )
            print(json.dumps(report, indent=2, sort_keys=True))
            return 0 if report.get("ready") else 1
        if not args.execute:
            parser.error("--execute is required for mask/full")
        result = _run_mode(
            args.run_root,
            args.chrom,
            args.command,
            args.java,
            args.beagle_jar,
            args.seed,
            args.timeout_seconds,
        )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["status"] == "complete" else 1
    except SystemExit:
        raise
    except Exception as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
