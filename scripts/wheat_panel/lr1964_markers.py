#!/usr/bin/env python3
"""Build the LR-only 1,964-sample marker panel for one chromosome.

Inputs (all under --root, with a canonical chromosome name):
  bed_fix_v1/<chrom>/lr.{bed,bim,fam,log} for chr3A, chr3B, chr3D only
  bed_v1/<chrom>/lr.{bed,bim,fam,log} for all other chromosomes
  cohort_v1/lr.ids
  maps_v1/<chrom>.map

The misplaced chr3 batch (built with --geno 0.12) is never accepted: chr3A,
chr3B and chr3D are routed exclusively through bed_fix_v1, with no fallback.
Before processing, the adjacent lr.log is audited for an effective --geno
0.10 (numeric equivalents accepted), --maf 0.02, the exact LR keep path, the
requested chromosome and 1,964 samples, and a successful BED-writing run.

Actual missingness and MAF are recomputed from the BED for every input site;
any site with missing >10% or MAF <2% is fatal rather than silently filtered.
The separate het<=2% site rule remains a selection eligibility rule.

The BED/BIM pair is PLINK2 SNP-major, biallelic ACGT.  This module assumes
PLINK2's BIM allele columns A1=ALT and A2=REF, preserves that orientation in
the VCF (REF=A2, ALT=A1), and retains unphased/missing calls.  BED code 0 is
hom-A1 (ALT) -> GT 1/1, code 3 is hom-A2 (REF) -> GT 0/0.  No phasing or
imputation is performed here.  The selected marker set is the union of one
eligible SNP from each 0.005 cM bin and each 100 kb physical bin, restricted
to the span between the first and last map anchors.  Genetic positions are
linearly interpolated within anchors only; no extrapolation is performed.

Execute mode writes two mask sidecars beside the VCF/map.  lr.resolution.tsv
has one row per selected marker: a marker is high resolution at an original
map anchor, and otherwise low resolution only when its enclosing original
anchor interval is strictly >2 Mb in bp or strictly >2 cM.  lr.holes.tsv lists
adjacent selected-marker pairs whose bp gap or cM gap is strictly >2 Mb/>2 cM.
Equality at either threshold remains high resolution and is not a hole.  The
manifest records each sidecar's SHA-256 and byte count.  Dry-run computes both
sidecars in memory and reports their would-be hashes, but writes no files.

Memory use is bounded by a chunk of BED rows plus the selected-bin state.  The
BED is never loaded in full.  Output is written only after all validation and
selection completes; a pre-existing output directory is never overwritten.
"""

from __future__ import annotations

import argparse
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
from itertools import islice
from pathlib import Path
from typing import NamedTuple, Sequence

import numpy as np


DEFAULT_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
VALID_CHROMS = tuple(f"chr{i}{sg}" for i in range(1, 8) for sg in ("A", "B", "D"))
EXPECTED_SAMPLES = 1964
MIN_MAF = 0.02
MAX_MISSING = 0.10
MAX_HET = 0.02
EXPECTED_GENO = 0.10
EXPECTED_MAF = 0.02
BED_MAGIC = b"\x6c\x1b\x01"
FIXED_BED_CHROMS = frozenset({"chr3A", "chr3B", "chr3D"})
BED_SOURCE_DEFAULT = "bed_v1"
BED_SOURCE_FIXED = "bed_fix_v1"
CM_BIN = 0.005
PHYSICAL_BIN = 100_000
BLOCK_ROWS = 8192
CANDIDATE_EXAMPLES = 100
GT_TEXT = ("1/1", "./.", "0/1", "0/0")  # BED code -> GT (A1=ALT, A2=REF)
BIM_COLUMNS_MSG = "BIM must have six columns: chr id cM bp A1 A2"
GAP_BP_THRESHOLD = 2_000_000
GAP_CM_THRESHOLD = 2.0
MASK_RULE = (
    "resolution=high at original map anchors; otherwise low only when the "
    "enclosing original anchor gap is strictly >2 Mb in bp or strictly >2 cM. "
    "Holes are adjacent selected-marker gaps strictly >2 Mb or >2 cM; equality "
    "at either threshold is high resolution and not a hole."
)
RESOLUTION_HEADER = (
    "chrom",
    "bp",
    "cm",
    "resolution",
    "low_resolution",
    "at_anchor",
    "left_anchor_bp",
    "right_anchor_bp",
    "anchor_gap_bp",
    "anchor_gap_cm",
)
HOLES_HEADER = ("chrom", "start_bp", "end_bp", "delta_cm")
MASK_FILENAMES = ("lr.resolution.tsv", "lr.holes.tsv")

# H1964e: the following constants make the one-time H1964d recovery a closed
# allowlist.  They are not used by ordinary dry-run or fresh execute mode.
RECOVERY_ROOT = DEFAULT_ROOT
RECOVERY_CHROM = "chr6D"
RECOVERY_ORIGINAL_RUNNER_SHA256 = (
    "e5216ce7f84b51f26cd10a8186db9c804240ffb43f12b57cce70302c5cfda7a9"
)
RECOVERY_FIXED_INPUTS = {
    "bed": {
        "sha256": "d68cd2ca4446e0022f75c15e0ebbcd5547f13b310b33dd4a6206bb1d91c0b6ef",
        "bytes": 241_180_676,
    },
    "bim": {
        "sha256": "1216091ba188abe12fcca07e5cd244e15d6ee5e1fc9fbb0976fd4c6f183cd28c",
        "bytes": 16_643_166,
    },
    "fam": {
        "sha256": "40490c49f301955e723cfc7acc0f6e03638bcd9853071a6693aae856985f65e3",
        "bytes": 44_081,
    },
    "log": {
        "sha256": "4a775b8bd46af5a6e907c4b817dced2aa5bb34d8fb469e626f4b9bc0ed5a4a18",
        "bytes": 1_920,
    },
    "ids": {
        "sha256": "3770d5f8e08238123b46ef51a62996c68da71da6c630b52895c066a06ca87eeb",
        "bytes": 22_477,
    },
    "map": {
        "sha256": "8e84f3e329c5b16a81ed4e884b707b093aaaa6ff5301384e32cbac0a6a8f3edb",
        "bytes": 93_430,
    },
}
RECOVERY_FIXED_OUTPUTS = {
    "lr.vcf.gz": {
        "sha256": "7b4cde699312f534dc0d54ab8f2b94700cbeeeb58a243bb960ef2e953b8c932b",
        "bytes": 7_627_310,
    },
    "lr.map": {
        "sha256": "6be095c5f466755627a07066b6c63ad57e5555f1a87d03f2b9bed5df57bc6fcc",
        "bytes": 1_297_315,
    },
    "lr.resolution.tsv": {
        "sha256": "09d657eba8c8558baacfc4a6eae6ea7567286ddf1accdbd123205810c78c8c8d",
        "bytes": 2_311_421,
    },
    "lr.holes.tsv": {
        "sha256": "fb9b265ef27ea33a4eebfe5129a37a2229747b93596fc629ecfefaf28266a0c4",
        "bytes": 31,
    },
}
RECOVERY_ORIGINAL_FAILURE = {
    "attempt": "H1964d",
    "command_mode": "execute",
    "exit_status": 1,
    "stage": "_make_stats",
    "exception": "NameError",
    "message": "name 'EXPECTED_MAF' is not defined",
    "wall_seconds": 326.2,
    "max_rss_kb": 358_996,
    "existing_artifacts": [
        "lr.vcf.gz",
        "lr.map",
        "lr.resolution.tsv",
        "lr.holes.tsv",
    ],
    "missing_artifacts": ["lr.stats.json", "lr.manifest.json"],
}


class ValidationError(RuntimeError):
    """Fail-closed input or interface validation error."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValidationError(message)


def _abs_path(path: Path) -> Path:
    path = Path(path)
    _require(path.is_absolute(), f"path must be absolute: {path}")
    return Path(os.path.abspath(path))


def _assert_owned_path(path: Path, uid: int, *, directory: bool) -> Path:
    """Return an absolute, symlink-free, current-user-owned path."""
    path = _abs_path(path)
    try:
        st = path.lstat()
    except FileNotFoundError as exc:
        raise ValidationError(f"missing path: {path}") from exc
    _require(not stat.S_ISLNK(st.st_mode), f"symlink rejected: {path}")
    is_wanted = stat.S_ISDIR(st.st_mode) if directory else stat.S_ISREG(st.st_mode)
    _require(is_wanted, f"wrong file type: {path}")
    _require(st.st_uid == uid, f"owned by uid {st.st_uid}, expected {uid}: {path}")
    _require(path.resolve(strict=True) == path, f"non-canonical/real path mismatch: {path}")
    return path


def _check_output(root: Path, chrom: str, uid: int) -> tuple[Path, Path]:
    """Validate the fresh output location without creating it."""
    markers = Path(os.path.abspath(root / "markers_v1"))
    if markers.is_symlink():
        raise ValidationError(f"symlink rejected: {markers}")
    if markers.exists():
        _assert_owned_path(markers, uid, directory=True)
    else:
        _require(markers.parent.resolve(strict=True) == markers.parent, "non-canonical root")
    out = markers / chrom
    if out.is_symlink() or out.exists():
        raise ValidationError(f"fresh output required; already exists: {out}")
    return markers, out


def _validate_chrom(chrom: str) -> str:
    _require(chrom in VALID_CHROMS, f"unsupported chromosome: {chrom}")
    return chrom


def bed_source_name(chrom: str) -> str:
    """Return the only permitted BED source for a canonical chromosome."""
    _validate_chrom(chrom)
    return BED_SOURCE_FIXED if chrom in FIXED_BED_CHROMS else BED_SOURCE_DEFAULT


def _interface(root: Path, chrom: str) -> dict[str, Path]:
    bed_dir = root / bed_source_name(chrom) / chrom
    return {
        "bed": bed_dir / "lr.bed",
        "bim": bed_dir / "lr.bim",
        "fam": bed_dir / "lr.fam",
        "log": bed_dir / "lr.log",
        "ids": root / "cohort_v1" / "lr.ids",
        "map": root / "maps_v1" / f"{chrom}.map",
    }


def count_text_lines(path: Path) -> int:
    """Count lines without materializing the file."""
    n = 0
    with path.open("rb") as handle:
        for _ in handle:
            n += 1
    _require(n > 0, f"empty file: {path}")
    return n


def parse_ids_text(text: str, expected: int = EXPECTED_SAMPLES) -> list[str]:
    """Parse lr.ids, allowing one optional header line."""
    lines = text.splitlines()
    if lines and (lines[0].startswith("#") or lines[0].strip().upper() == "IID"):
        lines = lines[1:]
    ids: list[str] = []
    for line in lines:
        _require(line.strip() != "", "blank line in lr.ids")
        fields = line.split()
        _require(len(fields) == 1, "lr.ids must contain one ID per line")
        ids.append(fields[0])
    _require(len(ids) == expected, f"expected {expected} LR IDs, found {len(ids)}")
    _require(len(set(ids)) == len(ids), "duplicate LR ID")
    return ids


def parse_fam_text(text: str, expected: int = EXPECTED_SAMPLES) -> list[str]:
    """Parse PLINK .fam IID (column 2) in file order."""
    ids: list[str] = []
    for line in text.splitlines():
        _require(line.strip() != "", "blank line in FAM")
        fields = line.split()
        _require(len(fields) == 6, "FAM must have six columns")
        _require(fields[1] != "", "empty FAM IID")
        ids.append(fields[1])
    _require(len(ids) == expected, f"expected {expected} FAM rows, found {len(ids)}")
    _require(len(set(ids)) == len(ids), "duplicate FAM IID")
    return ids


def sample_permutation(fam_ids: Sequence[str], lr_ids: Sequence[str]) -> np.ndarray:
    """Return FAM positions in requested lr.ids order."""
    _require(len(fam_ids) == len(lr_ids), "FAM and lr.ids sizes differ")
    _require(len(set(fam_ids)) == len(fam_ids), "duplicate FAM IID")
    _require(len(set(lr_ids)) == len(lr_ids), "duplicate lr.ids ID")
    _require(set(fam_ids) == set(lr_ids), "FAM and lr.ids sample sets differ")
    position = {iid: i for i, iid in enumerate(fam_ids)}
    return np.asarray([position[iid] for iid in lr_ids], dtype=np.int64)


def _single_log_option(options: dict[str, list[str | None]], name: str) -> str:
    """Return the sole non-empty value of a required lr.log option."""
    values = options.get(name)
    _require(
        values is not None and len(values) == 1,
        f"lr.log must contain exactly one --{name} option",
    )
    value = values[0]
    _require(value is not None and value != "", f"lr.log --{name} has no value")
    return value


def _log_float_option(
    options: dict[str, list[str | None]], name: str, expected: float
) -> float:
    raw = _single_log_option(options, name)
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValidationError(f"lr.log --{name} is not numeric: {raw!r}") from exc
    _require(math.isfinite(value), f"lr.log --{name} is not finite: {raw!r}")
    _require(
        math.isclose(value, expected, rel_tol=1e-12, abs_tol=1e-12),
        f"lr.log --{name}={raw!r} is not numerically equivalent to {expected:g}",
    )
    return value


def _log_abs_path_option(
    options: dict[str, list[str | None]], name: str
) -> Path:
    raw = _single_log_option(options, name)
    path = Path(raw)
    _require(path.is_absolute(), f"lr.log --{name} must be an absolute path: {raw!r}")
    return Path(os.path.abspath(path))


def parse_lr_log_text(
    text: str, root: Path, chrom: str, log_path: Path
) -> dict:
    """Audit PLINK2 lr.log provenance without reading the BED or actual inputs.

    This checks the recorded command and recorded run outcome only.  Actual
    site missingness/MAF are independently recomputed from the BED.
    """
    text = text.lstrip("\ufeff")
    _require(text.strip() != "", "empty lr.log")
    lines = text.splitlines()
    _require(lines[0].startswith("PLINK v"), "lr.log does not start with a PLINK version")

    option_markers = [i for i, line in enumerate(lines) if line.strip() == "Options in effect:"]
    _require(len(option_markers) == 1, "lr.log must contain exactly one Options block")
    options: dict[str, list[str | None]] = {}
    i = option_markers[0] + 1
    while i < len(lines) and lines[i].strip() != "":
        match = re.match(r"^\s*--([A-Za-z0-9-]+)(?:[=\s]+(.*?))?\s*$", lines[i])
        _require(match is not None, f"unparseable lr.log option line: {lines[i]!r}")
        name = match.group(1)
        value = match.group(2)
        if value is not None:
            value = value.strip()
        options.setdefault(name, []).append(value)
        i += 1
    _require(i < len(lines), "lr.log Options block is unterminated")
    _require("make-bed" in options, "lr.log is not a --make-bed run")

    geno = _log_float_option(options, "geno", EXPECTED_GENO)
    maf = _log_float_option(options, "maf", MIN_MAF)

    keep = _log_abs_path_option(options, "keep")
    expected_keep = Path(os.path.abspath(root / "cohort_v1" / "lr.ids"))
    _require(keep == expected_keep, f"lr.log --keep differs from LR keep path: {keep}")

    out = _log_abs_path_option(options, "out")
    expected_out = Path(os.path.abspath(log_path.parent / "lr"))
    _require(out == expected_out, f"lr.log --out differs from lr prefix: {out}")

    pfile = _log_abs_path_option(options, "pfile")
    _require(
        pfile.name == f"{chrom}.plink2",
        f"lr.log --pfile chromosome differs from {chrom}: {pfile}",
    )

    keep_counts = re.findall(r"^--keep: (\d+) samples remaining\.$", text, re.MULTILINE)
    _require(len(keep_counts) == 1, "lr.log must record exactly one --keep sample count")
    samples_after_keep = int(keep_counts[0])
    _require(
        samples_after_keep == EXPECTED_SAMPLES,
        f"lr.log kept {samples_after_keep} samples, expected {EXPECTED_SAMPLES}",
    )

    remaining_samples = re.findall(
        r"^(\d+) samples \([^\n]*\) remaining\s+after main filters\.",
        text,
        re.MULTILINE,
    )
    _require(len(remaining_samples) == 1, "lr.log must record exactly one final sample count")
    samples_remaining = int(remaining_samples[0])
    _require(
        samples_remaining == EXPECTED_SAMPLES,
        f"lr.log retained {samples_remaining} samples, expected {EXPECTED_SAMPLES}",
    )

    remaining_variants = re.findall(
        r"^(\d+) variants remaining after main filters\.$", text, re.MULTILINE
    )
    _require(len(remaining_variants) == 1, "lr.log must record exactly one final variant count")
    variants_remaining = int(remaining_variants[0])
    _require(variants_remaining > 0, "lr.log records no remaining variants")

    expected_written = {
        Path(os.path.abspath(log_path.parent / f"lr.{suffix}"))
        for suffix in ("fam", "bim", "bed")
    }
    written: list[tuple[Path, int]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "Writing":
            _require(i + 2 < len(lines), "lr.log has an unterminated Writing block")
            target = Path(lines[i + 1].strip())
            _require(target.is_absolute(), f"lr.log Writing path must be absolute: {target}")
            target = Path(os.path.abspath(target))
            _require(
                lines[i + 2].strip() == "... done.",
                f"lr.log Writing block did not complete for {target}",
            )
            written.append((target, i + 2))
            i += 3
        else:
            i += 1
    written_targets = {path for path, _ in written}
    _require(
        expected_written.issubset(written_targets),
        "lr.log does not record completed writing of lr.fam, lr.bim and lr.bed",
    )

    _require(
        not any(re.match(r"^\s*Error:", line, re.IGNORECASE) for line in lines),
        "lr.log records an Error line",
    )
    end_indices = [i for i, line in enumerate(lines) if line.startswith("End time:")]
    _require(len(end_indices) == 1, "lr.log must contain exactly one successful End time")
    end_index = end_indices[0]
    _require(
        all(done_index < end_index for _, done_index in written),
        "lr.log records writes after the End time",
    )

    return {
        "path": str(log_path),
        "status": "success",
        "plink_version": lines[0].strip(),
        "geno": geno,
        "maf": maf,
        "keep": str(keep),
        "out": str(out),
        "source_pfile": str(pfile),
        "chrom": chrom,
        "n_samples_after_keep": samples_after_keep,
        "n_samples_remaining": samples_remaining,
        "n_variants_remaining": variants_remaining,
        "written_outputs": [str(path) for path, _ in written],
    }


def validate_log_against_inputs(log_audit: dict, n_sites: int, n_samples: int) -> None:
    """Require the log's recorded final counts to match the actual inputs."""
    _require(
        log_audit["n_samples_remaining"] == n_samples,
        "lr.log final sample count does not match actual samples",
    )
    _require(
        log_audit["n_samples_after_keep"] == n_samples,
        "lr.log kept sample count does not match actual samples",
    )
    _require(
        log_audit["n_variants_remaining"] == n_sites,
        "lr.log final variant count does not match actual BIM records",
    )


@dataclass(frozen=True)
class MapData:
    bp: np.ndarray
    cm: np.ndarray
    ids: tuple[str, ...]


def parse_map_text(text: str, chrom: str) -> MapData:
    """Parse four-column headerless PLINK map: chr ID cM bp."""
    lines = text.splitlines()
    _require(len(lines) >= 2, "map needs at least two anchors")
    bps: list[int] = []
    cms: list[float] = []
    ids: list[str] = []
    previous_bp: int | None = None
    previous_cm: float | None = None
    for line in lines:
        _require(line.strip() != "", "blank line in map")
        _require(not line.startswith("#"), "map must be headerless")
        fields = line.split()
        _require(len(fields) == 4, "map must have four columns: chr ID cM bp")
        _require(fields[0] == chrom, f"map chromosome differs from {chrom}")
        marker_id = fields[1]
        _require(marker_id != "", "empty map ID")
        try:
            bp = int(fields[3])
            cm = float(fields[2])
        except ValueError as exc:
            raise ValidationError("invalid map coordinate") from exc
        _require(bp > 0, "map bp must be positive")
        _require(math.isfinite(cm), "map cM must be finite")
        if previous_bp is not None:
            _require(bp > previous_bp, "map anchors must have strictly increasing bp")
            _require(cm >= previous_cm, "map cM must be nondecreasing")
        bps.append(bp)
        cms.append(cm)
        ids.append(marker_id)
        previous_bp = bp
        previous_cm = cm
    _require(len(set(ids)) == len(ids), "duplicate map anchor ID")
    return MapData(np.asarray(bps, dtype=np.int64), np.asarray(cms, dtype=np.float64), tuple(ids))


def interpolate_cm(
    positions: np.ndarray, anchor_bp: np.ndarray, anchor_cm: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Linear interpolation; values outside the anchor span are NaN and False."""
    positions = np.asarray(positions, dtype=np.int64)
    inside = (positions >= anchor_bp[0]) & (positions <= anchor_bp[-1])
    result = np.full(positions.shape, np.nan, dtype=np.float64)
    if np.any(inside):
        x = positions[inside]
        i = np.searchsorted(anchor_bp, x, side="right") - 1
        i = np.clip(i, 0, len(anchor_bp) - 2)
        left = anchor_bp[i]
        right = anchor_bp[i + 1]
        result[inside] = anchor_cm[i] + (anchor_cm[i + 1] - anchor_cm[i]) * (x - left) / (right - left)
    return result, inside


@dataclass(frozen=True)
class BimBlock:
    row0: int
    bp: np.ndarray
    a1: tuple[str, ...]
    a2: tuple[str, ...]
    ids: tuple[str, ...]


class BimValidator:
    """Streaming BIM validation and duplicate-coordinate audit."""

    def __init__(self, chrom: str, example_limit: int = CANDIDATE_EXAMPLES) -> None:
        self.chrom = chrom
        self.example_limit = example_limit
        self.n_records = 0
        self.duplicate_coordinate_records = 0
        self.duplicate_coordinate_groups = 0
        self.allele_conflict_groups = 0
        self.first_bp: int | None = None
        self.last_bp: int | None = None
        self.examples: list[dict] = []
        self._prev_bp: int | None = None
        self._group_bp: int | None = None
        self._group_first_a1: str | None = None
        self._group_first_a2: str | None = None
        self._group_first_id: str | None = None
        self._group_has_duplicate = False
        self._group_conflict = False
        self._group_example: dict | None = None
        self._finished = False

    def _finalize_group(self) -> None:
        if self._group_bp is None:
            return
        if self._group_conflict:
            self.allele_conflict_groups += 1
            if self._group_example is not None:
                self._group_example["allele_conflict"] = True
        self._group_bp = None
        self._group_first_a1 = None
        self._group_first_a2 = None
        self._group_first_id = None
        self._group_has_duplicate = False
        self._group_conflict = False
        self._group_example = None

    def _start_group(self, bp: int, marker_id: str, a1: str, a2: str) -> None:
        self._group_bp = bp
        self._group_first_id = marker_id
        self._group_first_a1 = a1
        self._group_first_a2 = a2
        self._group_has_duplicate = False
        self._group_conflict = False
        self._group_example = None

    def consume(self, lines: Sequence[str], row0: int) -> BimBlock:
        _require(not self._finished, "BIM validator already finished")
        bps: list[int] = []
        a1s: list[str] = []
        a2s: list[str] = []
        ids: list[str] = []
        for line in lines:
            _require(line.strip() != "", "blank line in BIM")
            fields = line.split()
            _require(len(fields) == 6, BIM_COLUMNS_MSG)
            chrom, marker_id, cm_text, bp_text, a1, a2 = fields
            _require(chrom == self.chrom, f"BIM chromosome differs from {self.chrom}")
            _require(marker_id != "", "empty BIM marker ID")
            _require(a1 in "ACGT" and a2 in "ACGT" and a1 != a2, "BIM alleles must be biallelic ACGT")
            try:
                bp = int(bp_text)
                cm_value = float(cm_text)
            except ValueError as exc:
                raise ValidationError("invalid BIM coordinate") from exc
            _require(bp > 0, "BIM bp must be positive")
            _require(math.isfinite(cm_value), "BIM cM must be finite")
            if self._prev_bp is None:
                self._start_group(bp, marker_id, a1, a2)
            else:
                _require(bp >= self._prev_bp, "BIM positions must be nondecreasing")
                if bp > self._prev_bp:
                    self._finalize_group()
                    self._start_group(bp, marker_id, a1, a2)
                else:
                    if not self._group_has_duplicate:
                        self.duplicate_coordinate_groups += 1
                        self._group_has_duplicate = True
                        if len(self.examples) < self.example_limit:
                            self._group_example = {
                                "bp": bp,
                                "first_id": self._group_first_id,
                                "first_a1": self._group_first_a1,
                                "first_a2": self._group_first_a2,
                                "records": [],
                                "duplicate_records": 0,
                                "allele_conflict": False,
                            }
                            self.examples.append(self._group_example)
                    self.duplicate_coordinate_records += 1
                    if (a1, a2) != (self._group_first_a1, self._group_first_a2):
                        self._group_conflict = True
                    if self._group_example is not None:
                        self._group_example["duplicate_records"] += 1
                        if len(self._group_example["records"]) < 8:
                            self._group_example["records"].append(
                                {"id": marker_id, "a1": a1, "a2": a2}
                            )
            bps.append(bp)
            a1s.append(a1)
            a2s.append(a2)
            ids.append(marker_id)
            self.n_records += 1
            self.first_bp = bp if self.first_bp is None else self.first_bp
            self.last_bp = bp
            self._prev_bp = bp
        return BimBlock(
            row0=row0,
            bp=np.asarray(bps, dtype=np.int64),
            a1=tuple(a1s),
            a2=tuple(a2s),
            ids=tuple(ids),
        )

    def finish(self) -> None:
        if self._finished:
            return
        self._finalize_group()
        self._finished = True

    def summary(self) -> dict:
        return {
            "n_records": self.n_records,
            "first_bp": self.first_bp,
            "last_bp": self.last_bp,
            "duplicate_coordinate_records": self.duplicate_coordinate_records,
            "duplicate_coordinate_groups": self.duplicate_coordinate_groups,
            "allele_conflict_groups": self.allele_conflict_groups,
            "examples": self.examples,
        }


class BimReader:
    """Yield validated BED-order BIM blocks, then finish the audit."""

    def __init__(
        self,
        path: Path,
        chrom: str,
        block_rows: int = BLOCK_ROWS,
        *,
        hash_file: bool = False,
    ) -> None:
        self.path = path
        self.chrom = chrom
        self.block_rows = block_rows
        self.validator = BimValidator(chrom)
        self._iterated = False
        self.hash_file = hash_file
        self.sha256: str | None = None

    def __iter__(self):
        _require(not self._iterated, "BimReader can only be iterated once")
        self._iterated = True
        digest = hashlib.sha256() if self.hash_file else None
        with self.path.open("r", encoding="utf-8", newline="") as handle:
            row0 = 0
            while True:
                lines = list(islice(handle, self.block_rows))
                if not lines:
                    break
                if digest is not None:
                    # newline="" keeps the exact line endings; UTF-8 re-encoding
                    # therefore reproduces the input bytes without a second read.
                    digest.update("".join(lines).encode("utf-8"))
                yield self.validator.consume(lines, row0)
                row0 += len(lines)
        if digest is not None:
            self.sha256 = digest.hexdigest()
        self.validator.finish()


def validate_bed_shape(path: Path, n_samples: int) -> tuple[int, int]:
    """Derive and validate the SNP-major BED shape from its exact byte size."""
    width = (n_samples + 3) // 4
    size = path.stat().st_size
    payload = size - len(BED_MAGIC)
    _require(payload > 0, "BED has no variants")
    _require(
        payload % width == 0,
        "BED byte count does not match SNP-major sample width",
    )
    n_sites = payload // width
    _require(n_sites > 0, "BED has no variants")
    with path.open("rb") as handle:
        _require(handle.read(len(BED_MAGIC)) == BED_MAGIC, "BED is not SNP-major")
    return width, n_sites


def validate_bed(path: Path, n_samples: int, n_sites: int) -> int:
    width, actual_sites = validate_bed_shape(path, n_samples)
    _require(
        actual_sites == n_sites,
        "BED byte count does not match SNP-major shape",
    )
    return width


def decode_bed_rows(packed: np.ndarray, order: np.ndarray) -> np.ndarray:
    """Decode packed BED rows and reorder columns to requested sample order."""
    packed = np.asarray(packed, dtype=np.uint8)
    order = np.asarray(order, dtype=np.int64)
    _require(packed.ndim == 2, "packed BED block must be two-dimensional")
    _require(order.ndim == 1 and order.size > 0, "sample order must be nonempty")
    width = packed.shape[1]
    _require(order.min() >= 0, "negative sample position")
    _require(order.max() < 4 * width, "sample position outside BED row")
    byte_index = order // 4
    shift = (2 * (order % 4)).astype(np.uint8)
    return ((packed[:, byte_index] >> shift) & np.uint8(3)).astype(np.uint8)


class SiteCounts(NamedTuple):
    missing: np.ndarray
    het: np.ndarray
    alt: np.ndarray
    ref: np.ndarray


def genotype_counts(codes: np.ndarray) -> SiteCounts:
    """Return per-site missing, heterozygous, ALT and REF allele counts."""
    codes = np.asarray(codes, dtype=np.uint8)
    _require(codes.ndim == 2, "genotypes must be variants x samples")
    missing = np.count_nonzero(codes == 1, axis=1).astype(np.int64)
    het = np.count_nonzero(codes == 2, axis=1).astype(np.int64)
    hom_alt = np.count_nonzero(codes == 0, axis=1).astype(np.int64)
    hom_ref = np.count_nonzero(codes == 3, axis=1).astype(np.int64)
    alt = 2 * hom_alt + het
    ref = 2 * hom_ref + het
    return SiteCounts(missing, het, alt, ref)


def site_filter_masks(counts: SiteCounts, n_samples: int) -> dict[str, np.ndarray]:
    """Integer-threshold versions of missing<=10%, het<=2%, MAF>=2%."""
    missing_ok = counts.missing * 10 <= n_samples
    het_ok = counts.het * 50 <= n_samples
    total = counts.alt + counts.ref
    maf_ok = (total > 0) & (np.minimum(counts.alt, counts.ref) * 50 >= total)
    site_pass = missing_ok & het_ok & maf_ok
    return {
        "missing_ok": missing_ok,
        "het_ok": het_ok,
        "maf_ok": maf_ok,
        "site_pass": site_pass,
    }


def require_recomputed_site_quality(
    counts: SiteCounts, n_samples: int
) -> dict[str, np.ndarray]:
    """Fail if recomputed missing>10% or MAF<2% at any input site.

    The log is provenance, not evidence that these filters hold in the BED.
    """
    masks = site_filter_masks(counts, n_samples)
    n_bad_missing = int(np.count_nonzero(~masks["missing_ok"]))
    n_bad_maf = int(np.count_nonzero(~masks["maf_ok"]))
    _require(
        n_bad_missing == 0,
        f"recomputed missing >10% in {n_bad_missing} input site(s)",
    )
    _require(
        n_bad_maf == 0,
        f"recomputed MAF <2% in {n_bad_maf} input site(s)",
    )
    return masks


def all_complete_homozygous(counts: SiteCounts) -> np.ndarray:
    return (counts.missing == 0) & (counts.het == 0)


class SampleSiteCounts:
    """Per-sample missing/het counts for one stage."""

    def __init__(self, n_samples: int) -> None:
        self.n_samples = n_samples
        self.sites = 0
        self.missing = np.zeros(n_samples, dtype=np.int64)
        self.het = np.zeros(n_samples, dtype=np.int64)
        self.complete_homozygous_sites = 0

    def add(self, codes: np.ndarray) -> None:
        if codes.shape[0] == 0:
            return
        self.sites += int(codes.shape[0])
        self.missing += np.count_nonzero(codes == 1, axis=0).astype(np.int64)
        self.het += np.count_nonzero(codes == 2, axis=0).astype(np.int64)
        self.complete_homozygous_sites += int(
            np.count_nonzero(np.all((codes == 0) | (codes == 3), axis=1))
        )

    def as_dict(self) -> dict:
        n = self.sites
        called = n - self.missing
        homozygous = n - self.missing - self.het
        return {
            "n_sites": n,
            "all_samples_complete_homozygous_sites": self.complete_homozygous_sites,
            "missing": self.missing.tolist(),
            "heterozygous": self.het.tolist(),
            "homozygous": homozygous.tolist(),
            "called": called.tolist(),
            "missing_fraction": (self.missing / n).tolist() if n else [],
            "heterozygous_fraction": (self.het / n).tolist() if n else [],
        }


def cm_bin_indices(cm: np.ndarray) -> np.ndarray:
    _require(np.all(np.isfinite(cm)), "cM bins require finite values")
    return np.floor(np.asarray(cm, dtype=np.float64) * 200.0 + 1e-9).astype(np.int64)


def cm_bin_centers(bins: np.ndarray) -> np.ndarray:
    return (np.asarray(bins, dtype=np.float64) + 0.5) / 200.0


def physical_bin_indices(bp: np.ndarray) -> np.ndarray:
    return np.asarray(bp, dtype=np.int64) // PHYSICAL_BIN


def physical_bin_centers(bins: np.ndarray) -> np.ndarray:
    return (np.asarray(bins, dtype=np.float64) + 0.5) * PHYSICAL_BIN


def best_per_bin_indices(
    bins: np.ndarray,
    missing: np.ndarray,
    het: np.ndarray,
    distance: np.ndarray,
    bp: np.ndarray,
    rows: np.ndarray,
) -> np.ndarray:
    """Return local indices of the best candidate in each bin.

    Priority: fewer missing, fewer het, nearer bin centre, lower bp, lower
    source row.  The returned indices are ordered by bin.
    """
    bins = np.asarray(bins, dtype=np.int64)
    length = bins.size
    for array in (missing, het, distance, bp, rows):
        _require(len(array) == length, "candidate arrays must have equal length")
    if length == 0:
        return np.empty(0, dtype=np.int64)
    order = np.lexsort(
        (
            np.asarray(rows, dtype=np.int64),
            np.asarray(bp, dtype=np.int64),
            np.asarray(distance, dtype=np.float64),
            np.asarray(het, dtype=np.int64),
            np.asarray(missing, dtype=np.int64),
            bins,
        )
    )
    ordered_bins = bins[order]
    first = np.empty(order.size, dtype=bool)
    first[0] = True
    first[1:] = ordered_bins[1:] != ordered_bins[:-1]
    return order[first]


@dataclass(frozen=True)
class Candidate:
    row: int
    bp: int
    cm: float
    a1: str
    a2: str
    source_id: str
    missing: int
    het: int


def finalize_selection(
    map_best: dict[int, tuple[tuple, Candidate]],
    physical_best: dict[int, tuple[tuple, Candidate]],
) -> tuple[list[Candidate], dict]:
    """Union the two grid winners and collapse to one record per coordinate."""
    map_rows: set[int] = set()
    physical_rows: set[int] = set()
    union: dict[int, Candidate] = {}
    for _key, candidate in map_best.values():
        map_rows.add(candidate.row)
        union[candidate.row] = candidate
    for _key, candidate in physical_best.values():
        physical_rows.add(candidate.row)
        union[candidate.row] = candidate
    by_coordinate: dict[int, list[Candidate]] = {}
    for candidate in union.values():
        by_coordinate.setdefault(candidate.bp, []).append(candidate)
    selected: list[Candidate] = []
    collapsed = 0
    conflict_coordinates = 0
    both_grid_coordinates = 0
    for bp in sorted(by_coordinate):
        group = by_coordinate[bp]
        chosen = min(group, key=lambda c: (c.missing, c.het, c.row))
        selected.append(chosen)
        if len(group) > 1:
            collapsed += 1
            if len({(c.a1, c.a2) for c in group}) > 1:
                conflict_coordinates += 1
        if any(c.row in map_rows for c in group) and any(c.row in physical_rows for c in group):
            both_grid_coordinates += 1
    from_both = sum(
        1 for c in selected if c.row in map_rows and c.row in physical_rows
    )
    from_map = sum(
        1 for c in selected if c.row in map_rows and c.row not in physical_rows
    )
    from_physical = sum(
        1 for c in selected if c.row in physical_rows and c.row not in map_rows
    )
    _require(len({c.bp for c in selected}) == len(selected), "selected coordinates are not unique")
    summary = {
        "n_map_bin_winners": len(map_best),
        "n_physical_bin_winners": len(physical_best),
        "n_union_rows": len(union),
        "n_selected": len(selected),
        "n_coordinate_collapses": collapsed,
        "n_coordinate_conflicts_after_collapse": conflict_coordinates,
        "n_selected_coordinates_with_both_grids": both_grid_coordinates,
        "n_selected_from_both_grids": from_both,
        "n_selected_from_map_grid_only": from_map,
        "n_selected_from_physical_grid_only": from_physical,
    }
    return selected, summary


def anchor_gap_threshold_counts(anchor_bp: np.ndarray, anchor_cm: np.ndarray) -> dict:
    """Count original-anchor gaps using the strict >2 Mb />2 cM rule."""
    gap_bp = np.diff(np.asarray(anchor_bp, dtype=np.int64))
    step_cm = np.diff(np.asarray(anchor_cm, dtype=np.float64))
    return {
        "anchor_gaps_gt_2mb": int(np.count_nonzero(gap_bp > GAP_BP_THRESHOLD)),
        "anchor_gaps_eq_2mb": int(np.count_nonzero(gap_bp == GAP_BP_THRESHOLD)),
        "anchor_steps_gt_2cm": int(np.count_nonzero(step_cm > GAP_CM_THRESHOLD)),
        "anchor_steps_eq_2cm": int(np.count_nonzero(step_cm == GAP_CM_THRESHOLD)),
    }


def classify_resolution(site_bp: np.ndarray, map_data: MapData) -> dict[str, np.ndarray]:
    """Classify selected markers against the original adjacent map anchors.

    A site exactly on an original anchor is always high resolution.  Otherwise
    the enclosing anchor gap is low resolution only when strictly >2 Mb or >2 cM.
    """
    site_bp = np.asarray(site_bp, dtype=np.int64)
    anchor_bp = np.asarray(map_data.bp, dtype=np.int64)
    anchor_cm = np.asarray(map_data.cm, dtype=np.float64)
    _require(anchor_bp.ndim == 1 and anchor_bp.size >= 2, "resolution needs >=2 anchors")
    _require(site_bp.ndim == 1, "resolution sites must be one-dimensional")
    _require(
        site_bp.size == 0 or np.all(np.diff(site_bp) > 0),
        "resolution sites must be strictly increasing",
    )
    if site_bp.size:
        _require(
            np.all((site_bp >= anchor_bp[0]) & (site_bp <= anchor_bp[-1])),
            "resolution site outside original anchor span",
        )

    n = anchor_bp.size
    right_index = np.minimum(np.searchsorted(anchor_bp, site_bp, side="left"), n - 1)
    at_anchor = anchor_bp[right_index] == site_bp
    interval = np.where(at_anchor, np.clip(right_index, 0, n - 2), right_index - 1)
    left_anchor_bp = np.where(at_anchor, site_bp, anchor_bp[interval]).astype(np.int64)
    right_anchor_bp = np.where(at_anchor, site_bp, anchor_bp[interval + 1]).astype(np.int64)
    anchor_gap_bp = np.where(
        at_anchor, 0, anchor_bp[interval + 1] - anchor_bp[interval]
    ).astype(np.int64)
    anchor_gap_cm = np.where(
        at_anchor, 0.0, anchor_cm[interval + 1] - anchor_cm[interval]
    ).astype(np.float64)
    low_resolution = (~at_anchor) & (
        (anchor_gap_bp > GAP_BP_THRESHOLD) | (anchor_gap_cm > GAP_CM_THRESHOLD)
    )
    return {
        "at_anchor": at_anchor,
        "low_resolution": low_resolution,
        "left_anchor_bp": left_anchor_bp,
        "right_anchor_bp": right_anchor_bp,
        "anchor_gap_bp": anchor_gap_bp,
        "anchor_gap_cm": anchor_gap_cm,
    }


def resolution_summary(classification: dict[str, np.ndarray], map_data: MapData) -> dict:
    anchor_counts = anchor_gap_threshold_counts(map_data.bp, map_data.cm)
    gap_bp = np.diff(np.asarray(map_data.bp, dtype=np.int64))
    step_cm = np.diff(np.asarray(map_data.cm, dtype=np.float64))
    low = classification["low_resolution"]
    at_anchor = classification["at_anchor"]
    return {
        "n_selected_markers": int(low.size),
        "n_high_resolution": int(np.count_nonzero(~low)),
        "n_low_resolution": int(np.count_nonzero(low)),
        "n_at_anchor": int(np.count_nonzero(at_anchor)),
        **anchor_counts,
        "max_anchor_gap_bp": int(gap_bp.max()) if gap_bp.size else 0,
        "max_anchor_step_cm": float(step_cm.max()) if step_cm.size else 0.0,
    }


def selected_holes(chrom: str, selection: Sequence[Candidate]) -> tuple[list[dict], dict]:
    """List adjacent selected-marker gaps strictly >2 Mb or >2 cM."""
    _require(len(selection) > 0, "holes requires selected markers")
    bps = np.asarray([c.bp for c in selection], dtype=np.int64)
    cms = np.asarray([c.cm for c in selection], dtype=np.float64)
    _require(np.all(np.diff(bps) > 0), "selected marker coordinates are not increasing")
    gap_bp = np.diff(bps)
    gap_cm = np.diff(cms)
    _require(np.all(gap_cm >= 0.0), "selected marker cM values decrease")
    bp_gt = gap_bp > GAP_BP_THRESHOLD
    cm_gt = gap_cm > GAP_CM_THRESHOLD
    hit = bp_gt | cm_gt
    rows = [
        {
            "chrom": chrom,
            "start_bp": int(bps[index]),
            "end_bp": int(bps[index + 1]),
            "delta_cm": float(gap_cm[index]),
        }
        for index in np.nonzero(hit)[0]
    ]
    summary = {
        "n_selected_markers": int(bps.size),
        "n_adjacent_pairs": int(gap_bp.size),
        "n_holes": int(np.count_nonzero(hit)),
        "holes_gap_bp_gt_2mb": int(np.count_nonzero(bp_gt)),
        "holes_gap_cm_gt_2cm": int(np.count_nonzero(cm_gt)),
        "holes_both_gt": int(np.count_nonzero(bp_gt & cm_gt)),
        "adjacent_gaps_bp_eq_2mb": int(
            np.count_nonzero(gap_bp == GAP_BP_THRESHOLD)
        ),
        "adjacent_gaps_cm_eq_2cm": int(
            np.count_nonzero(gap_cm == GAP_CM_THRESHOLD)
        ),
        "max_adjacent_gap_bp": int(gap_bp.max()) if gap_bp.size else 0,
        "max_adjacent_gap_cm": float(gap_cm.max()) if gap_cm.size else 0.0,
        "max_hole_gap_bp": int(gap_bp[hit].max()) if np.any(hit) else 0,
        "max_hole_gap_cm": float(gap_cm[hit].max()) if np.any(hit) else 0.0,
    }
    return rows, summary


def _text_record(text: str) -> dict:
    raw = text.encode("utf-8")
    return {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def build_mask_sidecars(
    chrom: str, selection: Sequence[Candidate], map_data: MapData
) -> dict:
    """Build both mask sidecar texts and summaries without writing files."""
    _require(len(selection) > 0, "mask sidecars need selected markers")
    site_bp = np.asarray([c.bp for c in selection], dtype=np.int64)
    classification = classify_resolution(site_bp, map_data)
    hole_rows, hole_summary = selected_holes(chrom, selection)
    resolution_lines = ["\t".join(RESOLUTION_HEADER)]
    for candidate, at_anchor, low, left_bp, right_bp, gap_bp, gap_cm in zip(
        selection,
        classification["at_anchor"],
        classification["low_resolution"],
        classification["left_anchor_bp"],
        classification["right_anchor_bp"],
        classification["anchor_gap_bp"],
        classification["anchor_gap_cm"],
    ):
        resolution_lines.append(
            "\t".join(
                (
                    chrom,
                    str(candidate.bp),
                    format(float(candidate.cm), ".17g"),
                    "low" if bool(low) else "high",
                    "1" if bool(low) else "0",
                    "1" if bool(at_anchor) else "0",
                    str(int(left_bp)),
                    str(int(right_bp)),
                    str(int(gap_bp)),
                    format(float(gap_cm), ".17g"),
                )
            )
        )
    resolution_text = "\n".join(resolution_lines) + "\n"
    hole_lines = ["\t".join(HOLES_HEADER)]
    for row in hole_rows:
        hole_lines.append(
            "\t".join(
                (
                    row["chrom"],
                    str(row["start_bp"]),
                    str(row["end_bp"]),
                    format(float(row["delta_cm"]), ".17g"),
                )
            )
        )
    holes_text = "\n".join(hole_lines) + "\n"
    texts = {
        "lr.resolution.tsv": resolution_text,
        "lr.holes.tsv": holes_text,
    }
    summary = {
        "rule": MASK_RULE,
        "gap_bp_strictly_greater_than": GAP_BP_THRESHOLD,
        "gap_cm_strictly_greater_than": GAP_CM_THRESHOLD,
        "equality_policy": "equality at either threshold is high resolution and not a hole",
        "resolution": resolution_summary(classification, map_data),
        "holes": hole_summary,
    }
    return {
        "summary": summary,
        "texts": texts,
        "records": {name: _text_record(texts[name]) for name in MASK_FILENAMES},
    }


def format_gt_row(codes: np.ndarray) -> str:
    return "\t".join(GT_TEXT[int(code)] for code in codes)


def make_vcf_header(chrom: str, contig_length: int, sample_ids: Sequence[str]) -> list[str]:
    _require(len(sample_ids) == EXPECTED_SAMPLES, "VCF sample count must be 1964")
    return [
        "##fileformat=VCFv4.2",
        "##source=lr1964_markers.py",
        f"##contig=<ID={chrom},length={contig_length}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(sample_ids),
    ]


def format_vcf_record(chrom: str, candidate: Candidate, codes: np.ndarray) -> str:
    marker_id = f"{chrom}:{candidate.bp}"
    return (
        f"{chrom}\t{candidate.bp}\t{marker_id}\t{candidate.a2}\t{candidate.a1}"
        f"\t.\t.\t.\tGT\t{format_gt_row(codes)}"
    )


def format_map_record(chrom: str, candidate: Candidate) -> str:
    marker_id = f"{chrom}:{candidate.bp}"
    return f"{chrom}\t{marker_id}\t{format(candidate.cm, '.17g')}\t{candidate.bp}"


def bin_gap_summary(
    covered: set[int], low: int, high: int, kind: str, example_limit: int = 20
) -> dict:
    expected = set(range(low, high + 1))
    missing = sorted(expected - covered)
    examples = []
    for value in missing[:example_limit]:
        if kind == "map":
            examples.append(
                {"bin": value, "start_cm": value * CM_BIN, "end_cm": (value + 1) * CM_BIN}
            )
        else:
            examples.append(
                {
                    "bin": value,
                    "start_bp": value * PHYSICAL_BIN,
                    "end_bp": (value + 1) * PHYSICAL_BIN,
                }
            )
    return {
        "expected": len(expected),
        "covered": len(expected & covered),
        "missing": len(missing),
        "examples": examples,
    }


def gap_examples(values: np.ndarray, positions: np.ndarray, limit: int = 10) -> list[dict]:
    if values.size == 0:
        return []
    order = np.argsort(values)[::-1][:limit]
    return [
        {
            "left": int(positions[i]),
            "right": int(positions[i + 1]),
            "delta": float(values[i]) if np.issubdtype(values.dtype, np.floating) else int(values[i]),
        }
        for i in order
    ]


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def _read_text_sha256(path: Path) -> tuple[str, str]:
    """Decode a small UTF-8 input once and hash the exact bytes read."""
    raw = path.read_bytes()
    return raw.decode("utf-8"), hashlib.sha256(raw).hexdigest()


def audit_lr_log(log_path: Path, root: Path, chrom: str) -> dict:
    """Read, hash and provenance-audit the lr.log adjacent to the BED input."""
    raw = log_path.read_bytes()
    text = raw.decode("utf-8")
    audit = parse_lr_log_text(text, root, chrom, log_path)
    audit["sha256"] = hashlib.sha256(raw).hexdigest()
    return audit


def _json_text(data: dict) -> str:
    return json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _write_json(path: Path, data: dict) -> None:
    with path.open("x", encoding="utf-8") as handle:
        handle.write(_json_text(data))


def _prepare_output(root: Path, chrom: str, uid: int) -> None:
    markers, out = _check_output(root, chrom, uid)
    if markers.exists():
        _assert_owned_path(markers, uid, directory=True)
    else:
        markers.mkdir(mode=0o700)
    out.mkdir(mode=0o700, exist_ok=False)
    _assert_owned_path(out, uid, directory=True)


def _run_dry(
    root: Path, chrom: str, uid: int, layout: dict[str, Path], log_audit: dict
) -> dict:
    """Exercise validation and selection while guaranteeing no files are written."""
    loaded = _load_scan(
        layout,
        chrom,
        log_audit,
        hash_inputs=False,
        retain_packed=False,
    )
    map_data = loaded["map_data"]
    n_sites = loaded["n_sites"]
    reader = loaded["reader"]
    scan = loaded["scan"]
    bed = loaded["bed"]
    selection, selection_summary = finalize_selection(
        scan["map_best"], scan["physical_best"]
    )
    _require(len(selection) > 0, "no eligible markers selected")
    mask = build_mask_sidecars(chrom, selection, map_data)
    _check_output(root, chrom, uid)
    map_covered = set(scan["map_best"].keys())
    physical_covered = set(scan["physical_best"].keys())
    map_low = int(cm_bin_indices(np.asarray([map_data.cm[0]]))[0])
    map_high = int(cm_bin_indices(np.asarray([map_data.cm[-1]]))[0])
    physical_low = int(map_data.bp[0] // PHYSICAL_BIN)
    physical_high = int(map_data.bp[-1] // PHYSICAL_BIN)
    result = {
        "mode": "dry_run",
        "status": "ok",
        "writes": 0,
        "root": str(root),
        "chrom": chrom,
        "n_samples": EXPECTED_SAMPLES,
        "n_sites": n_sites,
        "n_map_anchors": int(map_data.bp.size),
        "bed_source": str(layout["bed"].parent),
        "lr_log": log_audit,
        "n_eligible": scan["site_counts"]["n_eligible"],
        "n_selected_markers": len(selection),
        "selected_first_bp": int(selection[0].bp),
        "selected_last_bp": int(selection[-1].bp),
        "samples_reordered_by_iid": True,
        "site_filters": scan["site_counts"],
        "site_qc": {
            "recomputed_from_bed": True,
            "missing_fatal_above": MAX_MISSING,
            "maf_fatal_below": MIN_MAF,
            "n_pass_missing": scan["site_counts"]["n_pass_missing"],
            "n_pass_maf": scan["site_counts"]["n_pass_maf"],
            "max_observed_missing_fraction": scan["site_counts"][
                "max_observed_missing_fraction"
            ],
            "min_observed_maf": scan["site_counts"]["min_observed_maf"],
        },
        "complete_homozygous": {
            "input": scan["n_complete_input"],
            "site_filter_pass": scan["n_complete_site_pass"],
            "eligible": scan["n_complete_eligible"],
        },
        "selection": {
            **selection_summary,
            "map_bins": bin_gap_summary(map_covered, map_low, map_high, "map"),
            "physical_bins": bin_gap_summary(
                physical_covered, physical_low, physical_high, "physical"
            ),
        },
        "mask": mask["summary"],
        "planned_sidecar_outputs": mask["records"],
        "bim": reader.validator.summary(),
        "would_write": [
            str(root / "markers_v1" / chrom / "lr.vcf.gz"),
            str(root / "markers_v1" / chrom / "lr.map"),
            str(root / "markers_v1" / chrom / "lr.resolution.tsv"),
            str(root / "markers_v1" / chrom / "lr.holes.tsv"),
            str(root / "markers_v1" / chrom / "lr.stats.json"),
            str(root / "markers_v1" / chrom / "lr.manifest.json"),
        ],
    }
    del bed
    return result


def _input_scan(
    reader: BimReader,
    bed: np.memmap,
    order: np.ndarray,
    map_data: MapData,
    *,
    hash_bed: bool = False,
    retain_packed: bool = False,
) -> dict:
    n_samples = EXPECTED_SAMPLES
    bed_hasher = hashlib.sha256(BED_MAGIC) if hash_bed else None
    packed_by_row: dict[int, bytes] | None = {} if retain_packed else None
    sample_input = SampleSiteCounts(n_samples)
    sample_eligible = SampleSiteCounts(n_samples)
    map_best: dict[int, tuple[tuple, Candidate]] = {}
    physical_best: dict[int, tuple[tuple, Candidate]] = {}
    counts = {
        "n_input_sites": 0,
        "n_inside_anchor_span": 0,
        "n_outside_anchor_span": 0,
        "n_pass_missing": 0,
        "n_pass_het": 0,
        "n_pass_maf": 0,
        "n_site_filter_pass": 0,
        "n_eligible": 0,
        "max_observed_missing_fraction": 0.0,
        "min_observed_maf": 1.0,
    }
    n_complete_input = 0
    n_complete_site_pass = 0
    n_complete_eligible = 0
    for block in reader:
        row1 = block.row0 + block.bp.size
        packed = np.asarray(bed[block.row0:row1])
        if bed_hasher is not None:
            # The page is already being read for decoding; hash the same bytes
            # instead of opening the BED a second time after the scan.
            bed_hasher.update(memoryview(packed).cast("B"))
        codes = decode_bed_rows(packed, order)
        _require(codes.shape == (block.bp.size, n_samples), "BED/BIM row mismatch")
        site_counts = genotype_counts(codes)
        masks = require_recomputed_site_quality(site_counts, n_samples)
        total_alleles = site_counts.alt + site_counts.ref
        maf_values = np.minimum(site_counts.alt, site_counts.ref) / total_alleles
        counts["max_observed_missing_fraction"] = max(
            counts["max_observed_missing_fraction"],
            float(np.max(site_counts.missing / n_samples)),
        )
        counts["min_observed_maf"] = min(
            counts["min_observed_maf"], float(np.min(maf_values))
        )
        cm, inside = interpolate_cm(block.bp, map_data.bp, map_data.cm)
        site_pass = masks["site_pass"]
        eligible = site_pass & inside
        complete_homo = all_complete_homozygous(site_counts)
        n = int(block.bp.size)
        counts["n_input_sites"] += n
        counts["n_inside_anchor_span"] += int(np.count_nonzero(inside))
        counts["n_outside_anchor_span"] += int(np.count_nonzero(~inside))
        counts["n_pass_missing"] += int(np.count_nonzero(masks["missing_ok"]))
        counts["n_pass_het"] += int(np.count_nonzero(masks["het_ok"]))
        counts["n_pass_maf"] += int(np.count_nonzero(masks["maf_ok"]))
        counts["n_site_filter_pass"] += int(np.count_nonzero(site_pass))
        counts["n_eligible"] += int(np.count_nonzero(eligible))
        n_complete_input += int(np.count_nonzero(complete_homo))
        n_complete_site_pass += int(np.count_nonzero(site_pass & complete_homo))
        n_complete_eligible += int(np.count_nonzero(eligible & complete_homo))
        sample_input.add(codes)
        sample_eligible.add(codes[eligible])
        eligible_index = np.flatnonzero(eligible)
        if eligible_index.size:
            local = eligible_index
            bp_e = block.bp[local]
            cm_e = cm[local]
            missing_e = site_counts.missing[local]
            het_e = site_counts.het[local]
            row_e = local.astype(np.int64) + block.row0
            a1_e = [block.a1[i] for i in local]
            a2_e = [block.a2[i] for i in local]
            source_id_e = [block.ids[i] for i in local]
            map_bins = cm_bin_indices(cm_e)
            map_distance = np.abs(cm_e - cm_bin_centers(map_bins))
            map_local = best_per_bin_indices(
                map_bins, missing_e, het_e, map_distance, bp_e, row_e
            )
            for j in map_local:
                value_bin = int(map_bins[j])
                key = (
                    int(missing_e[j]),
                    int(het_e[j]),
                    float(map_distance[j]),
                    int(bp_e[j]),
                    int(row_e[j]),
                )
                old = map_best.get(value_bin)
                if old is None or key < old[0]:
                    if packed_by_row is not None:
                        packed_by_row[int(row_e[j])] = packed[local[j]].tobytes()
                    map_best[value_bin] = (
                        key,
                        Candidate(
                            row=int(row_e[j]),
                            bp=int(bp_e[j]),
                            cm=float(cm_e[j]),
                            a1=a1_e[j],
                            a2=a2_e[j],
                            source_id=source_id_e[j],
                            missing=int(missing_e[j]),
                            het=int(het_e[j]),
                        ),
                    )
            physical_bins = physical_bin_indices(bp_e)
            physical_distance = np.abs(bp_e - physical_bin_centers(physical_bins))
            physical_local = best_per_bin_indices(
                physical_bins, missing_e, het_e, physical_distance, bp_e, row_e
            )
            for j in physical_local:
                value_bin = int(physical_bins[j])
                key = (
                    int(missing_e[j]),
                    int(het_e[j]),
                    float(physical_distance[j]),
                    int(bp_e[j]),
                    int(row_e[j]),
                )
                old = physical_best.get(value_bin)
                if old is None or key < old[0]:
                    if packed_by_row is not None:
                        packed_by_row[int(row_e[j])] = packed[local[j]].tobytes()
                    physical_best[value_bin] = (
                        key,
                        Candidate(
                            row=int(row_e[j]),
                            bp=int(bp_e[j]),
                            cm=float(cm_e[j]),
                            a1=a1_e[j],
                            a2=a2_e[j],
                            source_id=source_id_e[j],
                            missing=int(missing_e[j]),
                            het=int(het_e[j]),
                        ),
                    )
    reader.validator.finish()
    if packed_by_row is not None:
        final_rows = {candidate.row for _, candidate in map_best.values()}
        final_rows.update(candidate.row for _, candidate in physical_best.values())
        packed_by_row = {row: packed_by_row[row] for row in final_rows}
    return {
        "sample_input": sample_input,
        "sample_eligible": sample_eligible,
        "map_best": map_best,
        "physical_best": physical_best,
        "site_counts": counts,
        "n_complete_input": n_complete_input,
        "n_complete_site_pass": n_complete_site_pass,
        "n_complete_eligible": n_complete_eligible,
        "packed_by_row": packed_by_row,
        "bed_sha256": bed_hasher.hexdigest() if bed_hasher is not None else None,
    }


def _load_scan(
    layout: dict[str, Path],
    chrom: str,
    log_audit: dict,
    *,
    hash_inputs: bool,
    retain_packed: bool,
) -> dict:
    """Read and validate the interface once, then scan the BED/BIM pair."""
    ids_text, ids_sha256 = _read_text_sha256(layout["ids"])
    fam_text, fam_sha256 = _read_text_sha256(layout["fam"])
    map_text, map_sha256 = _read_text_sha256(layout["map"])
    ids = parse_ids_text(ids_text, EXPECTED_SAMPLES)
    fam_ids = parse_fam_text(fam_text, EXPECTED_SAMPLES)
    order = sample_permutation(fam_ids, ids)
    _require(order.size == EXPECTED_SAMPLES, "sample order length mismatch")
    map_data = parse_map_text(map_text, chrom)
    bed_width, n_sites = validate_bed_shape(layout["bed"], EXPECTED_SAMPLES)
    validate_log_against_inputs(log_audit, n_sites, EXPECTED_SAMPLES)
    reader = BimReader(layout["bim"], chrom, hash_file=hash_inputs)
    bed = np.memmap(
        layout["bed"],
        dtype=np.uint8,
        mode="r",
        offset=len(BED_MAGIC),
        shape=(n_sites, bed_width),
    )
    scan = _input_scan(
        reader,
        bed,
        order,
        map_data,
        hash_bed=hash_inputs,
        retain_packed=retain_packed,
    )
    _require(
        reader.validator.n_records == n_sites,
        "BIM row count does not match BED shape",
    )
    _require(
        scan["site_counts"]["n_input_sites"] == n_sites,
        "BED row count changed during scan",
    )
    input_hashes: dict | None = None
    if hash_inputs:
        shas = {
            "bed": scan["bed_sha256"],
            "bim": reader.sha256,
            "fam": fam_sha256,
            "log": log_audit["sha256"],
            "ids": ids_sha256,
            "map": map_sha256,
        }
        _require(
            all(isinstance(value, str) for value in shas.values()),
            "input hashing did not complete",
        )
        input_hashes = {}
        for name, path in layout.items():
            input_hashes[name] = {
                "path": str(path),
                "sha256": shas[name],
                "bytes": path.stat().st_size,
            }
    return {
        "ids": ids,
        "fam_ids": fam_ids,
        "order": order,
        "map_data": map_data,
        "bed_width": bed_width,
        "n_sites": n_sites,
        "reader": reader,
        "bed": bed,
        "scan": scan,
        "input_hashes": input_hashes,
    }


def _make_stats(
    root: Path,
    chrom: str,
    layout: dict[str, Path],
    ids: list[str],
    log_audit: dict,
    mask_summary: dict,
    map_data: MapData,
    bed_width: int,
    scan: dict,
    selection: list[Candidate],
    selection_summary: dict,
    bim_summary: dict,
    sample_selected: SampleSiteCounts,
    n_sites: int,
) -> dict:
    site_counts = scan["site_counts"]
    sample_input = scan["sample_input"].as_dict()
    sample_eligible = scan["sample_eligible"].as_dict()
    sample_selected_dict = sample_selected.as_dict()
    sample_input["n_sites"] = n_sites
    sample_eligible["n_sites"] = site_counts["n_eligible"]
    sample_selected_dict["n_sites"] = len(selection)

    anchor_bp = map_data.bp
    anchor_cm = map_data.cm
    anchor_gap_bp = np.diff(anchor_bp)
    anchor_step_cm = np.diff(anchor_cm)
    anchor_count_fields = anchor_gap_threshold_counts(anchor_bp, anchor_cm)
    selected_bp = np.asarray([c.bp for c in selection], dtype=np.int64)
    selected_cm = np.asarray([c.cm for c in selection], dtype=np.float64)
    selected_gap_bp = np.diff(selected_bp)
    selected_step_cm = np.diff(selected_cm)
    map_covered = set(scan["map_best"].keys())
    physical_covered = set(scan["physical_best"].keys())
    map_low = int(cm_bin_indices(np.asarray([anchor_cm[0]]))[0])
    map_high = int(cm_bin_indices(np.asarray([anchor_cm[-1]]))[0])
    physical_low = int(anchor_bp[0] // PHYSICAL_BIN)
    physical_high = int(anchor_bp[-1] // PHYSICAL_BIN)
    return {
        "schema": "wheat_lr1964_markers.stats.v1",
        "chrom": chrom,
        "root": str(root),
        "n_samples": EXPECTED_SAMPLES,
        "sample_order": ids,
        "sample_order_source": "cohort_v1/lr.ids",
        "bed_source": str(layout["bed"].parent),
        "lr_log": log_audit,
        "input_files": {name: str(path) for name, path in layout.items()},
        "parameters": {
            "min_maf": MIN_MAF,
            "max_missing": MAX_MISSING,
            "expected_log_geno": EXPECTED_GENO,
            "expected_log_maf": EXPECTED_MAF,
            "max_heterozygous_site_fraction": MAX_HET,
            "site_missing_policy": "fatal if recomputed missing >10%",
            "site_maf_policy": "fatal if recomputed MAF <2%",
            "site_het_policy": "exclude if heterozygous fraction >2%; not a run-fatal check",
            "bed_source_rule": "chr3A/chr3B/chr3D -> bed_fix_v1; all other chroms -> bed_v1",
            "map_bin_cm": CM_BIN,
            "physical_bin_bp": PHYSICAL_BIN,
            "anchor_rule": "linear_interpolation_within_first_last_anchor_only",
            "gap_bp_strictly_greater_than": GAP_BP_THRESHOLD,
            "gap_cm_strictly_greater_than": GAP_CM_THRESHOLD,
            "gap_threshold_equality": "equality at either threshold is high resolution and not a hole",
            "mask_sidecar_sites": "selected markers only",
            "selection_grids": "union of one qualified SNP per 0.005 cM bin and per 100 kb bin",
            "priority": "missing_count, het_count, distance_to_bin_center, bp, source_row",
            "maf_definition": "minor allele copies divided by called allele copies",
            "missing_definition": "missing genotypes divided by 1964 LR samples",
            "site_het_definition": "heterozygous LR genotypes divided by 1964 LR samples",
            "complete_homozygous_definition": "all 1964 LR samples non-missing and homozygous",
            "ref_alt_mapping": "REF=BIM_A2, ALT=BIM_A1",
            "bed_code_gt": {"0": "1/1", "1": "./.", "2": "0/1", "3": "0/0"},
        },
        "map": {
            "n_anchors": int(anchor_bp.size),
            "first_bp": int(anchor_bp[0]),
            "last_bp": int(anchor_bp[-1]),
            "first_cm": float(anchor_cm[0]),
            "last_cm": float(anchor_cm[-1]),
            "cM_span": float(anchor_cm[-1] - anchor_cm[0]),
            "max_anchor_gap_bp": int(anchor_gap_bp.max()) if anchor_gap_bp.size else 0,
            "max_anchor_step_cm": float(anchor_step_cm.max()) if anchor_step_cm.size else 0.0,
            **anchor_count_fields,
            "largest_anchor_gaps_bp": gap_examples(anchor_gap_bp, anchor_bp),
            "largest_anchor_steps_cm": gap_examples(anchor_step_cm, anchor_cm),
            "anchors_inside_rule": "no extrapolation beyond first or last anchor",
        },
        "site_filters": {
            **site_counts,
            "n_complete_homozygous_input": scan["n_complete_input"],
            "n_complete_homozygous_site_pass": scan["n_complete_site_pass"],
            "n_complete_homozygous_eligible": scan["n_complete_eligible"],
        },
        "site_qc": {
            "recomputed_from_bed": True,
            "missing_fatal_above": MAX_MISSING,
            "maf_fatal_below": MIN_MAF,
            "n_pass_missing": site_counts["n_pass_missing"],
            "n_pass_maf": site_counts["n_pass_maf"],
            "max_observed_missing_fraction": site_counts[
                "max_observed_missing_fraction"
            ],
            "min_observed_maf": site_counts["min_observed_maf"],
        },
        "stages": {
            "input": sample_input,
            "eligible": sample_eligible,
            "selected": sample_selected_dict,
        },
        "selection": {
            **selection_summary,
            "n_selected_markers": len(selection),
            "n_map_bins_expected": max(0, map_high - map_low + 1),
            "map_bins": bin_gap_summary(map_covered, map_low, map_high, "map"),
            "n_physical_bins_expected": max(0, physical_high - physical_low + 1),
            "physical_bins": bin_gap_summary(
                physical_covered, physical_low, physical_high, "physical"
            ),
            "selected_max_gap_bp": int(selected_gap_bp.max()) if selected_gap_bp.size else 0,
            "selected_max_step_cm": float(selected_step_cm.max()) if selected_step_cm.size else 0.0,
            "selected_gaps": gap_examples(selected_gap_bp, selected_bp),
            "selected_steps_cm": gap_examples(selected_step_cm, selected_cm),
        },
        "mask": mask_summary,
        "duplicates": {
            **bim_summary,
            "policy": "streaming audit; final union is collapsed to one record per coordinate by the same priority",
        },
        "bed": {
            "n_samples": EXPECTED_SAMPLES,
            "n_sites": n_sites,
            "snp_major_bytes_per_variant": bed_width,
            "n_output_sites": len(selection),
        },
        "alignment_key": {
            "format": "chrom:bp",
            "vcf_id_example": f"{chrom}:{selection[0].bp if selection else 0}",
            "map_id": "same as VCF ID",
            "single_record_per_coordinate": True,
        },
        "limitations": [
            "LR-only status is checked by exact cohort_v1/lr.ids and FAM set equality; no external phenotype check is performed.",
            "chr3A, chr3B and chr3D are forced to bed_fix_v1/<chrom>; bed_v1 files for those chromosomes are never read.",
            "lr.log is audited for recorded options, keep path, chromosome, sample/variant counts and successful BED writing; PLINK2 is not re-run.",
            "Actual site missingness and MAF are recomputed from the BED and are fatal above 10% / below 2%, regardless of lr.log; het<=2% remains a selection filter.",
            "BIM has no REF/ALT columns; VCF REF/ALT follows PLINK2 A1=ALT, A2=REF. Per-record re-validation against source .pvar is not implemented.",
            "Unphased and missing calls are intentionally retained; no phase or imputation is done.",
            "Selection is based on the LR panel and map geometry; it is not independent of source site ascertainment.",
            "lr.resolution.tsv covers selected markers only; original-anchor sites are high, and other sites are low only for enclosing anchor gaps strictly >2 Mb or >2 cM.",
            "lr.holes.tsv lists adjacent selected-marker pairs strictly >2 Mb or >2 cM; equality at either threshold is not a hole.",
            "Anchor-gap statistics count strictly >2 Mb, not >=2 Mb; equality is retained at high resolution and is not masked.",
            "Physical/cM bin gaps are recorded but not filled by extrapolation.",
        ],
    }


def _iter_vcf_lines(
    chrom: str,
    ids: Sequence[str],
    order: np.ndarray,
    selection: Sequence[Candidate],
    bim_last_bp: int,
    packed_by_row: dict[int, bytes],
    bed_width: int,
    sample_selected: SampleSiteCounts,
):
    """Yield the complete uncompressed VCF text, in 1,024-row batches.

    Selected packed BED rows are retained from the one BED pass, so writing or
    verifying the VCF never seeks back into the BED memmap.
    """
    for line in make_vcf_header(chrom, bim_last_bp, ids):
        yield line + "\n"
    for start in range(0, len(selection), 1024):
        batch = selection[start : start + 1024]
        raw_rows = b"".join(packed_by_row[candidate.row] for candidate in batch)
        _require(
            len(raw_rows) == len(batch) * bed_width,
            "retained BED row width mismatch",
        )
        packed = np.frombuffer(raw_rows, dtype=np.uint8).reshape(len(batch), bed_width)
        codes = decode_bed_rows(packed, order)
        sample_selected.add(codes)
        for candidate, row_codes in zip(batch, codes):
            yield format_vcf_record(chrom, candidate, row_codes) + "\n"


def _write_vcf_and_map(
    root: Path,
    chrom: str,
    ids: Sequence[str],
    order: np.ndarray,
    selection: list[Candidate],
    bim_last_bp: int,
    packed_by_row: dict[int, bytes],
    bed_width: int,
) -> tuple[SampleSiteCounts, Path, Path]:
    _prepare_output(root, chrom, _uid())
    vcf_path = root / "markers_v1" / chrom / "lr.vcf.gz"
    map_path = root / "markers_v1" / chrom / "lr.map"
    sample_selected = SampleSiteCounts(EXPECTED_SAMPLES)
    # A larger raw buffer coalesces the small compressed chunks emitted by
    # GzipFile.  Chunking the text writes changes no VCF content.
    with vcf_path.open("xb", buffering=1 << 20) as raw:
        with gzip.GzipFile(
            filename="",
            mode="wb",
            fileobj=raw,
            compresslevel=6,
            mtime=0,
        ) as gz:
            pending: list[str] = []
            for line in _iter_vcf_lines(
                chrom,
                ids,
                order,
                selection,
                bim_last_bp,
                packed_by_row,
                bed_width,
                sample_selected,
            ):
                pending.append(line)
                if len(pending) >= 256:
                    gz.write("".join(pending).encode("utf-8"))
                    pending.clear()
            if pending:
                gz.write("".join(pending).encode("utf-8"))
    with map_path.open("x", encoding="utf-8", buffering=1 << 20) as handle:
        for candidate in selection:
            handle.write(format_map_record(chrom, candidate) + "\n")
    return sample_selected, vcf_path, map_path


def _write_mask_sidecars(root: Path, chrom: str, mask: dict) -> dict[str, Path]:
    out = root / "markers_v1" / chrom
    paths: dict[str, Path] = {}
    for name in MASK_FILENAMES:
        path = out / name
        _require(not path.exists() and not path.is_symlink(), f"sidecar already exists: {path}")
        with path.open("x", encoding="utf-8", newline="") as handle:
            handle.write(mask["texts"][name])
        paths[name] = path
    return paths


def _execute(
    root: Path, chrom: str, uid: int, layout: dict[str, Path], log_audit: dict
) -> dict:
    loaded = _load_scan(
        layout,
        chrom,
        log_audit,
        hash_inputs=True,
        retain_packed=True,
    )
    ids = loaded["ids"]
    order = loaded["order"]
    map_data = loaded["map_data"]
    n_sites = loaded["n_sites"]
    reader = loaded["reader"]
    scan = loaded["scan"]
    bed = loaded["bed"]
    bed_width = loaded["bed_width"]
    input_hashes = loaded["input_hashes"]
    _require(input_hashes is not None, "input hashes were not collected")
    _require(scan["packed_by_row"] is not None, "selected BED rows were not retained")
    selection, selection_summary = finalize_selection(
        scan["map_best"], scan["physical_best"]
    )
    _require(len(selection) > 0, "no eligible markers selected")
    mask = build_mask_sidecars(chrom, selection, map_data)
    script_path = Path(__file__).resolve()
    script_hash = sha256_file(script_path)
    sample_selected, vcf_path, map_path = _write_vcf_and_map(
        root,
        chrom,
        ids,
        order,
        selection,
        int(reader.validator.last_bp or map_data.bp[-1]),
        scan["packed_by_row"],
        bed_width,
    )
    mask_paths = _write_mask_sidecars(root, chrom, mask)
    stats_path = root / "markers_v1" / chrom / "lr.stats.json"
    stats = _make_stats(
        root,
        chrom,
        layout,
        ids,
        log_audit,
        mask["summary"],
        map_data,
        bed_width,
        scan,
        selection,
        selection_summary,
        reader.validator.summary(),
        sample_selected,
        n_sites,
    )
    _write_json(stats_path, stats)
    manifest_path = root / "markers_v1" / chrom / "lr.manifest.json"
    manifest = {
        "schema": "wheat_lr1964_markers.manifest.v1",
        "status": "complete",
        "mode": "execute",
        "root": str(root),
        "chrom": chrom,
        "bed_source": str(layout["bed"].parent),
        "script": {"path": str(script_path), "sha256": script_hash},
        "command": list(sys.argv),
        "inputs": input_hashes,
        "lr_log": log_audit,
        "site_qc": stats["site_qc"],
        "mask": stats["mask"],
        "outputs": {
            "lr.vcf.gz": {
                "sha256": sha256_file(vcf_path),
                "bytes": vcf_path.stat().st_size,
            },
            "lr.map": {
                "sha256": sha256_file(map_path),
                "bytes": map_path.stat().st_size,
            },
            "lr.resolution.tsv": {
                "sha256": sha256_file(mask_paths["lr.resolution.tsv"]),
                "bytes": mask_paths["lr.resolution.tsv"].stat().st_size,
            },
            "lr.holes.tsv": {
                "sha256": sha256_file(mask_paths["lr.holes.tsv"]),
                "bytes": mask_paths["lr.holes.tsv"].stat().st_size,
            },
            "lr.stats.json": {
                "sha256": sha256_file(stats_path),
                "bytes": stats_path.stat().st_size,
            },
        },
        "n_samples": EXPECTED_SAMPLES,
        "n_input_sites": n_sites,
        "n_map_anchors": int(map_data.bp.size),
        "n_selected_markers": len(selection),
        "sample_order": "cohort_v1/lr.ids",
        "alignment_key": "chrom:bp (VCF ID and MAP ID)",
        "ref_alt_mapping": "REF=BIM_A2, ALT=BIM_A1",
        "bed_gt_code": {"0": "1/1", "1": "./.", "2": "0/1", "3": "0/0"},
        "limitations": stats["limitations"],
    }
    _write_json(manifest_path, manifest)
    del bed
    return {
        "mode": "execute",
        "status": "complete",
        "root": str(root),
        "chrom": chrom,
        "out": str(manifest_path.parent),
        "n_selected_markers": len(selection),
        "sidecars": {name: str(path) for name, path in mask_paths.items()},
        "manifest": str(manifest_path),
    }


def _check_recovery_state(root: Path, chrom: str, uid: int) -> dict:
    """Fail closed unless this is the exact H1964d chr6D partial state."""
    _require(chrom == RECOVERY_CHROM, f"recovery is limited to {RECOVERY_CHROM}")
    _require(
        str(root) == str(RECOVERY_ROOT),
        f"recovery is limited to root {RECOVERY_ROOT}",
    )
    _assert_owned_path(root, uid, directory=True)
    markers = root / "markers_v1"
    _assert_owned_path(markers, uid, directory=True)
    marker_entries = sorted(path.name for path in markers.iterdir())
    _require(
        marker_entries == [chrom],
        f"recovery requires markers_v1 to contain only {chrom}: {marker_entries!r}",
    )
    out = markers / chrom
    _assert_owned_path(out, uid, directory=True)
    output_entries = sorted(path.name for path in out.iterdir())
    expected_names = sorted(RECOVERY_FIXED_OUTPUTS)
    _require(
        output_entries == expected_names,
        "recovery requires exactly the four R1964d artifacts and no stats/manifest: "
        f"{output_entries!r}",
    )
    artifacts: dict[str, bytes] = {}
    for name, expected in RECOVERY_FIXED_OUTPUTS.items():
        path = out / name
        _assert_owned_path(path, uid, directory=False)
        raw = path.read_bytes()
        actual_sha = hashlib.sha256(raw).hexdigest()
        _require(
            actual_sha == expected["sha256"],
            f"recovery artifact SHA mismatch for {name}: "
            f"{actual_sha} != {expected['sha256']}",
        )
        _require(
            len(raw) == expected["bytes"],
            f"recovery artifact size mismatch for {name}: "
            f"{len(raw)} != {expected['bytes']}",
        )
        artifacts[name] = raw
    return {"markers": markers, "out": out, "artifacts": artifacts}


def _check_recovery_inputs(input_hashes: dict) -> None:
    _require(
        isinstance(input_hashes, dict)
        and set(input_hashes) == set(RECOVERY_FIXED_INPUTS),
        "recovery input allowlist does not match the six H1964d inputs",
    )
    expected_layout = _interface(RECOVERY_ROOT, RECOVERY_CHROM)
    for name, expected in RECOVERY_FIXED_INPUTS.items():
        entry = input_hashes.get(name)
        _require(isinstance(entry, dict), f"recovery input missing: {name}")
        _require(
            entry.get("path") == str(expected_layout[name]),
            f"recovery input path mismatch for {name}: {entry.get('path')!r}",
        )
        _require(
            entry.get("sha256") == expected["sha256"],
            f"recovery input SHA mismatch for {name}: "
            f"{entry.get('sha256')!r} != {expected['sha256']}",
        )
        _require(
            entry.get("bytes") == expected["bytes"],
            f"recovery input size mismatch for {name}: "
            f"{entry.get('bytes')!r} != {expected['bytes']}",
        )


def _verify_recovery_vcf(
    raw: bytes,
    chrom: str,
    ids: Sequence[str],
    order: np.ndarray,
    selection: Sequence[Candidate],
    bim_last_bp: int,
    packed_by_row: dict[int, bytes],
    bed_width: int,
) -> dict:
    """Compare the existing VCF content, including every GT field, line by line."""
    sample_selected = SampleSiteCounts(EXPECTED_SAMPLES)
    expected_lines = _iter_vcf_lines(
        chrom,
        ids,
        order,
        selection,
        bim_last_bp,
        packed_by_row,
        bed_width,
        sample_selected,
    )
    digest = hashlib.sha256()
    line_number = 0
    try:
        with gzip.GzipFile(fileobj=io.BytesIO(raw), mode="rb") as handle:
            for actual in handle:
                try:
                    expected_line = next(expected_lines)
                except StopIteration as exc:
                    raise ValidationError(
                        "lr.vcf.gz has more lines than the recomputed VCF"
                    ) from exc
                expected_bytes = expected_line.encode("utf-8")
                digest.update(expected_bytes)
                line_number += 1
                _require(
                    actual == expected_bytes,
                    f"lr.vcf.gz content mismatch at line {line_number}",
                )
            try:
                next(expected_lines)
            except StopIteration:
                pass
            else:
                raise ValidationError("lr.vcf.gz is missing recomputed lines")
    except ValidationError:
        raise
    except (OSError, EOFError) as exc:
        raise ValidationError(f"invalid lr.vcf.gz gzip stream: {exc}") from exc
    return {
        "content_sha256": digest.hexdigest(),
        "line_count": line_number,
        "sample_selected": sample_selected,
    }


def _prepare_recovery(
    root: Path,
    chrom: str,
    uid: int,
    layout: dict[str, Path],
    log_audit: dict,
) -> dict:
    """Verify the exact partial state and recompute all four artifacts in memory."""
    state = _check_recovery_state(root, chrom, uid)
    loaded = _load_scan(
        layout,
        chrom,
        log_audit,
        hash_inputs=True,
        retain_packed=True,
    )
    input_hashes = loaded["input_hashes"]
    _require(input_hashes is not None, "recovery input hashes were not collected")
    _check_recovery_inputs(input_hashes)
    ids = loaded["ids"]
    order = loaded["order"]
    map_data = loaded["map_data"]
    n_sites = loaded["n_sites"]
    bed_width = loaded["bed_width"]
    reader = loaded["reader"]
    scan = loaded["scan"]
    selection, selection_summary = finalize_selection(
        scan["map_best"], scan["physical_best"]
    )
    _require(len(selection) > 0, "no eligible markers selected")
    _require(
        scan["packed_by_row"] is not None,
        "selected BED rows were not retained for recovery",
    )
    mask = build_mask_sidecars(chrom, selection, map_data)
    artifacts = state["artifacts"]
    expected_map = "".join(
        format_map_record(chrom, candidate) + "\n" for candidate in selection
    ).encode("utf-8")
    _require(artifacts["lr.map"] == expected_map, "lr.map content differs from recomputation")
    recomputed_artifacts = {
        "lr.map": {
            "content_sha256": hashlib.sha256(expected_map).hexdigest(),
            "bytes": len(expected_map),
        }
    }
    content_equal = {"lr.map": True}
    for name in MASK_FILENAMES:
        expected_bytes = mask["texts"][name].encode("utf-8")
        _require(
            artifacts[name] == expected_bytes,
            f"{name} content differs from recomputation",
        )
        recomputed_artifacts[name] = {
            "content_sha256": hashlib.sha256(expected_bytes).hexdigest(),
            "bytes": len(expected_bytes),
        }
        content_equal[name] = True
    bim_last_bp = int(reader.validator.last_bp or map_data.bp[-1])
    vcf_verification = _verify_recovery_vcf(
        artifacts["lr.vcf.gz"],
        chrom,
        ids,
        order,
        selection,
        bim_last_bp,
        scan["packed_by_row"],
        bed_width,
    )
    recomputed_artifacts["lr.vcf.gz"] = {
        "content_sha256": vcf_verification["content_sha256"],
        "line_count": vcf_verification["line_count"],
    }
    content_equal["lr.vcf.gz"] = True
    sample_selected = vcf_verification["sample_selected"]
    stats = _make_stats(
        root,
        chrom,
        layout,
        ids,
        log_audit,
        mask["summary"],
        map_data,
        bed_width,
        scan,
        selection,
        selection_summary,
        reader.validator.summary(),
        sample_selected,
        n_sites,
    )
    script_path = Path(__file__).resolve()
    recovery_script_sha256 = sha256_file(script_path)
    recovery = {
        "kind": "one_time_h1964d_missing_stats_manifest_only",
        "one_time": True,
        "explicit_mode": "recover",
        "root": str(root),
        "chrom": chrom,
        "original_failure": RECOVERY_ORIGINAL_FAILURE,
        "original_runner": {
            "path": str(script_path),
            "sha256": RECOVERY_ORIGINAL_RUNNER_SHA256,
        },
        "recovery_runner": {
            "path": str(script_path),
            "sha256": recovery_script_sha256,
        },
        "original_runner_sha256": RECOVERY_ORIGINAL_RUNNER_SHA256,
        "recovery_runner_sha256": recovery_script_sha256,
        "existing_artifacts": {
            name: {
                "sha256": RECOVERY_FIXED_OUTPUTS[name]["sha256"],
                "bytes": RECOVERY_FIXED_OUTPUTS[name]["bytes"],
            }
            for name in RECOVERY_FIXED_OUTPUTS
        },
        "recomputed_artifacts": recomputed_artifacts,
        "content_equal": content_equal,
        "original_artifacts_rewritten": False,
    }
    return {
        "state": state,
        "loaded": loaded,
        "selection": selection,
        "mask": mask,
        "stats": stats,
        "recovery": recovery,
        "script_path": script_path,
        "script_sha256": recovery_script_sha256,
        "vcf_content_sha256": vcf_verification["content_sha256"],
        "vcf_line_count": vcf_verification["line_count"],
        "recomputed_artifacts": recomputed_artifacts,
    }


def _recovery_manifest(
    root: Path,
    chrom: str,
    loaded: dict,
    stats: dict,
    recovery: dict,
    script_path: Path,
    script_sha256: str,
    stats_path: Path,
) -> dict:
    input_hashes = loaded["input_hashes"]
    _require(input_hashes is not None, "recovery manifest inputs are missing")
    stats_sha = sha256_file(stats_path)
    stats_bytes = stats_path.stat().st_size
    recovery_manifest = dict(recovery)
    recovery_manifest["stats_output"] = {
        "name": "lr.stats.json",
        "sha256": stats_sha,
        "bytes": stats_bytes,
    }
    outputs = {}
    for name in ("lr.vcf.gz", "lr.map", "lr.resolution.tsv", "lr.holes.tsv"):
        outputs[name] = {
            "sha256": RECOVERY_FIXED_OUTPUTS[name]["sha256"],
            "bytes": RECOVERY_FIXED_OUTPUTS[name]["bytes"],
        }
    outputs["lr.stats.json"] = {"sha256": stats_sha, "bytes": stats_bytes}
    return {
        "schema": "wheat_lr1964_markers.manifest.v1",
        "status": "complete",
        "mode": "execute",
        "root": str(root),
        "chrom": chrom,
        "bed_source": stats["bed_source"],
        "script": {"path": str(script_path), "sha256": script_sha256},
        "command": list(sys.argv),
        "inputs": input_hashes,
        "lr_log": stats["lr_log"],
        "site_qc": stats["site_qc"],
        "mask": stats["mask"],
        "outputs": outputs,
        "recovery": recovery_manifest,
        "n_samples": EXPECTED_SAMPLES,
        "n_input_sites": loaded["n_sites"],
        "n_map_anchors": int(loaded["map_data"].bp.size),
        "n_selected_markers": stats["selection"]["n_selected_markers"],
        "sample_order": "cohort_v1/lr.ids",
        "alignment_key": "chrom:bp (VCF ID and MAP ID)",
        "ref_alt_mapping": "REF=BIM_A2, ALT=BIM_A1",
        "bed_gt_code": {"0": "1/1", "1": "./.", "2": "0/1", "3": "0/0"},
        "limitations": stats["limitations"],
    }


def _recover(
    root: Path,
    chrom: str,
    uid: int,
    layout: dict[str, Path],
    log_audit: dict,
    *,
    write: bool,
) -> dict:
    prepared = _prepare_recovery(root, chrom, uid, layout, log_audit)
    stats = prepared["stats"]
    recovery = prepared["recovery"]
    script_path = prepared["script_path"]
    script_sha256 = prepared["script_sha256"]
    out = root / "markers_v1" / chrom
    stats_path = out / "lr.stats.json"
    manifest_path = out / "lr.manifest.json"
    planned_stats = dict(stats)
    if write:
        recovery["stats_written_exclusively"] = True
        planned_stats["recovery"] = dict(recovery)
        _write_json(stats_path, planned_stats)
        manifest = _recovery_manifest(
            root,
            chrom,
            prepared["loaded"],
            planned_stats,
            recovery,
            script_path,
            script_sha256,
            stats_path,
        )
        _write_json(manifest_path, manifest)
        return {
            "mode": "recover",
            "status": "complete",
            "writes": 2,
            "root": str(root),
            "chrom": chrom,
            "out": str(out),
            "stats": str(stats_path),
            "manifest": str(manifest_path),
            "n_selected_markers": len(prepared["selection"]),
            "original_runner_sha256": RECOVERY_ORIGINAL_RUNNER_SHA256,
            "recovery_runner_sha256": script_sha256,
            "original_artifacts": {
                name: RECOVERY_FIXED_OUTPUTS[name]["sha256"]
                for name in RECOVERY_FIXED_OUTPUTS
            },
            "vcf_content_sha256": prepared["vcf_content_sha256"],
            "recomputed_artifacts": prepared["recomputed_artifacts"],
        }
    preview_recovery = dict(recovery)
    preview_recovery["stats_written_exclusively"] = False
    preview_stats = dict(stats)
    preview_stats["recovery"] = preview_recovery
    planned_recovery = dict(recovery)
    planned_recovery["stats_written_exclusively"] = True
    planned_stats = dict(stats)
    planned_stats["recovery"] = planned_recovery
    return {
        "mode": "recover_preflight",
        "status": "ready",
        "writes": 0,
        "root": str(root),
        "chrom": chrom,
        "n_selected_markers": len(prepared["selection"]),
        "original_runner_sha256": RECOVERY_ORIGINAL_RUNNER_SHA256,
        "recovery_runner_sha256": script_sha256,
        "original_artifacts": {
            name: RECOVERY_FIXED_OUTPUTS[name]["sha256"]
            for name in RECOVERY_FIXED_OUTPUTS
        },
        "recomputed_artifacts": prepared["recomputed_artifacts"],
        "vcf_content_sha256": prepared["vcf_content_sha256"],
        "vcf_line_count": prepared["vcf_line_count"],
        "would_write": [str(stats_path), str(manifest_path)],
        "planned_stats_sha256": hashlib.sha256(
            _json_text(planned_stats).encode("utf-8")
        ).hexdigest(),
        "preview_stats_sha256": hashlib.sha256(
            _json_text(preview_stats).encode("utf-8")
        ).hexdigest(),
    }


def _uid() -> int:
    return os.getuid()


def _preflight_common(
    root_arg: Path, chrom: str, uid: int, *, fresh_output: bool = True
) -> tuple[Path, dict[str, Path]]:
    chrom = _validate_chrom(chrom)
    root = _assert_owned_path(root_arg, uid, directory=True)
    for name in ("cohort_v1", "maps_v1"):
        _assert_owned_path(root / name, uid, directory=True)
    bed_root = _assert_owned_path(
        root / bed_source_name(chrom), uid, directory=True
    )
    _assert_owned_path(bed_root / chrom, uid, directory=True)
    layout = _interface(root, chrom)
    for path in layout.values():
        _assert_owned_path(path, uid, directory=False)
    if fresh_output:
        _check_output(root, chrom, uid)
    return root, layout


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--chrom", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--dry-run", action="store_true")
    mode.add_argument("--execute", action="store_true")
    mode.add_argument(
        "--recover",
        action="store_true",
        help="explicit one-time H1964d chr6D recovery; requires exact fixed state",
    )
    mode.add_argument(
        "--recover-preflight",
        action="store_true",
        help="read-only verification of the same exact recovery state",
    )
    args = parser.parse_args(argv)
    uid = _uid()
    try:
        chrom = _validate_chrom(args.chrom)
        recovery_mode = args.recover or args.recover_preflight
        root, layout = _preflight_common(
            args.root, chrom, uid, fresh_output=not recovery_mode
        )
        log_audit = audit_lr_log(layout["log"], root, chrom)
        if args.dry_run:
            result = _run_dry(root, chrom, uid, layout, log_audit)
        elif args.execute:
            result = _execute(root, chrom, uid, layout, log_audit)
        else:
            result = _recover(
                root,
                chrom,
                uid,
                layout,
                log_audit,
                write=bool(args.recover),
            )
        print(json.dumps(result, sort_keys=True))
        return 0
    except (ValidationError, OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
