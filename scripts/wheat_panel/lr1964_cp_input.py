#!/usr/bin/env python3
"""Build the diploid all-vs-all ChromoPainter input for the 1964 LR panel.

For one literal wheat chromosome this command first verifies the PH
acceptance sentinel ``phase_v1/<chrom>/ACCEPTED.json``.  The sentinel must
have ``status=complete``, the requested ``chrom``, and lowercase SHA-256
values for its same-directory ``lr.vcf.gz``, ``markers_v1/<chrom>/lr.map``,
``markers_v1/<chrom>/lr.manifest.json``, and ``cohort_v1/lr.ids`` that match
the actual files.  Missing, malformed, stale, symlinked, or wrong-owner
inputs stop the build before any output directory is created.  The command
then reads those files, validates them strictly, applies the reviewed marker
grid, and writes only ``cp_input_v2/<chrom>/`` with:

    lr.phase, lr.ids, lr.rec, markers.tsv, summary.json, SHA256SUMS

The previous ``cp_input_v1`` root is permanently deprecated and is neither read
nor written by this module.  The phase write streams the header followed by
the haplotype rows.  Before
summary.json or SHA256SUMS is published, the builder reopens the four data
files and verifies, line by line, the declared positions, row lengths, all
3928 phase rows, the 1964 individual IDs, and the rec positions/rates.

No ChromoPainter or Beagle process is started by this module.

Diploid phase format (source-checked in the local fs checkout):
  * A new-style phase file (third line starts with ``P``) puts the **total
    number of haplotype rows** on line 1 and the number of sites on line 2.
    Without ``-j``, ``ChromoPainterData.c:290`` sets ``hapsperind=2`` and
    ``ChromoPainterData.c:313-318`` sets ``nind = total_haplotypes / 2``.
    Thus 1964 diploid individuals require first line 3928 and 3928 rows in
    consecutive pairs (``lr.ids`` still has one row per individual).
  * All-vs-all makes each included individual its own donor population
    (``ChromoPainterDonors.c:421-430``).
  * For each recipient, ``setIndAsRecipient`` omits the recipient individual
    and appends both haplotypes of every other individual
    (``ChromoPainterData.c:90-129``).  The sampler normalizes with
    ``current_donor_nind * hapsperind`` and subtracts ``hapsperind`` from the
    self donor panel (``ChromoPainterSampler.c:709-723``).  Therefore both
    self haplotypes are excluded: 1963 donor individuals and 3926 donor
    haplotypes for each recipient.
  * ``-a start end`` is a 1-based inclusive **individual** range, decremented
    to zero-based at parse time; ``-a 0 0`` selects every individual
    (``ChromoPainterMutEM.c:425-441``).  This module never adds ``-j``.

The reviewed map/rate arithmetic is reproduced from the earlier LR24 input
builder: rates are (next cM - current cM) / (100 * bp interval), rendered at
12 significant digits before integration, a 1e-15 per-bp floor is applied,
and the selected-marker rec rates are written at 17 significant digits with
a zero tail rate.  Markers are the union of the marker nearest each nonempty
0.05 cM bin center and each nonempty 500 kb bin center, with the first and
last map markers forced.  Low-resolution diagnostics (empty bins and selected
gaps) are recorded in summary.json.  The selection is marker-level only; no
sample, donor, or chromosome subset is introduced.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import sys
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, ROUND_FLOOR
from pathlib import Path
from typing import Callable, Iterable, Iterator, Mapping, Sequence, TextIO

RUN_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
OUTPUT_BASE = RUN_ROOT / "cp_input_v2"
CP_SOURCE_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "44run_finescale_ibd_pilot/finestructure_official_8b30759"
)
CP_BIN = CP_SOURCE_ROOT / "build" / "fs"
EXPECTED_SAMPLES = 1964
HAPS_PER_INDIVIDUAL = 2
EXPECTED_HAPLOTYPES = EXPECTED_SAMPLES * HAPS_PER_INDIVIDUAL
HAPLOID_FLAG = False
CHROMS = tuple(
    f"chr{index}{subgenome}"
    for subgenome in ("A", "B", "D")
    for index in range(1, 8)
)
GENETIC_BIN_CM = Decimal("0.05")
PHYSICAL_BIN_BP = 500_000
RATE_SIGNIFICANT_DIGITS = 12
RATE_FLOOR = 1e-15
REC_RATE_FORMAT = ".17g"
SCHEMA = "wheat_cp_lr1964_cp_input_v2"
DATA_FILENAMES = ("lr.phase", "lr.ids", "lr.rec", "markers.tsv")
SUMMARY_FILENAME = "summary.json"
SHA_FILENAME = "SHA256SUMS"
OUTPUT_FILENAMES = DATA_FILENAMES + (SUMMARY_FILENAME, SHA_FILENAME)
ID_POP_DESCRIPTION = "individual ID (same in columns 1 and 2)"
ACCEPTED_FILENAME = "ACCEPTED.json"
ACCEPTED_STATUS = "complete"
ACCEPTED_HASH_FIELDS = (
    "vcf_sha256",
    "map_sha256",
    "ids_sha256",
    "marker_manifest_sha256",
)
ACCEPTED_REQUIRED_FIELDS = ("status", "chrom", *ACCEPTED_HASH_FIELDS)

_BP_RE = re.compile(r"^[0-9]+$")
_ALLELE_RE = re.compile(r"^[ACGT]+$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


class InputBuildError(ValueError):
    """Raised when the source data violate the frozen input contract."""


@dataclass(frozen=True)
class MapRow:
    index: int
    chrom: str
    marker_id: str
    cm_text: str
    cm: Decimal
    bp: int


@dataclass(frozen=True)
class SelectedMarker:
    index: int
    marker_id: str
    cm_text: str
    bp: int
    ref: str
    alt: str


@dataclass
class MarkerSelection:
    n_markers: int
    header_present: bool
    indices: tuple[int, ...]
    first: MapRow
    last: MapRow
    site_selection: dict
    low_resolution: dict


@dataclass
class PreparedInput:
    chrom: str
    cohort_ids: tuple[str, ...]
    selected: tuple[SelectedMarker, ...]
    hap_rows: tuple[bytearray, ...]
    rec_rates: tuple[float, ...]
    map_meta: dict
    site_selection: dict
    low_resolution: dict
    genetic_length: dict
    genotype_meta: dict

    @property
    def n_haplotypes(self) -> int:
        return len(self.hap_rows)

    def phase_header_bytes(self) -> bytes:
        positions = " ".join(str(marker.bp) for marker in self.selected)
        return (
            f"{len(self.hap_rows)}\n{len(self.selected)}\nP {positions}\n"
        ).encode("utf-8")

    def phase_file_chunks(self) -> Iterator[bytes]:
        """Yield the three phase header lines and then every haplotype row."""
        yield self.phase_header_bytes()
        yield from self.phase_chunks()

    def phase_chunks(self) -> Iterator[bytes]:
        n_sites = len(self.selected)
        if not self.selected:
            raise InputBuildError("No selected markers")
        if len(self.selected) != len(self.rec_rates):
            raise InputBuildError("Selected-marker and rec-rate counts differ")
        if len(self.hap_rows) != HAPS_PER_INDIVIDUAL * len(self.cohort_ids):
            raise InputBuildError("Phase row count is not two per individual")
        for index, row in enumerate(self.hap_rows):
            if len(row) != n_sites:
                raise InputBuildError(
                    f"Phase row {index + 1} has {len(row)} sites, expected {n_sites}"
                )
            if any(base not in (48, 49) for base in row):
                raise InputBuildError(
                    f"Phase row {index + 1} contains a non-0/1 allele code"
                )
            yield bytes(row) + b"\n"

    def phase_bytes(self) -> bytes:
        return self.phase_header_bytes() + b"".join(self.phase_chunks())

    def ids_bytes(self) -> bytes:
        # Column 2 is a population identifier.  In all-vs-all mode CP compares
        # it with individual donor labels in the donor-list/genotype-2
        # reallocation path, so every individual needs its own population ID.
        return "".join(
            f"{iid}\t{iid}\t1\n" for iid in self.cohort_ids
        ).encode("utf-8")

    def markers_bytes(self) -> bytes:
        lines = ["chrom\tpos\tid\tref\talt\n"]
        for marker in self.selected:
            lines.append(
                f"{self.chrom}\t{marker.bp}\t{marker.marker_id}\t"
                f"{marker.ref}\t{marker.alt}\n"
            )
        return "".join(lines).encode("utf-8")

    def rec_bytes(self) -> bytes:
        lines = ["start.pos recom.rate.perbp\n"]
        for marker, rate in zip(self.selected, self.rec_rates):
            lines.append(f"{marker.bp}\t{rate:.{17}g}\n")
        return "".join(lines).encode("utf-8")

    @property
    def expected_donor_individuals_per_recipient(self) -> int:
        return len(self.cohort_ids) - 1

    @property
    def expected_donor_haplotypes_per_recipient(self) -> int:
        return self.expected_donor_individuals_per_recipient * HAPS_PER_INDIVIDUAL

    def base_summary(self) -> dict:
        return {
            "schema": SCHEMA,
            "chromosome": self.chrom,
            "subgenome": self.chrom[-1],
            "status": "prepared_not_run",
            "counts": {
                "input_markers": self.map_meta["n_markers"],
                "selected_markers": len(self.selected),
                "individuals": len(self.cohort_ids),
                "haplotypes_in_phase": self.n_haplotypes,
            },
            "layout": {
                "individuals": len(self.cohort_ids),
                "haplotypes": self.n_haplotypes,
                "phase_header_first_line": self.n_haplotypes,
                "phase_header_second_line": len(self.selected),
                "phase_rows": self.n_haplotypes,
                "phase_layout": (
                    "two consecutive haplotype rows per individual; "
                    "lr.ids is one row per individual in the same order"
                ),
            },
            "cohort": {
                "n_ids": len(self.cohort_ids),
                "id_order_source": "cohort_v1/lr.ids, one ID per line",
                "phase_sample_order_matches_cohort": True,
                "ids_population_field": ID_POP_DESCRIPTION,
                "ids_include_field": "1",
            },
            "cp_mode": {
                "mode": "all-versus-all",
                "diploid": True,
                "haploid_flag": HAPLOID_FLAG,
                "all_vs_all_flag": "-a",
                "recipient_range_semantics": (
                    "1-based inclusive individual range; -a 0 0 selects all"
                ),
                "haps_per_individual": HAPS_PER_INDIVIDUAL,
                "phase_header_line1_is_total_haplotypes": True,
                "donor_individuals_per_recipient": self.expected_donor_individuals_per_recipient,
                "donor_haplotypes_per_recipient": self.expected_donor_haplotypes_per_recipient,
                "self_exclusion": (
                    "both haplotypes of the recipient individual are excluded "
                    "from that recipient's donor panel by ChromoPainter"
                ),
                "self_exclusion_runtime_verified": False,
            },
            "map": self.map_meta,
            "site_selection": self.site_selection,
            "low_resolution": self.low_resolution,
            "genetic_length": self.genetic_length,
            "genotype_checks": self.genotype_meta,
            "rate_precision": {
                "legacy_significant_digits": RATE_SIGNIFICANT_DIGITS,
                "rate_floor_per_bp": RATE_FLOOR,
                "rec_significant_digits": 17,
                "rec_rate_format": REC_RATE_FORMAT,
                "tail_rate": 0.0,
            },
            "cp_source_checks": {
                "source_root": str(CP_SOURCE_ROOT),
                "phase_header": (
                    "cp/ChromoPainterData.c:290,313-318: no -j means "
                    "hapsperind=2; new-style line 1 is total haplotypes"
                ),
                "diploid_self_exclusion": (
                    "cp/ChromoPainterData.c:90-129 excludes the current "
                    "individual and emits both haplotypes of every other "
                    "individual; cp/ChromoPainterSampler.c:709-723 normalizes "
                    "with current_donor_nind*hapsperind and removes the self "
                    "donor panel by hapsperind"
                ),
                "recipient_range": (
                    "cp/ChromoPainterMutEM.c:425-441: -a is a 1-based "
                    "inclusive individual range; 0 0 selects all"
                ),
                "all_vs_all_population_id": (
                    "cp/ChromoPainterDonors.c:3-48, :86-99, :421-430: the "
                    "standard -a all-vs-all path labels each donor with "
                    "Ids->id and does not call reallocateDataHaps; the "
                    "reallocation path (donor file or geno2) compares "
                    "Ids->popid to donor labels unless geno2_find. The "
                    "input still writes per-individual IDs in both columns "
                    "to remove the ALL mismatch in that path and make each "
                    "donor label explicit"
                ),
            },
            "cost_measurement": {
                "minimal_full_donor_shard_recipient_range": [1, 1],
                "full_cohort_recipient_range": [0, 0],
                "note": (
                    "The minimal shard paints one recipient against the full "
                    "1963-individual/3926-haplotype donor panel. The full "
                    "recipient run is -a 0 0. This builder ran no CP job."
                ),
            },
            "limitations": [
                "No ChromoPainter or Beagle process was run by this builder.",
                "Only the marker grid and the stated hard validations are applied; "
                "no sample, donor, chromosome, or allele subset is introduced.",
                "Marker grid is 0.05 cM and 500 kb; empty bins and selected "
                "gaps are recorded in low_resolution.",
                "The map-to-VCF cross-check is one-to-one in source order.",
                "Source-level diploid self-exclusion is checked in the local "
                "fs source; its runtime donor-dimension behavior remains to be "
                "verified in the first full-panel CP cost probe.",
            ],
        }


def _fail(message: str) -> None:
    raise InputBuildError(message)


def validate_chrom(chrom: str) -> str:
    if chrom not in CHROMS:
        _fail(f"Unsupported chromosome {chrom!r}; expected one of {list(CHROMS)}")
    return chrom


def parse_cohort_ids(text: str, *, expected_count: int = EXPECTED_SAMPLES) -> list[str]:
    if not isinstance(text, str):
        _fail("Cohort ID text must be a string")
    ids = text.splitlines()
    if len(ids) != expected_count:
        _fail(f"Cohort ID count is {len(ids)}, expected {expected_count}")
    for index, iid in enumerate(ids):
        if not iid:
            _fail(f"Cohort ID line {index + 1} is empty")
        if iid != iid.strip() or any(ch.isspace() for ch in iid):
            _fail(f"Cohort ID line {index + 1} contains whitespace")
    if len(set(ids)) != len(ids):
        _fail("Cohort ID file has duplicate IDs")
    return ids


def _looks_like_map_header(fields: Sequence[str]) -> bool:
    if len(fields) != 4:
        return False
    values = [field.lower() for field in fields]
    return (
        values[0] in {"chrom", "chromosome", "chr", "#chrom"}
        and values[1] in {"id", "marker", "snp", "#id"}
        and values[2] in {"cm", "genetic", "genetic_cm"}
        and values[3] in {"bp", "pos", "position"}
    )


class MapReader:
    """Streaming, validating reader for the four-column lr.map input."""

    def __init__(
        self,
        handle: TextIO,
        chrom: str,
        *,
        source: str = "map",
        check_unique_ids: bool = True,
    ) -> None:
        self.handle = handle
        self.chrom = chrom
        self.source = source
        self.check_unique_ids = check_unique_ids
        self.header_present = False
        self.rows = 0
        self._ids: set[str] = set()
        self._previous: MapRow | None = None
        self._first_nonblank = True

    def __iter__(self) -> Iterator[MapRow]:
        for line_number, raw in enumerate(self.handle, 1):
            line = raw.strip()
            if not line:
                continue
            fields = line.split()
            if self._first_nonblank:
                self._first_nonblank = False
                if _looks_like_map_header(fields):
                    self.header_present = True
                    continue
            if len(fields) != 4:
                _fail(
                    f"{self.source}:{line_number}: expected 4 fields "
                    f"(chrom id cM bp), found {len(fields)}"
                )
            row_chrom, marker_id, cm_text, bp_text = fields
            if row_chrom != self.chrom:
                _fail(
                    f"{self.source}:{line_number}: chromosome {row_chrom!r} "
                    f"!= {self.chrom!r}"
                )
            if not marker_id or marker_id == ".":
                _fail(f"{self.source}:{line_number}: missing marker ID")
            if self.check_unique_ids:
                if marker_id in self._ids:
                    _fail(
                        f"{self.source}:{line_number}: duplicate marker ID "
                        f"{marker_id!r}"
                    )
                self._ids.add(marker_id)
            if not _BP_RE.fullmatch(bp_text):
                _fail(f"{self.source}:{line_number}: invalid bp {bp_text!r}")
            bp = int(bp_text)
            if bp <= 0:
                _fail(f"{self.source}:{line_number}: bp must be positive")
            if not cm_text:
                _fail(f"{self.source}:{line_number}: missing cM")
            try:
                cm = Decimal(cm_text)
            except InvalidOperation:
                _fail(f"{self.source}:{line_number}: invalid cM {cm_text!r}")
            if not cm.is_finite() or cm < 0:
                _fail(
                    f"{self.source}:{line_number}: cM must be finite and "
                    f"nonnegative, got {cm_text!r}"
                )
            cm_float = float(cm_text)
            if not math.isfinite(cm_float):
                _fail(f"{self.source}:{line_number}: cM does not fit in float")
            if self._previous is not None:
                if bp <= self._previous.bp:
                    _fail(
                        f"{self.source}:{line_number}: bp is not strictly "
                        "increasing"
                    )
                if cm < self._previous.cm:
                    _fail(
                        f"{self.source}:{line_number}: cM is not nondecreasing"
                    )
            row = MapRow(
                index=self.rows,
                chrom=row_chrom,
                marker_id=marker_id,
                cm_text=cm_text,
                cm=cm,
                bp=bp,
            )
            self._previous = row
            self.rows += 1
            yield row


def _physical_bin_and_distance(bp: int) -> tuple[int, int]:
    """Reviewed 1-based physical bin key and twice the integer distance."""
    zero_based = bp - 1
    bin_index, local = divmod(zero_based, PHYSICAL_BIN_BP)
    distance2 = abs(2 * local - (PHYSICAL_BIN_BP - 1))
    return bin_index, distance2


def _genetic_bin_and_distance(cm: Decimal) -> tuple[int, Decimal]:
    bin_index = int(
        (cm / GENETIC_BIN_CM).to_integral_value(rounding=ROUND_FLOOR)
    )
    center = (Decimal(bin_index) + Decimal("0.5")) * GENETIC_BIN_CM
    return bin_index, abs(cm - center)


def _empty_bin_ranges(
    occupied: set[int], first_bin: int, last_bin: int
) -> list[list[int]]:
    ranges: list[list[int]] = []
    start: int | None = None
    for bin_index in range(first_bin, last_bin + 1):
        if bin_index in occupied:
            if start is not None:
                ranges.append([start, bin_index - 1])
                start = None
        elif start is None:
            start = bin_index
    if start is not None:
        ranges.append([start, last_bin])
    return ranges


def _marker_brief(row: MapRow) -> dict:
    return {
        "index": row.index,
        "id": row.marker_id,
        "bp": row.bp,
        "cm": row.cm_text,
    }


def select_markers(handle: TextIO, chrom: str) -> MarkerSelection:
    validate_chrom(chrom)
    reader = MapReader(handle, chrom, source="lr.map")
    genetic_candidates: dict[int, tuple[Decimal, int, MapRow]] = {}
    physical_candidates: dict[int, tuple[int, int, MapRow]] = {}
    first_row: MapRow | None = None
    last_row: MapRow | None = None
    count = 0

    for row in reader:
        if first_row is None:
            first_row = row
        last_row = row
        count += 1

        g_bin, g_distance = _genetic_bin_and_distance(row.cm)
        g_item = (g_distance, row.index, row)
        previous_g = genetic_candidates.get(g_bin)
        if previous_g is None or g_item[:2] < previous_g[:2]:
            genetic_candidates[g_bin] = g_item

        p_bin, p_distance = _physical_bin_and_distance(row.bp)
        p_item = (p_distance, row.index, row)
        previous_p = physical_candidates.get(p_bin)
        if previous_p is None or p_item[:2] < previous_p[:2]:
            physical_candidates[p_bin] = p_item

    if count < 2 or first_row is None or last_row is None:
        _fail("lr.map must contain at least two markers")

    genetic_rows = {
        item[2].index: item[2] for item in genetic_candidates.values()
    }
    physical_rows = {
        item[2].index: item[2] for item in physical_candidates.values()
    }
    genetic_indices = set(genetic_rows)
    physical_indices = set(physical_rows)
    grid_indices = genetic_indices | physical_indices
    endpoint_indices = {first_row.index, last_row.index}
    all_indices = grid_indices | endpoint_indices
    forced_indices = sorted(all_indices - grid_indices)

    selected_rows: dict[int, MapRow] = {}
    selected_rows.update(genetic_rows)
    selected_rows.update(physical_rows)
    selected_rows.setdefault(first_row.index, first_row)
    selected_rows.setdefault(last_row.index, last_row)
    selected_indices = tuple(sorted(all_indices))
    ordered_selected = [selected_rows[index] for index in selected_indices]

    both = genetic_indices & physical_indices
    genetic_only = genetic_indices - physical_indices
    physical_only = physical_indices - genetic_indices

    g_first, _ = _genetic_bin_and_distance(first_row.cm)
    g_last, _ = _genetic_bin_and_distance(last_row.cm)
    p_first, _ = _physical_bin_and_distance(first_row.bp)
    p_last, _ = _physical_bin_and_distance(last_row.bp)
    g_occupied = set(genetic_candidates)
    p_occupied = set(physical_candidates)
    g_empty_ranges = _empty_bin_ranges(g_occupied, g_first, g_last)
    p_empty_ranges = _empty_bin_ranges(p_occupied, p_first, p_last)
    g_empty = sum(end - start + 1 for start, end in g_empty_ranges)
    p_empty = sum(end - start + 1 for start, end in p_empty_ranges)

    if len(ordered_selected) >= 2:
        max_selected_gap_bp = max(
            second.bp - first.bp
            for first, second in zip(ordered_selected, ordered_selected[1:])
        )
        max_selected_step_cm = max(
            float(second.cm - first.cm)
            for first, second in zip(ordered_selected, ordered_selected[1:])
        )
    else:
        max_selected_gap_bp = 0
        max_selected_step_cm = 0.0

    site_selection = {
        "rule": (
            "union of the marker nearest the center of every nonempty "
            "0.05 cM bin and every nonempty 500 kb bin, plus first and last "
            "map markers; exact-distance ties choose the first map marker"
        ),
        "marker_level_only": True,
        "sample_subset": False,
        "genetic_grid": {
            "bin_width_cm": float(GENETIC_BIN_CM),
            "grid_origin": "0 cM; half-open bins [k*0.05, (k+1)*0.05)",
            "center": "geometric bin center (k+0.5)*0.05 cM",
            "bins_in_span": g_last - g_first + 1,
            "occupied_bins": len(g_occupied),
            "empty_bins": g_empty,
            "empty_bin_ranges": g_empty_ranges,
            "selected_markers": len(genetic_indices),
        },
        "physical_grid": {
            "bin_width_bp": PHYSICAL_BIN_BP,
            "grid_origin": (
                "1-based coordinates; bins [k*500000+1, (k+1)*500000]"
            ),
            "center": "geometric bin center k*500000+250000.5 bp",
            "bins_in_span": p_last - p_first + 1,
            "occupied_bins": len(p_occupied),
            "empty_bins": p_empty,
            "empty_bin_ranges": p_empty_ranges,
            "selected_markers": len(physical_indices),
        },
        "selected_by_genetic_grid": len(genetic_indices),
        "selected_by_physical_grid": len(physical_indices),
        "selected_by_both": len(both),
        "selected_by_genetic_only": len(genetic_only),
        "selected_by_physical_only": len(physical_only),
        "selected_by_endpoint_force": len(forced_indices),
        "forced_endpoint_markers": [
            _marker_brief(selected_rows[index]) for index in forced_indices
        ],
        "input_markers": count,
        "selected_markers": len(selected_indices),
    }
    low_resolution = {
        "recorded": True,
        "genetic_bin_width_cm": float(GENETIC_BIN_CM),
        "physical_bin_width_bp": PHYSICAL_BIN_BP,
        "genetic_bins_in_span": g_last - g_first + 1,
        "genetic_empty_bins": g_empty,
        "physical_bins_in_span": p_last - p_first + 1,
        "physical_empty_bins": p_empty,
        "max_selected_gap_bp": max_selected_gap_bp,
        "max_selected_step_cm": max_selected_step_cm,
        "empty_genetic_bin_ranges": g_empty_ranges,
        "empty_physical_bin_ranges": p_empty_ranges,
    }
    return MarkerSelection(
        n_markers=count,
        header_present=reader.header_present,
        indices=selected_indices,
        first=first_row,
        last=last_row,
        site_selection=site_selection,
        low_resolution=low_resolution,
    )


def _read_vcf_header(
    handle: TextIO, chrom: str, cohort_ids: Sequence[str]
) -> None:
    expected = tuple(cohort_ids)
    required_columns = [
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "QUAL",
        "FILTER",
        "INFO",
        "FORMAT",
    ]
    for line_number, raw in enumerate(handle, 1):
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            fields = line.split("\t")
            if fields[:9] != required_columns:
                _fail(
                    f"VCF header line {line_number} has nonstandard columns"
                )
            if len(fields) != 9 + len(expected):
                _fail(
                    f"VCF sample column count is {len(fields) - 9}, "
                    f"expected {len(expected)}"
                )
            samples = tuple(fields[9:])
            if samples != expected:
                _fail(
                    "VCF sample order differs from cohort_v1/lr.ids; "
                    "strict order is required"
                )
            return
        if line.startswith("#"):
            _fail(f"VCF header line {line_number}: unexpected header line")
        _fail(
            f"VCF data line {line_number} appears before #CHROM; "
            f"file={chrom}"
        )
    _fail("VCF has no #CHROM header line")


def _normalise_alleles(ref: str, alt: str, *, record: int) -> tuple[str, str]:
    normal_ref = ref.upper()
    normal_alt = alt.upper()
    if "," in normal_alt:
        _fail(f"VCF record {record}: multiallelic ALT is not allowed")
    if (
        not normal_ref
        or not normal_alt
        or normal_ref == "."
        or normal_alt == "."
        or normal_ref.startswith("<")
        or normal_alt.startswith("<")
    ):
        _fail(f"VCF record {record}: missing or symbolic REF/ALT")
    if not _ALLELE_RE.fullmatch(normal_ref) or not _ALLELE_RE.fullmatch(
        normal_alt
    ):
        _fail(f"VCF record {record}: REF/ALT must be DNA bases")
    if normal_ref == normal_alt:
        _fail(f"VCF record {record}: REF equals ALT")
    return normal_ref, normal_alt


@dataclass
class _ScanResult:
    selected: tuple[SelectedMarker, ...]
    hap_rows: tuple[bytearray, ...]
    rec_rates: tuple[float, ...]
    genotype_meta: dict
    genetic_length: dict
    selected_rows: tuple[MapRow, ...]


def _scan_vcf_and_map(
    *,
    chrom: str,
    cohort_ids: Sequence[str],
    map_factory: Callable[[], TextIO],
    vcf_handle: TextIO,
    selection: MarkerSelection,
) -> _ScanResult:
    with map_factory() as map_handle:
        map_reader = MapReader(
            map_handle,
            chrom,
            source="lr.map",
            check_unique_ids=False,
        )
        map_iter = iter(map_reader)
        _read_vcf_header(vcf_handle, chrom, cohort_ids)

        selected_index_set = set(selection.indices)
        hap_rows = [bytearray() for _ in range(HAPS_PER_INDIVIDUAL * len(cohort_ids))]
        selected_markers: list[SelectedMarker] = []
        selected_map_rows: list[MapRow] = []
        selected_cumulative: list[float] = []
        cumulative = 0.0
        previous_map: MapRow | None = None
        max_rate_delta = 0.0
        vcf_records = 0
        vcf_id_present = 0
        vcf_id_missing = 0

        for vcf_line_number, raw in enumerate(vcf_handle, 1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                _fail(f"VCF line {vcf_line_number}: header after #CHROM")
            map_row = next(map_iter, None)
            if map_row is None:
                _fail(f"VCF has more sites than lr.map at line {vcf_line_number}")
            if map_row.index != vcf_records:
                _fail("Internal map/VCF record alignment failure")
            fields = line.split("\t")
            if len(fields) != 9 + len(cohort_ids):
                _fail(
                    f"VCF record {vcf_records + 1}: field count "
                    f"{len(fields)} != {9 + len(cohort_ids)}"
                )
            if fields[0] != chrom:
                _fail(
                    f"VCF record {vcf_records + 1}: chromosome "
                    f"{fields[0]!r} != {chrom!r}"
                )
            if not _BP_RE.fullmatch(fields[1]):
                _fail(f"VCF record {vcf_records + 1}: invalid POS {fields[1]!r}")
            vcf_bp = int(fields[1])
            if vcf_bp != map_row.bp:
                _fail(
                    f"VCF record {vcf_records + 1}: physical position "
                    f"{vcf_bp} != map position {map_row.bp}"
                )
            vcf_id = fields[2]
            if vcf_id == ".":
                vcf_id_missing += 1
            else:
                vcf_id_present += 1
                if vcf_id != map_row.marker_id:
                    _fail(
                        f"VCF record {vcf_records + 1}: marker ID {vcf_id!r} "
                        f"!= map ID {map_row.marker_id!r}"
                    )
            ref, alt = _normalise_alleles(
                fields[3], fields[4], record=vcf_records + 1
            )

            format_fields = fields[8].split(":")
            if format_fields.count("GT") != 1:
                _fail(
                    f"VCF record {vcf_records + 1}: FORMAT must contain GT "
                    "exactly once"
                )
            gt_index = format_fields.index("GT")
            n_format_fields = len(format_fields)
            is_selected = map_row.index in selected_index_set

            for sample_index, sample_value in enumerate(fields[9:]):
                parts = sample_value.split(":")
                if len(parts) != n_format_fields:
                    _fail(
                        f"VCF record {vcf_records + 1}: sample "
                        f"{sample_index + 1} has {len(parts)} FORMAT values, "
                        f"expected {n_format_fields}"
                    )
                gt = parts[gt_index]
                if (
                    len(gt) != 3
                    or gt[1] != "|"
                    or gt[0] not in "01"
                    or gt[2] not in "01"
                ):
                    _fail(
                        f"VCF record {vcf_records + 1}: sample "
                        f"{sample_index + 1} GT {gt!r} is not a complete "
                        "phased diploid 0/1 genotype"
                    )
                if is_selected:
                    hap_rows[HAPS_PER_INDIVIDUAL * sample_index].append(
                        48 + (gt[0] == "1")
                    )
                    hap_rows[HAPS_PER_INDIVIDUAL * sample_index + 1].append(
                        48 + (gt[2] == "1")
                    )

            if previous_map is not None:
                bp_delta = map_row.bp - previous_map.bp
                full_rate = (float(map_row.cm) - float(previous_map.cm)) / (
                    100.0 * bp_delta
                )
                if not math.isfinite(full_rate) or full_rate < 0:
                    _fail(
                        f"lr.map interval ending at {map_row.bp}: invalid rate"
                    )
                legacy_rate = float(
                    f"{full_rate:.{RATE_SIGNIFICANT_DIGITS}g}"
                )
                if not math.isfinite(legacy_rate) or legacy_rate < 0:
                    _fail(
                        f"lr.map interval ending at {map_row.bp}: invalid "
                        "rounded rate"
                    )
                max_rate_delta = max(
                    max_rate_delta, abs(full_rate - legacy_rate)
                )
                cumulative += max(legacy_rate, RATE_FLOOR) * bp_delta
            if is_selected:
                selected_map_rows.append(map_row)
                selected_cumulative.append(cumulative)
                selected_markers.append(
                    SelectedMarker(
                        index=map_row.index,
                        marker_id=map_row.marker_id,
                        cm_text=map_row.cm_text,
                        bp=map_row.bp,
                        ref=ref,
                        alt=alt,
                    )
                )
            vcf_records += 1
            previous_map = map_row

        if next(map_iter, None) is not None:
            _fail("lr.map has more sites than the VCF")
        if map_reader.header_present != selection.header_present:
            _fail("lr.map header state changed between validation passes")
        if vcf_records != selection.n_markers:
            _fail(
                f"VCF record count {vcf_records} != map marker count "
                f"{selection.n_markers}"
            )
        if vcf_records == 0:
            _fail("VCF contains no data records")

    expected_indices = selection.indices
    if len(selected_map_rows) != len(expected_indices):
        _fail("Selected-marker capture count differs from the grid selection")
    if any(
        row.index != expected
        for row, expected in zip(selected_map_rows, expected_indices)
    ):
        _fail("Selected-marker order differs from the grid selection")
    if selected_map_rows[0].index != 0 or selected_map_rows[-1].index != (
        selection.n_markers - 1
    ):
        _fail("First/last marker endpoints were not retained")
    if len(selected_cumulative) != len(selected_map_rows):
        _fail("Cumulative-map capture count differs")
    for index, row in enumerate(hap_rows):
        if len(row) != len(selected_map_rows):
            _fail(
                f"Phase row {index + 1} length {len(row)} != selected markers "
                f"{len(selected_map_rows)}"
            )
        if any(base not in (48, 49) for base in row):
            _fail(f"Phase row {index + 1} contains a non-0/1 allele code")

    rec_rates: list[float] = []
    for position, row in enumerate(selected_map_rows):
        if position + 1 < len(selected_map_rows):
            bp_delta = selected_map_rows[position + 1].bp - row.bp
            if bp_delta <= 0:
                _fail("Selected BP positions are not strictly increasing")
            rate = (
                selected_cumulative[position + 1]
                - selected_cumulative[position]
            ) / bp_delta
            if not math.isfinite(rate) or rate < 0:
                _fail("Invalid selected-marker rec rate")
        else:
            rate = 0.0
        rec_rates.append(rate)

    map_span_cm = float(selection.last.cm - selection.first.cm)
    selected_span_cm = float(
        selected_map_rows[-1].cm - selected_map_rows[0].cm
    )
    rec_integrated_span_cm = 100.0 * (
        selected_cumulative[-1] - selected_cumulative[0]
    )
    genetic_length = {
        "map_first_marker": _marker_brief(selection.first),
        "map_last_marker": _marker_brief(selection.last),
        "map_span_cm": map_span_cm,
        "selected_first_marker": {
            "id": selected_map_rows[0].marker_id,
            "bp": selected_map_rows[0].bp,
            "cm": selected_map_rows[0].cm_text,
        },
        "selected_last_marker": {
            "id": selected_map_rows[-1].marker_id,
            "bp": selected_map_rows[-1].bp,
            "cm": selected_map_rows[-1].cm_text,
        },
        "selected_marker_span_cm": selected_span_cm,
        "cp_rec_integrated_span_cm": rec_integrated_span_cm,
        "endpoints_preserved": True,
        "first_and_last_forced": True,
        "max_abs_full_minus_legacy_rate": max_rate_delta,
    }
    genotype_meta = {
        "vcf_records": vcf_records,
        "samples": len(cohort_ids),
        "cohort_order_matches_vcf": True,
        "complete_phased_diploid_gt": True,
        "allele_code_direction": (
            "phase code 0=REF and 1=ALT; pair order follows the VCF phased "
            "first|second allele order"
        ),
        "phase_pair_order_matches_cohort": True,
        "missing_gt": 0,
        "unphased_or_partial_gt": 0,
        "biallelic_alt": True,
        "sample_format_values_consistent": True,
        "map_vcf_record_count_equal": True,
        "map_vcf_chromosome_and_bp_equal": True,
        "map_vcf_marker_id_equal_when_present": True,
        "vcf_id_present": vcf_id_present,
        "vcf_id_missing_dot": vcf_id_missing,
    }
    return _ScanResult(
        selected=tuple(selected_markers),
        hap_rows=tuple(hap_rows),
        rec_rates=tuple(rec_rates),
        genotype_meta=genotype_meta,
        genetic_length=genetic_length,
        selected_rows=tuple(selected_map_rows),
    )


def _validate_cohort_list(
    cohort_ids: Sequence[str], expected_count: int
) -> tuple[str, ...]:
    ids = tuple(cohort_ids)
    if len(ids) != expected_count:
        _fail(f"Cohort ID count is {len(ids)}, expected {expected_count}")
    if len(set(ids)) != len(ids):
        _fail("Cohort IDs are not unique")
    for index, iid in enumerate(ids):
        if not iid or iid != iid.strip() or any(ch.isspace() for ch in iid):
            _fail(f"Cohort ID {index + 1} is empty or contains whitespace")
    return ids


def prepare_inputs(
    *,
    chrom: str,
    cohort_ids: Sequence[str],
    map_factory: Callable[[], TextIO],
    vcf_handle: TextIO,
    expected_samples: int = EXPECTED_SAMPLES,
) -> PreparedInput:
    validate_chrom(chrom)
    ids = _validate_cohort_list(cohort_ids, expected_samples)
    with map_factory() as map_handle:
        selection = select_markers(map_handle, chrom)
    scan = _scan_vcf_and_map(
        chrom=chrom,
        cohort_ids=ids,
        map_factory=map_factory,
        vcf_handle=vcf_handle,
        selection=selection,
    )
    map_meta = {
        "n_markers": selection.n_markers,
        "header_present": selection.header_present,
        "marker_ids_unique": True,
        "bp_strictly_increasing": True,
        "cm_nondecreasing": True,
        "chromosome_literal_equals_input": True,
        "first_marker": _marker_brief(selection.first),
        "last_marker": _marker_brief(selection.last),
    }
    return PreparedInput(
        chrom=chrom,
        cohort_ids=ids,
        selected=scan.selected,
        hap_rows=scan.hap_rows,
        rec_rates=scan.rec_rates,
        map_meta=map_meta,
        site_selection=selection.site_selection,
        low_resolution=selection.low_resolution,
        genetic_length=scan.genetic_length,
        genotype_meta=scan.genotype_meta,
    )


def _format_cp_number(value: float) -> str:
    if not math.isfinite(value):
        _fail(f"CP parameter must be finite: {value!r}")
    if value == int(value):
        return str(int(value))
    return repr(float(value))


def cp_command_argv(
    chrom: str,
    input_dir: str | Path,
    output_prefix: str | Path,
    *,
    recipient_start: int,
    recipient_end: int,
    n_samples: int = EXPECTED_SAMPLES,
    ne: float = 100.0,
    mutation: float = 0.01,
    k: float = 100.0,
    seed: int = 20261219,
    fold: bool = False,
) -> list[str]:
    """Return the CP invocation for this input; no processes are started.

    ``-a`` uses a 1-based inclusive individual range, with 0 0 selecting all
    individuals.  The input directory and output prefix must be absolute, and
    the output prefix may not be inside the read-only cp input directory.
    ``-i 0`` and ``-s 0`` are fixed; ``-j`` and ``-f`` are never emitted.
    """
    validate_chrom(chrom)
    input_path = Path(input_dir)
    output_path = Path(output_prefix)
    if not input_path.is_absolute() or not output_path.is_absolute():
        _fail("CP input directory and output prefix must be absolute")
    if recipient_start == 0 and recipient_end == 0:
        pass
    elif not (
        1 <= recipient_start <= recipient_end <= n_samples
    ):
        _fail(
            f"Invalid recipient range -a {recipient_start} {recipient_end} "
            f"for {n_samples} individuals"
        )
    if not math.isfinite(ne) or ne <= 0:
        _fail("-n recombination scaling constant must be finite and > 0")
    if not math.isfinite(mutation) or not (0 < mutation < 1):
        _fail("-M global mutation probability must be finite and in (0, 1)")
    if not math.isfinite(k) or k < 1:
        _fail("-k expected chunks per region must be finite and >= 1")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        _fail("seed must be a nonnegative integer")
    try:
        output_path.relative_to(input_path)
    except ValueError:
        pass
    else:
        _fail("CP output prefix must be outside the cp input directory")
    argv = [
        str(CP_BIN),
        "cp",
        "-a",
        str(recipient_start),
        str(recipient_end),
        "-i",
        "0",
        "-n",
        _format_cp_number(ne),
        "-M",
        _format_cp_number(mutation),
        "-k",
        _format_cp_number(k),
        "-s",
        "0",
        "-S",
        str(seed),
    ]
    if fold:
        argv.append("-fold")
    argv.extend(
        [
            "-g",
            str(input_path / "lr.phase"),
            "-t",
            str(input_path / "lr.ids"),
            "-r",
            str(input_path / "lr.rec"),
            "-o",
            str(output_path),
        ]
    )
    return argv


def cp_runtime_prefix() -> list[str]:
    return [
        "taskset",
        "-c",
        "0",
        "env",
        "PYTHONDONTWRITEBYTECODE=1",
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "NUMEXPR_NUM_THREADS=1",
        "NUMBA_NUM_THREADS=1",
    ]


def _require_owned_real_directory(path: Path, label: str) -> None:
    if not os.path.lexists(path):
        _fail(f"Missing {label}: {path}")
    if path.is_symlink():
        _fail(f"{label} is a symlink: {path}")
    try:
        resolved = path.resolve(strict=True)
    except OSError as exc:
        _fail(f"{label} cannot be resolved: {path}: {exc}")
    if resolved != path:
        _fail(f"{label} has a symlinked path component: {path} -> {resolved}")
    if not path.is_dir():
        _fail(f"{label} is not a directory: {path}")
    stat = path.stat()
    if stat.st_uid != os.geteuid() or stat.st_gid != os.getegid():
        _fail(
            f"{label} ownership {stat.st_uid}:{stat.st_gid} != "
            f"{os.geteuid()}:{os.getegid()}: {path}"
        )


def _require_owned_real_file(path: Path, label: str) -> None:
    if not os.path.lexists(path):
        _fail(f"Missing {label}: {path}")
    if path.is_symlink():
        _fail(f"{label} is a symlink: {path}")
    try:
        resolved = path.resolve(strict=True)
    except OSError as exc:
        _fail(f"{label} cannot be resolved: {path}: {exc}")
    if resolved != path:
        _fail(f"{label} has a symlinked path component: {path} -> {resolved}")
    if not path.is_file():
        _fail(f"{label} is not a regular file: {path}")
    stat = path.stat()
    if stat.st_uid != os.geteuid() or stat.st_gid != os.getegid():
        _fail(
            f"{label} ownership {stat.st_uid}:{stat.st_gid} != "
            f"{os.geteuid()}:{os.getegid()}: {path}"
        )


def _paths_for(chrom: str) -> dict[str, Path]:
    validate_chrom(chrom)
    return {
        "phase_dir": RUN_ROOT / "phase_v1" / chrom,
        "vcf": RUN_ROOT / "phase_v1" / chrom / "lr.vcf.gz",
        "accepted": RUN_ROOT / "phase_v1" / chrom / ACCEPTED_FILENAME,
        "map_dir": RUN_ROOT / "markers_v1" / chrom,
        "map": RUN_ROOT / "markers_v1" / chrom / "lr.map",
        "marker_manifest": (
            RUN_ROOT / "markers_v1" / chrom / "lr.manifest.json"
        ),
        "cohort_dir": RUN_ROOT / "cohort_v1",
        "cohort_ids": RUN_ROOT / "cohort_v1" / "lr.ids",
        "output_parent": OUTPUT_BASE,
        "output_dir": OUTPUT_BASE / chrom,
    }


def _validate_source_paths(chrom: str) -> dict[str, Path]:
    paths = _paths_for(chrom)
    _require_owned_real_directory(RUN_ROOT, "run root")
    for label, path in (
        ("phase_v1", RUN_ROOT / "phase_v1"),
        ("phase_v1 chromosome directory", paths["phase_dir"]),
        ("markers_v1", RUN_ROOT / "markers_v1"),
        ("markers_v1 chromosome directory", paths["map_dir"]),
        ("cohort_v1", paths["cohort_dir"]),
    ):
        _require_owned_real_directory(path, label)
    _require_owned_real_file(paths["accepted"], "PH acceptance sentinel")
    _require_owned_real_file(paths["vcf"], "lr VCF")
    _require_owned_real_file(paths["map"], "lr map")
    _require_owned_real_file(
        paths["marker_manifest"], "marker manifest"
    )
    _require_owned_real_file(paths["cohort_ids"], "cohort IDs")
    if os.path.lexists(paths["output_dir"]):
        _fail(f"Output target already exists: {paths['output_dir']}")
    if os.path.lexists(paths["output_parent"]):
        _require_owned_real_directory(paths["output_parent"], "cp_input_v2")
    return paths


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _unique_json_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            _fail(f"Duplicate JSON key in {ACCEPTED_FILENAME}: {key}")
        result[key] = value
    return result


def _validate_sha256_field(label: str, value: object) -> str:
    if not isinstance(value, str) or _SHA256_RE.fullmatch(value) is None:
        _fail(f"{ACCEPTED_FILENAME} {label} is not a lowercase SHA-256")
    return value


def validate_accepted_sentinel(
    raw: bytes,
    *,
    chrom: str,
    actual_sha256: Mapping[str, str],
) -> dict[str, object]:
    """Validate PH ACCEPTED.json bytes and compare its four declared hashes.

    The JSON object must contain status, chrom, and the four SHA-256 fields.
    Unknown fields are tolerated for forward compatibility, matching the PH
    hap-IBD sentinel contract.  Duplicate keys, malformed values, or declared
    hashes that differ from the supplied actual hashes raise InputBuildError.
    """
    validate_chrom(chrom)
    if not isinstance(raw, bytes):
        _fail(f"{ACCEPTED_FILENAME} bytes are not a bytes object")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        _fail(f"{ACCEPTED_FILENAME} is not UTF-8: {exc}")
    try:
        obj = json.loads(text, object_pairs_hook=_unique_json_object)
    except json.JSONDecodeError as exc:
        _fail(f"Invalid {ACCEPTED_FILENAME}: {exc}")
    if not isinstance(obj, dict):
        _fail(f"{ACCEPTED_FILENAME} is not a JSON object")
    missing = [
        field for field in ACCEPTED_REQUIRED_FIELDS if field not in obj
    ]
    if missing:
        _fail(
            f"{ACCEPTED_FILENAME} lacks required fields: "
            f"{', '.join(missing)}"
        )
    if obj["status"] != ACCEPTED_STATUS:
        _fail(
            f"{ACCEPTED_FILENAME} status is not {ACCEPTED_STATUS!r}: "
            f"{obj['status']!r}"
        )
    if obj["chrom"] != chrom:
        _fail(
            f"{ACCEPTED_FILENAME} chrom mismatch: "
            f"{obj['chrom']!r} != {chrom!r}"
        )
    fields: dict[str, str] = {
        "status": ACCEPTED_STATUS,
        "chrom": chrom,
    }
    for field in ACCEPTED_HASH_FIELDS:
        fields[field] = _validate_sha256_field(field, obj[field])
    missing_actual = [
        field
        for field in ACCEPTED_HASH_FIELDS
        if not isinstance(actual_sha256.get(field), str)
    ]
    if missing_actual:
        _fail(
            f"Missing actual SHA-256 values for: {', '.join(missing_actual)}"
        )
    actual_fields = {
        field: actual_sha256[field] for field in ACCEPTED_HASH_FIELDS
    }
    for field in ACCEPTED_HASH_FIELDS:
        if fields[field] != actual_fields[field]:
            _fail(
                f"{ACCEPTED_FILENAME} {field} mismatch: "
                f"declared {fields[field]} != actual {actual_fields[field]}"
            )
    return {
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
        "fields": fields,
        "actual_sha256": actual_fields,
        "verified": True,
    }


def _snapshot(path: Path) -> tuple[int, int, int, int, int]:
    stat = path.stat()
    return (
        stat.st_dev,
        stat.st_ino,
        stat.st_size,
        stat.st_mtime_ns,
        stat.st_ctime_ns,
    )


def _require_full_panel(prepared: PreparedInput) -> None:
    if len(prepared.cohort_ids) != EXPECTED_SAMPLES:
        _fail(
            "The CP input writer requires exactly "
            f"{EXPECTED_SAMPLES} individuals, got {len(prepared.cohort_ids)}"
        )
    if len(prepared.hap_rows) != EXPECTED_HAPLOTYPES:
        _fail(
            "The CP input writer requires exactly "
            f"{EXPECTED_HAPLOTYPES} haplotype rows, got {len(prepared.hap_rows)}"
        )
    if len(prepared.hap_rows) != HAPS_PER_INDIVIDUAL * len(prepared.cohort_ids):
        _fail("Phase row count is not two per individual")
    if not prepared.selected:
        _fail("No selected markers")
    if len(prepared.rec_rates) != len(prepared.selected):
        _fail("Selected-marker and rec-rate counts differ")


def _verify_written_prepared(out_dir: Path, prepared: PreparedInput) -> None:
    """Re-read every written data file and fail before publishing a summary."""
    _require_full_panel(prepared)
    n_sites = len(prepared.selected)

    actual_marker_positions: list[int] = []
    marker_lines = prepared.markers_bytes().splitlines(keepends=True)
    with (out_dir / "markers.tsv").open("rb") as handle:
        for index, expected in enumerate(marker_lines, 1):
            actual = handle.readline()
            if actual != expected:
                _fail(f"markers.tsv line {index} differs from the prepared value")
            if index == 1:
                continue
            fields = actual.rstrip(b"\n").split(b"\t")
            if len(fields) != 5:
                _fail(f"markers.tsv line {index} does not have five fields")
            actual_marker_positions.append(int(fields[1]))
        if handle.readline() != b"":
            _fail("markers.tsv contains extra lines after the selected markers")
    expected_positions = [marker.bp for marker in prepared.selected]
    if actual_marker_positions != expected_positions:
        _fail(
            "markers.tsv positions differ from the prepared selected markers: "
            f"{actual_marker_positions} != {expected_positions}"
        )

    expected_ids = prepared.ids_bytes().splitlines(keepends=True)
    if len(expected_ids) != EXPECTED_SAMPLES:
        _fail("Prepared lr.ids does not contain 1964 individuals")
    with (out_dir / "lr.ids").open("rb") as handle:
        for index, expected in enumerate(expected_ids, 1):
            if handle.readline() != expected:
                _fail(f"lr.ids line {index} differs from the prepared ID")
        if handle.readline() != b"":
            _fail("lr.ids contains extra lines after the 1964 individuals")

    expected_header = prepared.phase_header_bytes()
    expected_header_lines = expected_header.splitlines(keepends=True)
    if (
        len(expected_header_lines) != 3
        or b"".join(expected_header_lines) != expected_header
    ):
        _fail("Prepared phase header is not exactly three newline-terminated lines")
    expected_positions_line = (
        b"P " + b" ".join(str(bp).encode("ascii") for bp in expected_positions) + b"\n"
    )
    if expected_header_lines[2] != expected_positions_line:
        _fail("Prepared phase P line differs from the selected-marker positions")

    with (out_dir / "lr.phase").open("rb") as handle:
        header_lines = [handle.readline() for _ in range(3)]
        if header_lines != expected_header_lines:
            _fail(
                "lr.phase header differs from the prepared 3928-row/site header; "
                f"got lines {header_lines!r}"
            )
        if header_lines[2] != expected_positions_line:
            _fail("lr.phase P positions differ from the selected-marker positions")
        for index, expected_row in enumerate(prepared.hap_rows, 1):
            raw = handle.readline()
            if not raw:
                _fail(f"lr.phase is missing haplotype row {index}")
            if not raw.endswith(b"\n"):
                _fail(f"lr.phase row {index} is not newline terminated")
            allele_row = raw[:-1]
            if len(allele_row) != n_sites:
                _fail(
                    f"lr.phase row {index} has {len(allele_row)} sites, "
                    f"expected {n_sites}"
                )
            if any(base not in (48, 49) for base in allele_row):
                _fail(f"lr.phase row {index} contains a non-0/1 allele code")
            if allele_row != bytes(expected_row):
                _fail(f"lr.phase row {index} differs from the prepared haplotypes")
        if handle.readline() != b"":
            _fail("lr.phase contains extra rows after the 3928 haplotypes")

    expected_rec_lines = prepared.rec_bytes().splitlines(keepends=True)
    with (out_dir / "lr.rec").open("rb") as handle:
        if handle.readline() != expected_rec_lines[0]:
            _fail("lr.rec header differs from 'start.pos recom.rate.perbp'")
        for index, (expected_line, marker, rate) in enumerate(
            zip(expected_rec_lines[1:], prepared.selected, prepared.rec_rates),
            1,
        ):
            actual = handle.readline()
            if actual != expected_line:
                _fail(f"lr.rec line {index} differs from the prepared rec rate")
            fields = actual.rstrip(b"\n").split(b"\t")
            if len(fields) != 2:
                _fail(f"lr.rec line {index} does not have two fields")
            if int(fields[0]) != marker.bp:
                _fail(f"lr.rec line {index} position differs from its marker")
            if fields[1] != f"{rate:.{17}g}".encode("ascii"):
                _fail(f"lr.rec line {index} rate text differs from the prepared rate")
        if handle.readline() != b"":
            _fail("lr.rec contains extra lines after the selected markers")


def _write_chunks_exclusive(path: Path, chunks: Iterable[bytes]) -> str:
    digest = hashlib.sha256()
    with path.open("xb") as handle:
        for chunk in chunks:
            handle.write(chunk)
            digest.update(chunk)
    return digest.hexdigest()


def write_prepared(
    prepared: PreparedInput,
    out_dir: Path,
    *,
    input_records: list[dict],
    builder_info: dict,
    accepted_sentinel: dict | None = None,
) -> dict:
    """Write the new output directory exclusively; no temp files are used."""
    if os.path.lexists(out_dir):
        _fail(f"Output target already exists: {out_dir}")
    _require_full_panel(prepared)
    parent = out_dir.parent
    if os.path.lexists(parent):
        _require_owned_real_directory(parent, "cp_input_v2")
    else:
        parent.mkdir()
    out_dir.mkdir()
    if parent.is_symlink() or out_dir.resolve(strict=True) != out_dir:
        _fail("Output directory has a symlinked path component")

    data_hashes: dict[str, str] = {}
    data_hashes["lr.phase"] = _write_chunks_exclusive(
        out_dir / "lr.phase", prepared.phase_file_chunks()
    )
    data_hashes["lr.ids"] = _write_chunks_exclusive(
        out_dir / "lr.ids", (prepared.ids_bytes(),)
    )
    data_hashes["lr.rec"] = _write_chunks_exclusive(
        out_dir / "lr.rec", (prepared.rec_bytes(),)
    )
    data_hashes["markers.tsv"] = _write_chunks_exclusive(
        out_dir / "markers.tsv", (prepared.markers_bytes(),)
    )

    # Do not publish a success summary until the bytes actually on disk prove
    # the phase header, positions, row lengths, all 3928 rows and the rec file.
    _verify_written_prepared(out_dir, prepared)

    summary = prepared.base_summary()
    summary["input_files"] = input_records
    summary["builder"] = builder_info
    if accepted_sentinel is not None:
        summary["accepted_sentinel"] = accepted_sentinel
    summary["output_dir"] = str(out_dir)
    summary["output_sha256"] = {
        name: data_hashes[name] for name in DATA_FILENAMES
    }
    summary["output_files"] = list(OUTPUT_FILENAMES)
    summary_bytes = (
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode("utf-8")
    summary_path = out_dir / SUMMARY_FILENAME
    summary_hash = _write_chunks_exclusive(summary_path, (summary_bytes,))

    sha_lines = "".join(
        f"{digest}  {name}\n"
        for name, digest in (
            *[(name, data_hashes[name]) for name in DATA_FILENAMES],
            (SUMMARY_FILENAME, summary_hash),
        )
    )
    _write_chunks_exclusive(
        out_dir / SHA_FILENAME, (sha_lines.encode("utf-8"),)
    )
    return summary


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build the 1964-LR diploid all-vs-all ChromoPainter input for one "
            "literal chromosome, exclusively under cp_input_v2/<chrom>."
        ),
        allow_abbrev=False,
    )
    parser.add_argument(
        "--chrom",
        required=True,
        choices=CHROMS,
        help="Literal chromosome (e.g. chr6D); all 21 use the same builder.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    chrom = validate_chrom(args.chrom)
    try:
        paths = _validate_source_paths(chrom)
        snapshots = {
            role: _snapshot(path)
            for role, path in (
                ("accepted", paths["accepted"]),
                ("vcf", paths["vcf"]),
                ("map", paths["map"]),
                ("marker_manifest", paths["marker_manifest"]),
                ("cohort_ids", paths["cohort_ids"]),
            )
        }
        cohort_raw = paths["cohort_ids"].read_bytes()
        actual_sha256 = {
            "vcf_sha256": _sha256_file(paths["vcf"]),
            "map_sha256": _sha256_file(paths["map"]),
            "ids_sha256": hashlib.sha256(cohort_raw).hexdigest(),
            "marker_manifest_sha256": _sha256_file(
                paths["marker_manifest"]
            ),
        }
        accepted_raw = paths["accepted"].read_bytes()
        accepted = validate_accepted_sentinel(
            accepted_raw,
            chrom=chrom,
            actual_sha256=actual_sha256,
        )
        accepted["path"] = str(paths["accepted"])
        cohort_text = cohort_raw.decode("utf-8")
        cohort_ids = parse_cohort_ids(
            cohort_text, expected_count=EXPECTED_SAMPLES
        )
        inputs = [
            {
                "role": "accepted_sentinel",
                "path": str(paths["accepted"]),
                "bytes": len(accepted_raw),
                "sha256": accepted["sha256"],
            },
            {
                "role": "marker_manifest",
                "path": str(paths["marker_manifest"]),
                "bytes": paths["marker_manifest"].stat().st_size,
                "sha256": actual_sha256["marker_manifest_sha256"],
            },
            {
                "role": "cohort_ids",
                "path": str(paths["cohort_ids"]),
                "bytes": len(cohort_raw),
                "sha256": actual_sha256["ids_sha256"],
            },
            {
                "role": "lr_vcf",
                "path": str(paths["vcf"]),
                "bytes": paths["vcf"].stat().st_size,
                "sha256": actual_sha256["vcf_sha256"],
            },
            {
                "role": "lr_map",
                "path": str(paths["map"]),
                "bytes": paths["map"].stat().st_size,
                "sha256": actual_sha256["map_sha256"],
            },
        ]
        map_path = paths["map"]
        with gzip.open(
            paths["vcf"], "rt", encoding="utf-8", newline=""
        ) as vcf_handle:
            prepared = prepare_inputs(
                chrom=chrom,
                cohort_ids=cohort_ids,
                map_factory=lambda: map_path.open(
                    "r", encoding="utf-8", newline=""
                ),
                vcf_handle=vcf_handle,
            )
        for role, path in (
            ("accepted", paths["accepted"]),
            ("vcf", paths["vcf"]),
            ("map", paths["map"]),
            ("marker_manifest", paths["marker_manifest"]),
            ("cohort_ids", paths["cohort_ids"]),
        ):
            if _snapshot(path) != snapshots[role]:
                _fail(f"Input changed during preparation: {path}")
        if os.path.lexists(paths["output_dir"]):
            _fail(f"Output target already exists: {paths['output_dir']}")
        builder_info = {
            "path": str(Path(__file__).resolve()),
            "sha256": _sha256_file(Path(__file__).resolve()),
        }
        summary = write_prepared(
            prepared,
            paths["output_dir"],
            input_records=inputs,
            builder_info=builder_info,
            accepted_sentinel=accepted,
        )
        print(
            json.dumps(
                {
                    "status": "ok",
                    "chromosome": chrom,
                    "output_dir": str(paths["output_dir"]),
                    "summary": str(paths["output_dir"] / SUMMARY_FILENAME),
                    "selected_markers": len(prepared.selected),
                    "input_markers": prepared.map_meta["n_markers"],
                    "individuals": len(prepared.cohort_ids),
                    "haplotypes": prepared.n_haplotypes,
                    "output_sha256": summary["output_sha256"],
                },
                sort_keys=True,
            )
        )
        return 0
    except (InputBuildError, OSError, UnicodeDecodeError, EOFError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
