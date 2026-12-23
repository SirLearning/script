#!/usr/bin/env python3
"""Read-only input audit for the pre-registered wheat CP stability run.

Reads only the frozen 53run training inputs on chr1-5 A/B/D.  It enforces
strict rec/marker/phase position identity, strict increasing positions within
each frozen window, strict three-column ID files ordered by the trusted
training manifest and roles, complete 0/1 donor genotypes, 0/1/9 recipient
genotypes, and strict common-ID/phase identity.  It checks the 23-vs-24 donor
common-marker intersection, exact chr/pos/ref/alt keys, and the frozen
site/spacing gates for the full and one-based odd/even marker subsets.  It
never invokes ChromoPainter, never writes into 53run, and writes only
inputs_audit.tsv and inputs_summary.json inside the verified 56run audit_v3
child directory, refusing links and overwrites.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

REPO = Path(__file__).resolve().parents[2]
ROOT53 = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/53run_wheat_ibd_calibration")
DEFAULT_MANIFEST = ROOT53 / "cp/predictive_v1/training_export_v1.json"
TRAINING_EXPORT_SHA256 = "a1264ec2b9b2e51f96cb29ba8b511593f6d935eda5a2c576c7a3e9d21db34220"
DEFAULT_OUTDIR = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/56run_wheat_cp_stability")
AUDIT_SUBDIR = "audit_v3"
AUDIT_DIR = DEFAULT_OUTDIR / AUDIT_SUBDIR
TRAIN_V1 = ROOT53 / "cp/predictive_v1"
TRAIN_EXT = ROOT53 / "cp/predictive_extend_v1"
ROOT51 = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom")
CHR1_WINDOWS = {"chr1A", "chr1B", "chr1D"}
EXPECTED_WINDOWS = frozenset(f"chr{i}{sg}" for i in range(1, 6) for sg in "ABD")
EXPECTED_REMOVED_DONOR = "ABD_0339"
GATE_FAILURE_EXIT_CODE = 2

# Frozen marker-selection language in predictive_freeze_v1.py:19-20:
# "strict retained >=100 SNP, >=2cM, <=2Mb/2cM gaps and <=50% single-step".
MIN_SITES = 100
MIN_SPAN_CM = 2.0
MAX_GAP_BP = 2_000_000
MAX_STEP_CM = 2.0
MAX_STEP_SPAN_FRACTION = 0.5

AUDIT_FIELDS = [
    "window",
    "density",
    "common_markers",
    "subset_markers",
    "marker_span_bp",
    "lr24_span_cm",
    "lr23_span_cm",
    "max_gap_bp",
    "lr24_max_step_cm",
    "lr23_max_step_cm",
    "lr24_max_step_fraction",
    "lr23_max_step_fraction",
    "lr24_site_gate",
    "lr23_site_gate",
    "lr24_spacing_gate",
    "lr23_spacing_gate",
    "lr24_step_fraction_gate",
    "lr23_step_fraction_gate",
    "lr24_gate",
    "lr23_gate",
    "gate_agree",
    "phase_compared_ids",
    "phase_compared_values",
    "phase_mismatches",
    "same_start_rate_mismatches",
    "same_start_rate_max_difference",
]


@dataclass(frozen=True)
class Marker:
    chrom: str
    pos: int
    ident: str
    ref: str
    alt: str

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)


@dataclass(frozen=True)
class Phase:
    n_ind: int
    positions: tuple[int, ...]
    haplotypes: tuple[str, ...]


@dataclass(frozen=True)
class RecMap:
    positions: tuple[int, ...]
    rates: tuple[float, ...]
    cm_by_position: Mapping[int, float]


@dataclass(frozen=True)
class GateResult:
    n: int
    first_bp: int | None
    last_bp: int | None
    span_bp: int
    span_cm: float
    max_gap_bp: int
    max_step_cm: float
    max_step_fraction: float | None
    site_gate: bool
    gap_gate: bool
    step_gate: bool
    spacing_gate: bool
    step_fraction_gate: bool
    gate: bool


@dataclass(frozen=True)
class PhaseResult:
    compared_ids: tuple[str, ...]
    compared_values: int
    mismatches: int
    mismatches_by_id: Mapping[str, int]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_marker_tsv(path: Path) -> list[Marker]:
    with path.open(newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if header != ["chrom", "pos", "id", "ref", "alt"]:
            raise ValueError(f"Unexpected marker header in {path}: {header}")
        rows: list[Marker] = []
        seen_keys: set[tuple[str, int, str, str]] = set()
        seen_ids: set[str] = set()
        for line_no, row in enumerate(reader, 2):
            if len(row) != 5:
                raise ValueError(f"{path}:{line_no}: expected 5 columns")
            chrom, pos_text, ident, ref, alt = row
            if not chrom or not pos_text.isdigit() or not ident or not ref or not alt:
                raise ValueError(f"{path}:{line_no}: invalid marker row {row!r}")
            marker = Marker(chrom, int(pos_text), ident, ref, alt)
            if rows and marker.chrom != rows[0].chrom:
                raise ValueError(f"{path}:{line_no}: marker file mixes chromosomes")
            if rows and marker.pos <= rows[-1].pos:
                raise ValueError(f"{path}:{line_no}: marker positions are not strictly increasing")
            if marker.key in seen_keys:
                raise ValueError(f"{path}:{line_no}: duplicate chr/pos/ref/alt")
            if ident in seen_ids:
                raise ValueError(f"{path}:{line_no}: duplicate marker ID")
            seen_keys.add(marker.key)
            seen_ids.add(ident)
            rows.append(marker)
    if not rows:
        raise ValueError(f"No markers in {path}")
    return rows


def read_donor_rows(path: Path) -> list[tuple[str, str]]:
    rows: list[tuple[str, str]] = []
    seen: set[str] = set()
    for line_no, line in enumerate(path.read_text().splitlines(), 1):
        if not line:
            raise ValueError(f"{path}:{line_no}: blank donor row")
        parts = line.split("\t")
        if len(parts) != 2 or parts[1] not in {"D", "R"} or not parts[0]:
            raise ValueError(f"{path}:{line_no}: expected sample<TAB>D|R")
        sample, role = parts
        if sample in seen:
            raise ValueError(f"{path}:{line_no}: duplicate sample {sample}")
        seen.add(sample)
        rows.append((sample, role))
    if not any(role == "D" for _, role in rows) or not any(role == "R" for _, role in rows):
        raise ValueError(f"{path}: missing D or R role")
    return rows


def read_donor_file(path: Path) -> dict[str, list[str]]:
    roles: dict[str, list[str]] = {"D": [], "R": []}
    for sample, role in read_donor_rows(path):
        roles[role].append(sample)
    return roles


def read_ids(path: Path) -> list[str]:
    ids: list[str] = []
    seen: set[str] = set()
    for line_no, line in enumerate(path.read_text().splitlines(), 1):
        parts = line.split("\t")
        if len(parts) != 3:
            raise ValueError(f"{path}:{line_no}: expected id<TAB>id<TAB>1")
        sample, second, flag = parts
        if not sample or sample != second or flag != "1":
            raise ValueError(f"{path}:{line_no}: expected id<TAB>id<TAB>1")
        if sample in seen:
            raise ValueError(f"{path}:{line_no}: duplicate sample ID")
        seen.add(sample)
        ids.append(sample)
    if not ids:
        raise ValueError(f"No IDs in {path}")
    return ids


def expected_panel_id_order(
    training_ids: Sequence[str], donor_ids: Sequence[str], recipient_ids: Sequence[str]
) -> list[str]:
    """Order panel IDs by the trusted 45-ID manifest, grouped by donor/recipient role.

    The order is derived for each panel from its own role membership.  The 24-
    and 23-donor panels therefore do not have to have the same sequence.
    """
    training = list(training_ids)
    training_set = set(training)
    if len(training_set) != len(training):
        raise ValueError("Training manifest IDs are not unique")
    donors = set(donor_ids)
    recipients = set(recipient_ids)
    if len(donors) != len(donor_ids) or len(recipients) != len(recipient_ids):
        raise ValueError("Duplicate donor or recipient IDs")
    if donors & recipients:
        raise ValueError("Donor and recipient IDs overlap")
    unknown = (donors | recipients) - training_set
    if unknown:
        raise ValueError(f"Panel IDs absent from the training manifest: {sorted(unknown)[:5]}")
    donor_order = [sid for sid in training if sid in donors]
    recipient_order = [sid for sid in training if sid in recipients]
    if len(donor_order) != len(donors) or len(recipient_order) != len(recipients):
        raise ValueError("Panel IDs are not fully ordered by the training manifest")
    return donor_order + recipient_order


def validate_role_rows(
    ids: Sequence[str], donor_rows: Sequence[tuple[str, str]], training_ids: Sequence[str]
) -> dict[str, list[str]]:
    if [sample for sample, _ in donor_rows] != list(ids):
        raise ValueError("Donor-role file row order differs from ID file order")
    roles: dict[str, list[str]] = {"D": [], "R": []}
    for sample, role in donor_rows:
        if role not in roles:
            raise ValueError(f"Invalid donor role {role!r}")
        roles[role].append(sample)
    expected = expected_panel_id_order(training_ids, roles["D"], roles["R"])
    if list(ids) != expected:
        raise ValueError("ID order differs from trusted manifest role order")
    return roles


def read_phase(path: Path) -> Phase:
    with path.open() as f:
        n_ind_text = f.readline().strip()
        n_sites_text = f.readline().strip()
        p_line = f.readline()
        haplotypes = tuple(line.rstrip("\n") for line in f)
    if not n_ind_text or not n_sites_text or not p_line:
        raise ValueError(f"Truncated phase header in {path}")
    n_ind, n_sites = int(n_ind_text), int(n_sites_text)
    if n_ind <= 0 or n_sites <= 0:
        raise ValueError(f"{path}: non-positive phase dimensions")
    tokens = p_line.split()
    if not tokens or tokens[0] != "P":
        raise ValueError(f"Phase position line must start with P in {path}")
    positions = tuple(int(x) for x in tokens[1:])
    if len(positions) != n_sites:
        raise ValueError(f"{path}: {len(positions)} phase positions != {n_sites}")
    if any(positions[i] <= positions[i - 1] for i in range(1, len(positions))):
        raise ValueError(f"{path}: phase positions are not strictly increasing")
    if len(haplotypes) != n_ind:
        raise ValueError(f"{path}: {len(haplotypes)} phase lines != {n_ind}")
    for i, line in enumerate(haplotypes, 1):
        # 9 is the frozen missing/neutral code; the other two are alleles.
        if len(line) != n_sites or any(ch not in "019" for ch in line):
            raise ValueError(f"{path}: invalid phase data line {i}")
    if len(set(positions)) != n_sites:
        raise ValueError(f"{path}: duplicate phase positions")
    return Phase(n_ind, positions, haplotypes)


def read_rec(path: Path) -> RecMap:
    lines = path.read_text().splitlines()
    if not lines or lines[0].split() != ["start.pos", "recom.rate.perbp"]:
        raise ValueError(f"Unexpected recombination-map header in {path}")
    rows: list[tuple[int, float]] = []
    for line_no, line in enumerate(lines[1:], 2):
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) != 2:
            raise ValueError(f"{path}:{line_no}: expected position<TAB>rate")
        pos = int(parts[0])
        rate = float(parts[1])
        if not math.isfinite(rate) or rate < 0:
            raise ValueError(f"{path}:{line_no}: invalid rate")
        if rows and pos <= rows[-1][0]:
            raise ValueError(f"{path}:{line_no}: positions not strictly increasing")
        rows.append((pos, rate))
    if len(rows) < 2:
        raise ValueError(f"Too few recombination-map rows in {path}")
    if rows[-1][1] != 0.0:
        raise ValueError(f"{path}: final recombination rate must be zero")
    cm_by_position: dict[int, float] = {}
    cm = 0.0
    for i, (pos, rate) in enumerate(rows):
        cm_by_position[pos] = cm
        if i + 1 < len(rows):
            cm += rate * (rows[i + 1][0] - pos) * 100.0
    return RecMap(
        positions=tuple(pos for pos, _ in rows),
        rates=tuple(rate for _, rate in rows),
        cm_by_position=cm_by_position,
    )


def validate_window_alignment(
    markers: Sequence[Marker],
    phase: Phase,
    rec: RecMap,
    ids: Sequence[str],
    *,
    label: str,
    chrom: str,
    start_bp: int,
    end_bp: int,
) -> None:
    """Fail closed unless markers, phase positions, and rec rows are identical."""
    if not markers:
        raise ValueError(f"{label}: no markers")
    if len(ids) != phase.n_ind or len(set(ids)) != len(ids):
        raise ValueError(f"{label}: phase/ID count or uniqueness mismatch")
    positions = tuple(m.pos for m in markers)
    if len(ids) != len(phase.haplotypes):
        raise ValueError(f"{label}: phase row count differs from ID count")
    if len(rec.positions) != len(positions):
        raise ValueError(f"{label}: rec row count differs from marker count")
    if any(m.chrom != chrom for m in markers):
        raise ValueError(f"{label}: marker chromosome differs from frozen window {chrom}")
    if any(positions[i] <= positions[i - 1] for i in range(1, len(positions))):
        raise ValueError(f"{label}: marker positions are not strictly increasing")
    if len(set(positions)) != len(positions):
        raise ValueError(f"{label}: duplicate marker positions")
    if not (start_bp <= positions[0] and positions[-1] <= end_bp):
        raise ValueError(
            f"{label}: marker positions outside frozen window "
            f"{start_bp}..{end_bp}"
        )
    if phase.positions != positions:
        raise ValueError(f"{label}: phase position order differs from markers")
    if rec.positions != positions:
        raise ValueError(f"{label}: rec position order differs from markers")
    if any(not math.isfinite(rate) or rate < 0 for rate in rec.rates):
        raise ValueError(f"{label}: rec rate is not finite and non-negative")
    if rec.rates[-1] != 0.0:
        raise ValueError(f"{label}: final rec rate must be zero")
    for i, (ary, hap) in enumerate(zip(ids, phase.haplotypes), 1):
        if len(hap) != len(positions):
            raise ValueError(f"{label}: phase data line {i} has wrong length")


def validate_phase_codes(
    phase: Phase,
    ids: Sequence[str],
    donor_ids: Sequence[str],
    recipient_ids: Sequence[str],
    *,
    label: str = "",
) -> None:
    """Donors must be complete 0/1; recipients may be 0/1/9."""
    if len(ids) != phase.n_ind or len(set(ids)) != len(ids):
        raise ValueError(f"{label}: phase/ID count or uniqueness mismatch")
    donor_set, recipient_set = set(donor_ids), set(recipient_ids)
    if donor_set & recipient_set or (donor_set | recipient_set) != set(ids):
        raise ValueError(f"{label}: donor/recipient IDs do not partition phase IDs")
    for sid, hap in zip(ids, phase.haplotypes):
        allowed = "01" if sid in donor_set else "019"
        if any(ch not in allowed for ch in hap):
            if sid in donor_set:
                raise ValueError(f"{label}: donor {sid} has missing/non-binary genotype")
            raise ValueError(f"{label}: recipient {sid} has invalid genotype code")


def validate_removed_donor(
    roles_a: Mapping[str, Sequence[str]],
    roles_b: Mapping[str, Sequence[str]],
    *,
    label: str = "",
) -> str:
    """Fail closed unless ABD_0339 is the sole donor removed from lr24."""
    removed = sorted(set(roles_a["D"]) - set(roles_b["D"]))
    if removed != [EXPECTED_REMOVED_DONOR]:
        raise ValueError(
            f"{label}: expected exactly one removed donor "
            f"{EXPECTED_REMOVED_DONOR}, got {removed}"
        )
    return removed[0]


def marker_intersection(
    lr24: Sequence[Marker], lr23: Sequence[Marker]
) -> tuple[list[Marker], int]:
    a = {m.key: m for m in lr24}
    b = {m.key: m for m in lr23}
    common = sorted(set(a) & set(b), key=lambda k: (k[0], k[1]))
    id_mismatches = sum(a[k].ident != b[k].ident for k in common)
    return [a[k] for k in common], id_mismatches


def split_one_based_odd_even(markers: Sequence[Marker]) -> dict[str, list[Marker]]:
    return {
        "full": list(markers),
        "odd": [m for i, m in enumerate(markers, 1) if i % 2 == 1],
        "even": [m for i, m in enumerate(markers, 1) if i % 2 == 0],
    }


def gate_metrics(markers: Sequence[Marker], rec: RecMap) -> GateResult:
    n = len(markers)
    if n == 0:
        return GateResult(0, None, None, 0, 0.0, 0, 0.0, None, False, False, False, False, False, False)
    missing = [m.pos for m in markers if m.pos not in rec.cm_by_position]
    if missing:
        raise ValueError(f"Markers absent from recombination map: {missing[:5]}")
    cm = [rec.cm_by_position[m.pos] for m in markers]
    gaps = [markers[i + 1].pos - markers[i].pos for i in range(n - 1)]
    steps = [cm[i + 1] - cm[i] for i in range(n - 1)]
    span_bp = markers[-1].pos - markers[0].pos if n > 1 else 0
    span_cm = cm[-1] - cm[0] if n > 1 else 0.0
    max_gap = max(gaps) if gaps else 0
    max_step = max(steps) if steps else 0.0
    max_step_fraction = max_step / span_cm if span_cm > 0 else None
    site_gate = n >= MIN_SITES and span_cm >= MIN_SPAN_CM
    gap_gate = n >= 2 and max_gap <= MAX_GAP_BP
    step_gate = n >= 2 and max_step <= MAX_STEP_CM
    spacing_gate = gap_gate and step_gate
    step_fraction_gate = (
        n >= 2
        and span_cm > 0
        and max_step_fraction is not None
        and max_step_fraction <= MAX_STEP_SPAN_FRACTION
    )
    return GateResult(
        n=n,
        first_bp=markers[0].pos,
        last_bp=markers[-1].pos,
        span_bp=span_bp,
        span_cm=span_cm,
        max_gap_bp=max_gap,
        max_step_cm=max_step,
        max_step_fraction=max_step_fraction,
        site_gate=site_gate,
        gap_gate=gap_gate,
        step_gate=step_gate,
        spacing_gate=spacing_gate,
        step_fraction_gate=step_fraction_gate,
        gate=site_gate and spacing_gate and step_fraction_gate,
    )


def same_start_rate_diagnostic(markers: Sequence[Marker], a: RecMap, b: RecMap) -> tuple[int, float]:
    """Compare rates at shared marker starts only; this is not a gate input.

    Rates are local slopes to each panel's next retained marker, which can
    differ after the shared start.  Gates use cumulative cM endpoint values.
    """
    ra = dict(zip(a.positions, a.rates))
    rb = dict(zip(b.positions, b.rates))
    missing = [m.pos for m in markers if m.pos not in ra or m.pos not in rb]
    if missing:
        raise ValueError(f"Common markers absent from cohort maps: {missing[:5]}")
    mismatches = 0
    max_diff = 0.0
    for m in markers:
        diff = abs(ra[m.pos] - rb[m.pos])
        max_diff = max(max_diff, diff)
        if not math.isclose(ra[m.pos], rb[m.pos], rel_tol=1e-12, abs_tol=1e-15):
            mismatches += 1
    return mismatches, max_diff


def phase_consistency(
    phase_a: Phase,
    phase_b: Phase,
    ids_a: Sequence[str],
    ids_b: Sequence[str],
    markers: Sequence[Marker],
) -> PhaseResult:
    if len(phase_a.haplotypes) != len(ids_a) or len(phase_b.haplotypes) != len(ids_b):
        raise ValueError("Phase line count does not match ID count")
    by_id_a = {sid: i for i, sid in enumerate(ids_a)}
    by_id_b = {sid: i for i, sid in enumerate(ids_b)}
    if len(by_id_a) != len(ids_a) or len(by_id_b) != len(ids_b):
        raise ValueError("Duplicate IDs")
    common_ids = tuple(sorted(set(ids_a) & set(ids_b)))
    pos_a = {pos: i for i, pos in enumerate(phase_a.positions)}
    pos_b = {pos: i for i, pos in enumerate(phase_b.positions)}
    if len(pos_a) != len(phase_a.positions) or len(pos_b) != len(phase_b.positions):
        raise ValueError("Duplicate phase positions")
    marker_positions = [m.pos for m in markers]
    if len(set(marker_positions)) != len(marker_positions):
        raise ValueError("Common marker positions are not unique")
    missing = [p for p in marker_positions if p not in pos_a or p not in pos_b]
    if missing:
        raise ValueError(f"Common marker positions absent from phase: {missing[:5]}")
    mismatches_by_id: dict[str, int] = {}
    for sid in common_ids:
        line_a = phase_a.haplotypes[by_id_a[sid]]
        line_b = phase_b.haplotypes[by_id_b[sid]]
        mismatches = 0
        for pos in marker_positions:
            if line_a[pos_a[pos]] != line_b[pos_b[pos]]:
                mismatches += 1
        if mismatches:
            mismatches_by_id[sid] = mismatches
    return PhaseResult(
        compared_ids=common_ids,
        compared_values=len(common_ids) * len(markers),
        mismatches=sum(mismatches_by_id.values()),
        mismatches_by_id=mismatches_by_id,
    )


def require_phase_identity(
    phase_a: Phase,
    phase_b: Phase,
    ids_a: Sequence[str],
    ids_b: Sequence[str],
    markers: Sequence[Marker],
    expected_common_ids: Sequence[str] | set[str],
    *,
    label: str = "",
) -> PhaseResult:
    """Fail closed unless all expected common IDs have identical phase values."""
    expected = set(expected_common_ids)
    if len(expected) != len(expected_common_ids):
        raise ValueError(f"{label}: expected common IDs are not unique")
    result = phase_consistency(phase_a, phase_b, ids_a, ids_b, markers)
    if set(result.compared_ids) != expected:
        raise ValueError(
            f"{label}: common IDs differ from expected panel roles; "
            f"got {len(result.compared_ids)}, expected {len(expected)}"
        )
    if result.mismatches:
        detail = sorted(result.mismatches_by_id.items())[:5]
        raise ValueError(
            f"{label}: phase mismatch at {result.mismatches} common values {detail}"
        )
    return result


def _window_dir(chrom: str) -> Path:
    if chrom in CHR1_WINDOWS:
        return TRAIN_V1 / f"training_{chrom}"
    return TRAIN_EXT / f"training_{chrom}"


def _window_files(chrom: str) -> dict[str, dict[str, Path]]:
    base = _window_dir(chrom)
    return {
        cohort: {
            "markers": base / f"{cohort}.markers.tsv",
            "phase": base / f"{cohort}.phase",
            "ids": base / f"{cohort}.ids",
            "rec": base / f"{cohort}.rec",
            "donors": base / f"{cohort}.donors",
        }
        for cohort in ("lr24", "lr23_transfer")
    }


def collect_oob_evidence(lr24_donor_order: Sequence[str]) -> dict[str, Any]:
    """Report the legacy 24-row OOB inputs and the dimensions of OOB outputs."""
    inputs: list[dict[str, Any]] = []
    for chrom in sorted(CHR1_WINDOWS):
        path = TRAIN_V1 / f"oob_{chrom}" / "donors.ids"
        if path.is_file():
            ids = read_ids(path)
            inputs.append(
                {
                    "path": str(path),
                    "ids_sha256": sha256_file(path),
                    "rows": len(ids),
                    "donor_order_matches_lr24_manifest": list(ids) == list(lr24_donor_order),
                }
            )
    corner_files = sorted((TRAIN_V1 / "oob_corners_v1").glob("*.chunkcounts.out"))
    max_recipient_rows = 0
    max_donor_columns = 0
    full_matrix_found = False
    for path in corner_files:
        with path.open() as f:
            header = f.readline().split()
            recipient_rows = sum(1 for line in f if line.strip())
        donor_columns = len(header) - 1 if header and header[0] == "Recipient" else 0
        max_recipient_rows = max(max_recipient_rows, recipient_rows)
        max_donor_columns = max(max_donor_columns, donor_columns)
        if donor_columns >= 24 and recipient_rows >= 24:
            full_matrix_found = True
    return {
        "oob_24row_inputs": inputs,
        "oob_24row_input_count": sum(item["rows"] == 24 for item in inputs),
        "oob_corner_chunkcounts": {
            "files": len(corner_files),
            "max_recipient_rows": max_recipient_rows,
            "max_donor_columns": max_donor_columns,
            "full_24donor_all_vs_all_matrix_found": full_matrix_found,
        },
    }


def _line_count(path: Path) -> int:
    with path.open() as f:
        return sum(1 for line in f if line.strip())


def compare_r79_baseline(
    rows: Sequence[Mapping[str, Any]],
    summary: dict[str, Any],
    *,
    old_dir: Path = DEFAULT_OUTDIR,
) -> dict[str, Any]:
    """Compare the new audit metrics with the preserved R79 audit outputs."""
    old_tsv = old_dir / "inputs_audit.tsv"
    old_summary_path = old_dir / "inputs_summary.json"
    if not old_tsv.is_file() or not old_summary_path.is_file():
        return {"available": False, "old_dir": str(old_dir)}
    with old_tsv.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        old_fields = list(reader.fieldnames or [])
        old_rows = list(reader)
    old_summary = json.loads(old_summary_path.read_text())
    differences: list[str] = []
    old_by_key = {(r["window"], r["density"]): r for r in old_rows}
    new_by_key = {(r["window"], r["density"]): r for r in rows}
    if set(old_by_key) != set(new_by_key) or len(old_rows) != len(rows):
        differences.append("window/density row keys differ")
    compared_cells = 0
    for key in sorted(set(old_by_key) & set(new_by_key)):
        old_row, new_row = old_by_key[key], new_by_key[key]
        for field in old_fields:
            if field in {"window", "density"}:
                continue
            old_value = old_row[field]
            if field == "rec_rate_mismatches":
                new_value = new_row["same_start_rate_mismatches"]
            else:
                new_value = new_row.get(field, "")
            compared_cells += 1
            if str(new_value) != old_value:
                differences.append(
                    f"{key}/{field}: old={old_value!r} new={new_value!r}"
                )
    if old_summary.get("common_marker_total") != summary.get("common_marker_total"):
        differences.append("common_marker_total differs")
    if old_summary.get("gate_counts") != summary.get("gate_counts"):
        differences.append("gate_counts differ")
    old_phase = old_summary.get("phase", {})
    for density in ("full", "odd", "even"):
        old_density = old_phase.get(density, {})
        new_density = summary["phase"][density]
        for field in ("compared_values", "mismatches", "compared_ids_per_window",
                      "donor_mismatches", "recipient_mismatches"):
            if old_density.get(field) != new_density.get(field):
                differences.append(f"summary phase.{density}.{field} differs")
        if old_density.get("rate_mismatches") != summary[
            "same_start_rate_diagnostic"
        ]["by_density"][density]["mismatches"]:
            differences.append(f"summary same-start rate mismatch count differs at {density}")
    if differences:
        raise ValueError("R79 baseline comparison mismatch: " + "; ".join(differences[:20]))
    return {
        "available": True,
        "old_inputs_audit_tsv": str(old_tsv),
        "old_inputs_audit_tsv_sha256": sha256_file(old_tsv),
        "old_inputs_summary_json": str(old_summary_path),
        "old_inputs_summary_json_sha256": sha256_file(old_summary_path),
        "old_rows": len(old_rows),
        "new_rows": len(rows),
        "row_keys_match": True,
        "metric_cells_compared": compared_cells,
        "differences": [],
        "diagnostic_field_mapping": {"rec_rate_mismatches": "same_start_rate_mismatches"},
        "common_marker_total": {
            "old": old_summary.get("common_marker_total"),
            "new": summary.get("common_marker_total"),
        },
        "gate_counts_equal": True,
        "phase": {
            "old": old_phase,
            "new": summary["phase"],
        },
        "same_start_rate_mismatches": {
            "old": {
                density: old_phase.get(density, {}).get("rate_mismatches")
                for density in ("full", "odd", "even")
            },
            "new": {
                density: summary["same_start_rate_diagnostic"]["by_density"][density]["mismatches"]
                for density in ("full", "odd", "even")
            },
        },
        "verdict": "all compared R79 audit metrics equal",
    }


def build_audit(
    manifest_path: Path = DEFAULT_MANIFEST,
    *,
    expected_manifest_sha256: str | None = TRAINING_EXPORT_SHA256,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    manifest_sha256 = sha256_file(manifest_path)
    if expected_manifest_sha256 is not None and manifest_sha256 != expected_manifest_sha256:
        raise ValueError(f"Training manifest SHA-256 mismatch: {manifest_sha256}")
    manifest = json.loads(manifest_path.read_text())
    windows = manifest.get("windows")
    if not isinstance(windows, list) or len(windows) != 15:
        raise ValueError("Expected exactly 15 training windows")
    window_bounds: dict[str, tuple[int, int]] = {}
    for w in windows:
        if not isinstance(w, dict):
            raise ValueError("Training window record is not an object")
        chrom = w.get("chromosome")
        window = w.get("window")
        start_bp = window.get("start_bp") if isinstance(window, dict) else None
        end_bp = window.get("end_bp") if isinstance(window, dict) else None
        if not isinstance(chrom, str) or chrom not in EXPECTED_WINDOWS:
            raise ValueError(f"Unexpected training window {chrom!r}")
        if (
            chrom in window_bounds
            or not isinstance(start_bp, int)
            or isinstance(start_bp, bool)
            or not isinstance(end_bp, int)
            or isinstance(end_bp, bool)
            or start_bp < 0
            or end_bp <= start_bp
        ):
            raise ValueError(f"Invalid/duplicate frozen window bounds for {chrom}")
        window_bounds[chrom] = (start_bp, end_bp)
    if set(window_bounds) != EXPECTED_WINDOWS:
        raise ValueError("Training windows are not the exact 15 chr1-5 A/B/D set")
    training_ids = list(manifest.get("training_ids_ordered", []))
    if len(training_ids) != 45 or len(set(training_ids)) != 45:
        raise ValueError("Expected 45 unique ordered training IDs")
    manifest_roles = {k: list(v) for k, v in manifest.get("training_roles", {}).items()}
    expected_roles = {"lr24_donor": 24, "lr_tune": 11, "cl8_donor": 8, "cl_tune": 2}
    if {k: len(v) for k, v in manifest_roles.items()} != expected_roles:
        raise ValueError("Unexpected training role counts")
    role_sets = {k: set(v) for k, v in manifest_roles.items()}
    for a, b in (("lr24_donor", "lr_tune"), ("lr24_donor", "cl8_donor"), ("lr24_donor", "cl_tune"),
                 ("lr_tune", "cl8_donor"), ("lr_tune", "cl_tune"), ("cl8_donor", "cl_tune")):
        if role_sets[a] & role_sets[b]:
            raise ValueError(f"Training roles overlap: {a}/{b}")
    if set().union(*role_sets.values()) != set(training_ids):
        raise ValueError("Training roles do not equal the 45 ordered IDs")
    prohibited = list(manifest.get("prohibited_chromosomes", []))
    excluded_protected = manifest.get("excluded_all_protected_count")

    rows: list[dict[str, Any]] = []
    input_paths: set[Path] = {manifest_path}
    windows_summary: list[dict[str, Any]] = []
    donor_recipient_summary: dict[str, Any] | None = None
    common_donors_ref: set[str] | None = None
    common_recipients_ref: set[str] | None = None

    for w in windows:
        chrom = w["chromosome"]
        start_bp, end_bp = window_bounds[chrom]
        files = _window_files(chrom)
        for cohort, paths in files.items():
            for path in paths.values():
                if not path.is_file():
                    raise FileNotFoundError(path)
                input_paths.add(path)

        markers_a = read_marker_tsv(files["lr24"]["markers"])
        markers_b = read_marker_tsv(files["lr23_transfer"]["markers"])
        donor_rows_a = read_donor_rows(files["lr24"]["donors"])
        donor_rows_b = read_donor_rows(files["lr23_transfer"]["donors"])
        ids_a = read_ids(files["lr24"]["ids"])
        ids_b = read_ids(files["lr23_transfer"]["ids"])
        phase_a = read_phase(files["lr24"]["phase"])
        phase_b = read_phase(files["lr23_transfer"]["phase"])
        rec_a = read_rec(files["lr24"]["rec"])
        rec_b = read_rec(files["lr23_transfer"]["rec"])

        roles_a = validate_role_rows(ids_a, donor_rows_a, training_ids)
        roles_b = validate_role_rows(ids_b, donor_rows_b, training_ids)
        validate_window_alignment(
            markers_a, phase_a, rec_a, ids_a,
            label=f"{chrom}/lr24", chrom=chrom, start_bp=start_bp, end_bp=end_bp,
        )
        validate_window_alignment(
            markers_b, phase_b, rec_b, ids_b,
            label=f"{chrom}/lr23_transfer", chrom=chrom, start_bp=start_bp, end_bp=end_bp,
        )
        validate_phase_codes(
            phase_a, ids_a, roles_a["D"], roles_a["R"], label=f"{chrom}/lr24"
        )
        validate_phase_codes(
            phase_b, ids_b, roles_b["D"], roles_b["R"], label=f"{chrom}/lr23_transfer"
        )
        if set(ids_a) != set(roles_a["D"]) | set(roles_a["R"]):
            raise ValueError(f"{chrom}: lr24 IDs differ from D/R roles")
        if set(ids_b) != set(roles_b["D"]) | set(roles_b["R"]):
            raise ValueError(f"{chrom}: lr23 IDs differ from D/R roles")
        if set(roles_a["D"]) != role_sets["lr24_donor"] or set(roles_a["R"]) != role_sets["lr_tune"]:
            raise ValueError(f"{chrom}: lr24 donors/recipients differ from freeze roles")
        if not set(roles_b["D"]) <= set(roles_a["D"]) or not set(roles_b["R"]) == set(roles_a["R"]):
            raise ValueError(f"{chrom}: lr23 roles are not the expected common subset")
        removed_donor = validate_removed_donor(roles_a, roles_b, label=chrom)
        if set(ids_a) | set(ids_b) != set(role_sets["lr24_donor"]) | set(role_sets["lr_tune"]):
            raise ValueError(f"{chrom}: LR panel IDs exceed expected LR training IDs")

        common_donors = set(roles_a["D"]) & set(roles_b["D"])
        common_recipients = set(roles_a["R"]) & set(roles_b["R"])
        if common_donors_ref is None:
            common_donors_ref = common_donors
            common_recipients_ref = common_recipients
        elif common_donors != common_donors_ref or common_recipients != common_recipients_ref:
            raise ValueError(f"{chrom}: donor/recipient common set changed across windows")
        if donor_recipient_summary is None:
            donor_recipient_summary = {
                "lr24_donors": sorted(roles_a["D"]),
                "lr23_transfer_donors": sorted(roles_b["D"]),
                "common_donors": sorted(common_donors),
                "removed_donor": removed_donor,
                "lr24_recipients": sorted(roles_a["R"]),
                "lr23_transfer_recipients": sorted(roles_b["R"]),
                "common_recipients": sorted(common_recipients),
            }

        common, id_mismatches = marker_intersection(markers_a, markers_b)
        if id_mismatches:
            raise ValueError(f"{chrom}: common keys have mismatched marker IDs")
        expected_common_ids = common_donors | common_recipients
        splits = split_one_based_odd_even(common)
        phase_total_by_density: dict[str, dict[str, Any]] = {}
        for density in ("full", "odd", "even"):
            subset = splits[density]
            gate_a = gate_metrics(subset, rec_a)
            gate_b = gate_metrics(subset, rec_b)
            phase = require_phase_identity(
                phase_a, phase_b, ids_a, ids_b, subset, expected_common_ids,
                label=f"{chrom}/{density}",
            )
            rate_mismatches, max_rate_diff = same_start_rate_diagnostic(
                subset, rec_a, rec_b
            )
            row = {
                "window": chrom,
                "density": density,
                "common_markers": len(common),
                "subset_markers": len(subset),
                "marker_span_bp": gate_a.span_bp,
                "lr24_span_cm": gate_a.span_cm,
                "lr23_span_cm": gate_b.span_cm,
                "max_gap_bp": gate_a.max_gap_bp,
                "lr24_max_step_cm": gate_a.max_step_cm,
                "lr23_max_step_cm": gate_b.max_step_cm,
                "lr24_max_step_fraction": gate_a.max_step_fraction,
                "lr23_max_step_fraction": gate_b.max_step_fraction,
                "lr24_site_gate": gate_a.site_gate,
                "lr23_site_gate": gate_b.site_gate,
                "lr24_spacing_gate": gate_a.spacing_gate,
                "lr23_spacing_gate": gate_b.spacing_gate,
                "lr24_step_fraction_gate": gate_a.step_fraction_gate,
                "lr23_step_fraction_gate": gate_b.step_fraction_gate,
                "lr24_gate": gate_a.gate,
                "lr23_gate": gate_b.gate,
                "gate_agree": gate_a.gate == gate_b.gate,
                "phase_compared_ids": len(phase.compared_ids),
                "phase_compared_values": phase.compared_values,
                "phase_mismatches": phase.mismatches,
                "same_start_rate_mismatches": rate_mismatches,
                "same_start_rate_max_difference": max_rate_diff,
            }
            rows.append(row)
            phase_total_by_density[density] = {
                "compared_ids_per_window": len(phase.compared_ids),
                "compared_values": phase.compared_values,
                "mismatches": phase.mismatches,
                "donor_mismatches": sum(
                    count for sid, count in phase.mismatches_by_id.items() if sid in common_donors
                ),
                "recipient_mismatches": sum(
                    count for sid, count in phase.mismatches_by_id.items() if sid in common_recipients
                ),
            }
        windows_summary.append(
            {
                "window": chrom,
                "window_start_bp": start_bp,
                "window_end_bp": end_bp,
                "lr24_markers": len(markers_a),
                "lr23_transfer_markers": len(markers_b),
                "common_markers": len(common),
                "common_markers_full": len(splits["full"]),
                "common_markers_odd": len(splits["odd"]),
                "common_markers_even": len(splits["even"]),
                "phase": phase_total_by_density,
                "strict_validation": {
                    "rec_marker_phase_position_order_identical": True,
                    "window_bounds_and_chromosome_verified": True,
                    "donors_complete_0_1": True,
                    "recipients_only_0_1_9": True,
                },
            }
        )

    if donor_recipient_summary is None:
        raise ValueError("No windows processed")
    failures = [
        {
            "window": r["window"],
            "density": r["density"],
            "lr24_gate": r["lr24_gate"],
            "lr23_gate": r["lr23_gate"],
            "lr24_site_gate": r["lr24_site_gate"],
            "lr23_site_gate": r["lr23_site_gate"],
            "lr24_spacing_gate": r["lr24_spacing_gate"],
            "lr23_spacing_gate": r["lr23_spacing_gate"],
            "lr24_step_fraction_gate": r["lr24_step_fraction_gate"],
            "lr23_step_fraction_gate": r["lr23_step_fraction_gate"],
        }
        for r in rows
        if not (r["lr24_gate"] and r["lr23_gate"])
    ]
    gate_counts: dict[str, dict[str, int]] = {}
    for density in ("full", "odd", "even"):
        subset = [r for r in rows if r["density"] == density]
        gate_counts[density] = {
            "windows": len(subset),
            "lr24_gate_pass": sum(bool(r["lr24_gate"]) for r in subset),
            "lr23_gate_pass": sum(bool(r["lr23_gate"]) for r in subset),
            "both_gate_pass": sum(bool(r["lr24_gate"] and r["lr23_gate"]) for r in subset),
            "either_gate_fail": sum(not bool(r["lr24_gate"] and r["lr23_gate"]) for r in subset),
        }
    phase_totals: dict[str, dict[str, int]] = {}
    for density in ("full", "odd", "even"):
        subset = [r for r in rows if r["density"] == density]
        phase_totals[density] = {
            "compared_values": sum(int(r["phase_compared_values"]) for r in subset),
            "mismatches": sum(int(r["phase_mismatches"]) for r in subset),
            "compared_ids_per_window": len(common_donors_ref) + len(common_recipients_ref),
        }
        # The per-window donor/recipient split is retained in windows_summary.
        phase_totals[density]["donor_mismatches"] = sum(
            w["phase"][density]["donor_mismatches"] for w in windows_summary
        )
        phase_totals[density]["recipient_mismatches"] = sum(
            w["phase"][density]["recipient_mismatches"] for w in windows_summary
        )
    same_start_rate_totals: dict[str, dict[str, Any]] = {}
    for density in ("full", "odd", "even"):
        subset = [r for r in rows if r["density"] == density]
        same_start_rate_totals[density] = {
            "mismatches": sum(int(r["same_start_rate_mismatches"]) for r in subset),
            "max_difference": max(
                (float(r["same_start_rate_max_difference"]) for r in subset), default=0.0
            ),
        }

    input_sha256 = {str(p): sha256_file(p) for p in sorted(input_paths)}
    oob_evidence = collect_oob_evidence(manifest_roles["lr24_donor"])
    legacy_matrix_ids = ROOT51 / "painting/chr1A.ids"
    legacy_matrix_chunkcounts = ROOT51 / "painting/chr1A_linked.chunkcounts.out"
    legacy_matrix_input_count = (
        _line_count(legacy_matrix_ids) if legacy_matrix_ids.is_file() else None
    )
    legacy_matrix_recipient_rows = (
        _line_count(legacy_matrix_chunkcounts) - 1
        if legacy_matrix_chunkcounts.is_file()
        else None
    )
    official_evidence = [
        REPO / "scripts/wheat_panel/README.md",
        REPO / "scripts/wheat_panel/multichrom_batch.py",
        REPO / "scripts/wheat_panel/summarize_cp.py",
        legacy_matrix_ids,
        legacy_matrix_chunkcounts,
    ]
    official_sha256 = {str(p): sha256_file(p) for p in official_evidence if p.is_file()}
    oob_corner = oob_evidence["oob_corner_chunkcounts"]
    oob_input_count = oob_evidence["oob_24row_input_count"]
    summary: dict[str, Any] = {
        "status": "PREFLIGHT_COMPLETE; no ChromoPainter calls",
        "run": "56run_wheat_cp_stability",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "manifest": str(manifest_path),
        "manifest_sha256": manifest_sha256,
        "manifest_sha256_expected": expected_manifest_sha256,
        "script": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "window_count": len(windows),
        "windows": windows_summary,
        "role_sets": {
            "training_ids_ordered_count": len(training_ids),
            "roles": {k: len(v) for k, v in manifest_roles.items()},
            "pairwise_role_intersections_zero": True,
            "prohibited_chromosomes": prohibited,
            "excluded_all_protected_count": excluded_protected,
            "lr24_donors": donor_recipient_summary["lr24_donors"],
            "lr23_transfer_donors": donor_recipient_summary["lr23_transfer_donors"],
            "common_donors": donor_recipient_summary["common_donors"],
            "removed_donor": donor_recipient_summary["removed_donor"],
            "lr24_recipients": donor_recipient_summary["lr24_recipients"],
            "lr23_transfer_recipients": donor_recipient_summary["lr23_transfer_recipients"],
            "common_recipients": donor_recipient_summary["common_recipients"],
        },
        "gate_counts": gate_counts,
        "failures": failures,
        "phase": phase_totals,
        "same_start_rate_diagnostic": {
            "name": "same-start rate diagnostic",
            "is_gate_input": False,
            "scope": "Rates are compared only at shared marker starts. Each panel's rate describes its own next retained marker, so disagreement is not a cM difference and does not drive any gate.",
            "by_density": same_start_rate_totals,
        },
        "validation": {
            "strict_window_count": len(windows),
            "strict_cohorts_per_window": 2,
            "rec_marker_phase_position_order_identity": True,
            "marker_phase_rec_positions_strictly_increasing": True,
            "frozen_window_chromosome_start_end_verified": True,
            "rec_final_rate_zero_finite_nonnegative": True,
            "ids_exactly_id_id_1": True,
            "ids_order_against_trusted_manifest_roles": True,
            "donors_complete_0_1": True,
            "recipients_only_0_1_9": True,
            "common_id_phase_identity_fail_closed": True,
            "same_start_rate_diagnostic_is_gate_input": False,
        },
        "input_sha256": input_sha256,
        "official_cp_mode": {
            "planned_r81": {
                "mode": "fs cp -j -f FILE 0 0",
                "recipients_per_invocation": 11,
                "combinations": 24,
                "official_invocations": 24,
                "execution_status": "planned, not executed",
                "provenance": (
                    "R79b local source inspection and prior GPT design decision; "
                    "descriptive plan only, not an R81 code-review conclusion"
                ),
                "source_evidence_sha256": official_sha256,
                "cp_invoked": False,
            },
            "legacy_all_vs_all_reference": {
                "mode": "fs cp -j -a 0 0",
                "verified_from": [str(p) for p in official_evidence if p.is_file()],
                "evidence_sha256": official_sha256,
                "chr1A_matrix_input_count": legacy_matrix_input_count,
                "chr1A_matrix_recipient_rows": legacy_matrix_recipient_rows,
                "self_exclusion": "zero diagonal self-copy checked by summarize_cp.py in 51run",
            },
            "oob_24row_inputs": oob_evidence["oob_24row_inputs"],
            "oob_corner_chunkcounts": oob_corner,
            "finding": (
                "The old OOB donor inputs exist as 24-row IDs files "
                f"({oob_input_count} such inputs inspected), but the OOB corner "
                f"chunkcounts have at most {oob_corner['max_recipient_rows']} recipient row(s); "
                "no full 24-donor all-versus-all matrix is present in that OOB evidence. "
                "The existing 51run chr1A all-versus-all reference is not a 24-donor matrix. "
                "The planned interface in planned_r81 has execution_status "
                "'planned, not executed': fs cp -j -f FILE 0 0, one invocation per "
                "combination for the 11 LR tune recipients, 24 combinations and 24 "
                "invocations. No CP was invoked."
            ),
            "cp_invoked": False,
            "self_exclusion": "planned directional interface uses 11 tune recipients disjoint from the 24/23 donors; no self-copy",
        },
        "limitations": "Training-only chr1-5 A/B/D inputs; no chr6/7, no reserved samples, no 53run modification, no CP call.",
        "no_cp_invoked": True,
    }
    # Sanity: full common marker total must equal the sum of lr24/lr23 intersections.
    summary["common_marker_total"] = sum(w["common_markers"] for w in windows_summary)
    if failures:
        summary["r79_comparison"] = {
            "available": True,
            "enforced": False,
            "reason": "gate failures present; R79 baseline equality was not asserted",
        }
    else:
        summary["r79_comparison"] = compare_r79_baseline(rows, summary)
    return rows, summary


def _assert_no_symlink_components(path: Path) -> None:
    absolute = Path(os.path.abspath(path))
    current = Path(absolute.anchor)
    for part in absolute.parts[1:]:
        current = current / part
        if current.is_symlink():
            raise ValueError(f"Symlink component rejected: {current}")


def validate_audit_outdir(outdir: Path, *, run_dir: Path = DEFAULT_OUTDIR) -> Path:
    """Return the verified 56run/audit_v3 directory, creating it if absent.

    Only the direct audit_v3 child of the verified run directory is accepted.
    Symlinked paths, other children, wrong owners, non-directories, and
    overwrite targets fail closed.
    """
    run_dir = Path(run_dir)
    _assert_no_symlink_components(run_dir)
    _assert_no_symlink_components(outdir)
    if not run_dir.is_dir() or run_dir.is_symlink():
        raise ValueError(f"Run directory is not a real directory: {run_dir}")
    if run_dir.lstat().st_uid != os.getuid():
        raise ValueError(f"Run directory owner is not current user: {run_dir}")
    resolved_run = run_dir.resolve(strict=True)
    expected = resolved_run / AUDIT_SUBDIR
    candidate = Path(os.path.abspath(outdir))
    if candidate != expected:
        raise ValueError(f"Output directory must be exactly {expected}")
    if candidate.is_symlink():
        raise ValueError(f"Output directory is a symlink: {candidate}")
    if candidate.exists():
        if not candidate.is_dir():
            raise ValueError(f"Output path is not a directory: {candidate}")
        if candidate.lstat().st_uid != os.getuid():
            raise ValueError(f"Output directory owner is not current user: {candidate}")
    else:
        candidate.mkdir(mode=0o700)
        if candidate.is_symlink() or not candidate.is_dir():
            raise ValueError(f"Created output path is not a real directory: {candidate}")
    return candidate


def write_outputs(
    rows: Sequence[Mapping[str, Any]],
    summary: dict[str, Any],
    outdir: Path,
    *,
    run_dir: Path = DEFAULT_OUTDIR,
) -> tuple[Path, Path]:
    outdir = validate_audit_outdir(outdir, run_dir=run_dir)
    tsv_path = outdir / "inputs_audit.tsv"
    summary_path = outdir / "inputs_summary.json"
    for path in (tsv_path, summary_path):
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
    with tsv_path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=AUDIT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in AUDIT_FIELDS})
    summary["outputs"] = {
        "inputs_audit.tsv": {"path": str(tsv_path), "sha256": sha256_file(tsv_path)},
        "inputs_summary.json": {"path": str(summary_path), "self_sha256": None},
    }
    with summary_path.open("x") as f:
        json.dump(summary, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    return tsv_path, summary_path


def gate_failure_diagnostic(summary: Mapping[str, Any]) -> dict[str, Any] | None:
    """Return the fail-closed diagnostic when any audit gate failed."""
    failures = list(summary.get("failures") or [])
    if not failures:
        return None
    return {
        "status": "GATE_FAILURES_PRESENT",
        "failure_count": len(failures),
        "failures": failures,
    }


def _emit_gate_failure(diagnostic: dict[str, Any]) -> None:
    print(json.dumps(diagnostic, indent=2, sort_keys=True), file=sys.stderr)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--outdir", type=Path, default=AUDIT_DIR)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(argv)
    rows, summary = build_audit(args.manifest)
    diagnostic = gate_failure_diagnostic(summary)
    if args.check_only:
        print(json.dumps({
            "rows": len(rows),
            "common_marker_total": summary["common_marker_total"],
            "gate_counts": summary["gate_counts"],
            "failures": len(summary["failures"]),
            "phase": summary["phase"],
            "same_start_rate_diagnostic": summary["same_start_rate_diagnostic"],
            "no_cp_invoked": summary["no_cp_invoked"],
        }, indent=2, sort_keys=True))
        if diagnostic is not None:
            _emit_gate_failure(diagnostic)
            return GATE_FAILURE_EXIT_CODE
        return 0
    tsv_path, summary_path = write_outputs(rows, summary, args.outdir)
    print(json.dumps({
        "inputs_audit_tsv": str(tsv_path),
        "inputs_summary_json": str(summary_path),
        "rows": len(rows),
        "common_marker_total": summary["common_marker_total"],
        "gate_counts": summary["gate_counts"],
        "failures": len(summary["failures"]),
        "phase": summary["phase"],
        "same_start_rate_diagnostic": summary["same_start_rate_diagnostic"],
        "no_cp_invoked": summary["no_cp_invoked"],
    }, indent=2, sort_keys=True))
    if diagnostic is not None:
        _emit_gate_failure(diagnostic)
        return GATE_FAILURE_EXIT_CODE
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
