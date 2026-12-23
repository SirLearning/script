#!/usr/bin/env python3
"""Build the LR24-only all-vs-all OOB inputs for chr1-5 A/B/D.

The source genotype rows and the full MAC1 marker universe are the 53run
training LR24 files only.  The 24 LR donors are located by true sample ID;
the 11 tuning recipients are never used in the OOB panel.  Sites are retained
when the minor allele count among the 24 donors is >=2, then the frozen
site/spacing gates are re-applied.

Recombination is recomputed from the original 51run map rather than copied
from a 53run rec file.  To reproduce the already-established OOB inputs, map
rates use the legacy 12-significant-digit rendering and the 1e-15 per-bp
floor used by predictive_oob_prepare.py; marker positions must be bracketed
by the map (no extrapolation).  The three legacy chr1 bases are compared to
the regenerated files and expected to be byte-identical.

No ChromoPainter or ChromoCombine binary is invoked.  Output is exclusive and
refuses existing directories, files and symlinks.
"""
from __future__ import annotations

import bisect
import hashlib
import json
import math
import os
import resource
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

from cp_likelihood_toy import FLOOR
from inventory import sha256
import predictive_training_prepare as legacy

REPO = Path(__file__).resolve().parents[2]
RUN53 = legacy.ROOT.parent.parent
MODULE = RUN53.parent
TRAIN_V1 = legacy.ROOT
TRAIN_EXT = TRAIN_V1.parent / "predictive_extend_v1"
OUT_ROOT = MODULE / "56run_wheat_cp_stability/oob_inputs_v1"
MAP_ROOT = legacy.OLD
MAP_PLAN = legacy.MAP_PLAN
MAP_PLAN_SHA256 = legacy.MH
FREEZE = legacy.FREEZE
FREEZE_SHA256 = legacy.FH
EXPORT = legacy.EXPORT
EXPORT_SHA256 = legacy.EH
CORNER_PLAN = TRAIN_V1 / "oob_corner_plan.json"
CORNER_PLAN_SHA256 = "10a24e82d1273b1edcba3be5ac30d6337b6ec4851676609dbab91a04bf235ace"
LEGACY_CORNERS = TRAIN_V1 / "oob_corners_v1/summary.json"
DESIGN_REVIEW = TRAIN_V1.parent / "sg_predictive_design_review.md"
CP_BIN = MODULE / "44run_finescale_ibd_pilot/finestructure_official_8b30759/build/fs"
CP_SHA256 = "91bc60c09eb0f02cd9625b2d342c93f4f7258a61e490ffc0986ed51a2e5c6b80"
LEGACY_CORNER_PREREG = MAP_ROOT / "painting/em_k_v1/preregister.json"

WINDOW_GROUPS = {
    "A": ("chr1A", "chr2A", "chr3A", "chr4A", "chr5A"),
    "B": ("chr1B", "chr2B", "chr3B", "chr4B", "chr5B"),
    "D": ("chr1D", "chr2D", "chr3D", "chr4D", "chr5D"),
}
WINDOWS = tuple(ch for group in WINDOW_GROUPS.values() for ch in group)
FIRST3 = ("chr1A", "chr1B", "chr1D")
LEGACY_FILES = ("markers.tsv", "donors.phase", "donors.ids", "donors.rec")
SOURCE_ROLE_FILES = ("lr24.donors", "lr24.ids", "lr24.markers.tsv", "lr24.phase", "lr24.rec")

N_DONORS = 24
N_TRAIN_IDS = 35
LEGACY_RATE_SIGNIFICANT_DIGITS = 12
MIN_SITES = 100
MIN_SPAN_CM = 2.0
MAX_GAP_BP = 2_000_000
MAX_STEP_CM = 2.0
MAX_STEP_SPAN_FRACTION = 0.5

ARGS = {
    "argv": [
        str(CP_BIN), "cp", "-j", "-a", "0", "0", "-i", "0",
        "-n", "{Ne}", "-M", "{mu}", "-s", "0", "-S", "20261219",
        "-g", "{window_dir}/donors.phase",
        "-t", "{window_dir}/donors.ids",
        "-r", "{window_dir}/donors.rec",
        "-o", "{prefix}",
    ],
    "runtime_prefix": [
        "taskset", "-c", "0", "env", "PYTHONDONTWRITEBYTECODE=1",
        "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1", "NUMEXPR_NUM_THREADS=1",
        "NUMBA_NUM_THREADS=1",
    ],
    "mode": "all-versus-all -a 0 0; all 24 recipients/donors, self excluded; 23 effective donor haplotypes",
    "note": "Uses the regenerated 24-row donors.* files; do not substitute the 35-row training files or target-directional -f/-a index files.",
}


def _lexists(path: Path) -> bool:
    return path.exists() or path.is_symlink()


def _json(path: Path) -> dict[str, Any]:
    with path.open() as handle:
        return json.load(handle)


def _require_regular(path: Path) -> Path:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular source file: {path}")
    return path


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _training_dir(ch: str) -> Path:
    return (TRAIN_V1 if ch.startswith("chr1") else TRAIN_EXT) / f"training_{ch}"


def _map_path(ch: str) -> Path:
    return MAP_ROOT / "maps" / f"{ch}.map"


def load_training_roles(training_dir: Path, freeze: Mapping[str, Any]) -> tuple[list[str], list[str], list[str]]:
    """Select explicit D rows by role and validate them against the freeze."""
    role_path = _require_regular(training_dir / "lr24.donors")
    role_rows = [line.split("\t") for line in role_path.read_text().splitlines()]
    if len(role_rows) != N_TRAIN_IDS or any(len(row) != 2 for row in role_rows):
        raise ValueError("Malformed lr24.donors role file")
    roles = {row[0]: row[1] for row in role_rows}
    if len(roles) != N_TRAIN_IDS or any(role not in ("D", "R") for role in roles.values()):
        raise ValueError("Invalid or duplicate donor roles")
    ids = [line.split()[0] for line in (training_dir / "lr24.ids").read_text().splitlines()]
    if len(ids) != N_TRAIN_IDS or len(set(ids)) != N_TRAIN_IDS or ids != list(roles):
        raise ValueError("lr24.ids order does not match lr24.donors")
    donors = [iid for iid, role in roles.items() if role == "D"]
    tune = [iid for iid, role in roles.items() if role == "R"]
    if len(donors) != N_DONORS or len(tune) != 11:
        raise ValueError("Expected 24 LR donors and 11 tuning recipients")
    lr = freeze["cohorts"]["lr24"]
    if donors != lr["donors"] or tune != lr["tune"]:
        raise ValueError("Training role order differs from the frozen LR24 split")
    if donors != freeze["lr24_oob"]["donors_and_recipients"]:
        raise ValueError("OOB donor order differs from the frozen OOB manifest")
    protected = set().union(*(set(cohort["protected"]) for cohort in freeze["cohorts"].values()))
    if set(ids) & protected:
        raise ValueError("Training ID set overlaps protected IDs")
    return donors, tune, ids


def resolve_donor_sequences(
    phase_ids: Sequence[str], phase_sequences: Sequence[str], donor_ids: Sequence[str]
) -> list[str]:
    """Locate donor sequences by true ID, independent of phase row order."""
    if len(phase_ids) != len(set(phase_ids)) or len(phase_ids) != len(phase_sequences):
        raise ValueError("Phase IDs/sequences are malformed")
    index = {iid: i for i, iid in enumerate(phase_ids)}
    if len(donor_ids) != N_DONORS or any(iid not in index for iid in donor_ids):
        raise ValueError("A requested LR24 donor is absent from the training phase")
    return [phase_sequences[index[iid]] for iid in donor_ids]


def mac2_keep(sequences: Sequence[str]) -> list[int]:
    """Return sites with minor allele count >=2 among exactly 24 0/1 donors."""
    if len(sequences) != N_DONORS:
        raise ValueError("MAC2 derivation requires exactly 24 donor sequences")
    if not sequences or not sequences[0]:
        raise ValueError("Empty donor sequences")
    nsites = len(sequences[0])
    if any(len(seq) != nsites or set(seq) - {"0", "1"} for seq in sequences):
        raise ValueError("Donors must be strictly complete 0/1 across the window")
    keep: list[int] = []
    for j in range(nsites):
        alt = sum(seq[j] == "1" for seq in sequences)
        if min(alt, N_DONORS - alt) >= 2:
            keep.append(j)
    return keep


def interpolate_map_positions(
    positions: Sequence[int], map_positions: Sequence[int], map_cm: Sequence[float]
) -> list[float]:
    """Interpolate original-map cM at markers; fail if any marker is unbracketed."""
    if not positions or len(map_positions) < 2 or len(map_positions) != len(map_cm):
        raise ValueError("Empty markers or malformed map")
    if any(not math.isfinite(x) for x in map_cm):
        raise ValueError("Non-finite map cM")
    if any(a >= b for a, b in zip(map_positions, map_positions[1:])):
        raise ValueError("Map positions are not strictly increasing")
    if any(a > b for a, b in zip(map_cm, map_cm[1:])):
        raise ValueError("Map cM is decreasing")
    if positions[0] < map_positions[0] or positions[-1] > map_positions[-1]:
        raise ValueError("Marker outside original map; extrapolation refused")
    values: list[float] = []
    for position in positions:
        if not map_positions[0] <= position <= map_positions[-1]:
            raise ValueError("Marker outside original map; extrapolation refused")
        idx = min(bisect.bisect_right(map_positions, position) - 1, len(map_positions) - 2)
        values.append(
            map_cm[idx]
            + (map_cm[idx + 1] - map_cm[idx])
            * (position - map_positions[idx])
            / (map_positions[idx + 1] - map_positions[idx])
        )
    return values


def recompute_rates(
    positions: Sequence[int], marker_cm: Sequence[float]
) -> tuple[list[float], list[float]]:
    """Return full-precision and legacy 12g rates at marker intervals."""
    if len(positions) != len(marker_cm) or not positions:
        raise ValueError("Marker positions/cM length mismatch")
    if any(a >= b for a, b in zip(positions, positions[1:])):
        raise ValueError("Markers are not strictly increasing")
    rates: list[float] = []
    for i in range(len(positions) - 1):
        rate = (marker_cm[i + 1] - marker_cm[i]) / (100 * (positions[i + 1] - positions[i]))
        if not math.isfinite(rate) or rate < 0:
            raise ValueError("Invalid map rate")
        rates.append(rate)
    rates.append(0.0)
    legacy_rates = [
        float(f"{rate:.{LEGACY_RATE_SIGNIFICANT_DIGITS}g}") for rate in rates
    ]
    return rates, legacy_rates


def cumulative_from_rates(
    positions: Sequence[int], rates: Sequence[float]
) -> list[float]:
    """Integrate rates in cM, using the frozen 1e-15 per-bp floor."""
    if len(positions) != len(rates):
        raise ValueError("Position/rate length mismatch")
    cumulative = [0.0]
    for i in range(1, len(positions)):
        if positions[i] <= positions[i - 1]:
            raise ValueError("Markers are not strictly increasing")
        cumulative.append(
            cumulative[-1]
            + max(rates[i - 1], FLOOR) * (positions[i] - positions[i - 1])
        )
    return cumulative


def gate_metrics(
    positions: Sequence[int], cumulative: Sequence[float], keep: Sequence[int]
) -> dict[str, Any]:
    """Apply the original five OOB retained-site gates to the retained panel."""
    n = len(keep)
    if n < 2:
        return {
            "retained_MAC2": n,
            "span_cm": 0.0,
            "max_gap_bp": None,
            "max_step_cm": None,
            "max_step_fraction": None,
            "gates": {
                "count": n >= MIN_SITES,
                "span": False,
                "max_gap": False,
                "max_step": False,
                "step_fraction": False,
            },
            "gate_pass": False,
        }
    gaps = [positions[b] - positions[a] for a, b in zip(keep, keep[1:])]
    steps = [100.0 * (cumulative[b] - cumulative[a]) for a, b in zip(keep, keep[1:])]
    span = 100.0 * (cumulative[keep[-1]] - cumulative[keep[0]])
    max_gap = max(gaps)
    max_step = max(steps)
    fraction = max_step / span if span > 0 else None
    gates = {
        "count": n >= MIN_SITES,
        "span": span >= MIN_SPAN_CM,
        "max_gap": max_gap <= MAX_GAP_BP,
        "max_step": max_step <= MAX_STEP_CM,
        "step_fraction": fraction is not None and fraction <= MAX_STEP_SPAN_FRACTION,
    }
    return {
        "retained_MAC2": n,
        "span_cm": span,
        "max_gap_bp": max_gap,
        "max_step_cm": max_step,
        "max_step_fraction": fraction,
        "gates": gates,
        "gate_pass": all(gates.values()),
    }


def markers_bytes(header: str, raw_rows: Sequence[str], keep: Sequence[int]) -> bytes:
    if keep:
        return (header + "\n" + "\n".join(raw_rows[j] for j in keep) + "\n").encode("utf-8")
    return (header + "\n").encode("utf-8")


def phase_bytes(sequences: Sequence[str], positions: Sequence[int], keep: Sequence[int]) -> bytes:
    lines = [f"{len(sequences)}\n{len(keep)}\nP " + " ".join(str(positions[j]) for j in keep) + "\n"]
    lines.extend("".join(seq[j] for j in keep) + "\n" for seq in sequences)
    return "".join(lines).encode("utf-8")


def ids_bytes(donor_ids: Sequence[str]) -> bytes:
    return "".join(f"{iid}\t{iid}\t1\n" for iid in donor_ids).encode("utf-8")


def rec_bytes(positions: Sequence[int], cumulative: Sequence[float], keep: Sequence[int]) -> bytes:
    lines = ["start.pos recom.rate.perbp\n"]
    for k, j in enumerate(keep):
        if k + 1 < len(keep):
            rate = (cumulative[keep[k + 1]] - cumulative[j]) / (
                positions[keep[k + 1]] - positions[j]
            )
        else:
            rate = 0.0
        lines.append(f"{positions[j]}\t{rate:.17g}\n")
    return "".join(lines).encode("utf-8")


def build_window(ch: str, freeze: Mapping[str, Any]) -> dict[str, Any]:
    """Build one in-memory window and return artifacts plus its audit summary."""
    if ch not in WINDOWS:
        raise ValueError(f"Window outside the 15 authorized windows: {ch}")
    training_dir = _training_dir(ch)
    for name in (*SOURCE_ROLE_FILES, "summary.json"):
        _require_regular(training_dir / name)
    map_path = _require_regular(_map_path(ch))
    donors, tune, ids = load_training_roles(training_dir, freeze)
    summary_path = training_dir / "summary.json"
    training_summary = _json(summary_path)
    if training_summary.get("chromosome") != ch:
        raise ValueError("Training summary chromosome mismatch")
    if training_summary.get("freeze_sha256") != FREEZE_SHA256 or training_summary.get("export_sha256") != EXPORT_SHA256:
        raise ValueError("Training summary references changed splits")
    lr_source = training_summary["cohorts"]["lr24"]
    if not lr_source.get("gate_pass"):
        raise ValueError("Source LR24 training window did not pass its original gate")
    output_hashes = lr_source.get("output_sha256", {})
    for name in SOURCE_ROLE_FILES:
        path = training_dir / name
        if output_hashes.get(str(path)) != sha256(path):
            raise ValueError(f"Training source hash mismatch: {path}")
    map_expected = training_summary["input_sha256"].get(str(map_path))
    if map_expected != sha256(map_path):
        raise ValueError("Original 51run map differs from the hashed training input")
    map_plan = _json(MAP_PLAN)
    selected = [w for w in map_plan["windows"] if w["chromosome"] == ch]
    if len(selected) != 1 or selected[0]["status"] != "selected":
        raise ValueError("Window is not a unique selected 51run map window")
    map_window = selected[0]["window"]
    map_rows = [
        line.split()
        for line in map_path.read_text().splitlines()
        if line.strip()
    ]
    map_positions = [int(row[3]) for row in map_rows]
    map_cm = [float(row[2]) for row in map_rows]
    if len(map_rows) < 20 or any(len(row) != 4 for row in map_rows):
        raise ValueError("Malformed original map")
    if map_positions[0] != map_window["start_bp"] or map_positions[-1] != map_window["end_bp"]:
        raise ValueError("Map endpoints differ from the frozen window")
    if map_cm[0] < 0 or any(not math.isfinite(x) for x in map_cm):
        raise ValueError("Invalid original map cM")

    marker_path = training_dir / "lr24.markers.tsv"
    marker_lines = marker_path.read_text().splitlines()
    if not marker_lines or marker_lines[0] != "chrom\tpos\tid\tref\talt":
        raise ValueError("Malformed training marker header")
    raw_rows = marker_lines[1:]
    if len(raw_rows) != lr_source["counts"]["retained"]:
        raise ValueError("Training marker count differs from its summary")
    marker_positions: list[int] = []
    marker_ids: list[str] = []
    for line in raw_rows:
        fields = line.split("\t")
        if len(fields) != 5 or fields[0] != ch or fields[3] == fields[4]:
            raise ValueError("Malformed training marker row")
        try:
            marker_positions.append(int(fields[1]))
        except ValueError as exc:
            raise ValueError("Non-integer training marker position") from exc
        marker_ids.append(fields[2])
    if any(a >= b for a, b in zip(marker_positions, marker_positions[1:])):
        raise ValueError("Training markers are not strictly increasing")
    if len(set(marker_ids)) != len(marker_ids):
        raise ValueError("Duplicate source marker IDs")
    if marker_positions[0] < map_positions[0] or marker_positions[-1] > map_positions[-1]:
        raise ValueError("Training markers fall outside the original map")

    phase_path = training_dir / "lr24.phase"
    with phase_path.open() as handle:
        n_ids = int(handle.readline())
        nsites = int(handle.readline())
        head = handle.readline().split()
        sequences = [line.strip() for line in handle]
    if n_ids != N_TRAIN_IDS or len(sequences) != N_TRAIN_IDS:
        raise ValueError("Training phase row count mismatch")
    if head[0] != "P" or len(head) - 1 != nsites:
        raise ValueError("Malformed training phase header")
    positions = [int(x) for x in head[1:]]
    if positions != marker_positions or nsites != len(raw_rows):
        raise ValueError("Training phase/marker position mismatch")
    if any(len(seq) != nsites or set(seq) - {"0", "1", "9"} for seq in sequences):
        raise ValueError("Malformed training phase rows")

    rec_lines = (training_dir / "lr24.rec").read_text().splitlines()
    if not rec_lines or rec_lines[0] != "start.pos recom.rate.perbp":
        raise ValueError("Malformed training rec header")
    if len(rec_lines) - 1 != nsites or [int(line.split()[0]) for line in rec_lines[1:]] != marker_positions:
        raise ValueError("Training rec/marker position mismatch")

    donor_sequences = resolve_donor_sequences(ids, sequences, donors)
    keep = mac2_keep(donor_sequences)
    marker_cm = interpolate_map_positions(marker_positions, map_positions, map_cm)
    full_rates, legacy_rates = recompute_rates(marker_positions, marker_cm)
    cumulative = cumulative_from_rates(marker_positions, legacy_rates)
    full_cumulative = cumulative_from_rates(marker_positions, full_rates)
    full_span_cm = (
        100.0 * (full_cumulative[keep[-1]] - full_cumulative[keep[0]]) if keep else 0.0
    )
    rate_deltas = [abs(full - legacy) for full, legacy in zip(full_rates, legacy_rates)]
    gates = gate_metrics(marker_positions, cumulative, keep)
    status = "available" if gates["gate_pass"] else "unavailable"

    artifacts = {
        "markers.tsv": markers_bytes(marker_lines[0], raw_rows, keep),
    }
    if status == "available":
        artifacts["donors.phase"] = phase_bytes(donor_sequences, positions, keep)
        artifacts["donors.ids"] = ids_bytes(donors)
        artifacts["donors.rec"] = rec_bytes(marker_positions, cumulative, keep)
    else:
        artifacts.update({name: None for name in LEGACY_FILES if name != "markers.tsv"})

    first_marker = {
        "bp": marker_positions[keep[0]],
        "id": marker_ids[keep[0]],
        "cm": marker_cm[keep[0]],
    } if keep else None
    last_marker = {
        "bp": marker_positions[keep[-1]],
        "id": marker_ids[keep[-1]],
        "cm": marker_cm[keep[-1]],
    } if keep else None
    source_paths = [
        path
        for path in (*[training_dir / name for name in SOURCE_ROLE_FILES], training_dir / "summary.json", map_path, MAP_PLAN, FREEZE, EXPORT)
        if path.exists()
    ]
    summary = {
        "schema": "wheat_cp_lr24_oob_inputs_v1_window",
        "chromosome": ch,
        "subgenome": ch[-1],
        "status": status,
        "gate_pass": gates["gate_pass"],
        "source_lr24_gate_pass": bool(lr_source["gate_pass"]),
        "counts": {
            "input_MAC1": nsites,
            "retained_MAC2": len(keep),
            "removed_MAC1": nsites - len(keep),
        },
        "span_cm": gates["span_cm"],
        "map_direct_span_cm": marker_cm[keep[-1]] - marker_cm[keep[0]] if keep else 0.0,
        "max_gap_bp": gates["max_gap_bp"],
        "max_step_cm": gates["max_step_cm"],
        "max_step_fraction": gates["max_step_fraction"],
        "gates": gates["gates"],
        "first_marker": first_marker,
        "last_marker": last_marker,
        "window": {
            "start_bp": map_window["start_bp"],
            "end_bp": map_window["end_bp"],
        },
        "donor_count": len(donors),
        "excluded_tuning_recipient_count": len(tune),
        "training_id_count": len(ids),
        "rate_source": {
            "map": str(map_path),
            "map_sha256": sha256(map_path),
            "rate_precision": "legacy 12 significant digits",
            "legacy_significant_digits": LEGACY_RATE_SIGNIFICANT_DIGITS,
            "per_bp_floor": FLOOR,
            "extrapolation": "forbidden",
            "max_abs_rate_difference_vs_full": max(rate_deltas) if rate_deltas else 0.0,
            "span_difference_vs_full_cm": gates["span_cm"] - full_span_cm,
        },
        "source_files": {str(path): sha256(path) for path in source_paths},
        "output_sha256": {
            name: _sha256_bytes(data) for name, data in artifacts.items() if data is not None
        },
        "limits": (
            "LR24 OOB panel only; 24 complete donors, 11 tuning recipients excluded "
            "from marker ascertainment and output; target contributes to MAC2. "
            "Map distances were recomputed from the 51run map with legacy 12g "
            "rate rendering and 1e-15 floor, not copied from the 53run training rec."
        ),
    }
    return {
        "chromosome": ch,
        "artifacts": artifacts,
        "summary": summary,
        "donor_ids": donors,
        "tune_ids": tune,
        "keep": keep,
        "positions": marker_positions,
        "marker_cm": marker_cm,
        "cumulative": cumulative,
        "legacy_rates": legacy_rates,
        "full_rates": full_rates,
        "full_cumulative": full_cumulative,
    }


def _source_file_comparison(ch: str, build: Mapping[str, Any]) -> dict[str, Any]:
    legacy_dir = TRAIN_V1 / f"oob_{ch}"
    summary = build["summary"]
    files: dict[str, Any] = {}
    differences: list[str] = []
    for name in LEGACY_FILES:
        old_path = legacy_dir / name
        old = old_path.read_bytes()
        new = build["artifacts"][name]
        equal = new is not None and old == new
        files[name] = {
            "equal": equal,
            "legacy_sha256": _sha256_bytes(old),
            "new_sha256": _sha256_bytes(new) if new is not None else None,
        }
        if not equal:
            differences.append(f"{name} bytes differ")
    old_summary = _json(legacy_dir / "summary.json")
    fields = {
        "input_sites": summary["counts"]["input_MAC1"],
        "retained_MAC2": summary["counts"]["retained_MAC2"],
        "removed_MAC1": summary["counts"]["removed_MAC1"],
        "span_cm": summary["span_cm"],
        "max_gap_bp": summary["max_gap_bp"],
        "max_step_cm": summary["max_step_cm"],
        "gate_pass": summary["gate_pass"],
    }
    summary_equal = all(old_summary.get(key) == value for key, value in fields.items())
    if not summary_equal:
        differences.append("legacy summary counts/spacing/gate differ")
    return {
        "chromosome": ch,
        "consistent": not differences,
        "all_files_equal": all(item["equal"] for item in files.values()),
        "summary_equal": summary_equal,
        "legacy_dir": str(legacy_dir),
        "legacy_files": files,
        "legacy_summary": {key: old_summary.get(key) for key in fields},
        "new_summary": fields,
        "differences": differences,
    }


def first3_consistency(builds: Mapping[str, Any]) -> dict[str, Any]:
    per_window = [_source_file_comparison(ch, builds[ch]) for ch in FIRST3]
    return {
        "windows": per_window,
        "all_consistent": all(row["consistent"] for row in per_window),
        "rule": (
            "Legacy chr1A/B/D marker bytes, phase, IDs and rec must be identical; "
            "counts, span, max gap, max step and gate must match."
        ),
    }


def build_groups(builds: Mapping[str, Any]) -> list[dict[str, Any]]:
    groups = []
    for name, windows in WINDOW_GROUPS.items():
        rows = [builds[ch]["summary"] for ch in windows]
        groups.append(
            {
                "subgenome": name,
                "windows": list(windows),
                "window_count": len(windows),
                "available": sum(row["status"] == "available" for row in rows),
                "gate_pass": sum(row["gate_pass"] for row in rows),
            }
        )
    return groups


def build_by_chromosome(builds: Mapping[str, Any]) -> list[dict[str, Any]]:
    return [
        {
            "chromosome": chrom,
            "windows": [f"chr{chrom}{subgenome}" for subgenome in "ABD"],
            "window_count": 3,
            "available": sum(builds[f"chr{chrom}{sg}"]["summary"]["status"] == "available" for sg in "ABD"),
        }
        for chrom in range(1, 6)
    ]


def read_only_references() -> dict[str, Any]:
    freeze = _json(FREEZE)
    plan = _json(CORNER_PLAN)
    legacy_corners = _json(LEGACY_CORNERS)
    review_hash = sha256(DESIGN_REVIEW)
    script_hashes = {}
    for name in ("em_k_freeze.py", "em_k_batch.py", "em_k_collect.py"):
        path = REPO / "scripts/wheat_panel" / name
        script_hashes[str(path)] = sha256(path)
    return {
        "freeze": {"path": str(FREEZE), "sha256": FREEZE_SHA256},
        "training_export": {"path": str(EXPORT), "sha256": EXPORT_SHA256},
        "map_plan": {"path": str(MAP_PLAN), "sha256": MAP_PLAN_SHA256},
        "parameter_grid": {
            "coarse_grid": freeze["coarse_grid"],
            "first_pilot_corners": freeze["first_pilot_corners"],
            "fine_grid": freeze["fine_grid"],
            "status": "frozen grid definition only; no real-data OOB grid executed in R92",
        },
        "identifiability": {
            "selection": freeze["selection"],
            "transfer": freeze["transfer"],
            "validation": freeze["validation"],
            "limitations": freeze["limitations"],
        },
        "design_review": {
            "path": str(DESIGN_REVIEW),
            "sha256": review_hash,
            "statement": "bounded engineering study; no real-data grid authorized or run by the review",
        },
        "corner_plan": {
            "path": str(CORNER_PLAN),
            "sha256": CORNER_PLAN_SHA256,
            "windows": plan["windows"],
            "recipient": plan["recipient"],
            "corners": plan["corners"],
            "mode": plan["mode"],
            "limits": plan["limits"],
        },
        "k_c_reference": {
            "frozen_gate": freeze["c"],
            "gate_scripts": script_hashes,
            "legacy_preregister": str(LEGACY_CORNER_PREREG),
            "legacy_scope": (
                "51run 32-recipient, 20-window k=5/10/20 engineering sensitivity; "
                "not the 24-donor LR24 all-vs-all model; no K optimization."
            ),
            "status": "eligibility/construction rules only; no c estimate accepted or supplied",
        },
        "legacy_corner_results": {
            "path": str(LEGACY_CORNERS),
            "sha256": sha256(LEGACY_CORNERS),
            "tasks": legacy_corners["tasks"],
            "max_abs_difference": legacy_corners["max_abs_difference"],
            "all_pass": legacy_corners["all_pass"],
            "limits": legacy_corners["limits"],
        },
    }


def output_argv_template() -> dict[str, Any]:
    return {
        "argv": list(ARGS["argv"]),
        "runtime_prefix": list(ARGS["runtime_prefix"]),
        "mode": ARGS["mode"],
        "note": ARGS["note"],
    }


def _write_exclusive(path: Path, data: bytes) -> None:
    with path.open("xb") as handle:
        handle.write(data)


def _check_no_symlinks(root: Path) -> None:
    if root.is_symlink() or any(path.is_symlink() for path in root.rglob("*")):
        raise ValueError("Symlink found in output tree")


def write_outputs(
    builds: Mapping[str, Any],
    first3: Mapping[str, Any],
    resources: Mapping[str, Any],
    root: Path = OUT_ROOT,
) -> int:
    if _lexists(root):
        raise FileExistsError(f"Fresh exclusive output root required: {root}")
    if root.parent.is_symlink():
        raise ValueError("Output parent is a symlink")
    root.mkdir(mode=0o700)
    for ch in WINDOWS:
        build = builds[ch]
        window_dir = root / ch
        window_dir.mkdir()
        _write_exclusive(window_dir / "markers.tsv", build["artifacts"]["markers.tsv"])
        for name in ("donors.phase", "donors.ids", "donors.rec"):
            data = build["artifacts"][name]
            if data is not None:
                _write_exclusive(window_dir / name, data)
        build["summary"]["output_sha256"] = {
            name: _sha256_bytes(data)
            for name, data in build["artifacts"].items()
            if data is not None
        }
        _write_exclusive(
            window_dir / "summary.json",
            (json.dumps(build["summary"], indent=2, allow_nan=False) + "\n").encode("utf-8"),
        )
    all_available = all(builds[ch]["summary"]["status"] == "available" for ch in WINDOWS)
    status = "complete" if all_available and first3["all_consistent"] else "blocked"
    manifest = {
        "schema": "wheat_cp_lr24_oob_inputs_v1",
        "status": status,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "output_root": str(root),
        "cp_invoked": False,
        "fs_invoked": False,
        "cp_binary_path": str(CP_BIN),
        "cp_binary_sha256": CP_SHA256,
        "scope": (
            "LR24-only all-versus-all OOB inputs for the 15 exposed training "
            "windows chr1-5 A/B/D; exactly 24 donors and no tuning recipients."
        ),
        "window_order": list(WINDOWS),
        "window_groups": build_groups(builds),
        "by_chromosome": build_by_chromosome(builds),
        "window_count": len(WINDOWS),
        "available_window_count": sum(
            builds[ch]["summary"]["status"] == "available" for ch in WINDOWS
        ),
        "mac2_gate_pass_count": sum(builds[ch]["summary"]["gate_pass"] for ch in WINDOWS),
        "windows": [
            {
                "chromosome": ch,
                "subgenome": ch[-1],
                "status": builds[ch]["summary"]["status"],
                "gate_pass": builds[ch]["summary"]["gate_pass"],
                "input_MAC1": builds[ch]["summary"]["counts"]["input_MAC1"],
                "retained_MAC2": builds[ch]["summary"]["counts"]["retained_MAC2"],
                "source_lr24_gate_pass": builds[ch]["summary"]["source_lr24_gate_pass"],
                "because": "24 complete LR24 donors, no 11R",
                "span_cm": builds[ch]["summary"]["span_cm"],
                "map_direct_span_cm": builds[ch]["summary"]["map_direct_span_cm"],
                "max_gap_bp": builds[ch]["summary"]["max_gap_bp"],
                "max_step_cm": builds[ch]["summary"]["max_step_cm"],
                "max_step_fraction": builds[ch]["summary"]["max_step_fraction"],
                "first_marker": builds[ch]["summary"]["first_marker"],
                "last_marker": builds[ch]["summary"]["last_marker"],
            }
            for ch in WINDOWS
        ],
        "first_three_legacy_consistency": first3,
        "argv_template": output_argv_template(),
        "read_only_references": read_only_references(),
        "resources": dict(resources),
        "limitations": [
            "24 LR24 donor/recipient haplotypes; each recipient has 23 effective donors after self-exclusion.",
            "The target contributes to MAC2 ascertainment; this is an internal OOB comparator, not independent held-out prediction.",
            "No OOB parameter optimum, c estimate, cluster K, or biological validation is supplied.",
            "Outputs are new files under oob_inputs_v1 only; R87-R90 and 53run inputs were read-only.",
        ],
    }
    _write_exclusive(
        root / "manifest.json",
        (json.dumps(manifest, indent=2, allow_nan=False) + "\n").encode("utf-8"),
    )
    _check_no_symlinks(root)
    return 0 if status == "complete" else 2


def _resources(started: float) -> dict[str, Any]:
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return {
        "wall_seconds": round(time.monotonic() - started, 6),
        "user_seconds": round(usage.ru_utime, 6),
        "system_seconds": round(usage.ru_stime, 6),
        "max_rss_kib": usage.ru_maxrss,
        "disk_free_bytes": shutil.disk_usage(OUT_ROOT.parent).free,
        "cpu_affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
    }


def validate_static_sources() -> tuple[dict[str, Any], dict[str, Any]]:
    for path, digest in (
        (FREEZE, FREEZE_SHA256),
        (EXPORT, EXPORT_SHA256),
        (MAP_PLAN, MAP_PLAN_SHA256),
        (CORNER_PLAN, CORNER_PLAN_SHA256),
    ):
        if sha256(path) != digest:
            raise ValueError(f"Changed static source: {path}")
    if sha256(CP_BIN) != CP_SHA256:
        raise ValueError("Pinned CP binary hash mismatch")
    freeze = _json(FREEZE)
    export = _json(EXPORT)
    if set(WINDOWS) != {
        ch for group in freeze["chromosomes"].values() for ch in group["tune"]
    }:
        raise ValueError("Frozen tune windows differ from the 15 authorized windows")
    if len(export.get("windows", [])) != len(WINDOWS):
        raise ValueError("Training export window count mismatch")
    if any(w["chromosome"] not in WINDOWS for w in export["windows"]):
        raise ValueError("Training export contains an out-of-scope window")
    if set(WINDOWS) & set(export.get("prohibited_chromosomes", [])):
        raise ValueError("Protected chromosome in output list")
    return freeze, export


def main() -> int:
    started = time.monotonic()
    if _lexists(OUT_ROOT):
        raise FileExistsError(f"Fresh exclusive output root required: {OUT_ROOT}")
    freeze, _ = validate_static_sources()
    builds = {ch: build_window(ch, freeze) for ch in WINDOWS}
    first3 = first3_consistency(builds)
    resources = _resources(started)
    code = write_outputs(builds, first3, resources)
    print(
        json.dumps(
            {
                "status": "complete" if code == 0 else "blocked",
                "window_count": len(builds),
                "available": sum(b["summary"]["status"] == "available" for b in builds.values()),
                "gate_pass": sum(b["summary"]["gate_pass"] for b in builds.values()),
                "first3_consistent": first3["all_consistent"],
                "out": str(OUT_ROOT),
            }
        )
    )
    return code


if __name__ == "__main__":
    raise SystemExit(main())
