#!/usr/bin/env python3
"""Independent LR24 OOB 5x5 fine-grid scoring over the expected long TSV.

The fixed R96 baseline is ``(Ne=100, mutation=0.01)`` in each A/B/D stratum.
The 25 fine cells around that point are exactly the frozen 53run log10 offsets
``(-0.5, -0.25, 0, 0.25, 0.5)`` on both axes, with no adaptive extension.

The input table is the readable 9,000-row TSV with columns, in order::

    window    sg    ne    mu    recipient    observed_snps    logL

Each of the three strata contributes five windows x 25 cells x 24 recipients
(3,000 normalized likelihoods; 9,000 across all strata).  Every
``(sg, window, Ne, mu)`` group must list the fixed 24 R92 recipients in the
fixed order, use the exact fine cell for that stratum, and use the exact R92
marker count for that window.  The 24-sample 52run ``component_05`` mapping is
fixed and checked against its binding digest.

Scoring reuses the authoritative legacy code without modifying or patching it:
``lr24_oob_score`` supplies the old finite/count/ID/component validation,
strict 0.001 margin, component floor, and leave-one-out thresholds;
``predictive_grid_refine`` supplies the frozen 5x5 cell construction and the
fine-grid winner/aggregate implementation.  The old 20-cell ``score_oob``
function is intentionally not called because its fixed contract cannot accept
25 fine cells.  Neither legacy module is modified or monkeypatched.  This
module never invokes ChromoPainter or fs, never calibrates c, and never writes
an output file.

The ``-B`` CLI reads ``--input TSV`` (or ``--input -`` for stdin) and prints a
single JSON report to stdout.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import lr24_oob_score as coarse
import predictive_grid_refine as refine

ANALYSIS_STEP = "R98S"
FORMAT = "wheat_cp_lr24_oob_fine_v1_score"

COARSE_SCORER_SHA256 = (
    "4dbc7a095eeca2a816a997c18687dc42a3d50524d469c9760f027c2e58887dcf"
)
FINE_GRID_REFINE_SHA256 = (
    "f47cb06104350e0b1ce19ce5026c22b011a3e91459cc0660dd20b5bf316a8c4a"
)
COMPONENT_LEDGER_SHA256 = (
    "31afd52ada3fd3351af571e663a24af85f55c2f3979facbce33d55b51545d72f"
)
COMPONENT_05_BINDING_SHA256 = (
    "ff74f715d0e104f58468f507c844fd49abcdb5495dbe8e70db0cde5c430b0989"
)

EXPECTED_SG = ("A", "B", "D")
SG_WINDOWS = {
    "A": ("chr1A", "chr2A", "chr3A", "chr4A", "chr5A"),
    "B": ("chr1B", "chr2B", "chr3B", "chr4B", "chr5B"),
    "D": ("chr1D", "chr2D", "chr3D", "chr4D", "chr5D"),
}
EXPECTED_WINDOWS = tuple(window for sg in EXPECTED_SG for window in SG_WINDOWS[sg])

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

R92_MARKER_COUNTS = {
    "chr1A": 7276,
    "chr2A": 7946,
    "chr3A": 9079,
    "chr4A": 6454,
    "chr5A": 7351,
    "chr1B": 5051,
    "chr2B": 1158,
    "chr3B": 6037,
    "chr4B": 9917,
    "chr5B": 4119,
    "chr1D": 869,
    "chr2D": 5543,
    "chr3D": 1778,
    "chr4D": 853,
    "chr5D": 1073,
}

# The 52run usage-ledger mapping for these 24 LR samples is one distinct
# component per sample.  It is retained as an explicit fixed map, not inferred.
FIXED_COMPONENT_05 = {sample: sample for sample in EXPECTED_DONORS}

FINE_OFFSETS = tuple(refine.FINE_OFFSETS)
FINE_STEP_LOG10 = float(refine.FINE_STEP_LOG10)
FINE_HALF_WIDTH_LOG10 = float(refine.FINE_HALF_WIDTH_LOG10)
FINE_DECLARATION = str(refine.EXPECTED_FINE_GRID)

R96_BASELINE_BY_SG = {
    "A": (100.0, 0.01),
    "B": (100.0, 0.01),
    "D": (100.0, 0.01),
}
FINE_CELLS_BY_SG = {
    sg: refine.fine_cells_for_peak(R96_BASELINE_BY_SG[sg])
    for sg in EXPECTED_SG
}
FINE_CELLS = FINE_CELLS_BY_SG["A"]
FINE_CELL_SET_BY_SG = {
    sg: frozenset(cells) for sg, cells in FINE_CELLS_BY_SG.items()
}
EXPECTED_GROUPS = frozenset(
    (sg, window, cell)
    for sg in EXPECTED_SG
    for window in SG_WINDOWS[sg]
    for cell in FINE_CELLS_BY_SG[sg]
)

TABLE_COLUMNS = (
    "window",
    "sg",
    "ne",
    "mu",
    "recipient",
    "observed_snps",
    "logL",
)
EXPECTED_DATA_ROWS = len(EXPECTED_GROUPS) * len(EXPECTED_DONORS)
CELL_REL_TOL = 1e-12
_COUNT_PATTERN = re.compile(r"[0-9]+")

__all__ = [
    "ANALYSIS_STEP",
    "FORMAT",
    "COARSE_SCORER_SHA256",
    "FINE_GRID_REFINE_SHA256",
    "COMPONENT_LEDGER_SHA256",
    "COMPONENT_05_BINDING_SHA256",
    "EXPECTED_SG",
    "SG_WINDOWS",
    "EXPECTED_WINDOWS",
    "EXPECTED_DONORS",
    "R92_MARKER_COUNTS",
    "FIXED_COMPONENT_05",
    "FINE_OFFSETS",
    "FINE_STEP_LOG10",
    "FINE_HALF_WIDTH_LOG10",
    "R96_BASELINE_BY_SG",
    "FINE_CELLS",
    "FINE_CELLS_BY_SG",
    "TABLE_COLUMNS",
    "EXPECTED_DATA_ROWS",
    "component_05_binding_sha256",
    "score_fine_tsv",
    "main",
]


def _canonical_bytes(value: Any) -> bytes:
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def component_05_binding_sha256(component_05: Mapping[str, str]) -> str:
    """Return the old R94 binding digest for the fixed recipient ordering."""
    if not isinstance(component_05, Mapping):
        raise ValueError("component_05 must be a mapping")
    try:
        pairs = [[sample, component_05[sample]] for sample in EXPECTED_DONORS]
    except KeyError as exc:
        raise ValueError("component_05 is missing a fixed LR24 sample") from exc
    return hashlib.sha256(_canonical_bytes(pairs)).hexdigest()


def _assert_fixed_legacy_constants() -> None:
    if tuple(FINE_OFFSETS) != (-0.5, -0.25, 0.0, 0.25, 0.5):
        raise RuntimeError("53run fine-grid log10 offsets differ from the contract")
    if FINE_STEP_LOG10 != 0.25 or FINE_HALF_WIDTH_LOG10 != 0.5:
        raise RuntimeError("53run fine-grid step or half-width differs")
    if len(set(R96_BASELINE_BY_SG.values())) != 1:
        raise RuntimeError("R96 fine-grid baselines must be identical across SG")
    if FINE_CELLS_BY_SG != {
        sg: refine.fine_cells_for_peak(R96_BASELINE_BY_SG[sg])
        for sg in EXPECTED_SG
    }:
        raise RuntimeError("fine-grid cells are not deterministic")
    if len(FINE_CELLS) != 25 or len(set(FINE_CELLS)) != 25:
        raise RuntimeError("each fixed fine grid must contain 25 unique cells")
    if len(EXPECTED_GROUPS) != 375 or EXPECTED_DATA_ROWS != 9000:
        raise RuntimeError("fixed fine table is not 375 groups x 24 rows")
    if refine.grid_math.MARGIN != coarse.MARGIN:
        raise RuntimeError("legacy fine and OOB strict margins disagree")
    if refine.LEAVE_CHROMOSOME_REQUIRED != coarse.MIN_SAME_WINDOWS:
        raise RuntimeError("legacy fine and OOB leave-window thresholds disagree")
    if refine.LEAVE_RECIPIENT_FRACTION != coarse.RECIPIENT_SAME_FRACTION:
        raise RuntimeError("legacy fine and OOB leave-recipient fractions disagree")
    if len(FIXED_COMPONENT_05) != 24:
        raise RuntimeError("fixed component_05 mapping does not have 24 samples")
    if component_05_binding_sha256(FIXED_COMPONENT_05) != COMPONENT_05_BINDING_SHA256:
        raise RuntimeError("fixed component_05 mapping binding differs")


_assert_fixed_legacy_constants()


def _resolve_component_05(
    component_05: Mapping[str, str] | None,
) -> tuple[dict[str, str], tuple[str, ...]]:
    mapping = FIXED_COMPONENT_05 if component_05 is None else component_05
    if not isinstance(mapping, Mapping):
        raise ValueError("component_05 must be a mapping")
    try:
        materialized = dict(mapping)
    except (TypeError, ValueError) as exc:
        raise ValueError("component_05 must be a readable mapping") from exc
    if set(materialized) != set(EXPECTED_DONORS):
        raise ValueError("component_05 must contain exactly the fixed 24 LR24 IDs")
    if materialized != FIXED_COMPONENT_05:
        raise ValueError("component_05 differs from the fixed 52run mapping")
    if component_05_binding_sha256(materialized) != COMPONENT_05_BINDING_SHA256:
        raise ValueError("component_05 binding digest differs from the fixed value")
    labels, components = coarse._components(materialized, EXPECTED_DONORS)
    return labels, components


def _parse_finite(value: object, label: str) -> float:
    if not isinstance(value, str):
        raise ValueError(f"{label} must be a decimal number")
    try:
        number = float(value)
    except ValueError as exc:
        raise ValueError(f"{label} must be a decimal number") from exc
    return coarse._finite_number(number, label)


def _parse_count(value: object, label: str) -> int:
    if not isinstance(value, str) or _COUNT_PATTERN.fullmatch(value) is None:
        raise ValueError(f"{label} must be a positive integer")
    try:
        return coarse._positive_count(int(value), label)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a positive integer") from exc


def _canonical_cell(
    sg: str, ne_text: str, mu_text: str, row_number: int
) -> tuple[float, float]:
    ne = _parse_finite(ne_text, f"row {row_number}.ne")
    mu = _parse_finite(mu_text, f"row {row_number}.mu")
    matches = [
        cell
        for cell in FINE_CELLS_BY_SG[sg]
        if math.isclose(ne, cell[0], rel_tol=CELL_REL_TOL, abs_tol=0.0)
        and math.isclose(mu, cell[1], rel_tol=CELL_REL_TOL, abs_tol=0.0)
    ]
    if len(matches) != 1:
        raise ValueError(
            f"row {row_number}: ({ne!r}, {mu!r}) is not an exact sg={sg} fine cell"
        )
    return matches[0]


def _read_table(
    text: str,
) -> tuple[dict[str, dict[tuple[str, str, tuple[float, float]], list[tuple[str, int, float, int]]]], int]:
    if not isinstance(text, str):
        raise ValueError("TSV input must be text")
    reader = csv.reader(io.StringIO(text, newline=""), delimiter="\t")
    header = next(reader, None)
    if header is None:
        raise ValueError("TSV input is empty")
    if tuple(header) != TABLE_COLUMNS:
        raise ValueError(
            f"TSV header must be exactly {list(TABLE_COLUMNS)}; got {header}"
        )

    groups: dict[
        str, dict[tuple[str, str, tuple[float, float]], list[tuple[str, int, float, int]]]
    ] = {sg: {} for sg in EXPECTED_SG}
    seen: set[tuple[str, str, tuple[float, float], str]] = set()
    row_count = 0

    for row_number, row in enumerate(reader, start=2):
        if not row:
            raise ValueError(f"row {row_number} is blank")
        if len(row) != len(TABLE_COLUMNS):
            raise ValueError(
                f"row {row_number} must contain exactly {len(TABLE_COLUMNS)} columns"
            )
        row_count += 1
        window, sg, ne_text, mu_text, recipient, count_text, log_text = row
        if not window:
            raise ValueError(f"row {row_number}.window is empty")
        if sg not in SG_WINDOWS:
            raise ValueError(f"row {row_number}.sg is not one of {list(EXPECTED_SG)}")
        if window not in SG_WINDOWS[sg]:
            raise ValueError(
                f"row {row_number}: window {window!r} does not belong to sg={sg!r}"
            )
        cell = _canonical_cell(sg, ne_text, mu_text, row_number)
        if recipient not in EXPECTED_DONOR_SET:
            raise ValueError(
                f"row {row_number}: recipient is not one of the fixed 24 R92 IDs"
            )
        count = _parse_count(count_text, f"row {row_number}.observed_snps")
        if count != R92_MARKER_COUNTS[window]:
            raise ValueError(
                f"row {row_number}.observed_snps does not equal the fixed R92 "
                f"count for {window}"
            )
        log_value = _parse_finite(log_text, f"row {row_number}.logL")
        record_key = (sg, window, cell, recipient)
        if record_key in seen:
            raise ValueError(
                f"row {row_number} duplicates sg={sg}, window={window}, "
                f"Ne={cell[0]}, mu={cell[1]}, recipient={recipient}"
            )
        seen.add(record_key)
        groups[sg].setdefault((window, cell), []).append(
            (recipient, count, log_value, row_number)
        )

    if row_count != EXPECTED_DATA_ROWS:
        raise ValueError(
            f"TSV must contain exactly {EXPECTED_DATA_ROWS} data rows; got {row_count}"
        )
    return groups, row_count


def _validate_groups(
    groups: Mapping[
        str, Mapping[tuple[str, str, tuple[float, float]], list[tuple[str, int, float, int]]]
    ],
) -> dict[str, dict[tuple[str, str, tuple[float, float]], float]]:
    present: set[tuple[str, str, tuple[float, float]]] = set()
    for sg in EXPECTED_SG:
        for (window, cell) in groups[sg]:
            present.add((sg, window, cell))
    missing = sorted(EXPECTED_GROUPS - present)
    extra = sorted(present - EXPECTED_GROUPS)
    if missing or extra:
        raise ValueError(
            "TSV cell-group set differs from the fixed 3 x 5 x 25 table; "
            f"missing={missing[:3]} extra={extra[:3]}"
        )

    scores_by_sg: dict[
        str, dict[tuple[str, str, tuple[float, float]], float]
    ] = {}
    for sg in EXPECTED_SG:
        windows = SG_WINDOWS[sg]
        cells = FINE_CELLS_BY_SG[sg]
        scores: dict[tuple[str, str, tuple[float, float]], float] = {}
        for window in windows:
            for cell in cells:
                key = (window, cell)
                rows = groups[sg].get(key)
                if rows is None:
                    raise ValueError(
                        f"missing TSV group sg={sg}, window={window}, "
                        f"Ne={cell[0]}, mu={cell[1]}"
                    )
                label = (
                    f"sg={sg}/window={window}/Ne={cell[0]}/mu={cell[1]}"
                )
                recipients = tuple(item[0] for item in rows)
                counts = tuple(item[1] for item in rows)
                log_values = tuple(item[2] for item in rows)
                coarse._ids(
                    recipients,
                    f"{label}.recipient",
                    expected=EXPECTED_DONORS,
                )
                checked_logs = coarse._log_likelihoods(
                    log_values, f"{label}.logL"
                )
                checked_counts = coarse._observed_counts(
                    counts, f"{label}.observed_snps"
                )
                if set(checked_counts) != {R92_MARKER_COUNTS[window]}:
                    raise ValueError(
                        f"{label}.observed_snps does not equal the fixed R92 count"
                    )
                denominator = float(checked_counts[0])
                for recipient, log_value in zip(EXPECTED_DONORS, checked_logs):
                    scores[(window, recipient, cell)] = log_value / denominator
        scores_by_sg[sg] = scores
    return scores_by_sg


def _aggregate(
    scores: Mapping[tuple[str, str, tuple[float, float]], float],
    windows: Sequence[str],
    recipients: Sequence[str],
    cells: Sequence[tuple[float, float]],
) -> dict[tuple[float, float], float]:
    surface = refine._aggregate_fine(
        dict(scores),  # type: ignore[arg-type]
        tuple(windows),
        tuple(recipients),
        tuple(cells),
        classes=None,
    )
    if any(not math.isfinite(value) for value in surface.values()):
        raise ValueError("non-finite aggregate fine OOB score")
    return surface


def _winner(
    surface: Mapping[tuple[float, float], float],
    cells: tuple[tuple[float, float], ...],
) -> dict[str, Any]:
    if set(surface) != set(cells) or len(cells) != len(set(cells)):
        raise ValueError("fine-grid surface is missing, extra, or has duplicate cells")
    legacy = refine._fine_winner(surface, cells)
    ranked = coarse._ranked(surface)
    top_cell, top_score = ranked[0]
    second_cell, second_score = ranked[1]
    gap = top_score - second_score
    unique = sum(value == top_score for value in surface.values()) == 1
    ne_axis = sorted({cell[0] for cell in cells})
    mu_axis = sorted({cell[1] for cell in cells})
    boundary = top_cell[0] in (ne_axis[0], ne_axis[-1]) or top_cell[1] in (
        mu_axis[0],
        mu_axis[-1],
    )
    reasons: list[str] = []
    if boundary:
        reasons.append("boundary")
    if not unique:
        reasons.append("not_unique")
    if gap <= coarse.MARGIN:
        reasons.append("near_tie")
    accepted = bool(legacy["accepted"])
    expected_accepted = not boundary and unique and gap > coarse.MARGIN
    if accepted != expected_accepted:
        raise RuntimeError(
            "legacy fine-grid winner and inherited OOB strict gate disagree"
        )
    return {
        "cell": top_cell,
        "score": top_score,
        "second_cell": second_cell,
        "second_score": second_score,
        "gap": gap,
        "unique": unique,
        "boundary": boundary,
        "accepted": accepted,
        "failure_reasons": reasons,
    }


def _control(
    scores: Mapping[tuple[str, str, tuple[float, float]], float],
    windows: Sequence[str],
    recipients: Sequence[str],
    cells: tuple[tuple[float, float], ...],
    target_cell: tuple[float, float] | None,
) -> dict[str, Any]:
    if not windows or not recipients:
        return {
            "winner": None,
            "winner_accepted": False,
            "unique": False,
            "boundary": None,
            "gap": None,
            "same_unique_winner": False,
            "failure_reasons": ["no_remaining_scoring_units"],
        }
    surface = _aggregate(scores, windows, recipients, cells)
    winner = _winner(surface, cells)
    reasons = list(winner["failure_reasons"])
    same_unique_winner = bool(
        target_cell is not None
        and winner["accepted"]
        and winner["cell"] == target_cell
    )
    if target_cell is None:
        reasons.append("full_winner_not_accepted")
    elif winner["accepted"] and winner["cell"] != target_cell:
        reasons.append("different_winner")
    return {
        "winner": {
            "ne": winner["cell"][0],
            "mu": winner["cell"][1],
            "score": winner["score"],
        },
        "winner_accepted": winner["accepted"],
        "unique": winner["unique"],
        "boundary": winner["boundary"],
        "gap": winner["gap"],
        "same_unique_winner": same_unique_winner,
        "failure_reasons": reasons,
    }


def _score_sg(
    sg: str,
    scores: Mapping[tuple[str, str, tuple[float, float]], float],
    labels: Mapping[str, str],
    components: tuple[str, ...],
) -> dict[str, Any]:
    windows = SG_WINDOWS[sg]
    cells = FINE_CELLS_BY_SG[sg]
    recipients = EXPECTED_DONORS
    refined = refine.fine_cells_for_peak(R96_BASELINE_BY_SG[sg])
    if refined != cells or len(cells) != 25:
        raise RuntimeError("fixed fine grid changed while scoring")

    surface = _aggregate(scores, windows, recipients, cells)
    ranked = coarse._ranked(surface)
    top_cell, top_score = ranked[0]
    winner = _winner(surface, cells)
    target_cell = top_cell if winner["accepted"] else None

    ne_axis = sorted({cell[0] for cell in cells})
    mu_axis = sorted({cell[1] for cell in cells})
    ranking = []
    for rank, (cell, value) in enumerate(ranked, start=1):
        ranking.append(
            {
                "rank": rank,
                "ne": cell[0],
                "mu": cell[1],
                "score": value,
                "difference_from_top": top_score - value,
                "boundary": cell[0] in (ne_axis[0], ne_axis[-1])
                or cell[1] in (mu_axis[0], mu_axis[-1]),
            }
        )

    window_controls = []
    for omitted in windows:
        remaining = tuple(window for window in windows if window != omitted)
        control = _control(scores, remaining, recipients, cells, target_cell)
        window_controls.append(
            {
                "omitted_window": omitted,
                "remaining_windows": len(remaining),
                **control,
            }
        )
    window_same = sum(
        bool(item["same_unique_winner"]) for item in window_controls
    )
    window_pass = window_same >= coarse.MIN_SAME_WINDOWS

    recipient_controls = []
    for omitted in recipients:
        remaining = tuple(
            recipient for recipient in recipients if recipient != omitted
        )
        control = _control(scores, windows, remaining, cells, target_cell)
        recipient_controls.append(
            {
                "omitted_recipient": omitted,
                "component_05": labels[omitted],
                **control,
            }
        )
    recipient_same = sum(
        bool(item["same_unique_winner"]) for item in recipient_controls
    )
    recipient_pass = recipient_same >= coarse.MIN_SAME_RECIPIENTS

    component_controls = []
    for component in components:
        omitted_recipients = [
            recipient
            for recipient in recipients
            if labels[recipient] == component
        ]
        remaining = tuple(
            recipient
            for recipient in recipients
            if labels[recipient] != component
        )
        control = _control(scores, windows, remaining, cells, target_cell)
        component_controls.append(
            {
                "omitted_component": component,
                "omitted_recipients": omitted_recipients,
                "remaining_recipients": len(remaining),
                **control,
            }
        )
    component_same = sum(
        bool(item["same_unique_winner"]) for item in component_controls
    )
    component_floor_pass = len(components) >= coarse.MIN_COMPONENTS

    failure_reasons: list[str] = []
    if not component_floor_pass:
        failure_reasons.append("fewer_than_five_components")
    failure_reasons.extend(winner["failure_reasons"])
    if not window_pass:
        failure_reasons.append("leave_window_below_4_of_5")
    if not recipient_pass:
        failure_reasons.append("leave_recipient_below_80_percent")
    accepted = bool(
        component_floor_pass
        and winner["accepted"]
        and window_pass
        and recipient_pass
    )

    return {
        "sg": sg,
        "windows": list(windows),
        "scope": "internal LR24 OOB fine-grid candidate diagnostic; no c selection",
        "automatic_next_step": None,
        "weighting": (
            "per-person logL/observed_snps; equal recipients within window; "
            "equal windows"
        ),
        "near_tie_margin": coarse.MARGIN,
        "margin_rule": (
            "top-second gap > 0.001 nat/observed SNP (old strict convention)"
        ),
        "grid": {
            "Ne": ne_axis,
            "mutation": mu_axis,
            "cells": [[ne, mu] for ne, mu in cells],
            "baseline": {
                "Ne": R96_BASELINE_BY_SG[sg][0],
                "mutation": R96_BASELINE_BY_SG[sg][1],
            },
            "fine_offsets_log10": list(FINE_OFFSETS),
            "fine_step_log10": FINE_STEP_LOG10,
            "fine_half_width_log10": FINE_HALF_WIDTH_LOG10,
            "adaptive_extension": False,
            "fine_declaration": FINE_DECLARATION,
        },
        "contract": {
            "windows": len(windows),
            "recipients": len(recipients),
            "parameter_cells_per_window": len(cells),
            "likelihoods": len(windows) * len(recipients) * len(cells),
            "all_finite": True,
            "unique_ids": True,
            "same_id_order": True,
            "unique_window_cell_records": True,
            "same_window_observed_snps": True,
            "fixed_component_05": True,
            "fixed_r92_marker_counts": True,
        },
        "window_observed_snps": {
            window: R92_MARKER_COUNTS[window] for window in windows
        },
        "component_05": dict(labels),
        "components": list(components),
        "component_count": len(components),
        "component_floor": coarse.MIN_COMPONENTS,
        "ranking": ranking,
        "winner": {
            "ne": winner["cell"][0],
            "mu": winner["cell"][1],
            "score": winner["score"],
            "gap_to_second": winner["gap"],
            "second_ne": winner["second_cell"][0],
            "second_mu": winner["second_cell"][1],
            "second_score": winner["second_score"],
            "unique": winner["unique"],
            "boundary": winner["boundary"],
            "accepted": winner["accepted"],
            "failure_reasons": winner["failure_reasons"],
        },
        "leave_one_window": {
            "required_same_unique_winner": coarse.MIN_SAME_WINDOWS,
            "total": len(windows),
            "same_unique_winner": window_same,
            "pass": window_pass,
            "controls": window_controls,
        },
        "leave_one_recipient": {
            "required_same_unique_winner": coarse.MIN_SAME_RECIPIENTS,
            "required_fraction": coarse.RECIPIENT_SAME_FRACTION,
            "total": len(recipients),
            "same_unique_winner": recipient_same,
            "fraction": recipient_same / len(recipients),
            "pass": recipient_pass,
            "controls": recipient_controls,
        },
        "leave_one_component": {
            "gate_applied": False,
            "total": len(components),
            "same_unique_winner": component_same,
            "fraction": component_same / len(components) if components else 0.0,
            "controls": component_controls,
        },
        "component_floor_pass": component_floor_pass,
        "accepted": accepted,
        "failure_reasons": failure_reasons,
    }


def score_fine_tsv(
    text: str,
    component_05: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Validate and score the fixed three-stratum long TSV.

    ``text`` is the complete TSV, including its header.  ``component_05`` may
    be omitted (the fixed 52run mapping is used) or must equal that fixed
    mapping exactly.  Structural, fixed-ID, R92-count, and cell-contract
    violations raise ``ValueError``.  No files are read and no inputs are
    mutated.
    """
    labels, components = _resolve_component_05(component_05)
    groups, row_count = _read_table(text)
    scores_by_sg = _validate_groups(groups)
    sg_results = {
        sg: _score_sg(sg, scores_by_sg[sg], labels, components)
        for sg in EXPECTED_SG
    }
    accepted_by_sg = {
        sg: bool(sg_results[sg]["accepted"]) for sg in EXPECTED_SG
    }
    return {
        "format": FORMAT,
        "analysis_step": ANALYSIS_STEP,
        "scope": "independent internal LR24 OOB fine-grid candidate diagnostic",
        "automatic_next_step": None,
        "sg_independent": True,
        "cross_sg_consensus_required": False,
        "no_shared_parameter_required_across_sg": True,
        "cp_invoked": False,
        "fs_invoked": False,
        "c_calibration_started": False,
        "selection_made": False,
        "limits": (
            "Training LR24 OOB only; three subgenomes are scored independently. "
            "No chr6/chr7, protected samples, CL/joint model, c calibration, "
            "or new CP/FS run contributes.  This is a fixed fine-grid diagnostic, "
            "not an official selection."
        ),
        "scoring_engine": {
            "module": "lr24_oob_fine_score",
            "function": "score_fine_tsv",
            "legacy_coarse_scorer": "lr24_oob_score",
            "legacy_coarse_scorer_sha256": COARSE_SCORER_SHA256,
            "legacy_fine_helper": "predictive_grid_refine",
            "legacy_fine_helper_sha256": FINE_GRID_REFINE_SHA256,
        },
        "fine_grid": {
            "source": "53run frozen 5x5 log10 offsets around the R96 baseline",
            "offsets_log10": list(FINE_OFFSETS),
            "step_log10": FINE_STEP_LOG10,
            "half_width_log10": FINE_HALF_WIDTH_LOG10,
            "cells_per_peak": 25,
            "adaptive_extension": False,
            "declaration": FINE_DECLARATION,
            "baseline_by_sg": {
                sg: [R96_BASELINE_BY_SG[sg][0], R96_BASELINE_BY_SG[sg][1]]
                for sg in EXPECTED_SG
            },
        },
        "table": {
            "columns": list(TABLE_COLUMNS),
            "header_rows": 1,
            "data_rows": row_count,
            "sg_count": len(EXPECTED_SG),
            "cell_groups": len(EXPECTED_GROUPS),
            "cell_groups_per_sg": len(EXPECTED_GROUPS) // len(EXPECTED_SG),
            "windows_per_sg": 5,
            "fine_cells_per_window": 25,
            "recipients_per_cell": len(EXPECTED_DONORS),
            "likelihoods": len(EXPECTED_GROUPS) * len(EXPECTED_DONORS),
            "fixed_r92_ids_verified": True,
            "fixed_r92_window_marker_counts_verified": True,
            "fixed_52run_component_05_verified": True,
        },
        "fixed_binding": {
            "r92_donors": list(EXPECTED_DONORS),
            "r92_marker_counts": dict(R92_MARKER_COUNTS),
            "component_05": dict(FIXED_COMPONENT_05),
            "component_05_binding_sha256": COMPONENT_05_BINDING_SHA256,
            "component_ledger_sha256": COMPONENT_LEDGER_SHA256,
            "coarse_scorer_sha256": COARSE_SCORER_SHA256,
            "fine_grid_helper_sha256": FINE_GRID_REFINE_SHA256,
        },
        "sg_order": list(EXPECTED_SG),
        "sg_results": sg_results,
        "accepted_by_sg": accepted_by_sg,
        "any_sg_accepted": any(accepted_by_sg.values()),
        "failure_reasons_by_sg": {
            sg: list(sg_results[sg]["failure_reasons"])
            for sg in EXPECTED_SG
        },
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        required=True,
        metavar="TSV",
        help="expected long TSV file; use - to read stdin",
    )
    args = parser.parse_args(argv)
    try:
        if args.input == "-":
            text = sys.stdin.read()
        else:
            text = Path(args.input).read_text(encoding="utf-8")
        report = score_fine_tsv(text)
    except (OSError, UnicodeError, ValueError) as exc:
        print(
            json.dumps(
                {"status": "FAILED", "error": str(exc)},
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 2
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
