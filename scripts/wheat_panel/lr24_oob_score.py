#!/usr/bin/env python3
"""Pure prospective scoring for one wheat subgenome's LR24 OOB grid.

The caller supplies verified, fixed-parameter, all-versus-all EMPAR natural-log
likelihoods for the 24 LR donors/recipients in one subgenome.  This module does
not read files, invoke ChromoPainter, refine the grid, or calibrate c.  It only
scores the predeclared design and reports every deletion comparison and every
reason a candidate surface is not acceptable.

Input is a sequence of 5 x 20 = 100 cell records.  Each record has:

    window              non-empty window label
    ne, mu              one of the frozen 20 (Ne, mutation) cells
    ids                 24 recipient IDs in fixed order
    logL                24 finite EMPAR natural-log likelihoods, same order
    observed_snps       one positive observed-SNP count for the window, or a
                        24-element vector of positive counts that must all be
                        equal in that window and identical across all cells

`component_05` maps every one of those 24 IDs to its 5%-component label.  At
least five distinct components are required for an acceptable candidate.  A
shorter component map is retained as a complete diagnostic surface but fails
acceptance with an explicit reason.

Scoring follows the frozen 53run convention: divide each person's likelihood by
the observed-SNP denominator of that same fixed window, then give recipients
equal weight within a window and give the five windows equal weight.  The old
near-tie rule is applied strictly: the top-second gap must be *greater than*
0.001 nat/observed SNP.  The top must be unique and non-boundary, at least 4/5
leave-one-window surfaces must retain that same accepted winner, and at least
20/24 (80%) leave-one-recipient surfaces must retain it.  Leave-one-component
surfaces are reported, not gated.
"""
from __future__ import annotations

import itertools
import math
from collections.abc import Mapping, Sequence

N_PEOPLE = 24
N_WINDOWS = 5
NE = (10.0, 100.0, 1000.0, 10000.0, 100000.0)
MU = (0.0001, 0.001, 0.01, 0.1)
CELLS = tuple(itertools.product(NE, MU))
CELL_SET = frozenset(CELLS)
MARGIN = 0.001
MIN_COMPONENTS = 5
MIN_SAME_WINDOWS = 4
RECIPIENT_SAME_FRACTION = 0.8
MIN_SAME_RECIPIENTS = math.ceil(N_PEOPLE * RECIPIENT_SAME_FRACTION)

_REQUIRED_KEYS = ("window", "ne", "mu", "ids", "logL", "observed_snps")

__all__ = [
    "N_PEOPLE",
    "N_WINDOWS",
    "NE",
    "MU",
    "CELLS",
    "MARGIN",
    "MIN_COMPONENTS",
    "MIN_SAME_WINDOWS",
    "RECIPIENT_SAME_FRACTION",
    "MIN_SAME_RECIPIENTS",
    "score_oob",
]


def _finite_number(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite")
    return result


def _positive_count(value: object, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be a positive integer")
    number = float(value)
    if not math.isfinite(number) or number <= 0 or not number.is_integer():
        raise ValueError(f"{label} must be a finite positive integer")
    return int(number)


def _ids(value: object, label: str, expected: tuple[str, ...] | None = None) -> tuple[str, ...]:
    try:
        ids = tuple(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError(f"{label} must be an ordered sequence of IDs") from exc
    if len(ids) != N_PEOPLE:
        raise ValueError(f"{label} must contain exactly {N_PEOPLE} IDs")
    if any(not isinstance(item, str) or not item for item in ids):
        raise ValueError(f"{label} must contain non-empty string IDs")
    if len(set(ids)) != N_PEOPLE:
        raise ValueError(f"{label} contains duplicate IDs")
    if expected is not None and ids != expected:
        raise ValueError(f"{label} must have the same ID order in every cell")
    return ids


def _observed_counts(value: object, label: str) -> tuple[int, ...]:
    if isinstance(value, bool):
        raise ValueError(f"{label} must be a positive integer or 24-element vector")
    if isinstance(value, (int, float)):
        count = _positive_count(value, label)
        return (count,) * N_PEOPLE
    try:
        raw = tuple(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError(f"{label} must be a positive integer or 24-element vector") from exc
    if len(raw) != N_PEOPLE:
        raise ValueError(f"{label} must contain exactly {N_PEOPLE} counts")
    counts = tuple(_positive_count(item, f"{label}[{index}]") for index, item in enumerate(raw))
    if len(set(counts)) != 1:
        raise ValueError(f"{label} must be constant across the 24 IDs in one window")
    return counts


def _log_likelihoods(value: object, label: str) -> tuple[float, ...]:
    try:
        raw = tuple(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError(f"{label} must be an ordered 24-element sequence") from exc
    if len(raw) != N_PEOPLE:
        raise ValueError(f"{label} must contain exactly {N_PEOPLE} log likelihoods")
    return tuple(_finite_number(item, f"{label}[{index}]") for index, item in enumerate(raw))


def _components(
    component_05: object, samples: tuple[str, ...]
) -> tuple[dict[str, str], tuple[str, ...]]:
    if not isinstance(component_05, Mapping):
        raise ValueError("component_05 must be a mapping from sample ID to component")
    if set(component_05) != set(samples):
        missing = sorted(set(samples) - set(component_05))
        extra = sorted(set(component_05) - set(samples))
        raise ValueError(
            f"component_05 must contain exactly the 24 sample IDs "
            f"(missing={missing}, extra={extra})"
        )
    labels: dict[str, str] = {}
    for sample in samples:
        label = component_05[sample]
        if not isinstance(label, str) or not label:
            raise ValueError("component_05 labels must be non-empty strings")
        labels[sample] = label
    return labels, tuple(sorted(set(labels.values())))


def _surface(
    normalized: dict[str, dict[tuple[float, float], tuple[float, ...]]],
    windows: Sequence[str],
    recipient_indices: Sequence[int],
) -> dict[tuple[float, float], float]:
    if not windows or not recipient_indices:
        raise ValueError("a scoring subset must retain at least one window and recipient")
    n_windows = len(windows)
    n_recipients = len(recipient_indices)
    surface: dict[tuple[float, float], float] = {}
    for cell in CELLS:
        window_means = []
        for window in windows:
            values = normalized[window][cell]
            window_means.append(
                math.fsum(values[index] for index in recipient_indices) / n_recipients
            )
        score = math.fsum(window_means) / n_windows
        if not math.isfinite(score):
            raise ValueError("non-finite aggregate OOB score")
        surface[cell] = score
    return surface


def _ranked(surface: Mapping[tuple[float, float], float]) -> list[tuple[tuple[float, float], float]]:
    return sorted(surface.items(), key=lambda item: (-item[1], item[0]))


def _winner(surface: Mapping[tuple[float, float], float]) -> dict[str, object]:
    ranked = _ranked(surface)
    top_cell, top_score = ranked[0]
    second_cell, second_score = ranked[1]
    gap = top_score - second_score
    unique = sum(score == top_score for score in surface.values()) == 1
    boundary = top_cell[0] in (NE[0], NE[-1]) or top_cell[1] in (MU[0], MU[-1])
    reasons: list[str] = []
    if boundary:
        reasons.append("boundary")
    if not unique:
        reasons.append("not_unique")
    # The old 53run convention used a strict operational near-tie margin.
    if gap <= MARGIN:
        reasons.append("near_tie")
    accepted = bool(not boundary and unique and gap > MARGIN)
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
    normalized: dict[str, dict[tuple[float, float], tuple[float, ...]]],
    windows: Sequence[str],
    recipient_indices: Sequence[int],
    target_cell: tuple[float, float] | None,
) -> dict[str, object]:
    if not windows or not recipient_indices:
        return {
            "winner": None,
            "winner_accepted": False,
            "unique": False,
            "boundary": None,
            "gap": None,
            "same_unique_winner": False,
            "failure_reasons": ["no_remaining_scoring_units"],
        }
    surface = _surface(normalized, windows, recipient_indices)
    winner = _winner(surface)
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


def _validate(
    cells: object, component_05: object
) -> dict[str, object]:
    try:
        records = list(cells)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError("cells must be an iterable of cell records") from exc
    expected_records = N_WINDOWS * len(CELLS)
    if len(records) != expected_records:
        raise ValueError(
            f"cells must contain exactly {expected_records} records "
            f"({N_WINDOWS} windows x {len(CELLS)} parameter cells)"
        )

    grouped: dict[str, dict[tuple[float, float], tuple[float, ...]]] = {}
    counts_by_window: dict[str, set[int]] = {}
    seen_records: set[tuple[str, tuple[float, float]]] = set()
    samples: tuple[str, ...] | None = None

    for index, record in enumerate(records):
        if not isinstance(record, Mapping):
            raise ValueError(f"cells[{index}] must be a mapping")
        missing = [key for key in _REQUIRED_KEYS if key not in record]
        if missing:
            raise ValueError(f"cells[{index}] is missing keys: {missing}")
        window = record["window"]
        if not isinstance(window, str) or not window:
            raise ValueError(f"cells[{index}].window must be a non-empty string")
        ne = _finite_number(record["ne"], f"cells[{index}].ne")
        mu = _finite_number(record["mu"], f"cells[{index}].mu")
        cell = (ne, mu)
        if cell not in CELL_SET:
            raise ValueError(f"cells[{index}] is not one of the frozen 20 (Ne, mu) cells")

        record_key = (window, cell)
        if record_key in seen_records:
            raise ValueError(
                f"duplicate cell record for window={window!r}, Ne={ne}, mu={mu}"
            )
        seen_records.add(record_key)

        ids = _ids(record["ids"], f"cells[{index}].ids", samples)
        if samples is None:
            samples = ids
        logs = _log_likelihoods(record["logL"], f"cells[{index}].logL")
        counts = _observed_counts(
            record["observed_snps"], f"cells[{index}].observed_snps"
        )
        counts_by_window.setdefault(window, set()).update(counts)
        grouped.setdefault(window, {})[cell] = logs

    if samples is None:
        raise ValueError("cells must contain an observation")

    if len(grouped) != N_WINDOWS:
        raise ValueError(f"exactly {N_WINDOWS} unique windows are required")
    windows = tuple(sorted(grouped))
    for window in windows:
        present = set(grouped[window])
        if present != set(CELLS):
            missing_cells = sorted(set(CELLS) - present)
            raise ValueError(
                f"window {window!r} must contain all 20 frozen cells; "
                f"missing={missing_cells}"
            )
        if len(counts_by_window[window]) != 1:
            raise ValueError(
                f"observed_snps must be identical across all cells and IDs "
                f"in window {window!r}"
            )

    labels, components = _components(component_05, samples)
    observed = {window: next(iter(counts_by_window[window])) for window in windows}

    normalized: dict[str, dict[tuple[float, float], tuple[float, ...]]] = {}
    for window in windows:
        denominator = float(observed[window])
        normalized[window] = {}
        for cell in CELLS:
            normalized[window][cell] = tuple(
                value / denominator for value in grouped[window][cell]
            )

    return {
        "samples": samples,
        "windows": windows,
        "observed": observed,
        "normalized": normalized,
        "labels": labels,
        "components": components,
    }


def score_oob(cells: object, component_05: object) -> dict[str, object]:
    """Score one subgenome and return a JSON-serializable diagnostic report.

    Parameters
    ----------
    cells:
        The 100 cell records described in the module docstring.  Record order
        is irrelevant, but every record must use the same 24 IDs in the same
        order and contain all 20 frozen parameter cells for each window.
    component_05:
        Mapping from each of those 24 IDs to its 5%-component label.

    The function is pure and deterministic: it does not mutate inputs and does
    not start a fine grid, c calibration, or any external process.  Structural
    contract violations raise ``ValueError``.  A valid surface with fewer than
    five distinct components is returned with ``accepted=False`` and
    ``fewer_than_five_components`` in ``failure_reasons``.
    """
    validated = _validate(cells, component_05)
    samples: tuple[str, ...] = validated["samples"]
    windows: tuple[str, ...] = validated["windows"]
    observed: dict[str, int] = validated["observed"]
    normalized = validated["normalized"]
    labels: dict[str, str] = validated["labels"]
    components: tuple[str, ...] = validated["components"]

    all_indices = tuple(range(len(samples)))
    surface = _surface(normalized, windows, all_indices)
    ranked = _ranked(surface)
    top_cell, top_score = ranked[0]
    winner = _winner(surface)
    target_cell = top_cell if winner["accepted"] else None

    ranking = []
    for rank, (cell, value) in enumerate(ranked, start=1):
        ranking.append(
            {
                "rank": rank,
                "ne": cell[0],
                "mu": cell[1],
                "score": value,
                "difference_from_top": top_score - value,
                "boundary": cell[0] in (NE[0], NE[-1])
                or cell[1] in (MU[0], MU[-1]),
            }
        )

    window_controls = []
    for omitted in windows:
        remaining = [window for window in windows if window != omitted]
        control = _control(normalized, remaining, all_indices, target_cell)
        window_controls.append(
            {
                "omitted_window": omitted,
                "remaining_windows": len(remaining),
                **control,
            }
        )
    window_same = sum(bool(item["same_unique_winner"]) for item in window_controls)
    window_pass = window_same >= MIN_SAME_WINDOWS

    recipient_controls = []
    for index, omitted in enumerate(samples):
        remaining_indices = all_indices[:index] + all_indices[index + 1 :]
        control = _control(normalized, windows, remaining_indices, target_cell)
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
    recipient_pass = recipient_same >= MIN_SAME_RECIPIENTS

    component_controls = []
    for component in components:
        omitted_recipients = [sample for sample in samples if labels[sample] == component]
        remaining_indices = tuple(
            index for index, sample in enumerate(samples) if labels[sample] != component
        )
        control = _control(normalized, windows, remaining_indices, target_cell)
        component_controls.append(
            {
                "omitted_component": component,
                "omitted_recipients": omitted_recipients,
                "remaining_recipients": len(remaining_indices),
                **control,
            }
        )
    component_same = sum(
        bool(item["same_unique_winner"]) for item in component_controls
    )

    component_pass = len(components) >= MIN_COMPONENTS
    failure_reasons: list[str] = []
    if not component_pass:
        failure_reasons.append("fewer_than_five_components")
    failure_reasons.extend(winner["failure_reasons"])
    if not window_pass:
        failure_reasons.append("leave_window_below_4_of_5")
    if not recipient_pass:
        failure_reasons.append("leave_recipient_below_80_percent")
    accepted = bool(
        component_pass
        and winner["accepted"]
        and window_pass
        and recipient_pass
    )

    return {
        "scope": "internal LR24 OOB candidate diagnostic; no fine grid or c selection",
        "automatic_next_step": None,
        "weighting": "per-person logL/observed_snps; equal recipients within window; equal windows",
        "near_tie_margin": MARGIN,
        "margin_rule": "top-second gap > 0.001 nat/observed SNP (old strict convention)",
        "grid": {"Ne": list(NE), "mutation": list(MU)},
        "contract": {
            "windows": len(windows),
            "recipients": len(samples),
            "parameter_cells_per_window": len(CELLS),
            "likelihoods": len(windows) * len(samples) * len(CELLS),
            "all_finite": True,
            "unique_ids": True,
            "same_id_order": True,
            "unique_window_cell_records": True,
            "same_window_observed_snps": True,
        },
        "window_observed_snps": observed,
        "component_05": labels,
        "components": list(components),
        "component_count": len(components),
        "component_floor": MIN_COMPONENTS,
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
            "required_same_unique_winner": MIN_SAME_WINDOWS,
            "total": len(windows),
            "same_unique_winner": window_same,
            "pass": window_pass,
            "controls": window_controls,
        },
        "leave_one_recipient": {
            "required_same_unique_winner": MIN_SAME_RECIPIENTS,
            "required_fraction": RECIPIENT_SAME_FRACTION,
            "total": len(samples),
            "same_unique_winner": recipient_same,
            "fraction": recipient_same / len(samples),
            "pass": recipient_pass,
            "controls": recipient_controls,
        },
        "leave_one_component": {
            "gate_applied": False,
            "total": len(components),
            "same_unique_winner": component_same,
            "fraction": component_same / len(components),
            "controls": component_controls,
        },
        "component_floor_pass": component_pass,
        "accepted": accepted,
        "failure_reasons": failure_reasons,
    }
