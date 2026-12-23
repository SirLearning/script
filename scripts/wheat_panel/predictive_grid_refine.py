#!/usr/bin/env python3
"""Fixed local fine-grid refinement after the frozen coarse gate.

The frozen `fine_grid` rule is a 5x5 log10 refinement around every interior
coarse local maximum.  This module reuses the R67/grid_math peak rule,
`predictive_grid_run` hash/mask contract, and the frozen near-tie and
leave-one-out diagnostics.  It is a read-only planner and an in-memory
refinement library: it never writes fine-grid artifacts and never performs the
official comparison required before formal selection.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Callable

import numpy as np

import predictive_grid_math as grid_math
import predictive_grid_run as coarse
from inventory import sha256

Refusal = coarse.Refusal

FINE_OFFSETS = (-0.5, -0.25, 0.0, 0.25, 0.5)
FINE_STEP_LOG10 = 0.25
FINE_HALF_WIDTH_LOG10 = 0.5
EXPECTED_FINE_GRID = (
    "For each interior coarse local maximum, exact log10 offsets "
    "-0.5,-0.25,0,0.25,0.5 on both axes; no adaptive extension."
)
MIN_COMMON_RECIPIENTS = 5
LEAVE_CHROMOSOME_REQUIRED = 4
LEAVE_RECIPIENT_FRACTION = 0.8
LIMITS = (
    "Fine-stage training-only diagnostic around frozen interior coarse local "
    "maxima. Cells are exactly the frozen log10 offsets and are not extended "
    "adaptively. Five-window common recipients and the frozen near-tie and "
    "leave-one-out rules are reused. No holdout/protected IDs are read. No "
    "formal selection is made; an official multi-vs-single comparison and "
    "reserved validation remain required."
)


def _is_sha(value: Any) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(char in "0123456789abcdef" for char in value)
    )


def _require_regular_file(path: Path, label: str) -> Path:
    path = Path(path)
    if path.is_symlink():
        raise Refusal(f"{label} is a symlink: {path}")
    if not path.is_file():
        raise Refusal(f"Missing {label}: {path}")
    return path


def _read_json(path: Path, label: str) -> Any:
    path = _require_regular_file(path, label)
    try:
        return json.loads(path.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise Refusal(f"Invalid {label}: {path}") from exc


def _load_fine_declaration() -> str:
    freeze = _read_json(coarse.FREEZE, "frozen freeze manifest")
    if not isinstance(freeze, dict):
        raise Refusal("Frozen freeze manifest is not an object")
    declaration = freeze.get("fine_grid")
    if declaration != EXPECTED_FINE_GRID:
        raise Refusal("Frozen fine-grid declaration differs from the R74 contract")
    return declaration


def fine_cells_for_peak(peak: tuple[float, float]) -> tuple[tuple[float, float], ...]:
    """Return the frozen 5x5 log10 grid around one interior coarse peak."""
    ne, mu = float(peak[0]), float(peak[1])
    if not (
        math.isfinite(ne)
        and ne > 0.0
        and math.isfinite(mu)
        and 0.0 < mu < 0.5
    ):
        raise Refusal(f"Invalid coarse peak: {peak!r}")
    log_ne = math.log10(ne)
    log_mu = math.log10(mu)
    cells = tuple(
        (10 ** (log_ne + x), 10 ** (log_mu + y))
        for x in FINE_OFFSETS
        for y in FINE_OFFSETS
    )
    if len(cells) != 25 or len(set(cells)) != 25:
        raise Refusal("Frozen fine grid did not produce 25 unique cells")
    return cells


def _surface_list(
    surface: dict[tuple[float, float], float],
    cells: tuple[tuple[float, float], ...] | list[tuple[float, float]],
) -> list[dict[str, float]]:
    return [
        {"Ne": float(ne), "mu": float(mu), "value": float(surface[(ne, mu)])}
        for ne, mu in cells
    ]


def _winner_json(winner: dict[str, Any]) -> dict[str, Any]:
    out = dict(winner)
    cell = out.get("cell")
    if isinstance(cell, (tuple, list)) and len(cell) == 2:
        out["cell"] = [float(cell[0]), float(cell[1])]
    return out


def _winner_matches(recorded: Any, recomputed: dict[str, Any]) -> bool:
    if not isinstance(recorded, dict):
        return False
    if bool(recorded.get("accepted")) != bool(recomputed.get("accepted")):
        return False
    if recorded.get("reason") != recomputed.get("reason"):
        return False
    if "cell" in recomputed:
        cell = recorded.get("cell")
        if not isinstance(cell, (list, tuple)) or len(cell) != 2:
            return False
        if tuple(float(value) for value in cell) != tuple(
            float(value) for value in recomputed["cell"]
        ):
            return False
    if "gap" in recomputed:
        try:
            recorded_gap = float(recorded.get("gap"))
            recomputed_gap = float(recomputed["gap"])
        except (TypeError, ValueError):
            return False
        if not math.isclose(recorded_gap, recomputed_gap, rel_tol=0.0, abs_tol=1e-12):
            return False
    return True


def _coarse_surface(
    summary: dict[str, Any],
) -> tuple[dict[str, Any], dict[tuple[float, float], float], dict[str, Any]]:
    pooled = summary.get("pooled")
    if not isinstance(pooled, dict):
        raise Refusal("Coarse summary has no pooled block")
    raw = pooled.get("surface")
    if not isinstance(raw, list) or len(raw) != len(grid_math.CELLS):
        raise Refusal("Coarse summary surface is not the frozen 20-cell set")
    surface: dict[tuple[float, float], float] = {}
    for item in raw:
        if not isinstance(item, dict):
            raise Refusal("Malformed coarse surface entry")
        try:
            ne = float(item["Ne"])
            mu = float(item["mu"])
            value = float(item["value"])
        except (KeyError, TypeError, ValueError) as exc:
            raise Refusal("Malformed coarse surface entry") from exc
        if not math.isfinite(ne) or ne <= 0.0 or not math.isfinite(mu) or mu <= 0.0:
            raise Refusal("Invalid coarse surface cell")
        if not math.isfinite(value):
            raise Refusal("Nonfinite coarse surface value")
        cell = (ne, mu)
        if cell in surface:
            raise Refusal(f"Duplicate coarse surface cell: {cell}")
        surface[cell] = value
    if set(surface) != set(grid_math.CELLS):
        raise Refusal("Coarse surface cells differ from predictive_grid_math")
    recomputed = grid_math.winner(surface)
    recorded = pooled.get("winner")
    if not _winner_matches(recorded, recomputed):
        raise Refusal("Coarse summary winner disagrees with predictive_grid_math")
    return pooled, surface, recomputed


def _load_summary(
    cohort: str,
    subgenome: str,
    contract: coarse.Contract,
    roots: coarse.MaskRoots,
    coarse_root: Path,
    expected_sha256: str | None,
) -> tuple[Path, str, dict[str, Any], dict[str, str], dict[str, dict[str, str]]]:
    if cohort not in coarse.COHORTS:
        raise Refusal(f"Unknown frozen cohort: {cohort}")
    if subgenome not in coarse.SUBGENOMES:
        raise Refusal(f"Unknown subgenome: {subgenome}")
    summary_path = Path(coarse_root) / cohort / subgenome / "summary.json"
    if summary_path.parent.is_symlink():
        raise Refusal(f"Coarse output directory is a symlink: {summary_path.parent}")
    _require_regular_file(summary_path, "coarse summary")
    summary_sha256 = sha256(summary_path)
    if expected_sha256 is not None:
        if not _is_sha(expected_sha256) or summary_sha256 != expected_sha256:
            raise Refusal("Coarse summary SHA-256 does not match the expected input")
    summary = _read_json(summary_path, "coarse summary")
    if not isinstance(summary, dict):
        raise Refusal("Coarse summary is not an object")
    if summary.get("cohort") != cohort or summary.get("subgenome") != subgenome:
        raise Refusal("Coarse summary cohort/subgenome mismatch")
    output_dir = summary.get("output_dir")
    if (
        not isinstance(output_dir, str)
        or Path(output_dir).resolve() != summary_path.parent.resolve()
    ):
        raise Refusal("Coarse summary output_dir does not match its location")
    windows = tuple(contract.subgenomes[subgenome])
    if summary.get("windows") != list(windows):
        raise Refusal("Coarse summary windows differ from the frozen five windows")
    if summary.get("manifest_sha256") != dict(contract.manifest_sha256):
        raise Refusal("Coarse summary manifest_sha256 differs from the frozen contract")
    if summary.get("cells") != [
        [float(ne), float(mu)] for ne, mu in grid_math.CELLS
    ]:
        raise Refusal("Coarse summary cells differ from the frozen coarse grid")
    spec = contract.cohorts.get(cohort)
    if spec is None:
        raise Refusal(f"Missing frozen cohort: {cohort}")
    common = summary.get("common_recipients")
    if (
        not isinstance(common, list)
        or len(common) != len(set(common))
        or not set(common) <= set(spec.tune)
    ):
        raise Refusal("Coarse summary common_recipients outside the frozen tuning set")

    mask_summary_sha256 = summary.get("mask_summary_sha256")
    if (
        not isinstance(mask_summary_sha256, dict)
        or set(mask_summary_sha256) != set(windows)
    ):
        raise Refusal("Coarse summary does not bind all five mask summaries")
    input_sha256 = summary.get("input_sha256")
    if not isinstance(input_sha256, dict) or set(input_sha256) != set(windows):
        raise Refusal("Coarse summary does not bind all five mask input hashes")

    for chrom in windows:
        mask_dir = coarse.mask_directory(chrom, contract, roots)
        mask_summary_path = mask_dir / "summary.json"
        if mask_summary_path.parent.is_symlink():
            raise Refusal(f"Mask directory is a symlink: {mask_summary_path.parent}")
        _require_regular_file(mask_summary_path, f"mask summary {chrom}")
        digest = mask_summary_sha256.get(chrom)
        if not _is_sha(digest) or sha256(mask_summary_path) != digest:
            raise Refusal(f"Mask summary hash mismatch: {chrom}")
        mask_summary = _read_json(mask_summary_path, f"mask summary {chrom}")
        if not isinstance(mask_summary, dict):
            raise Refusal(f"Mask summary is not an object: {chrom}")
        if mask_summary.get("chromosome") != chrom:
            raise Refusal(f"Mask summary chromosome mismatch: {chrom}")
        if mask_summary.get("freeze_sha256") != contract.manifest_sha256["freeze"]:
            raise Refusal(f"Mask summary freeze hash mismatch: {chrom}")
        if mask_summary.get("export_sha256") != contract.manifest_sha256["export"]:
            raise Refusal(f"Mask summary export hash mismatch: {chrom}")
        cohorts = mask_summary.get("cohorts")
        if not isinstance(cohorts, dict):
            raise Refusal(f"Mask summary has no cohort block: {chrom}")
        cohort_block = cohorts.get(cohort)
        if not isinstance(cohort_block, dict) or cohort_block.get("gate_pass") is not True:
            raise Refusal(f"Mask gate failed for {cohort}/{chrom}")
        mask_inputs = mask_summary.get("input_sha256")
        if mask_inputs != input_sha256.get(chrom):
            raise Refusal(f"Mask input hashes disagree with the coarse summary: {chrom}")
        if not isinstance(mask_inputs, dict) or not mask_inputs:
            raise Refusal(f"Mask summary has no input_sha256: {chrom}")
        by_name = {Path(path).name: digest for path, digest in mask_inputs.items()}
        required = {"map_window_plan_v2.json": contract.manifest_sha256["map_plan"]}
        if chrom[3] in "2345":
            required.update(
                {
                    "cp45_execution_plan_v4.json": contract.manifest_sha256["v4_plan"],
                    "training45.keep": contract.manifest_sha256["keep"],
                }
            )
        for name, expected in required.items():
            if by_name.get(name) != expected:
                raise Refusal(f"Mask input hash is not bound to frozen {name}: {chrom}")

    window_files = summary.get("window_files")
    if not isinstance(window_files, list) or len(window_files) != len(windows):
        raise Refusal("Coarse summary does not bind all five window files")
    bound_chromosomes = set()
    for item in window_files:
        if not isinstance(item, dict):
            raise Refusal("Malformed coarse window-file record")
        name = item.get("name")
        chrom = item.get("chromosome")
        digest = item.get("sha256")
        if (
            not isinstance(name, str)
            or not isinstance(chrom, str)
            or chrom not in windows
            or chrom in bound_chromosomes
            or not _is_sha(digest)
        ):
            raise Refusal("Malformed or duplicate coarse window-file record")
        bound_chromosomes.add(chrom)
        window_path = summary_path.parent / name
        _require_regular_file(window_path, f"coarse window file {name}")
        if window_path.parent.resolve() != summary_path.parent.resolve():
            raise Refusal(f"Coarse window file escapes its output directory: {name}")
        if sha256(window_path) != digest:
            raise Refusal(f"Coarse window file hash mismatch: {name}")
    if bound_chromosomes != set(windows):
        raise Refusal("Coarse window-file records do not cover the five windows")
    return summary_path, summary_sha256, summary, mask_summary_sha256, input_sha256


def _coarse_gate(
    summary: dict[str, Any],
    pooled: dict[str, Any],
    winner: dict[str, Any],
    common_count: int,
) -> dict[str, Any]:
    eligible = pooled.get("eligible") is True
    accepted = pooled.get("accepted") is True
    reason = pooled.get("reason")
    if not isinstance(reason, str):
        raise Refusal("Coarse summary has no gate reason")
    winner_record = _winner_json(pooled.get("winner")) if isinstance(pooled.get("winner"), dict) else None
    if winner_record is None:
        raise Refusal("Coarse summary has no winner record")
    leave_chromosome = pooled.get("leave_chromosome_same")
    leave_recipient = pooled.get("leave_recipient_same")
    leave_recipient_fraction = None
    if type(leave_recipient) is int and common_count:
        leave_recipient_fraction = leave_recipient / common_count
    gate = {
        "eligible": eligible,
        "accepted": accepted,
        "reason": reason,
        "winner": winner_record,
        "common_recipient_count": common_count,
        "leave_chromosome_same": leave_chromosome,
        "leave_recipient_same": leave_recipient,
        "leave_recipient_fraction": leave_recipient_fraction,
        "leave_chromosome_required": LEAVE_CHROMOSOME_REQUIRED,
        "leave_recipient_required": (
            math.ceil(LEAVE_RECIPIENT_FRACTION * common_count)
            if common_count
            else None
        ),
        "passed": False,
    }
    if accepted:
        if not eligible:
            raise Refusal("Coarse summary claims acceptance while ineligible")
        if reason != "pass":
            raise Refusal("Coarse summary claims acceptance without a pass reason")
        if (
            winner_record.get("accepted") is not True
            or winner_record.get("reason") != "unique_interior"
        ):
            raise Refusal("Coarse summary claims acceptance without a unique interior winner")
        if common_count < MIN_COMMON_RECIPIENTS:
            raise Refusal("Coarse summary claims acceptance below five common recipients")
        if type(leave_chromosome) is not int or type(leave_recipient) is not int:
            raise Refusal("Coarse summary lacks integer leave-one-out counts")
        if leave_chromosome < LEAVE_CHROMOSOME_REQUIRED:
            raise Refusal("Coarse summary acceptance fails leave-chromosome stability")
        if (
            leave_recipient < 0
            or leave_recipient > common_count
            or leave_recipient / common_count < LEAVE_RECIPIENT_FRACTION
        ):
            raise Refusal("Coarse summary acceptance fails leave-recipient stability")
        gate["passed"] = True
    elif reason == "pass":
        raise Refusal("Coarse summary has a pass reason without acceptance")
    return gate


def _base_record(
    cohort: str,
    subgenome: str,
    summary_path: Path,
    summary_sha256: str,
    summary: dict[str, Any],
    mask_summary_sha256: dict[str, str],
    input_sha256: dict[str, dict[str, str]],
) -> dict[str, Any]:
    return {
        "cohort": cohort,
        "subgenome": subgenome,
        "coarse_summary_path": str(summary_path),
        "coarse_summary_sha256": summary_sha256,
        "windows": list(summary.get("windows", [])),
        "common_recipients": list(summary.get("common_recipients", [])),
        "classes": summary.get("classes"),
        "manifest_sha256": dict(summary.get("manifest_sha256", {})),
        "mask_summary_sha256": dict(mask_summary_sha256),
        "input_sha256": {
            chrom: dict(values) for chrom, values in input_sha256.items()
        },
        "coarse_window_files": [
            {
                "name": item.get("name"),
                "chromosome": item.get("chromosome"),
                "sha256": item.get("sha256"),
            }
            for item in summary.get("window_files", [])
            if isinstance(item, dict)
        ],
        "formal_selection": False,
        "official_validation_required": True,
        "official_comparison_required": True,
        "limits": LIMITS,
    }


def _prepare(
    cohort: str,
    subgenome: str,
    *,
    contract: coarse.Contract | None,
    roots: coarse.MaskRoots | None,
    coarse_root: Path,
    freeze_declaration: str | None,
    expected_coarse_summary_sha256: str | None,
) -> tuple[dict[str, Any], list[coarse.WindowMask]]:
    contract = coarse.load_contract() if contract is None else contract
    roots = coarse.MaskRoots() if roots is None else roots
    if freeze_declaration is None:
        freeze_declaration = _load_fine_declaration()
    elif freeze_declaration != EXPECTED_FINE_GRID:
        raise Refusal("Fine-grid declaration differs from the frozen R74 contract")

    summary_path, summary_sha256, summary, mask_summary_sha256, input_sha256 = _load_summary(
        cohort,
        subgenome,
        contract,
        roots,
        coarse_root,
        expected_coarse_summary_sha256,
    )
    pooled, surface, coarse_winner = _coarse_surface(summary)
    gate = _coarse_gate(
        summary,
        pooled,
        coarse_winner,
        len(summary.get("common_recipients", [])),
    )
    base = _base_record(
        cohort,
        subgenome,
        summary_path,
        summary_sha256,
        summary,
        mask_summary_sha256,
        input_sha256,
    )
    base["stage"] = "coarse_gate_and_fine_plan"
    base["coarse_gate"] = gate
    base["coarse_surface"] = _surface_list(surface, grid_math.CELLS)

    if not gate["passed"]:
        base.update(
            {
                "status": "rejected",
                "reason": gate["reason"],
                "fine_grid": None,
                "peaks": [],
                "fine_union_cells": [],
            }
        )
        return base, []

    windows = tuple(contract.subgenomes[subgenome])
    spec = contract.cohorts[cohort]
    masks = [coarse.load_window_mask(cohort, chrom, contract, roots) for chrom in windows]
    common = [
        iid
        for iid in spec.tune
        if all(iid in set(mask.recipients) for mask in masks)
    ]
    if common != summary.get("common_recipients"):
        raise Refusal("Five-window common recipients differ from the coarse summary")
    if any(mask.summary_sha256 != mask_summary_sha256[mask.chromosome] for mask in masks):
        raise Refusal("Loaded mask summary hashes differ from the coarse summary")
    if any(dict(mask.input_sha256) != input_sha256[mask.chromosome] for mask in masks):
        raise Refusal("Loaded mask input hashes differ from the coarse summary")
    expected_window_eligible = {
        mask.chromosome: list(mask.recipients) for mask in masks
    }
    if summary.get("window_eligible") != expected_window_eligible:
        raise Refusal("Coarse window eligibility differs from the loaded masks")

    if spec.classes is not None:
        expected_classes = {iid: spec.classes[iid] for iid in common}
        if summary.get("classes") != expected_classes:
            raise Refusal("Coarse joint classes differ from the frozen recipient classes")
    else:
        expected_classes = None
        if summary.get("classes") not in (None, {}):
            raise Refusal("Coarse summary has unexpected recipient classes")

    peaks, fine_union = grid_math.local_refinements(surface)
    if not peaks:
        raise Refusal("No interior coarse local maximum was found for refinement")
    winner_cell = coarse_winner.get("cell")
    if winner_cell not in peaks:
        raise Refusal("Accepted coarse winner is absent from the R67 local maxima")
    peak_plans = []
    for peak in peaks:
        cells = fine_cells_for_peak(peak)
        if not set(cells) <= set(fine_union):
            raise Refusal("R67 fine-grid union does not contain the peak grid")
        peak_plans.append(
            {
                "coarse_peak": {
                    "Ne": float(peak[0]),
                    "mu": float(peak[1]),
                    "value": float(surface[peak]),
                },
                "is_coarse_winner": peak == winner_cell,
                "fine_cells": [[float(ne), float(mu)] for ne, mu in cells],
            }
        )

    base.update(
        {
            "status": "planned",
            "common_recipients": common,
            "classes": expected_classes,
            "fine_grid": {
                "declaration": freeze_declaration,
                "offsets_log10": list(FINE_OFFSETS),
                "step_log10": FINE_STEP_LOG10,
                "half_width_log10": FINE_HALF_WIDTH_LOG10,
                "adaptive_extension": False,
                "cells_per_peak": 25,
                "peak_count": len(peak_plans),
            },
            "peaks": peak_plans,
            "fine_union_cells": [
                [float(ne), float(mu)] for ne, mu in sorted(fine_union)
            ],
        }
    )
    return base, masks


def plan_refinement(
    cohort: str,
    subgenome: str,
    *,
    contract: coarse.Contract | None = None,
    roots: coarse.MaskRoots | None = None,
    coarse_root: Path = coarse.GRID_ROOT,
    freeze_declaration: str | None = None,
    expected_coarse_summary_sha256: str | None = None,
) -> dict[str, Any]:
    """Return a read-only fine-grid plan or a coarse-gate rejection."""
    plan, _ = _prepare(
        cohort,
        subgenome,
        contract=contract,
        roots=roots,
        coarse_root=coarse_root,
        freeze_declaration=freeze_declaration,
        expected_coarse_summary_sha256=expected_coarse_summary_sha256,
    )
    return plan


def _fine_winner(
    surface: dict[tuple[float, float], float],
    cells: tuple[tuple[float, float], ...],
) -> dict[str, Any]:
    cells = tuple(cells)
    if len(cells) != len(set(cells)):
        raise ValueError("Duplicate fine-grid cells")
    if set(surface) != set(cells) or any(
        not math.isfinite(float(value)) for value in surface.values()
    ):
        return {"accepted": False, "reason": "missing_or_nonfinite"}
    ne_axis = sorted({cell[0] for cell in cells})
    mu_axis = sorted({cell[1] for cell in cells})
    if len(ne_axis) < 3 or len(mu_axis) < 3:
        raise ValueError("Fine grid does not have a usable interior")
    ranked = sorted(surface.items(), key=lambda item: (-item[1], item[0]))
    cell, value = ranked[0]
    gap = value - ranked[1][1]
    if cell[0] in (ne_axis[0], ne_axis[-1]) or cell[1] in (mu_axis[0], mu_axis[-1]):
        return {"accepted": False, "reason": "edge", "cell": cell, "gap": gap}
    if gap <= grid_math.MARGIN:
        return {"accepted": False, "reason": "near_tie", "cell": cell, "gap": gap}
    return {
        "accepted": True,
        "reason": "unique_interior",
        "cell": cell,
        "gap": gap,
    }


def _aggregate_fine(
    scores: dict[tuple[str, str, tuple[float, float]], float],
    windows: tuple[str, ...],
    recipients: tuple[str, ...],
    cells: tuple[tuple[float, float], ...],
    classes: dict[str, str] | None,
) -> dict[tuple[float, float], float]:
    result = {}
    for cell in cells:
        window_values = []
        for window in windows:
            if classes:
                groups = sorted({classes[recipient] for recipient in recipients})
                if set(groups) != {"CL", "LR"}:
                    raise ValueError("Missing joint class")
                class_means = []
                for group in groups:
                    members = [recipient for recipient in recipients if classes[recipient] == group]
                    class_means.append(
                        sum(scores[(window, recipient, cell)] for recipient in members)
                        / len(members)
                    )
                window_values.append(sum(class_means) / 2.0)
            else:
                window_values.append(
                    sum(scores[(window, recipient, cell)] for recipient in recipients)
                    / len(recipients)
                )
        result[cell] = sum(window_values) / len(window_values)
    return result


def _pool_fine(
    scores: dict[tuple[str, str, tuple[float, float]], float],
    windows: tuple[str, ...],
    recipients: tuple[str, ...],
    cells: tuple[tuple[float, float], ...],
    classes: dict[str, str] | None = None,
) -> dict[str, Any]:
    windows = tuple(windows)
    recipients = tuple(recipients)
    cells = tuple(cells)
    if len(windows) != 5 or len(set(windows)) != 5:
        raise ValueError("Wrong tuning design")
    if len(recipients) != len(set(recipients)):
        raise ValueError("Duplicate recipients")
    if not cells or len(cells) != len(set(cells)):
        raise ValueError("Fine-grid cells are not unique")
    expected = {
        (window, recipient, cell)
        for window in windows
        for recipient in recipients
        for cell in cells
    }
    if set(scores) != expected or any(
        not math.isfinite(float(value)) for value in scores.values()
    ):
        raise ValueError("Missing, extra or invalid score")
    if classes:
        if set(classes) != set(recipients) or set(classes.values()) != {"CL", "LR"}:
            raise ValueError("Missing joint class")
    whole = _aggregate_fine(scores, windows, recipients, cells, classes)
    winner = _fine_winner(whole, cells)
    out: dict[str, Any] = {
        "surface": whole,
        "winner": winner,
        "eligible": len(recipients) >= MIN_COMMON_RECIPIENTS,
    }
    if not out["eligible"]:
        out["accepted"] = False
        out["reason"] = "fewer_than_five_recipients"
        return out
    target = winner.get("cell") if winner["accepted"] else None
    if target is None:
        out["accepted"] = False
        out["reason"] = "fine_not_identifiable"
        return out
    chromosome_results = []
    for window in windows:
        remaining = tuple(item for item in windows if item != window)
        surface = _aggregate_fine(scores, remaining, recipients, cells, classes)
        chromosome_results.append(_fine_winner(surface, cells))
    recipient_results = []
    for recipient in recipients:
        remaining = tuple(item for item in recipients if item != recipient)
        try:
            surface = _aggregate_fine(scores, windows, remaining, cells, classes)
        except ValueError as exc:
            if "Missing joint class" not in str(exc):
                raise
            recipient_results.append({"accepted": False, "reason": "missing_joint_class"})
            continue
        recipient_results.append(_fine_winner(surface, cells))
    nwin = sum(
        result["accepted"] and result["cell"] == target
        for result in chromosome_results
    )
    nrec = sum(
        result["accepted"] and result["cell"] == target
        for result in recipient_results
    )
    accepted = (
        nwin >= LEAVE_CHROMOSOME_REQUIRED
        and nrec / len(recipients) >= LEAVE_RECIPIENT_FRACTION
    )
    out.update(
        {
            "leave_chromosome_same": nwin,
            "leave_recipient_same": nrec,
            "leave_chromosome_required": LEAVE_CHROMOSOME_REQUIRED,
            "leave_recipient_fraction": nrec / len(recipients),
            "leave_recipient_required": math.ceil(
                LEAVE_RECIPIENT_FRACTION * len(recipients)
            ),
            "accepted": accepted,
            "reason": "pass" if accepted else "leaveout_instability",
        }
    )
    return out


def _score_window_fine(
    mask: coarse.WindowMask,
    fine_cells: tuple[tuple[float, float], ...],
    score_arrays: Callable[..., Any],
) -> dict[str, Any]:
    try:
        log_likelihood, normalized, calls = score_arrays(
            mask.donor_sequences,
            mask.recipient_sequences,
            mask.positions,
            mask.rates,
            cells=fine_cells,
        )
    except ValueError as exc:
        raise Refusal(f"Fine grid math rejected mask arrays: {exc}") from exc
    log_likelihood = np.asarray(log_likelihood, dtype=float)
    normalized = np.asarray(normalized, dtype=float)
    calls = np.asarray(calls, dtype=int)
    recipients = list(mask.recipients)
    shape = (len(recipients), len(fine_cells))
    if (
        log_likelihood.shape != shape
        or normalized.shape != shape
        or calls.shape != (len(recipients),)
    ):
        raise Refusal("Fine grid scoring returned an unexpected shape")
    if not np.all(np.isfinite(log_likelihood)) or not np.all(np.isfinite(normalized)):
        raise Refusal("Fine grid scoring returned a nonfinite surface")
    if np.any(calls <= 0) or tuple(int(value) for value in calls) != mask.calls:
        raise Refusal(f"Fine grid calls disagree for {mask.cohort}/{mask.chromosome}")
    return {
        "cohort": mask.cohort,
        "subgenome": mask.chromosome[-1],
        "chromosome": mask.chromosome,
        "mask_dir": str(mask.directory),
        "mask_summary_sha256": mask.summary_sha256,
        "manifest_sha256": dict(mask.manifest_sha256),
        "input_sha256": dict(mask.input_sha256),
        "artifact_sha256": dict(mask.artifact_sha256),
        "markers": mask.markers,
        "donors": list(mask.donors),
        "recipients": recipients,
        "ineligible_recipients": list(mask.ineligible),
        "cells": [[float(ne), float(mu)] for ne, mu in fine_cells],
        "log_likelihood": {
            iid: [float(value) for value in log_likelihood[index]]
            for index, iid in enumerate(recipients)
        },
        "normalized": {
            iid: [float(value) for value in normalized[index]]
            for index, iid in enumerate(recipients)
        },
        "calls": {iid: int(calls[index]) for index, iid in enumerate(recipients)},
        "gate_pass": True,
        "fine_stage": True,
    }


def refine_cohort_subgenome(
    cohort: str,
    subgenome: str,
    *,
    contract: coarse.Contract | None = None,
    roots: coarse.MaskRoots | None = None,
    coarse_root: Path = coarse.GRID_ROOT,
    freeze_declaration: str | None = None,
    expected_coarse_summary_sha256: str | None = None,
    score_arrays: Callable[..., Any] | None = None,
) -> dict[str, Any]:
    """Return the complete in-memory fine surface and diagnostics; no writes."""
    contract = coarse.load_contract() if contract is None else contract
    plan, masks = _prepare(
        cohort,
        subgenome,
        contract=contract,
        roots=roots,
        coarse_root=coarse_root,
        freeze_declaration=freeze_declaration,
        expected_coarse_summary_sha256=expected_coarse_summary_sha256,
    )
    if plan["status"] != "planned":
        return plan
    score_arrays = coarse.score_arrays if score_arrays is None else score_arrays
    windows = tuple(contract.subgenomes[subgenome])
    union_cells = tuple(
        (float(item[0]), float(item[1])) for item in plan["fine_union_cells"]
    )
    fine_windows = [
        _score_window_fine(mask, union_cells, score_arrays) for mask in masks
    ]
    common = tuple(plan["common_recipients"])
    classes = plan["classes"]
    cell_index = {cell: index for index, cell in enumerate(union_cells)}
    peak_results = []
    for peak_plan in plan["peaks"]:
        cells = tuple(
            (float(item[0]), float(item[1])) for item in peak_plan["fine_cells"]
        )
        scores = {}
        for window_result in fine_windows:
            for iid in common:
                values = window_result["normalized"].get(iid)
                if values is None or len(values) != len(union_cells):
                    raise Refusal(
                        f"Missing fine pooled score for {iid}/{window_result['chromosome']}"
                    )
                for cell in cells:
                    scores[(window_result["chromosome"], iid, cell)] = float(
                        values[cell_index[cell]]
                    )
        pooled = _pool_fine(scores, windows, common, cells, classes=classes)
        peak_results.append(
            {
                "coarse_peak": peak_plan["coarse_peak"],
                "is_coarse_winner": peak_plan["is_coarse_winner"],
                "fine_cells": peak_plan["fine_cells"],
                "surface": _surface_list(pooled["surface"], cells),
                "winner": _winner_json(pooled["winner"]),
                "eligible": pooled["eligible"],
                "accepted": pooled["accepted"],
                "reason": pooled["reason"],
                "leave_chromosome_same": pooled.get("leave_chromosome_same"),
                "leave_recipient_same": pooled.get("leave_recipient_same"),
                "leave_chromosome_required": pooled.get(
                    "leave_chromosome_required", LEAVE_CHROMOSOME_REQUIRED
                ),
                "leave_recipient_fraction": pooled.get("leave_recipient_fraction"),
                "leave_recipient_required": pooled.get("leave_recipient_required"),
                "recipient_count": len(common),
                "window_count": len(windows),
                "stage": "fine",
                "formal_selection": False,
            }
        )
    result = dict(plan)
    result.pop("status", None)
    result.pop("stage", None)
    result.pop("fine_grid", None)
    result.pop("peaks", None)
    result.pop("fine_union_cells", None)
    result.update(
        {
            "status": "fine_stage",
            "stage": "fine",
            "formal_selection": False,
            "official_validation_required": True,
            "official_comparison_required": True,
            "fine_grid": plan["fine_grid"],
            "fine_union_cells": plan["fine_union_cells"],
            "fine_windows": fine_windows,
            "peaks": peak_results,
            "fine_gate_pass_count": sum(
                1 for result in peak_results if result["accepted"]
            ),
            "any_fine_gate_pass": any(result["accepted"] for result in peak_results),
            "limits": LIMITS,
        }
    )
    return result


def dry_run_all(
    *,
    contract: coarse.Contract | None = None,
    roots: coarse.MaskRoots | None = None,
    coarse_root: Path = coarse.GRID_ROOT,
    freeze_declaration: str | None = None,
) -> dict[str, Any]:
    """Plan every frozen cohort/SG without scoring a fine cell."""
    contract = coarse.load_contract() if contract is None else contract
    roots = coarse.MaskRoots() if roots is None else roots
    if freeze_declaration is None:
        freeze_declaration = _load_fine_declaration()
    results = []
    for cohort in coarse.COHORTS:
        for subgenome in coarse.SUBGENOMES:
            results.append(
                plan_refinement(
                    cohort,
                    subgenome,
                    contract=contract,
                    roots=roots,
                    coarse_root=coarse_root,
                    freeze_declaration=freeze_declaration,
                )
            )
    planned = [
        f"{result['cohort']}/{result['subgenome']}"
        for result in results
        if result["status"] == "planned"
    ]
    rejected = [
        {
            "group": f"{result['cohort']}/{result['subgenome']}",
            "reason": result["reason"],
        }
        for result in results
        if result["status"] == "rejected"
    ]
    return {
        "stage": "read_only_dry_run",
        "formal_selection": False,
        "official_validation_required": True,
        "official_comparison_required": True,
        "groups_checked": len(results),
        "planned_groups": planned,
        "rejected_groups": rejected,
        "counts": {"planned": len(planned), "rejected": len(rejected)},
        "results": results,
        "limits": LIMITS,
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", choices=coarse.COHORTS)
    parser.add_argument("--sg", choices=coarse.SUBGENOMES)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if (args.cohort is None) != (args.sg is None):
        print("refused: --cohort and --sg must be supplied together", file=sys.stderr)
        return 2
    try:
        if args.cohort is None:
            output = dry_run_all()
        else:
            output = plan_refinement(args.cohort, args.sg)
    except (Refusal, FileNotFoundError, json.JSONDecodeError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(output, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
