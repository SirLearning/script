#!/usr/bin/env python3
"""Synthetic tests for the fixed fine-grid refinement module."""

import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

import predictive_grid_math as grid_math
import predictive_grid_refine as refine
import predictive_grid_run as grid
from inventory import sha256
from predictive_grid_math import CELLS
from test_predictive_grid_run import _MaskFixture, _contract


def _write_json(path, data):
    Path(path).write_text(
        json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


def _set_designed_pool(summary, mode):
    if mode == "pass":
        values = {(1000.0, 0.001): 1.0}
        winner = [1000.0, 0.001]
        gap = 1.0
    elif mode == "two_peaks":
        values = {(100.0, 0.001): 1.0, (10000.0, 0.001): 0.5}
        winner = [100.0, 0.001]
        gap = 0.5
    else:
        raise AssertionError(mode)
    summary["pooled"]["surface"] = [
        {
            "Ne": float(cell[0]),
            "mu": float(cell[1]),
            "value": float(values.get(cell, 0.0)),
        }
        for cell in CELLS
    ]
    summary["pooled"]["winner"] = {
        "accepted": True,
        "reason": "unique_interior",
        "cell": winner,
        "gap": gap,
    }
    summary["pooled"]["eligible"] = True
    summary["pooled"]["accepted"] = True
    summary["pooled"]["reason"] = "pass"
    summary["pooled"]["leave_chromosome_same"] = 5
    summary["pooled"]["leave_recipient_same"] = len(summary["common_recipients"])


def _build(root, mode="pass", ineligible=()):
    contract = _contract()
    root = Path(root)
    roots = grid.MaskRoots(
        frozen=root / "frozen", extension=root / "extension"
    )
    for chromosome in contract.subgenomes["D"]:
        _MaskFixture(
            root,
            contract,
            chromosome=chromosome,
            ineligible=ineligible if chromosome == "chr3D" else (),
        )
    summary = grid.run_cohort_subgenome(
        "lr24",
        "D",
        contract=contract,
        roots=roots,
        output_root=root / "grid",
    )
    summary_path = root / "grid" / "lr24" / "D" / "summary.json"
    designed = mode not in ("edge", "ineligible")
    if designed:
        _set_designed_pool(summary, "two_peaks" if mode == "two_peaks" else "pass")

    if mode == "tamper_window":
        _write_json(summary_path, summary)
        window_path = root / "grid" / "lr24" / "D" / "window_chr1D.json"
        with window_path.open("a") as handle:
            handle.write(" ")
        return contract, roots, summary_path, summary
    if mode == "tamper_marker":
        _write_json(summary_path, summary)
        marker_path = (
            grid.mask_directory("chr1D", contract, roots) / "lr24.markers.tsv"
        )
        with marker_path.open("a") as handle:
            handle.write("# tampered\n")
        return contract, roots, summary_path, summary

    if mode in ("tamper_mask_input", "tamper_mask_gate"):
        mask_summary_path = (
            grid.mask_directory("chr1D", contract, roots) / "summary.json"
        )
        mask_summary = json.loads(mask_summary_path.read_text())
        if mode == "tamper_mask_input":
            for key in list(mask_summary["input_sha256"]):
                if Path(key).name == "map_window_plan_v2.json":
                    mask_summary["input_sha256"][key] = "0" * 64
                    break
            else:
                raise AssertionError("map plan input not found")
            summary["input_sha256"]["chr1D"] = dict(mask_summary["input_sha256"])
        else:
            mask_summary["cohorts"]["lr24"]["gate_pass"] = False
        _write_json(mask_summary_path, mask_summary)
        summary["mask_summary_sha256"]["chr1D"] = sha256(mask_summary_path)
    elif mode == "tamper_mask_summary_hash":
        summary["mask_summary_sha256"]["chr1D"] = "0" * 64
    elif mode == "tamper_manifest":
        summary["manifest_sha256"]["freeze"] = "0" * 64
    elif mode == "tamper_winner":
        summary["pooled"]["winner"]["cell"] = [100.0, 0.01]
    elif mode == "reorder_common":
        summary["common_recipients"].reverse()
    elif mode == "drop_common":
        summary["common_recipients"] = summary["common_recipients"][:-1]

    if designed:
        _write_json(summary_path, summary)
    return contract, roots, summary_path, summary


def _fake_score_arrays(targets):
    seen = []
    targets = set(targets)

    def score(donors, recipients, positions, rates, cells=CELLS):
        cells = tuple(cells)
        seen.append(cells)
        calls = np.array(
            [sum(char in "01" for char in sequence) for sequence in recipients],
            dtype=int,
        )
        values = np.zeros((len(recipients), len(cells)), dtype=float)
        for index, cell in enumerate(cells):
            if cell in targets:
                values[:, index] = 1.0
        return values * calls[:, None], values, calls

    return score, seen


class GridRefineTest(unittest.TestCase):
    def test_fine_offsets_match_frozen_and_r67(self):
        cases = (
            {(1000.0, 0.001): 1.0},
            {(100.0, 0.001): 1.0, (10000.0, 0.001): 0.5},
        )
        for values in cases:
            surface = {cell: values.get(cell, 0.0) for cell in CELLS}
            peaks, fine_union = grid_math.local_refinements(surface)
            ours = set()
            for peak in peaks:
                cells = refine.fine_cells_for_peak(peak)
                self.assertEqual(len(cells), 25)
                self.assertEqual(len(set(cells)), 25)
                ours |= set(cells)
                ne_axis = sorted({cell[0] for cell in cells})
                mu_axis = sorted({cell[1] for cell in cells})
                for axis, center in ((ne_axis, peak[0]), (mu_axis, peak[1])):
                    offsets = [
                        round(math.log10(value / center), 12) for value in axis
                    ]
                    self.assertEqual(
                        offsets, [-0.5, -0.25, 0.0, 0.25, 0.5]
                    )
            self.assertEqual(ours, set(fine_union))
            self.assertEqual(len(ours), len(fine_union))
        self.assertEqual(
            [len(refine.fine_cells_for_peak(peak)) for peak in ((1000.0, 0.001),)],
            [25],
        )

    def test_fine_winner_rejects_edges_and_near_ties(self):
        cells = refine.fine_cells_for_peak((1000.0, 0.001))
        target = (1000.0, 0.001)
        edge_surface = {cell: 0.0 for cell in cells}
        edge_surface[cells[0]] = 1.0
        winner = refine._fine_winner(edge_surface, cells)
        self.assertFalse(winner["accepted"])
        self.assertEqual(winner["reason"], "edge")
        near = {cell: 0.0 for cell in cells}
        near[target] = 1.0
        near[cells[1]] = 0.9995
        winner = refine._fine_winner(near, cells)
        self.assertFalse(winner["accepted"])
        self.assertEqual(winner["reason"], "near_tie")
        self.assertEqual(winner["cell"], target)
        unique = {cell: 0.0 for cell in cells}
        unique[target] = 1.0
        winner = refine._fine_winner(unique, cells)
        self.assertTrue(winner["accepted"])
        self.assertEqual(winner["reason"], "unique_interior")
        self.assertEqual(winner["cell"], target)
        self.assertGreater(winner["gap"], grid_math.MARGIN)

    def test_pooling_reuses_leaveout_thresholds(self):
        windows = tuple(f"chr{index}D" for index in range(1, 6))
        recipients = tuple(f"R{index}" for index in range(5))
        cells = refine.fine_cells_for_peak((1000.0, 0.001))
        target = (1000.0, 0.001)
        other = cells[7]

        stable = {
            (window, recipient, cell): (1.0 if cell == target else 0.0)
            for window in windows
            for recipient in recipients
            for cell in cells
        }
        pooled = refine._pool_fine(stable, windows, recipients, cells)
        self.assertTrue(pooled["accepted"])
        self.assertEqual(pooled["reason"], "pass")
        self.assertEqual(pooled["leave_chromosome_same"], 5)
        self.assertEqual(pooled["leave_recipient_same"], 5)
        self.assertEqual(pooled["leave_chromosome_required"], 4)
        self.assertEqual(pooled["leave_recipient_fraction"], 1.0)

        chromosome_instability = {}
        for window in windows:
            favored = target if window in windows[:3] else other
            for recipient in recipients:
                for cell in cells:
                    chromosome_instability[(window, recipient, cell)] = (
                        1.0 if cell == favored else 0.0
                    )
        pooled = refine._pool_fine(
            chromosome_instability, windows, recipients, cells
        )
        self.assertFalse(pooled["accepted"])
        self.assertEqual(pooled["reason"], "leaveout_instability")
        self.assertLess(pooled["leave_chromosome_same"], 4)
        self.assertEqual(pooled["leave_recipient_same"], 5)

        recipient_instability = {}
        for window in windows:
            for recipient in recipients:
                favored = target if recipient in recipients[:3] else other
                for cell in cells:
                    recipient_instability[(window, recipient, cell)] = (
                        1.0 if cell == favored else 0.0
                    )
        pooled = refine._pool_fine(
            recipient_instability, windows, recipients, cells
        )
        self.assertFalse(pooled["accepted"])
        self.assertEqual(pooled["reason"], "leaveout_instability")
        self.assertEqual(pooled["leave_chromosome_same"], 5)
        self.assertLess(pooled["leave_recipient_fraction"], 0.8)

    def test_joint_class_means_are_balanced(self):
        windows = tuple(f"chr{index}D" for index in range(1, 6))
        recipients = tuple(f"R{index}" for index in range(6))
        cells = refine.fine_cells_for_peak((1000.0, 0.001))
        target = (1000.0, 0.001)
        other = cells[7]
        balanced_classes = {
            "R0": "LR",
            "R1": "LR",
            "R2": "LR",
            "R3": "CL",
            "R4": "CL",
            "R5": "CL",
        }
        scores = {
            (window, recipient, cell): (1.0 if cell == target else 0.0)
            for window in windows
            for recipient in recipients
            for cell in cells
        }
        pooled = refine._pool_fine(
            scores, windows, recipients, cells, classes=balanced_classes
        )
        self.assertTrue(pooled["accepted"])
        self.assertEqual(pooled["leave_recipient_same"], 6)
        self.assertEqual(pooled["leave_recipient_fraction"], 1.0)

        unbalanced_classes = {
            "R0": "LR",
            "R1": "LR",
            "R2": "LR",
            "R3": "LR",
            "R4": "CL",
            "R5": "CL",
        }
        scores = {}
        for window in windows:
            for recipient in recipients:
                favored = (
                    target
                    if unbalanced_classes[recipient] == "LR"
                    else other
                )
                for cell in cells:
                    scores[(window, recipient, cell)] = (
                        1.0 if cell == favored else 0.0
                    )
        pooled = refine._pool_fine(
            scores, windows, recipients, cells, classes=unbalanced_classes
        )
        self.assertFalse(pooled["accepted"])
        self.assertEqual(pooled["reason"], "fine_not_identifiable")
        self.assertEqual(pooled["winner"]["reason"], "near_tie")

    def test_fewer_than_five_recipients_rejected(self):
        windows = tuple(f"chr{index}D" for index in range(1, 6))
        recipients = tuple(f"R{index}" for index in range(4))
        cells = refine.fine_cells_for_peak((1000.0, 0.001))
        target = (1000.0, 0.001)
        scores = {
            (window, recipient, cell): (1.0 if cell == target else 0.0)
            for window in windows
            for recipient in recipients
            for cell in cells
        }
        pooled = refine._pool_fine(scores, windows, recipients, cells)
        self.assertFalse(pooled["eligible"])
        self.assertFalse(pooled["accepted"])
        self.assertEqual(pooled["reason"], "fewer_than_five_recipients")

    def test_coarse_gate_rejects_edge_and_low_common(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="edge")
            plan = refine.plan_refinement(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
            )
            self.assertEqual(plan["status"], "rejected")
            self.assertEqual(plan["reason"], "coarse_not_identifiable")
            self.assertIsNone(plan["fine_grid"])
            self.assertEqual(plan["peaks"], [])
            self.assertEqual(plan["fine_union_cells"], [])
            self.assertEqual(len(plan["common_recipients"]), 5)
            self.assertFalse(plan["formal_selection"])
            self.assertTrue(plan["official_validation_required"])

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(
                root, mode="ineligible", ineligible=("R4",)
            )
            plan = refine.plan_refinement(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
            )
            self.assertEqual(plan["status"], "rejected")
            self.assertEqual(plan["reason"], "fewer_than_five_recipients")
            self.assertEqual(len(plan["common_recipients"]), 4)
            self.assertIsNone(plan["fine_grid"])
            self.assertEqual(plan["peaks"], [])

    def test_hash_tampering_and_common_recipient_binding_are_refused(self):
        modes = (
            "tamper_marker",
            "tamper_window",
            "tamper_mask_summary_hash",
            "tamper_manifest",
            "tamper_mask_input",
            "tamper_mask_gate",
            "tamper_winner",
            "reorder_common",
            "drop_common",
        )
        for mode in modes:
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                contract, roots, summary_path, summary = _build(root, mode=mode)
                with self.assertRaises(refine.Refusal):
                    refine.plan_refinement(
                        "lr24",
                        "D",
                        contract=contract,
                        roots=roots,
                        coarse_root=root / "grid",
                        freeze_declaration=refine.EXPECTED_FINE_GRID,
                    )

    def test_expected_coarse_hash_and_declaration_are_checked(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="pass")
            plan = refine.plan_refinement(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
                expected_coarse_summary_sha256=sha256(summary_path),
            )
            self.assertEqual(plan["status"], "planned")
            with self.assertRaises(refine.Refusal):
                refine.plan_refinement(
                    "lr24",
                    "D",
                    contract=contract,
                    roots=roots,
                    coarse_root=root / "grid",
                    freeze_declaration=refine.EXPECTED_FINE_GRID,
                    expected_coarse_summary_sha256="0" * 64,
                )
            with self.assertRaises(refine.Refusal):
                refine.plan_refinement(
                    "lr24",
                    "D",
                    contract=contract,
                    roots=roots,
                    coarse_root=root / "grid",
                    freeze_declaration="not the frozen declaration",
                )

    def test_read_only_plan_uses_fixed_fine_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="pass")
            before = {str(path) for path in root.rglob("*")}
            plan = refine.plan_refinement(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
            )
            after = {str(path) for path in root.rglob("*")}
            self.assertEqual(before, after)
            self.assertEqual(plan["status"], "planned")
            self.assertTrue(plan["coarse_gate"]["passed"])
            self.assertEqual(
                plan["coarse_gate"]["winner"]["cell"], [1000.0, 0.001]
            )
            self.assertEqual(plan["fine_grid"]["offsets_log10"], list(refine.FINE_OFFSETS))
            self.assertFalse(plan["fine_grid"]["adaptive_extension"])
            self.assertEqual(plan["fine_grid"]["cells_per_peak"], 25)
            self.assertEqual(plan["fine_grid"]["peak_count"], 1)
            self.assertEqual(len(plan["peaks"]), 1)
            self.assertTrue(plan["peaks"][0]["is_coarse_winner"])
            self.assertEqual(len(plan["peaks"][0]["fine_cells"]), 25)
            self.assertEqual(len(plan["fine_union_cells"]), 25)
            self.assertEqual(plan["coarse_summary_sha256"], sha256(summary_path))
            self.assertEqual(len(plan["mask_summary_sha256"]), 5)
            self.assertEqual(len(plan["input_sha256"]), 5)
            self.assertEqual(len(plan["coarse_window_files"]), 5)
            self.assertEqual(len(plan["common_recipients"]), 5)
            self.assertIsNone(plan["classes"])
            self.assertTrue(
                set(plan["common_recipients"]) <= contract.training_ids
            )
            self.assertFalse(plan["formal_selection"])
            self.assertTrue(plan["official_validation_required"])
            self.assertTrue(plan["official_comparison_required"])
            target = (1000.0, 0.001)
            for point in plan["fine_union_cells"]:
                self.assertLessEqual(
                    abs(math.log10(point[0] / target[0])), 0.5 + 1e-12
                )
                self.assertLessEqual(
                    abs(math.log10(point[1] / target[1])), 0.5 + 1e-12
                )

    def test_refine_uses_common_recipients_and_injected_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="pass")
            target = (1000.0, 0.001)
            score_arrays, seen = _fake_score_arrays({target})
            before = {str(path) for path in root.rglob("*")}
            result = refine.refine_cohort_subgenome(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
                score_arrays=score_arrays,
            )
            after = {str(path) for path in root.rglob("*")}
            self.assertEqual(before, after)
            self.assertEqual(result["status"], "fine_stage")
            self.assertEqual(len(result["peaks"]), 1)
            peak = result["peaks"][0]
            self.assertTrue(peak["accepted"])
            self.assertEqual(peak["reason"], "pass")
            self.assertEqual(peak["leave_chromosome_same"], 5)
            self.assertEqual(peak["leave_recipient_same"], 5)
            self.assertEqual(peak["leave_recipient_fraction"], 1.0)
            self.assertEqual(peak["winner"]["cell"], [1000.0, 0.001])
            self.assertEqual(len(peak["surface"]), 25)
            self.assertEqual(len(result["fine_windows"]), 5)
            self.assertEqual(len(seen), 5)
            for window in result["fine_windows"]:
                self.assertEqual(len(window["cells"]), 25)
                self.assertEqual(len(window["calls"]), 5)
                self.assertEqual(len(window["normalized"]), 5)
                self.assertEqual(len(seen[0]), 25)
            self.assertEqual(len(result["fine_union_cells"]), 25)
            self.assertEqual(result["fine_gate_pass_count"], 1)
            self.assertTrue(result["any_fine_gate_pass"])
            self.assertEqual(result["coarse_summary_sha256"], sha256(summary_path))
            self.assertTrue(
                set(result["common_recipients"]) <= contract.training_ids
            )
            self.assertFalse(result["formal_selection"])
            self.assertTrue(result["official_validation_required"])
            self.assertTrue(result["official_comparison_required"])

    def test_two_peaks_are_refined_separately(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="two_peaks")
            plan = refine.plan_refinement(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
            )
            self.assertEqual(plan["status"], "planned")
            self.assertEqual(len(plan["peaks"]), 2)
            self.assertEqual(len(plan["fine_union_cells"]), 50)
            self.assertEqual(
                sum(1 for peak in plan["peaks"] if peak["is_coarse_winner"]), 1
            )
            self.assertTrue(all(len(peak["fine_cells"]) == 25 for peak in plan["peaks"]))
            targets = {(100.0, 0.001), (10000.0, 0.001)}
            score_arrays, seen = _fake_score_arrays(targets)
            before = {str(path) for path in root.rglob("*")}
            result = refine.refine_cohort_subgenome(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
                score_arrays=score_arrays,
            )
            after = {str(path) for path in root.rglob("*")}
            self.assertEqual(before, after)
            self.assertEqual(result["status"], "fine_stage")
            self.assertEqual(len(result["peaks"]), 2)
            self.assertEqual(result["fine_gate_pass_count"], 2)
            self.assertTrue(result["any_fine_gate_pass"])
            self.assertEqual(len(result["fine_windows"]), 5)
            self.assertTrue(all(len(window["cells"]) == 50 for window in result["fine_windows"]))
            self.assertEqual(len(seen), 5)
            self.assertTrue(all(len(cells) == 50 for cells in seen))
            for peak in result["peaks"]:
                self.assertTrue(peak["accepted"])
                self.assertEqual(peak["reason"], "pass")
                self.assertEqual(len(peak["fine_cells"]), 25)
                self.assertEqual(len(peak["surface"]), 25)
                center = (
                    peak["coarse_peak"]["Ne"],
                    peak["coarse_peak"]["mu"],
                )
                self.assertEqual(tuple(peak["winner"]["cell"]), center)

    def test_refine_rejected_coarse_group_does_not_score(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="edge")
            calls = []

            def score_arrays(*args, **kwargs):
                calls.append((args, kwargs))
                raise AssertionError("fine scoring must not run")

            result = refine.refine_cohort_subgenome(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
                score_arrays=score_arrays,
            )
            self.assertEqual(result["status"], "rejected")
            self.assertEqual(result["reason"], "coarse_not_identifiable")
            self.assertEqual(calls, [])

    def test_fine_edge_surface_is_rejected_with_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contract, roots, summary_path, summary = _build(root, mode="pass")
            cells = refine.fine_cells_for_peak((1000.0, 0.001))
            edge_cell = cells[0]
            score_arrays, seen = _fake_score_arrays({edge_cell})
            result = refine.refine_cohort_subgenome(
                "lr24",
                "D",
                contract=contract,
                roots=roots,
                coarse_root=root / "grid",
                freeze_declaration=refine.EXPECTED_FINE_GRID,
                score_arrays=score_arrays,
            )
            self.assertEqual(result["status"], "fine_stage")
            self.assertEqual(result["fine_gate_pass_count"], 0)
            self.assertFalse(result["any_fine_gate_pass"])
            peak = result["peaks"][0]
            self.assertFalse(peak["accepted"])
            self.assertEqual(peak["reason"], "fine_not_identifiable")
            self.assertEqual(peak["winner"]["reason"], "edge")
            self.assertEqual(len(seen), 5)


if __name__ == "__main__":
    unittest.main()
