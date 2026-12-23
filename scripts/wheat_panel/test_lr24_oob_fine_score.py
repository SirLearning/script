#!/usr/bin/env python3
"""Synthetic and read-table tests for the independent fine-grid OOB scorer."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import subprocess
import sys
import unittest
from pathlib import Path

import lr24_oob_fine_score as fine

CENTER = tuple(fine.R96_BASELINE_BY_SG["A"])
ALT = next(
    cell
    for cell in fine.FINE_CELLS_BY_SG["A"]
    if cell[0] > CENTER[0] and cell[1] == CENTER[1]
)
NE_AXIS = sorted({cell[0] for cell in fine.FINE_CELLS_BY_SG["A"]})
EDGE = (NE_AXIS[0], CENTER[1])

_LEDGER = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "52run_finescale_ibd_multiregion/design_v2/usage_ledger.tsv"
)
_INPUT_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/oob_inputs_v1"
)
_OLD_SCORER = Path(fine.coarse.__file__).resolve()
_FINE_HELPER = Path(fine.refine.__file__).resolve()


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _base_surface() -> dict[tuple[float, float], float]:
    return {
        cell: -0.05
        * (
            abs(math.log10(cell[0]) - math.log10(CENTER[0]))
            + abs(math.log10(cell[1]) - math.log10(CENTER[1]))
        )
        for cell in fine.FINE_CELLS
    }


_BASE_SURFACE = _base_surface()


def _base_score(
    sg: str,
    window: str,
    recipient: str,
    cell: tuple[float, float],
) -> float:
    return _BASE_SURFACE[cell]


def _rows(score_for) -> list[list[str]]:
    rows = []
    for sg in fine.EXPECTED_SG:
        for window in fine.SG_WINDOWS[sg]:
            count = fine.R92_MARKER_COUNTS[window]
            for cell in fine.FINE_CELLS_BY_SG[sg]:
                for recipient in fine.EXPECTED_DONORS:
                    normalized = float(score_for(sg, window, recipient, cell))
                    rows.append(
                        [
                            window,
                            sg,
                            repr(cell[0]),
                            repr(cell[1]),
                            recipient,
                            str(count),
                            repr(normalized * count),
                        ]
                    )
    return rows


def _text(rows, header=None) -> str:
    if header is None:
        header = fine.TABLE_COLUMNS
    lines = ["\t".join(header)]
    lines.extend("\t".join(row) for row in rows)
    return "\n".join(lines) + "\n"


class FineScoringTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_rows = _rows(_base_score)
        cls.base_text = _text(cls.base_rows)

    def test_scores_all_three_sg_and_reports_every_deletion(self):
        report = fine.score_fine_tsv(self.base_text)
        self.assertEqual(report["format"], fine.FORMAT)
        self.assertEqual(report["analysis_step"], "R98S")
        self.assertFalse(report["cp_invoked"])
        self.assertFalse(report["fs_invoked"])
        self.assertFalse(report["c_calibration_started"])
        self.assertFalse(report["selection_made"])
        self.assertIsNone(report["automatic_next_step"])
        self.assertEqual(tuple(report["sg_order"]), fine.EXPECTED_SG)
        self.assertEqual(report["table"]["columns"], list(fine.TABLE_COLUMNS))
        self.assertEqual(report["table"]["data_rows"], 9000)
        self.assertEqual(report["table"]["cell_groups"], 375)
        self.assertEqual(report["table"]["cell_groups_per_sg"], 125)
        self.assertEqual(report["table"]["likelihoods"], 9000)
        self.assertTrue(report["table"]["fixed_r92_ids_verified"])
        self.assertTrue(
            report["table"]["fixed_r92_window_marker_counts_verified"]
        )
        self.assertTrue(report["table"]["fixed_52run_component_05_verified"])
        self.assertEqual(
            report["fixed_binding"]["component_05_binding_sha256"],
            fine.COMPONENT_05_BINDING_SHA256,
        )
        self.assertEqual(report["fixed_binding"]["r92_donors"], list(fine.EXPECTED_DONORS))
        self.assertEqual(
            report["fixed_binding"]["r92_marker_counts"], fine.R92_MARKER_COUNTS
        )
        self.assertEqual(report["fixed_binding"]["component_05"], fine.FIXED_COMPONENT_05)
        self.assertEqual(report["accepted_by_sg"], {"A": True, "B": True, "D": True})
        self.assertTrue(report["any_sg_accepted"])

        for sg in fine.EXPECTED_SG:
            with self.subTest(sg=sg):
                result = report["sg_results"][sg]
                self.assertEqual(result["sg"], sg)
                self.assertEqual(tuple(result["windows"]), fine.SG_WINDOWS[sg])
                self.assertEqual(len(result["ranking"]), 25)
                self.assertEqual(result["contract"]["windows"], 5)
                self.assertEqual(result["contract"]["recipients"], 24)
                self.assertEqual(
                    result["contract"]["parameter_cells_per_window"], 25
                )
                self.assertEqual(result["contract"]["likelihoods"], 3000)
                self.assertEqual(result["winner"]["ne"], CENTER[0])
                self.assertEqual(result["winner"]["mu"], CENTER[1])
                self.assertTrue(result["winner"]["accepted"])
                self.assertTrue(result["winner"]["unique"])
                self.assertFalse(result["winner"]["boundary"])
                self.assertGreater(result["winner"]["gap_to_second"], 0.001)
                self.assertEqual(result["winner"]["failure_reasons"], [])
                self.assertEqual(len(result["leave_one_window"]["controls"]), 5)
                self.assertEqual(
                    len(result["leave_one_recipient"]["controls"]), 24
                )
                self.assertEqual(
                    len(result["leave_one_component"]["controls"]), 24
                )
                self.assertEqual(result["leave_one_window"]["same_unique_winner"], 5)
                self.assertEqual(
                    result["leave_one_recipient"]["same_unique_winner"], 24
                )
                self.assertEqual(
                    result["leave_one_component"]["same_unique_winner"], 24
                )
                self.assertFalse(result["leave_one_component"]["gate_applied"])
                self.assertEqual(result["component_count"], 24)
                self.assertTrue(result["component_floor_pass"])
                self.assertEqual(result["failure_reasons"], [])
                self.assertTrue(result["accepted"])
                self.assertEqual(
                    result["window_observed_snps"],
                    {
                        window: fine.R92_MARKER_COUNTS[window]
                        for window in fine.SG_WINDOWS[sg]
                    },
                )
                self.assertIn("fine_offsets_log10", result["grid"])
                self.assertEqual(
                    result["grid"]["fine_offsets_log10"], list(fine.FINE_OFFSETS)
                )
                self.assertFalse(result["grid"]["adaptive_extension"])
                self.assertEqual(result["component_05"], fine.FIXED_COMPONENT_05)

    def test_strict_margin_and_fine_grid_edge(self):
        cells = fine.FINE_CELLS
        surface = {cell: -1.0 for cell in cells}
        surface[CENTER] = fine.coarse.MARGIN
        surface[ALT] = 0.0
        at_margin = fine._winner(surface, cells)
        self.assertTrue(at_margin["unique"])
        self.assertFalse(at_margin["boundary"])
        self.assertEqual(at_margin["gap"], fine.coarse.MARGIN)
        self.assertFalse(at_margin["accepted"])
        self.assertIn("near_tie", at_margin["failure_reasons"])

        surface[CENTER] = math.nextafter(fine.coarse.MARGIN, math.inf)
        above_margin = fine._winner(surface, cells)
        self.assertGreater(above_margin["gap"], fine.coarse.MARGIN)
        self.assertTrue(above_margin["accepted"])
        self.assertEqual(above_margin["failure_reasons"], [])

        edge_surface = {cell: -1.0 for cell in cells}
        edge_surface[EDGE] = 0.0
        edge_surface[CENTER] = -0.05
        edge = fine._winner(edge_surface, cells)
        self.assertFalse(edge["accepted"])
        self.assertTrue(edge["boundary"])
        self.assertIn("boundary", edge["failure_reasons"])

    def test_fine_edge_and_equal_top_are_rejected(self):
        def edge_score(sg, window, recipient, cell):
            if sg != "A":
                return _base_score(sg, window, recipient, cell)
            if cell == EDGE:
                return 0.0
            if cell == CENTER:
                return -0.05
            return -1000.0

        edge_report = fine.score_fine_tsv(_text(_rows(edge_score)))
        edge_result = edge_report["sg_results"]["A"]
        self.assertFalse(edge_report["accepted_by_sg"]["A"])
        self.assertTrue(edge_result["winner"]["boundary"])
        self.assertFalse(edge_result["winner"]["accepted"])
        self.assertIn("boundary", edge_result["failure_reasons"])
        self.assertEqual(edge_result["leave_one_window"]["same_unique_winner"], 0)
        self.assertEqual(
            edge_result["leave_one_recipient"]["same_unique_winner"], 0
        )

        def tie_score(sg, window, recipient, cell):
            if sg != "A":
                return _base_score(sg, window, recipient, cell)
            return 0.0 if cell in (CENTER, ALT) else -1000.0

        tie_report = fine.score_fine_tsv(_text(_rows(tie_score)))
        tie_result = tie_report["sg_results"]["A"]
        self.assertFalse(tie_report["accepted_by_sg"]["A"])
        self.assertFalse(tie_result["winner"]["accepted"])
        self.assertFalse(tie_result["winner"]["unique"])
        self.assertFalse(tie_result["winner"]["boundary"])
        self.assertIn("not_unique", tie_result["winner"]["failure_reasons"])
        self.assertIn("near_tie", tie_result["winner"]["failure_reasons"])

    def test_leave_one_window_failure_is_reported(self):
        windows = fine.SG_WINDOWS["A"]
        normal_windows = set(windows[:4])
        special_window = windows[-1]

        def score(sg, window, recipient, cell):
            if sg != "A":
                return _base_score(sg, window, recipient, cell)
            if window == special_window:
                if cell == CENTER:
                    return -100.0
                if cell == ALT:
                    return 0.0
            elif window in normal_windows:
                if cell == CENTER:
                    return 0.0
                if cell == ALT:
                    return -30.0
            return -1000.0

        report = fine.score_fine_tsv(_text(_rows(score)))
        self.assertEqual(report["accepted_by_sg"], {"A": False, "B": True, "D": True})
        result = report["sg_results"]["A"]
        self.assertTrue(result["winner"]["accepted"])
        self.assertEqual(result["winner"]["ne"], CENTER[0])
        self.assertEqual(result["winner"]["mu"], CENTER[1])
        self.assertEqual(result["leave_one_window"]["same_unique_winner"], 1)
        self.assertFalse(result["leave_one_window"]["pass"])
        self.assertTrue(result["leave_one_recipient"]["pass"])
        self.assertEqual(result["failure_reasons"], ["leave_window_below_4_of_5"])

    def test_leave_one_recipient_and_component_controls_are_distinct(self):
        def score(sg, window, recipient, cell):
            if sg != "A":
                return _base_score(sg, window, recipient, cell)
            index = fine.EXPECTED_DONORS.index(recipient)
            if index < 19:
                if cell == CENTER:
                    return 0.0
                if cell == ALT:
                    return -1.0
            else:
                if cell == CENTER:
                    return -3.7
                if cell == ALT:
                    return 0.0
            return -1000.0

        report = fine.score_fine_tsv(_text(_rows(score)))
        self.assertEqual(report["accepted_by_sg"], {"A": False, "B": True, "D": True})
        result = report["sg_results"]["A"]
        self.assertTrue(result["winner"]["accepted"])
        self.assertEqual(result["leave_one_window"]["same_unique_winner"], 5)
        self.assertEqual(result["leave_one_recipient"]["same_unique_winner"], 5)
        self.assertFalse(result["leave_one_recipient"]["pass"])
        self.assertEqual(result["leave_one_component"]["same_unique_winner"], 5)
        self.assertFalse(result["leave_one_component"]["gate_applied"])
        self.assertTrue(result["component_floor_pass"])
        self.assertEqual(result["failure_reasons"], ["leave_recipient_below_80_percent"])
        self.assertNotIn("component", " ".join(result["failure_reasons"]))

    def test_component_mapping_must_equal_the_fixed_52run_map(self):
        altered = dict(fine.FIXED_COMPONENT_05)
        altered[fine.EXPECTED_DONORS[0]] = "DIFFERENT_COMPONENT"
        with self.assertRaisesRegex(ValueError, "fixed 52run mapping"):
            fine.score_fine_tsv(self.base_text, altered)

        self.assertEqual(
            fine.component_05_binding_sha256(fine.FIXED_COMPONENT_05),
            fine.COMPONENT_05_BINDING_SHA256,
        )


class TableRejectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_rows = _rows(_base_score)

    def assert_rejected(self, text):
        with self.assertRaises(ValueError):
            fine.score_fine_tsv(text)

    def test_bad_headers_rows_counts_ids_cells_and_values_are_rejected(self):
        base = self.base_rows
        cases = {}

        cases["header"] = _text(
            base,
            header=(
                "window",
                "sg",
                "ne",
                "mu",
                "recipient",
                "observed_snps",
                "logl",
            ),
        )

        rows = [list(row) for row in base]
        rows[0][1] = "B"
        cases["wrong_sg"] = _text(rows)

        rows = [list(row) for row in base]
        rows[0][5] = str(int(rows[0][5]) + 1)
        cases["wrong_marker_count"] = _text(rows)

        rows = [list(row) for row in base]
        rows[0][2] = "12.0"
        cases["off_grid_cell"] = _text(rows)

        rows = [list(row) for row in base]
        rows[0][6] = "nan"
        cases["nonfinite_logL"] = _text(rows)

        rows = [list(row) for row in base]
        rows[0][5] = "7276.0"
        cases["non_integer_count"] = _text(rows)

        rows = [list(row) for row in base]
        rows[0][5] = "9" * 400
        cases["overflowing_count"] = _text(rows)

        rows = [list(row) for row in base]
        rows[0][4], rows[1][4] = rows[1][4], rows[0][4]
        cases["wrong_recipient_order"] = _text(rows)

        cases["missing_row"] = _text(base[:-1])
        cases["duplicate_row"] = _text([*base, list(base[-1])])

        for name, text in cases.items():
            with self.subTest(case=name):
                self.assert_rejected(text)

    def test_cli_json_stdout_and_failure_status(self):
        module = Path(fine.__file__).resolve()
        completed = subprocess.run(
            [sys.executable, "-B", str(module), "--input", "-"],
            input=_text(self.base_rows),
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(
            json.loads(completed.stdout),
            fine.score_fine_tsv(_text(self.base_rows)),
        )

        failed = subprocess.run(
            [sys.executable, "-B", str(module), "--input", "-"],
            input=_text(self.base_rows[:-1]),
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        self.assertEqual(failed.returncode, 2)
        payload = json.loads(failed.stdout)
        self.assertEqual(payload["status"], "FAILED")
        self.assertIn("data rows", payload["error"])


class FixedBindingReadTests(unittest.TestCase):
    def test_legacy_source_hashes_are_unchanged(self):
        self.assertEqual(_sha256(_OLD_SCORER), fine.COARSE_SCORER_SHA256)
        self.assertEqual(_sha256(_FINE_HELPER), fine.FINE_GRID_REFINE_SHA256)
        self.assertEqual(_sha256(_LEDGER), fine.COMPONENT_LEDGER_SHA256)

    def test_legacy_rules_and_fine_offsets_are_fixed(self):
        self.assertEqual(fine.coarse.MARGIN, 0.001)
        self.assertEqual(fine.refine.grid_math.MARGIN, 0.001)
        self.assertEqual(fine.coarse.MIN_SAME_WINDOWS, 4)
        self.assertEqual(fine.refine.LEAVE_CHROMOSOME_REQUIRED, 4)
        self.assertEqual(fine.coarse.MIN_SAME_RECIPIENTS, 20)
        self.assertEqual(fine.coarse.MIN_COMPONENTS, 5)
        self.assertEqual(fine.coarse.RECIPIENT_SAME_FRACTION, 0.8)
        self.assertEqual(fine.refine.LEAVE_RECIPIENT_FRACTION, 0.8)
        self.assertEqual(
            tuple(fine.FINE_OFFSETS), (-0.5, -0.25, 0.0, 0.25, 0.5)
        )
        self.assertEqual(fine.FINE_STEP_LOG10, 0.25)
        self.assertEqual(fine.FINE_HALF_WIDTH_LOG10, 0.5)
        self.assertEqual(len(fine.FINE_CELLS), 25)
        self.assertEqual(len(set(fine.FINE_CELLS)), 25)
        self.assertEqual(len(fine.FINE_OFFSETS), 5)
        self.assertEqual(
            fine.R96_BASELINE_BY_SG,
            {"A": (100.0, 0.01), "B": (100.0, 0.01), "D": (100.0, 0.01)},
        )

    def test_52run_component_mapping_matches_the_ledger(self):
        mapping = {}
        with _LEDGER.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                sample = row.get("sample")
                if sample not in fine.EXPECTED_DONOR_SET:
                    continue
                self.assertEqual(row.get("type"), "LR")
                self.assertNotIn(sample, mapping)
                mapping[sample] = row.get("component_05")
        self.assertEqual(set(mapping), fine.EXPECTED_DONOR_SET)
        self.assertEqual(mapping, fine.FIXED_COMPONENT_05)
        self.assertEqual(
            fine.component_05_binding_sha256(mapping),
            fine.COMPONENT_05_BINDING_SHA256,
        )

    def test_r92_has_fixed_24_ids_and_exact_window_marker_counts(self):
        manifest = json.loads((_INPUT_ROOT / "manifest.json").read_text())
        self.assertEqual(tuple(manifest["window_order"]), fine.EXPECTED_WINDOWS)
        self.assertEqual(manifest["window_count"], 15)
        self.assertEqual(manifest["available_window_count"], 15)
        for window in fine.EXPECTED_WINDOWS:
            with self.subTest(window=window):
                summary = json.loads(
                    (_INPUT_ROOT / window / "summary.json").read_text()
                )
                self.assertEqual(summary["donor_count"], 24)
                self.assertEqual(
                    summary["counts"]["retained_MAC2"],
                    fine.R92_MARKER_COUNTS[window],
                )
                lines = (
                    (_INPUT_ROOT / window / "donors.ids")
                    .read_text()
                    .splitlines()
                )
                self.assertEqual(len(lines), 24)
                ids = []
                for line in lines:
                    parts = line.split("\t")
                    self.assertEqual(len(parts), 3)
                    self.assertEqual(parts[0], parts[1])
                    self.assertEqual(parts[2], "1")
                    ids.append(parts[0])
                self.assertEqual(tuple(ids), fine.EXPECTED_DONORS)


if __name__ == "__main__":
    unittest.main()
