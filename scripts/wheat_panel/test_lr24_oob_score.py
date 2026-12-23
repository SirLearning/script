#!/usr/bin/env python3
"""Synthetic mathematical and contract tests for lr24_oob_score.py.

No run files, genotypes, genotype-derived data, or ChromoPainter calls are used.
"""
import copy
import json
import math
import random
import unittest

from lr24_oob_score import (
    CELLS,
    MARGIN,
    N_PEOPLE,
    N_WINDOWS,
    score_oob,
)

WINDOWS = ("chr1A", "chr2A", "chr3A", "chr4A", "chr5A")
IDS = tuple(f"LR{i:02d}" for i in range(N_PEOPLE))
COUNTS = {window: 1000 * (index + 1) for index, window in enumerate(WINDOWS)}
TOP = (1000.0, 0.001)
SECOND = (1000.0, 0.01)
BOUNDARY = (10.0, 0.1)
COMPONENTS = {sample: f"C{index % 5}" for index, sample in enumerate(IDS)}


def make_cells(per_window, counts):
    """Build 100 synthetic records from normalized per-window surfaces."""
    records = []
    for window in WINDOWS:
        denominator = counts[window]
        for cell in CELLS:
            raw = per_window[window][cell]
            if isinstance(raw, (int, float)) and not isinstance(raw, bool):
                values = [float(raw)] * N_PEOPLE
            else:
                values = list(raw)
                if len(values) != N_PEOPLE:
                    raise AssertionError("synthetic recipient vector must have 24 values")
            records.append(
                {
                    "window": window,
                    "ne": cell[0],
                    "mu": cell[1],
                    "ids": list(IDS),
                    "logL": [value * float(denominator) for value in values],
                    "observed_snps": [denominator] * N_PEOPLE,
                }
            )
    return records


NAMED_CELLS = {"TOP": TOP, "SECOND": SECOND, "BOUNDARY": BOUNDARY}


def uniform_surface(default=-10.0, **overrides):
    surface = {cell: default for cell in CELLS}
    for name, value in overrides.items():
        if name not in NAMED_CELLS:
            raise KeyError(f"unknown synthetic cell alias: {name}")
        surface[NAMED_CELLS[name]] = value
    return surface


def per_window(surface):
    return {window: surface for window in WINDOWS}


def clean_surface():
    return uniform_surface(TOP=-1.0, SECOND=-2.0)


def clean_report(cells=None, component_05=None):
    cells = make_cells(per_window(clean_surface()), COUNTS) if cells is None else cells
    component_05 = dict(COMPONENTS) if component_05 is None else component_05
    return score_oob(cells, component_05)


class SyntheticScoringTests(unittest.TestCase):
    def test_valid_surface_ranking_weights_and_all_delete_controls(self):
        cells = make_cells(per_window(clean_surface()), COUNTS)
        component_05 = dict(COMPONENTS)
        cells_before = copy.deepcopy(cells)
        components_before = dict(component_05)

        report = score_oob(cells, component_05)

        self.assertEqual(cells, cells_before)
        self.assertEqual(component_05, components_before)
        self.assertTrue(report["accepted"])
        self.assertEqual(report["failure_reasons"], [])
        self.assertEqual(report["contract"]["likelihoods"], 5 * 24 * 20)
        self.assertEqual(report["window_observed_snps"], COUNTS)
        self.assertEqual(len(report["ranking"]), 20)
        self.assertEqual(
            [row["rank"] for row in report["ranking"]], list(range(1, 21))
        )
        scores = [row["score"] for row in report["ranking"]]
        self.assertEqual(scores, sorted(scores, reverse=True))
        top_score = scores[0]
        for row in report["ranking"]:
            self.assertAlmostEqual(
                row["difference_from_top"], top_score - row["score"], places=12
            )

        winner = report["winner"]
        self.assertEqual((winner["ne"], winner["mu"]), TOP)
        self.assertAlmostEqual(winner["score"], -1.0, places=12)
        self.assertAlmostEqual(winner["gap_to_second"], 1.0, places=12)
        self.assertFalse(winner["boundary"])
        self.assertTrue(winner["unique"])
        self.assertTrue(winner["accepted"])
        self.assertEqual(report["ranking"][0]["difference_from_top"], 0.0)
        self.assertAlmostEqual(report["ranking"][1]["difference_from_top"], 1.0, places=12)

        self.assertEqual(report["component_count"], 5)
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 5)
        self.assertEqual(report["leave_one_window"]["total"], 5)
        self.assertTrue(report["leave_one_window"]["pass"])
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 24)
        self.assertEqual(report["leave_one_recipient"]["total"], 24)
        self.assertTrue(report["leave_one_recipient"]["pass"])
        self.assertEqual(report["leave_one_component"]["same_unique_winner"], 5)
        self.assertEqual(report["leave_one_component"]["total"], 5)
        self.assertFalse(report["leave_one_component"]["gate_applied"])

        self.assertEqual(
            [row["omitted_window"] for row in report["leave_one_window"]["controls"]],
            list(WINDOWS),
        )
        self.assertEqual(
            [row["omitted_recipient"] for row in report["leave_one_recipient"]["controls"]],
            list(IDS),
        )
        self.assertEqual(
            [row["omitted_component"] for row in report["leave_one_component"]["controls"]],
            ["C0", "C1", "C2", "C3", "C4"],
        )
        for group in ("leave_one_window", "leave_one_recipient", "leave_one_component"):
            for control in report[group]["controls"]:
                self.assertTrue(control["same_unique_winner"])
                self.assertIsNotNone(control["winner"])
                self.assertIsNotNone(control["gap"])

        json.dumps(report, allow_nan=False)

    def test_scalar_window_denominator_and_input_order_independence(self):
        cells = make_cells(per_window(clean_surface()), COUNTS)
        for record in cells:
            record["observed_snps"] = COUNTS[record["window"]]

        report = clean_report(cells=cells)
        self.assertTrue(report["accepted"])
        self.assertEqual(report["window_observed_snps"], COUNTS)

        shuffled = list(cells)
        random.Random(20261219).shuffle(shuffled)
        self.assertEqual(score_oob(shuffled, COMPONENTS), report)

    def test_per_person_denominator_and_equal_window_weighting(self):
        # Each window has a different SNP denominator.  Cell TOP has normalized
        # scores -1,...,-5 in this window order.  Equal window weighting gives
        # -3.0; a SNP-count-weighted pool would give -3.6667.
        per = {}
        for index, window in enumerate(WINDOWS):
            surface = uniform_surface(-20.0)
            surface[TOP] = -1.0 - index
            surface[SECOND] = -10.0
            per[window] = surface
        report = clean_report(cells=make_cells(per, COUNTS))
        self.assertTrue(report["accepted"])
        self.assertAlmostEqual(report["winner"]["score"], -3.0, places=12)
        self.assertEqual(report["window_observed_snps"], COUNTS)
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 5)
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 24)

    def test_margin_is_strict_at_exact_001(self):
        counts = {window: 1000 for window in WINDOWS}
        surface = uniform_surface(TOP=0.001, SECOND=0.0)
        report = clean_report(
            cells=make_cells(per_window(surface), counts)
        )
        winner = report["winner"]
        self.assertTrue(winner["unique"])
        self.assertFalse(winner["boundary"])
        self.assertEqual(winner["gap_to_second"], MARGIN)
        self.assertIn("near_tie", winner["failure_reasons"])
        self.assertFalse(winner["accepted"])
        self.assertFalse(report["accepted"])

    def test_boundary_winner_is_rejected(self):
        surface = uniform_surface(BOUNDARY=1.0, SECOND=-1.0)
        report = clean_report(cells=make_cells(per_window(surface), COUNTS))
        self.assertTrue(report["winner"]["unique"])
        self.assertTrue(report["winner"]["boundary"])
        self.assertGreater(report["winner"]["gap_to_second"], MARGIN)
        self.assertIn("boundary", report["winner"]["failure_reasons"])
        self.assertFalse(report["accepted"])

    def test_top_tie_is_not_unique(self):
        surface = uniform_surface(TOP=1.0, SECOND=1.0)
        report = clean_report(cells=make_cells(per_window(surface), COUNTS))
        self.assertFalse(report["winner"]["unique"])
        self.assertEqual(report["winner"]["gap_to_second"], 0.0)
        self.assertIn("not_unique", report["winner"]["failure_reasons"])
        self.assertIn("near_tie", report["winner"]["failure_reasons"])
        self.assertFalse(report["accepted"])

    def test_leave_one_window_threshold(self):
        # C is supported by two windows and D by three.  C wins overall, but
        # removing either C window makes D win; removing each D window retains
        # C.  Thus only 3/5 deletions retain the full winner.
        per = {}
        for index, window in enumerate(WINDOWS):
            surface = uniform_surface(-20.0)
            if index < 2:
                surface[TOP] = -8.0
                surface[SECOND] = -10.0
            else:
                surface[TOP] = -10.0
                surface[SECOND] = -9.0
            per[window] = surface
        report = clean_report(cells=make_cells(per, COUNTS))
        self.assertTrue(report["winner"]["accepted"])
        self.assertAlmostEqual(report["winner"]["score"], -9.2, places=12)
        self.assertAlmostEqual(report["winner"]["gap_to_second"], 0.2, places=12)
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 24)
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 3)
        self.assertFalse(report["leave_one_window"]["pass"])
        self.assertIn("leave_window_below_4_of_5", report["failure_reasons"])
        self.assertFalse(report["accepted"])
        for control in report["leave_one_window"]["controls"][:2]:
            self.assertFalse(control["same_unique_winner"])
            self.assertIn("different_winner", control["failure_reasons"])
            self.assertEqual(
                (control["winner"]["ne"], control["winner"]["mu"]), SECOND
            )
        for control in report["leave_one_window"]["controls"][2:]:
            self.assertTrue(control["same_unique_winner"])

    def test_leave_one_recipient_threshold_and_equal_recipient_weighting(self):
        # Five recipients strongly prefer C; 19 mildly prefer D.  C wins, but
        # deleting any of the five critical recipients makes D win.  Only
        # 19/24 = 79.17% of recipient deletions retain the winner.
        per = {}
        for window in WINDOWS:
            surface = uniform_surface(-20.0)
            surface[TOP] = [-6.0 if index < 5 else -10.0 for index in range(N_PEOPLE)]
            surface[SECOND] = [-10.0 if index < 5 else -9.0 for index in range(N_PEOPLE)]
            per[window] = surface
        report = clean_report(cells=make_cells(per, COUNTS))
        self.assertTrue(report["winner"]["accepted"])
        expected_top = (5 * -6.0 + 19 * -10.0) / 24
        expected_second = (5 * -10.0 + 19 * -9.0) / 24
        self.assertAlmostEqual(report["winner"]["score"], expected_top, places=12)
        self.assertAlmostEqual(
            report["winner"]["gap_to_second"], expected_top - expected_second, places=12
        )
        self.assertTrue(report["leave_one_window"]["pass"])
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 5)
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 19)
        self.assertAlmostEqual(
            report["leave_one_recipient"]["fraction"], 19 / 24, places=12
        )
        self.assertFalse(report["leave_one_recipient"]["pass"])
        self.assertIn("leave_recipient_below_80_percent", report["failure_reasons"])
        self.assertFalse(report["accepted"])
        for control in report["leave_one_recipient"]["controls"][:5]:
            self.assertFalse(control["same_unique_winner"])
            self.assertEqual(
                (control["winner"]["ne"], control["winner"]["mu"]), SECOND
            )
        for control in report["leave_one_recipient"]["controls"][5:]:
            self.assertTrue(control["same_unique_winner"])

    def test_component_leaveout_is_reported_but_not_gated(self):
        critical = set(IDS[:4])
        component_05 = {}
        for index, sample in enumerate(IDS):
            if sample in critical:
                component_05[sample] = "C_CRIT"
            else:
                component_05[sample] = f"C{(index - 4) // 5}"
        per_window_data = {}
        for window in WINDOWS:
            surface = uniform_surface(-20.0)
            surface[TOP] = [0.0 if index < 4 else -10.0 for index in range(N_PEOPLE)]
            surface[SECOND] = [-10.0 if index < 4 else -9.0 for index in range(N_PEOPLE)]
            per_window_data[window] = surface
        report = clean_report(
            cells=make_cells(per_window_data, COUNTS),
            component_05=component_05,
        )
        self.assertEqual(report["component_count"], 5)
        self.assertTrue(report["winner"]["accepted"])
        self.assertTrue(report["leave_one_window"]["pass"])
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 5)
        self.assertTrue(report["leave_one_recipient"]["pass"])
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 24)
        self.assertEqual(report["leave_one_component"]["same_unique_winner"], 4)
        self.assertFalse(report["leave_one_component"]["gate_applied"])
        self.assertTrue(report["accepted"])
        self.assertEqual(report["failure_reasons"], [])

        omitted = {
            control["omitted_component"]: control
            for control in report["leave_one_component"]["controls"]
        }
        self.assertFalse(omitted["C_CRIT"]["same_unique_winner"])
        self.assertEqual(
            (omitted["C_CRIT"]["winner"]["ne"], omitted["C_CRIT"]["winner"]["mu"]),
            SECOND,
        )
        self.assertIn("different_winner", omitted["C_CRIT"]["failure_reasons"])
        for label in ("C0", "C1", "C2", "C3"):
            self.assertTrue(omitted[label]["same_unique_winner"])

    def test_fewer_than_five_components_is_reported_not_raised(self):
        component_05 = {sample: f"C{index % 4}" for index, sample in enumerate(IDS)}
        report = clean_report(component_05=component_05)
        self.assertEqual(report["component_count"], 4)
        self.assertFalse(report["component_floor_pass"])
        self.assertFalse(report["accepted"])
        self.assertIn("fewer_than_five_components", report["failure_reasons"])
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 5)
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 24)
        self.assertEqual(len(report["ranking"]), 20)


class ContractRejectionTests(unittest.TestCase):
    def setUp(self):
        self.cells = make_cells(per_window(clean_surface()), COUNTS)
        self.components = dict(COMPONENTS)

    def assert_rejected(self, mutate, fragment):
        cells = copy.deepcopy(self.cells)
        components = copy.deepcopy(self.components)
        mutate(cells, components)
        with self.assertRaisesRegex(ValueError, fragment):
            score_oob(cells, components)

    def test_all_24_ids_must_be_present_unique_and_ordered(self):
        self.assert_rejected(
            lambda cells, _: cells[0]["ids"].pop(), "exactly 24 IDs"
        )
        self.assert_rejected(
            lambda cells, _: cells[0]["ids"].__setitem__(1, cells[0]["ids"][0]),
            "duplicate IDs",
        )
        self.assert_rejected(
            lambda cells, _: cells[0]["ids"].reverse(), "same ID order"
        )

    def test_all_likelihoods_must_be_finite(self):
        self.assert_rejected(
            lambda cells, _: cells[0]["logL"].__setitem__(0, math.nan),
            "must be finite",
        )
        self.assert_rejected(
            lambda cells, _: cells[0]["logL"].__setitem__(0, math.inf),
            "must be finite",
        )
        self.assert_rejected(
            lambda cells, _: cells[0]["logL"].pop(), "exactly 24 log likelihoods"
        )

    def test_cells_must_be_unique_frozen_5x20(self):
        self.assert_rejected(
            lambda cells, _: cells.__setitem__(1, copy.deepcopy(cells[0])),
            "duplicate cell record",
        )
        self.assert_rejected(
            lambda cells, _: cells[0].__setitem__("ne", 1.0),
            "frozen 20",
        )
        self.assert_rejected(
            lambda cells, _: cells.pop(), "exactly 100 records"
        )
        # Create a sixth window while keeping record keys unique.
        self.cells[0]["window"] = "chr6A"
        with self.assertRaisesRegex(ValueError, "exactly 5 unique windows"):
            score_oob(self.cells, self.components)

    def test_observed_snps_must_be_positive_integer_and_invariant_per_window(self):
        self.assert_rejected(
            lambda cells, _: cells[0].__setitem__(
                "observed_snps", [COUNTS[WINDOWS[0]] + 1] * N_PEOPLE
            ),
            "must be identical",
        )
        self.assert_rejected(
            lambda cells, _: cells[0]["observed_snps"].__setitem__(
                1, COUNTS[WINDOWS[0]] + 1
            ),
            "constant across the 24 IDs",
        )
        self.assert_rejected(
            lambda cells, _: cells[0].__setitem__(
                "observed_snps", [10.5] * N_PEOPLE
            ),
            "positive integer",
        )
        self.assert_rejected(
            lambda cells, _: cells[0]["observed_snps"].__setitem__(0, 0),
            "positive integer",
        )

    def test_component_map_must_exactly_match_24_ids(self):
        def drop(cells, components):
            del components[IDS[0]]

        def extra(cells, components):
            components["UNKNOWN"] = "C0"

        self.assert_rejected(drop, "exactly the 24 sample IDs")
        self.assert_rejected(extra, "exactly the 24 sample IDs")
        self.assert_rejected(
            lambda cells, components: components.__setitem__(IDS[0], ""),
            "non-empty strings",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
