#!/usr/bin/env python3
"""Tests for the LR24-only OOB input builder.

The real checks read only the 15 exposed 53run training windows and the legacy
chr1 OOB bases.  No test writes files, invokes CP/implementations, or reads
protected/chr6-7 genotypes.
"""
from __future__ import annotations

import unittest

import lr24_oob_inputs as oob


class SyntheticRules(unittest.TestCase):
    def test_mac2_requires_minor_count_two_of_twenty_four(self) -> None:
        alt_counts = (0, 1, 2, 3, 22, 23, 24)
        sequences = [
            "".join("1" if j < count else "0" for count in alt_counts)
            for j in range(24)
        ]
        self.assertEqual(oob.mac2_keep(sequences), [2, 3, 4])

    def test_mac2_rejects_nonbinary_or_wrong_donor_count(self) -> None:
        with self.assertRaises(ValueError):
            oob.mac2_keep(["0" * 4] * 23)
        with self.assertRaises(ValueError):
            oob.mac2_keep(["0" * 4] * 23 + ["2" * 4])

    def test_donor_sequences_are_located_by_true_id_not_row_order(self) -> None:
        donor_ids = [f"D{i:02d}" for i in range(24)]
        sequences = {
            "D00": "0000",
            "D01": "0001",
            "D02": "0010",
            "D03": "0011",
            "D04": "0100",
            "D05": "0101",
        }
        defaults = "0" * 4
        phase_ids = list(reversed(donor_ids))
        phase_sequences = [sequences.get(iid, defaults) for iid in phase_ids]
        self.assertEqual(
            oob.resolve_donor_sequences(phase_ids, phase_sequences, donor_ids),
            [sequences.get(iid, defaults) for iid in donor_ids],
        )

    def test_map_interpolation_rejects_extrapolation(self) -> None:
        self.assertEqual(
            oob.interpolate_map_positions([50, 150, 200], [0, 100, 200], [0.0, 0.1, 0.1]),
            [0.05, 0.1, 0.1],
        )
        with self.assertRaises(ValueError):
            oob.interpolate_map_positions([101], [0, 100], [0.0, 0.1])
        self.assertEqual(
            oob.cumulative_from_rates([0, 100], [0.0, 0.0]),
            [0.0, 1e-13],
        )

    def test_legacy_rate_rendering_and_floor(self) -> None:
        full, legacy = oob.recompute_rates([100, 200, 300], [0.0, 0.01, 0.010000001])
        self.assertAlmostEqual(full[0], 1e-6)
        self.assertEqual(legacy[0], float(f"{1e-6:.12g}"))
        self.assertEqual(legacy[-1], 0.0)
        with self.assertRaises(ValueError):
            oob.recompute_rates([1, 2], [0.0, 0.01, 0.02])

    def test_gate_failure_is_reported(self) -> None:
        metrics = oob.gate_metrics(list(range(99)), [i * 0.04 for i in range(99)], list(range(99)))
        self.assertFalse(metrics["gate_pass"])
        self.assertFalse(metrics["gates"]["count"])

    def test_argv_template_is_all_vs_all_and_has_no_directional_target_file(self) -> None:
        argv = oob.output_argv_template()["argv"]
        joined = " ".join(argv)
        self.assertEqual(argv[argv.index("-a") + 1 : argv.index("-a") + 3], ["0", "0"])
        self.assertIn("-i 0", joined)
        self.assertIn("-g {window_dir}/donors.phase", joined)
        self.assertIn("-t {window_dir}/donors.ids", joined)
        self.assertIn("-r {window_dir}/donors.rec", joined)
        self.assertNotIn("-f", argv)


class RealTrainingWindows(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        freeze, _ = oob.validate_static_sources()
        cls.builds = {ch: oob.build_window(ch, freeze) for ch in oob.WINDOWS}
        cls.freeze = freeze

    def test_all_fifteen_windows_are_available_with_24_donors(self) -> None:
        self.assertEqual(set(self.builds), set(oob.WINDOWS))
        self.assertEqual(len(self.builds), 15)
        self.assertEqual(
            {sg: len([ch for ch in self.builds if ch.endswith(sg)]) for sg in "ABD"},
            {"A": 5, "B": 5, "D": 5},
        )
        for ch, build in self.builds.items():
            summary = build["summary"]
            self.assertEqual(summary["status"], "available", ch)
            self.assertTrue(summary["gate_pass"], ch)
            self.assertEqual(summary["donor_count"], 24, ch)
            self.assertEqual(summary["excluded_tuning_recipient_count"], 11, ch)
            self.assertEqual(summary["counts"]["input_MAC1"], len(build["positions"]), ch)
            self.assertEqual(build["artifacts"]["markers.tsv"].splitlines()[0], b"chrom\tpos\tid\tref\talt", ch)
            self.assertEqual(
                build["artifacts"]["donors.ids"].decode().count("\n"), 24, ch
            )

    def test_first_three_match_legacy_oob_bytes(self) -> None:
        consistency = oob.first3_consistency(self.builds)
        self.assertTrue(consistency["all_consistent"])
        for item in consistency["windows"]:
            self.assertEqual(item["differences"], [])
            self.assertTrue(item["all_files_equal"])
            for name in oob.LEGACY_FILES:
                self.assertTrue(item["legacy_files"][name]["equal"], (item["chromosome"], name))

    def test_first_three_have_no_tuning_recipients(self) -> None:
        for ch in oob.FIRST3:
            build = self.builds[ch]
            tune = set(build["tune_ids"])
            out_ids = {
                line.split("\t")[0]
                for line in build["artifacts"]["donors.ids"].decode().splitlines()
            }
            self.assertEqual(len(tune), 11)
            self.assertTrue(tune.isdisjoint(build["donor_ids"]))
            self.assertFalse(tune.intersection(out_ids))

    def test_grouping_and_chromosome_partition(self) -> None:
        groups = oob.build_groups(self.builds)
        self.assertEqual([g["window_count"] for g in groups], [5, 5, 5])
        self.assertEqual([g["available"] for g in groups], [5, 5, 5])
        by_chrom = oob.build_by_chromosome(self.builds)
        self.assertEqual(len(by_chrom), 5)
        self.assertEqual(sum(row["available"] for row in by_chrom), 15)

    def test_all_windows_recompute_from_51run_maps(self) -> None:
        for ch, build in self.builds.items():
            self.assertEqual(
                build["summary"]["rate_source"]["map"], str(oob._map_path(ch)), ch
            )
            self.assertEqual(build["summary"]["rate_source"]["extrapolation"], "forbidden")


if __name__ == "__main__":
    unittest.main(verbosity=2)
