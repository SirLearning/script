#!/usr/bin/env python3
"""Unit and read-only contract tests for the MAC2/MAC1 IBD spike planner."""

from __future__ import annotations

import contextlib
import io
import json
import resource
import signal
import subprocess
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import lr24_ibd_spike as spike


class IntervalAndMetricTests(unittest.TestCase):
    def test_merge_duplicates_adjacent_and_zero_length(self) -> None:
        merged = spike.merge_intervals(
            [(0, 2), (0, 2), (1, 3), (3, 5), (5, 5), (-1, 0)]
        )
        self.assertEqual(merged, ((-1.0, 5.0),))
        self.assertAlmostEqual(spike.union_length(merged), 6.0)

    def test_clip_truncated_and_empty(self) -> None:
        intervals = [(-2, 1), (2, 5), (5, 8)]
        self.assertEqual(
            spike.clip_intervals(intervals, 0, 4),
            ((0.0, 1.0), (2.0, 4.0)),
        )
        self.assertEqual(spike.clip_intervals([], 0, 4), ())
        self.assertEqual(spike.clip_intervals(intervals, 4, 4), ())
        self.assertAlmostEqual(spike.covered_cm(intervals, 0, 4), 3.0)

    def test_boundaries_are_half_open_for_zero_coverage(self) -> None:
        self.assertEqual(spike.covered_cm([(0, 2)], 2, 4), 0.0)
        self.assertEqual(spike.covered_cm([(2, 4)], 0, 2), 0.0)
        self.assertEqual(
            spike.intersect_intervals([(0, 2), (2, 4)], [(2, 3)]),
            ((2.0, 3.0),),
        )

    def test_overhang_beyond_both_ends(self) -> None:
        left, right, both = spike.target_boundary_overhang(
            [(-1, 1), (3, 5)], 0, 4
        )
        self.assertAlmostEqual(left, 1.0)
        self.assertAlmostEqual(right, 1.0)
        self.assertTrue(both)
        self.assertEqual(
            spike.target_boundary_overhang([(0, 1), (3, 4)], 0, 4),
            (0.0, 0.0, False),
        )
        self.assertEqual(
            spike.target_boundary_overhang([], 0, 4),
            (0.0, 0.0, False),
        )

    def test_pair_metrics_exact_half_and_new_detection(self) -> None:
        metrics = spike.pair_metrics([], [(0, 2)], 0, 4, 3)
        self.assertAlmostEqual(metrics["positive_covered_cm"], 2.0)
        self.assertAlmostEqual(metrics["positive_fraction"], 0.5)
        self.assertTrue(metrics["positive_ge50"])
        self.assertTrue(metrics["new_hit"])
        self.assertTrue(metrics["new_ge50"])
        self.assertAlmostEqual(metrics["added_cm"], 2.0)
        self.assertFalse(metrics["no_genotype_change"])

    def test_pair_metrics_original_background_and_added(self) -> None:
        metrics = spike.pair_metrics([(0, 2)], [(1, 3)], 0, 4, 10)
        self.assertAlmostEqual(metrics["original_fraction"], 0.5)
        self.assertAlmostEqual(metrics["positive_fraction"], 0.5)
        self.assertTrue(metrics["original_ge50"])
        self.assertTrue(metrics["positive_ge50"])
        self.assertFalse(metrics["new_ge50"])
        self.assertAlmostEqual(metrics["added_cm"], 1.0)

    def test_pair_metrics_empty_and_zero_effect(self) -> None:
        metrics = spike.pair_metrics([], [], 0, 4, 0)
        self.assertFalse(metrics["positive_hit"])
        self.assertFalse(metrics["positive_ge50"])
        self.assertFalse(metrics["positive_both_end_overrun"])
        self.assertTrue(metrics["no_genotype_change"])
        self.assertEqual(metrics["added_cm"], 0.0)

    def test_non_target_gains_losses_and_empty(self) -> None:
        empty = spike.CallSet({}, 0, 0, 0, 0, 0)
        original = spike.CallSet({("A", "C"): ((0.0, 1.0),)}, 1, 0, 0, 0, 0)
        positive = spike.CallSet({("A", "D"): ((0.0, 2.0),)}, 1, 0, 0, 0, 0)
        result = spike.non_target_metrics(
            original,
            positive,
            [("A", "B"), ("C", "D")],
            ["A", "B", "C", "D"],
        )
        self.assertEqual(result["pairs_total"], 4)
        self.assertEqual(result["changed_pairs"], 2)
        self.assertEqual(result["gained_pairs"], 1)
        self.assertEqual(result["lost_pairs"], 1)
        self.assertAlmostEqual(result["added_cm"], 2.0)
        self.assertAlmostEqual(result["lost_cm"], 1.0)
        self.assertEqual(len(result["changed_rows"]), 2)

        zero = spike.non_target_metrics(
            empty,
            empty,
            [("A", "B"), ("C", "D")],
            ["A", "B", "C", "D"],
        )
        self.assertEqual(zero["pairs_total"], 4)
        self.assertEqual(zero["changed_pairs"], 0)
        self.assertEqual(zero["added_cm"], 0.0)
        self.assertEqual(zero["changed_rows"], [])

    def test_actual_non_target_pair_total_is_264(self) -> None:
        empty = spike.CallSet({}, 0, 0, 0, 0, 0)
        result = spike.non_target_metrics(
            empty,
            empty,
            [p.key for p in spike.load_inputs().pairs],
            spike.load_inputs().donor_ids,
        )
        self.assertEqual(result["pairs_total"], 264)


class CallerParsingTests(unittest.TestCase):
    def setUp(self) -> None:
        self.map = spike.GeneticMap(
            "chr1A", ((0, 0.0), (10, 1.0), (20, 2.0))
        )
        self.ids = ("A", "B", "C")
        self.positions = (0, 10, 20)

    def test_hap_joint_rows_fold_and_self_removed(self) -> None:
        lines = [
            "A 1 B 1 chr1A 0 10 1.0\n",
            "A 1 B 2 chr1A 0 10 1.0\n",
            "A 2 B 1 chr1A 0 10 1.0\n",
            "A 2 B 2 chr1A 0 10 1.0\n",
            "A 1 A 2 chr1A 0 10 1.0\n",
        ]
        result = spike.parse_call_lines(
            lines,
            "hap_ibd",
            "chr1A",
            self.ids,
            self.map,
            valid_positions=self.positions,
            hbd_lines_excluded=3,
        )
        self.assertEqual(result.intervals, {("A", "B"): ((0.0, 1.0),)})
        self.assertEqual(result.raw_lines, 5)
        self.assertEqual(result.self_removed, 1)
        self.assertEqual(result.folded_duplicate_rows, 3)
        self.assertEqual(result.distinct_pair_segments, 1)
        self.assertEqual(result.hbd_lines_excluded, 3)

    def test_ibdseq_fields_are_lod_not_cm(self) -> None:
        lines = ["A 0 B 0 chr1A 0 10 99.0\n"]
        result = spike.parse_call_lines(
            lines,
            "ibdseq",
            "chr1A",
            self.ids,
            self.map,
            valid_positions=self.positions,
        )
        self.assertEqual(result.intervals, {("A", "B"): ((0.0, 1.0),)})
        self.assertEqual(result.folded_duplicate_rows, 0)

    def test_empty_call_set(self) -> None:
        result = spike.parse_call_lines(
            [],
            "hap_ibd",
            "chr1A",
            self.ids,
            self.map,
            valid_positions=self.positions,
        )
        self.assertEqual(result.intervals, {})
        self.assertEqual(result.raw_lines, 0)
        self.assertEqual(result.self_removed, 0)
        self.assertEqual(result.folded_duplicate_rows, 0)

    def test_duplicate_identical_rows_union_once(self) -> None:
        lines = [
            "A 0 B 0 chr1A 0 10 99\n",
            "A 0 B 0 chr1A 0 10 99\n",
        ]
        result = spike.parse_call_lines(
            lines,
            "ibdseq",
            "chr1A",
            self.ids,
            self.map,
            valid_positions=self.positions,
        )
        self.assertEqual(result.intervals, {("A", "B"): ((0.0, 1.0),)})
        self.assertAlmostEqual(
            spike.union_length(result.intervals[("A", "B")]), 1.0
        )

    def test_hap_cm_mismatch_rejected(self) -> None:
        with self.assertRaises(ValueError):
            spike.parse_call_lines(
                ["A 1 B 1 chr1A 0 10 2.0\n"],
                "hap_ibd",
                "chr1A",
                self.ids,
                self.map,
                valid_positions=self.positions,
            )

    def test_bad_hap_fields_rejected(self) -> None:
        with self.assertRaises(ValueError):
            spike.parse_call_lines(
                ["A 1 B 1 chr1A 0 10 1.0\n"],
                "ibdseq",
                "chr1A",
                self.ids,
                self.map,
                valid_positions=self.positions,
            )


class SyntheticVcfAndCopyTests(unittest.TestCase):
    def test_vcf_rows_are_only_homozygous(self) -> None:
        markers = (
            spike.Marker("chr1A", 100, "m1", "A", "G"),
            spike.Marker("chr1A", 200, "m2", "C", "T"),
        )
        base = spike.BaseData(
            "chr1A", "r92_mac2", markers, ("S", "R"), ("01", "10")
        )
        unphased = list(spike.vcf_lines(base, base.sequences, False))
        phased = list(spike.vcf_lines(base, base.sequences, True))
        self.assertEqual(len(unphased), 2 + 5)
        self.assertTrue(all(line.startswith("##") for line in unphased[:4]))
        self.assertTrue(unphased[4].startswith("#CHROM\t"))
        self.assertEqual(unphased[4].rstrip("\n").split("\t")[-2:], ["S", "R"])
        for line in unphased[5:]:
            gts = line.rstrip("\n").split("\t")[9:]
            self.assertTrue(set(gts) <= {"0/0", "1/1"})
        for line in phased[5:]:
            gts = line.rstrip("\n").split("\t")[9:]
            self.assertTrue(set(gts) <= {"0|0", "1|1"})
        self.assertTrue(phased[5].startswith("chr1A\t100\tm1\tA\tG\t.\t.\t.\tGT\t"))

    def test_copy_is_inclusive_and_does_not_change_outside(self) -> None:
        markers = (
            spike.Marker("chr1A", 10, "m1", "A", "G"),
            spike.Marker("chr1A", 20, "m2", "C", "T"),
            spike.Marker("chr1A", 30, "m3", "G", "A"),
        )
        base = spike.BaseData(
            "chr1A", "r92_mac2", markers, ("S", "R"), ("000", "111")
        )
        target = spike.Target("chr1A", 10, 20, 0.0, 1.0)
        pair = spike.Pair("test", "S", "R")
        edited, changed = spike.copy_sequences(base, target, [pair])
        self.assertEqual(edited[1], "001")
        self.assertEqual(edited[0], "000")
        self.assertEqual(edited[1][2], base.sequences[1][2])
        self.assertEqual(changed[pair.key], 2)

    def test_copy_zero_change_pair(self) -> None:
        markers = (
            spike.Marker("chr1A", 10, "m1", "A", "G"),
            spike.Marker("chr1A", 20, "m2", "C", "T"),
        )
        base = spike.BaseData(
            "chr1A", "r92_mac2", markers, ("S", "R"), ("01", "01")
        )
        target = spike.Target("chr1A", 10, 20, 0.0, 1.0)
        edited, changed = spike.copy_sequences(
            base, target, [spike.Pair("test", "S", "R")]
        )
        self.assertEqual(edited, base.sequences)
        self.assertEqual(changed[("R", "S")], 0)


class ActualInputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.inputs = spike.load_inputs()
        cls.specs = spike.build_run_specs(cls.inputs)

    def test_roster_pairs_and_bases(self) -> None:
        self.assertEqual(len(self.inputs.donor_ids), 24)
        self.assertEqual(len(self.inputs.pairs), 12)
        membership = []
        for pair in self.inputs.pairs:
            membership.extend([pair.source, pair.recipient])
        self.assertEqual(len(membership), 24)
        self.assertEqual(set(membership), set(self.inputs.donor_ids))
        self.assertEqual(
            len(self.inputs.bases[("chr1A", "r92_mac2")].markers), 7276
        )
        self.assertEqual(
            len(self.inputs.bases[("chr1A", "original_mac1")].markers), 12843
        )

    def test_shared_targets_and_maps(self) -> None:
        for chrom in spike.CHROMS:
            target = self.inputs.targets[chrom]
            self.assertEqual(
                (target.start_bp, target.end_bp), spike.TARGET_BP[chrom]
            )
            self.assertAlmostEqual(
                target.span_cm, spike.TARGET_EXPECTED_SPAN_CM[chrom], places=9
            )
            self.assertEqual(self.inputs.maps[chrom].chrom, chrom)
        self.assertEqual(
            len({(t.start_cm, t.end_cm) for t in self.inputs.targets.values()}), 3
        )

    def test_expected_processed_polymorphism(self) -> None:
        self.assertEqual(
            len(self.inputs.panels[("chr1A", "r92_mac2", "positive")].target_poly_positions),
            2323,
        )
        self.assertEqual(
            len(self.inputs.panels[("chr1D", "original_mac1", "positive")].target_poly_positions),
            638,
        )
        for chrom in spike.CHROMS:
            for label in spike.MARKER_BASES:
                for panel in spike.PANELS:
                    state = self.inputs.panels[(chrom, label, panel)]
                    self.assertEqual(
                        len(state.poly_positions),
                        spike.EXPECTED_POLYMORPHIC[(chrom, label, panel)],
                    )
                    self.assertEqual(
                        len(state.target_poly_positions),
                        spike.EXPECTED_TARGET_POLYMORPHIC[(chrom, label, panel)],
                    )

    def test_mac2_is_exact_subset_and_same_24(self) -> None:
        for chrom in spike.CHROMS:
            m2 = self.inputs.bases[(chrom, "r92_mac2")]
            m1 = self.inputs.bases[(chrom, "original_mac1")]
            self.assertEqual(m2.donor_ids, m1.donor_ids)
            by_pos = {m.pos: (i, m) for i, m in enumerate(m1.markers)}
            self.assertTrue(all(m.pos in by_pos for m in m2.markers))
            for j, marker in enumerate(m2.markers):
                i, other = by_pos[marker.pos]
                self.assertEqual(
                    (marker.ident, marker.ref, marker.alt),
                    (other.ident, other.ref, other.alt),
                )
                for donor_i in range(24):
                    self.assertEqual(
                        m2.sequences[donor_i][j], m1.sequences[donor_i][i]
                    )

    def test_copy_changes_only_inside_target_and_zero_pair_is_reported(self) -> None:
        for chrom in spike.CHROMS:
            for label in spike.MARKER_BASES:
                base = self.inputs.bases[(chrom, label)]
                target = self.inputs.targets[chrom]
                positive = self.inputs.panels[(chrom, label, "positive")].sequences
                for pos_i, marker in enumerate(base.markers):
                    if not (target.start_bp <= marker.pos <= target.end_bp):
                        for donor_i in range(24):
                            self.assertEqual(
                                positive[donor_i][pos_i], base.sequences[donor_i][pos_i]
                            )
        zero = [
            (chrom, label, p.source, p.recipient)
            for chrom in spike.CHROMS
            for label in spike.MARKER_BASES
            for p in self.inputs.pairs
            if self.inputs.changed_sites[(chrom, label, p.key)] == 0
        ]
        self.assertEqual(
            zero,
            [("chr1A", "r92_mac2", "SAMEA10944075", "SAMEA10944077")],
        )

    def test_exactly_24_runs_with_frozen_commands(self) -> None:
        self.assertEqual(len(self.specs), 24)
        seen = set()
        for spec in self.specs:
            self.assertNotIn(spec.run_id, seen)
            seen.add(spec.run_id)
            args = list(spec.command)
            self.assertIn("nthreads=2", args)
            for flag in spike.JVM_RESOURCE_FLAGS:
                self.assertIn(flag, args)
            self.assertEqual(spec.caller in ("hap_ibd", "ibdseq"), True)
            if spec.caller == "hap_ibd":
                self.assertTrue(any(a.startswith("map=") for a in args))
                for bad in ("min-seed=", "max-gap=", "min-extend=", "min-output=", "min-markers=", "min-mac="):
                    self.assertFalse(any(a.startswith(bad) for a in args))
            else:
                self.assertFalse(any(a.startswith("map=") for a in args))
                for bad in ("minalleles=", "ibdlod=", "ibdtrim=", "errormax=", "errorprop=", "r2window=", "r2max="):
                    self.assertFalse(any(a.startswith(bad) for a in args))
        self.assertEqual(
            {s.caller for s in self.specs}, {"hap_ibd", "ibdseq"}
        )
        self.assertEqual(
            {s.panel for s in self.specs}, {"original", "positive"}
        )
        self.assertEqual(
            {s.marker_base for s in self.specs}, set(spike.MARKER_BASES)
        )

    def test_ld_filtered_is_excluded_and_ld_thinned_is_retained(self) -> None:
        old_dir = spike.IBD52 / "chr1A_official_v1"
        panel = self.inputs.panels[("chr1A", "original_mac1", "original")]
        base = self.inputs.bases[("chr1A", "original_mac1")]
        stats = spike._marker_stats_for_ibdseq(
            panel, base, old_dir / "donor24_uw.log", old_dir / "donor24_uw.r2.filtered"
        )
        log = spike._parse_log_marker_counts(old_dir / "donor24_uw.log")
        self.assertEqual(log["ld_thinned"], 614)
        self.assertEqual(stats["ld_removed_total"], 12229)
        self.assertEqual(stats["ld_retained_total"], 614)
        self.assertEqual(stats["ld_removed_target"], 3280)
        self.assertEqual(stats["ld_retained_target"], 169)
        self.assertEqual(stats["usable_target_markers"], 169)
        self.assertEqual(stats["caller_reported_minalleles"], 12843)
        self.assertEqual(stats["minalleles_removed_total"], 0)
        self.assertEqual(stats["minalleles_removed_target"], 0)
        self.assertEqual(stats["minalleles_filter_role"], spike.IBDSEQ_MIN_ALLELES_ROLE)
        self.assertEqual(stats["r2_filtered_file_role"], spike.IBDSEQ_R2_FILTERED_ROLE)
        self.assertEqual(stats["ld_thinned_log_role"], spike.IBDSEQ_LD_THINNED_ROLE)
        with (old_dir / "donor24_uw.r2.filtered").open() as handle:
            nonempty = sum(1 for line in handle if line.strip())
        self.assertEqual(nonempty, stats["ld_removed_total"])
        self.assertEqual(
            stats["ld_retained_total"],
            stats["polymorphic_sites"] - stats["ld_removed_total"],
        )

    def test_minalleles_counts_homozygous_single_alt_donor_as_two_copies(self) -> None:
        old_dir = spike.IBD52 / "chr1A_official_v1"
        base = self.inputs.bases[("chr1A", "original_mac1")]
        single_alt = sum(
            1
            for j in range(len(base.markers))
            if sum(seq[j] == "1" for seq in base.sequences) == 1
        )
        single_ref = sum(
            1
            for j in range(len(base.markers))
            if sum(seq[j] == "0" for seq in base.sequences) == 1
        )
        self.assertEqual(single_alt, 5543)
        self.assertEqual(single_ref, 24)
        log = spike._parse_log_marker_counts(old_dir / "donor24_uw.log")
        self.assertEqual(log["markers"], 12843)
        self.assertEqual(log["minalleles"], 12843)
        # r1206 counts allele copies, so one 1/1 donor already contributes two
        # minor copies and default minalleles=2 removes none of these sites.
        self.assertEqual(log["minalleles"], len(base.markers))

    def test_minalleles_filter_is_separate_from_ld_thinning_old_copy4(self) -> None:
        old_dir = spike.IBD52 / "chr1A_official_v1"
        panel = self.inputs.panels[("chr1A", "original_mac1", "positive")]
        base = self.inputs.bases[("chr1A", "original_mac1")]
        stats = spike._marker_stats_for_ibdseq(
            panel,
            base,
            old_dir / "donor24_copy4_uw.log",
            old_dir / "donor24_copy4_uw.r2.filtered",
        )
        log = spike._parse_log_marker_counts(old_dir / "donor24_copy4_uw.log")
        self.assertEqual(log["markers"], 12843)
        self.assertEqual(log["minalleles"], 12479)
        self.assertEqual(stats["minalleles_removed_total"], 364)
        self.assertEqual(stats["target_polymorphic_sites"], 3085)
        self.assertEqual(stats["minalleles_removed_target"], 364)
        self.assertEqual(stats["minalleles_filter_role"], spike.IBDSEQ_MIN_ALLELES_ROLE)
        self.assertEqual(stats["ld_removed_total"], 11959)
        self.assertEqual(stats["ld_retained_total"], 520)
        self.assertEqual(stats["ld_removed_target"], 3016)
        self.assertEqual(stats["ld_retained_target"], 69)
        self.assertEqual(stats["usable_target_markers"], 69)
        self.assertNotEqual(stats["minalleles_removed_total"], stats["ld_removed_total"])
        self.assertEqual(
            stats["minalleles_removed_total"],
            stats["caller_log_markers"] - stats["caller_reported_minalleles"],
        )

    def test_pre_call_verify_rechecks_all_roles(self) -> None:
        spec = next(s for s in self.specs if s.caller == "hap_ibd")
        old_vcf = spike.IBD52 / f"{spec.chrom}_official_v1/donor24.vcf.gz"
        probe = replace(spec, input_vcf=old_vcf)
        expected_input = spike.MAC1_VCF_EXPECTED_SHA256[spec.chrom]
        expected_runner = spike.sha256_file(Path(spike.__file__).resolve())
        verified = spike._pre_call_verify(probe, expected_input, expected_runner)
        self.assertEqual(
            set(verified), {"jar", "map", "input_vcf", "pair_plan", "runner"}
        )
        with mock.patch.object(spike, "verify_sha256", side_effect=lambda p, e, l: e) as verify:
            spike._pre_call_verify(probe, expected_input, expected_runner)
        self.assertEqual(
            [call.args[2] for call in verify.call_args_list],
            [
                "pre-call jar",
                "pre-call map",
                "pre-call input_vcf",
                "pre-call pair_plan",
                "pre-call runner",
            ],
        )
        with mock.patch.object(spike, "verify_sha256", side_effect=ValueError("SHA mismatch")):
            with self.assertRaises(ValueError):
                spike._pre_call_verify(probe, expected_input, expected_runner)

    def test_dry_payload_does_not_create_result_directory(self) -> None:
        before = spike.RESULT_ROOT.exists()
        payload = spike.dry_payload(self.inputs)
        after = spike.RESULT_ROOT.exists()
        self.assertEqual(before, after)
        self.assertFalse(payload["caller_invoked"])
        self.assertEqual(payload["run_count"], 24)
        self.assertEqual(len(payload["runs"]), 24)
        self.assertIn("zero_change_target_pairs", payload)
        limits = payload["resource_limits"]
        self.assertEqual(limits["threads"], 2)
        self.assertEqual(limits["call_timeout_seconds"], 900)
        self.assertEqual(limits["max_address_space_bytes"], 8 * 1024 ** 3)
        self.assertEqual(limits["max_rss_kb"], 8 * 1024 * 1024)
        self.assertEqual(limits["jvm_flags"], list(spike.JVM_RESOURCE_FLAGS))
        self.assertIn("-XX:CompressedClassSpaceSize=128m", limits["jvm_flags"])
        self.assertIn("-XX:ReservedCodeCacheSize=128m", limits["jvm_flags"])
        self.assertEqual(
            payload["ld_semantics"]["r2_filtered_file"],
            spike.IBDSEQ_R2_FILTERED_ROLE,
        )
        self.assertEqual(
            payload["ld_semantics"]["ld_thinned_log"],
            spike.IBDSEQ_LD_THINNED_ROLE,
        )
        self.assertEqual(
            payload["ld_semantics"]["minalleles_filter_role"],
            spike.IBDSEQ_MIN_ALLELES_ROLE,
        )
        self.assertEqual(payload["ld_semantics"]["minalleles_default"], 2)
        stats = payload["marker_stats"]
        self.assertEqual(stats["chr1A.original_mac1.original"]["minalleles_removed_total"], 0)
        self.assertEqual(stats["chr1A.original_mac1.positive"]["minalleles_removed_total"], 364)
        self.assertEqual(stats["chr1A.original_mac1.positive"]["minalleles_removed_target"], 364)
        self.assertEqual(stats["chr1A.r92_mac2.positive"]["minalleles_removed_total"], 174)
        self.assertEqual(stats["chr1D.original_mac1.positive"]["minalleles_removed_total"], 572)
        for key, row in stats.items():
            self.assertEqual(
                row["minalleles_removed_total"],
                row["input_sites"] - row["polymorphic_sites"],
            )
            self.assertEqual(
                row["minalleles_removed_target"],
                row["target_sites"] - row["target_polymorphic_sites"],
            )
            if key.endswith(".positive"):
                self.assertEqual(
                    row["minalleles_removed_total"],
                    row["minalleles_removed_target"],
                )
            else:
                self.assertEqual(row["minalleles_removed_total"], 0)

    def test_dry_cli(self) -> None:
        before = spike.RESULT_ROOT.exists()
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = spike.main(["dry"])
        after = spike.RESULT_ROOT.exists()
        self.assertEqual(rc, 0)
        self.assertEqual(before, after)
        payload = json.loads(buf.getvalue())
        self.assertEqual(payload["mode"], "dry")
        self.assertEqual(len(payload["runs"]), 24)


class ExecutionSafetyTests(unittest.TestCase):
    def setUp(self) -> None:
        self.specs = [
            SimpleNamespace(run_id="r0", caller="ibdseq"),
            SimpleNamespace(run_id="r1", caller="ibdseq"),
            SimpleNamespace(run_id="r2", caller="ibdseq"),
        ]
        self.empty_callset = spike.CallSet({}, 0, 0, 0, 0, 0)

    def test_child_hard_address_space_limit(self) -> None:
        with mock.patch.object(spike.resource, "setrlimit") as setrlimit:
            spike._child_limits()
        setrlimit.assert_called_once_with(
            resource.RLIMIT_AS,
            (spike.MAX_ADDRESS_SPACE_BYTES, spike.MAX_ADDRESS_SPACE_BYTES),
        )

    def test_bounded_run_uses_hard_limit_and_new_process_group(self) -> None:
        proc = mock.Mock()
        proc.wait.return_value = 0
        out, err = io.BytesIO(), io.BytesIO()
        with mock.patch.object(spike.subprocess, "Popen", return_value=proc) as popen:
            result = spike._run_bounded(["caller"], out, err)
        self.assertEqual(result, (0, False))
        kwargs = popen.call_args.kwargs
        self.assertIs(kwargs["preexec_fn"], spike._child_limits)
        self.assertTrue(kwargs["start_new_session"])
        self.assertIs(kwargs["stdout"], out)
        self.assertIs(kwargs["stderr"], err)
        proc.wait.assert_called_once_with(timeout=spike.CALL_TIMEOUT_SECONDS)

    def test_timeout_terminates_the_whole_process_group(self) -> None:
        proc = mock.Mock()
        proc.pid = 43210
        proc.wait.side_effect = [
            subprocess.TimeoutExpired("caller", spike.CALL_TIMEOUT_SECONDS),
            subprocess.TimeoutExpired("caller", spike.CALL_KILL_GRACE_SECONDS),
            -signal.SIGKILL,
        ]
        with mock.patch.object(spike.subprocess, "Popen", return_value=proc), mock.patch.object(
            spike.os, "killpg"
        ) as killpg:
            result = spike._run_bounded(["caller"], io.BytesIO(), io.BytesIO())
        self.assertEqual(result, (-signal.SIGKILL, True))
        self.assertEqual(
            [call.args for call in killpg.call_args_list],
            [(43210, signal.SIGTERM), (43210, signal.SIGKILL)],
        )
        self.assertEqual(
            proc.wait.call_args_list,
            [
                mock.call(timeout=spike.CALL_TIMEOUT_SECONDS),
                mock.call(timeout=spike.CALL_KILL_GRACE_SECONDS),
                mock.call(),
            ],
        )

    def test_timeout_kills_remaining_group_after_wrapper_exits(self) -> None:
        proc = mock.Mock()
        proc.pid = 43211
        proc.wait.side_effect = [
            subprocess.TimeoutExpired("caller", spike.CALL_TIMEOUT_SECONDS),
            -signal.SIGTERM,
        ]
        with mock.patch.object(spike.subprocess, "Popen", return_value=proc), mock.patch.object(
            spike.os, "killpg"
        ) as killpg:
            result = spike._run_bounded(["caller"], io.BytesIO(), io.BytesIO())
        self.assertEqual(result, (-signal.SIGTERM, True))
        self.assertEqual(
            [call.args for call in killpg.call_args_list],
            [(43211, signal.SIGTERM), (43211, signal.SIGKILL)],
        )

    def test_marker_log_failure_is_immediate_and_stops_before_next_call(self) -> None:
        events = []
        sink = []

        def pre(spec):
            events.append(("pre", spec.run_id))
            return {"runner": "x"}

        def run_one(spec):
            events.append(("run", spec.run_id))
            return {"run_id": spec.run_id, "caller": spec.caller, "status": "ok"}

        def marker(spec):
            events.append(("marker", spec.run_id))
            if spec.run_id == "r1":
                raise ValueError("bad LD-thinned marker log")
            return {"low_power": False}

        def call_parse(spec):
            events.append(("call", spec.run_id))
            return self.empty_callset

        result = spike._execute_checked_sequence(
            self.specs, pre, run_one, marker, call_parse, sink.append
        )
        self.assertEqual(result["status"], "failed")
        self.assertEqual(result["failed_run"]["status"], "failed_marker_log")
        self.assertEqual(sorted(result["validated"]), ["r0"])
        self.assertEqual(len(sink), 2)
        self.assertEqual(sink[-1]["status"], "failed_marker_log")
        self.assertIn("bad LD-thinned marker log", sink[-1]["validation_error"])
        self.assertEqual(
            events,
            [
                ("pre", "r0"), ("run", "r0"), ("marker", "r0"), ("call", "r0"),
                ("pre", "r1"), ("run", "r1"), ("marker", "r1"),
            ],
        )

    def test_nonzero_or_timeout_run_status_stops_before_marker_check(self) -> None:
        events = []
        sink = []

        def pre(spec):
            events.append(("pre", spec.run_id))
            return {"runner": "x"}

        def run_one(spec):
            events.append(("run", spec.run_id))
            status = "failed_timeout" if spec.run_id == "r1" else "ok"
            return {
                "run_id": spec.run_id,
                "caller": spec.caller,
                "status": status,
            }

        def marker(spec):
            events.append(("marker", spec.run_id))
            return {"low_power": False}

        def call_parse(spec):
            events.append(("call", spec.run_id))
            return self.empty_callset

        result = spike._execute_checked_sequence(
            self.specs, pre, run_one, marker, call_parse, sink.append
        )
        self.assertEqual(result["status"], "failed")
        self.assertEqual(result["failed_run"]["status"], "failed_timeout")
        self.assertEqual(sorted(result["validated"]), ["r0"])
        self.assertEqual(len(sink), 2)
        self.assertEqual(
            events,
            [
                ("pre", "r0"), ("run", "r0"), ("marker", "r0"), ("call", "r0"),
                ("pre", "r1"), ("run", "r1"),
            ],
        )

    def test_pre_call_failure_stops_before_caller_launch(self) -> None:
        events = []
        sink = []

        def pre(spec):
            events.append(("pre", spec.run_id))
            if spec.run_id == "r1":
                raise ValueError("jar SHA changed")
            return {"runner": "x"}

        def run_one(spec):
            events.append(("run", spec.run_id))
            return {"run_id": spec.run_id, "caller": spec.caller, "status": "ok"}

        def marker(spec):
            events.append(("marker", spec.run_id))
            return {"low_power": False}

        def call_parse(spec):
            events.append(("call", spec.run_id))
            return self.empty_callset

        result = spike._execute_checked_sequence(
            self.specs,
            pre,
            run_one,
            marker,
            call_parse,
            sink.append,
        )
        self.assertEqual(result["status"], "failed")
        self.assertEqual(result["failed_run"]["status"], "failed_pre_call_sha256")
        self.assertEqual(sorted(result["validated"]), ["r0"])
        self.assertEqual(len(sink), 2)
        self.assertEqual(
            events,
            [
                ("pre", "r0"), ("run", "r0"), ("marker", "r0"),
                ("call", "r0"), ("pre", "r1"),
            ],
        )
        self.assertNotIn("run", [event[0] for event in events if event[1] == "r1"])

    def test_checked_sequence_rechecks_before_every_caller(self) -> None:
        events = []
        sink = []
        marker_calls = []
        parse_calls = []

        def pre(spec):
            events.append(("pre", spec.run_id))
            return {"runner": "x"}

        def run_one(spec):
            events.append(("run", spec.run_id))
            return {"run_id": spec.run_id, "caller": spec.caller, "status": "ok"}

        def marker(spec):
            marker_calls.append(spec.run_id)
            return {"low_power": False}

        def call_parse(spec):
            parse_calls.append(spec.run_id)
            return self.empty_callset

        result = spike._execute_checked_sequence(
            self.specs, pre, run_one, marker, call_parse, sink.append
        )
        self.assertEqual(result["status"], "complete")
        self.assertEqual(len(result["records"]), 3)
        self.assertEqual(len(sink), 3)
        self.assertEqual(marker_calls, ["r0", "r1", "r2"])
        self.assertEqual(parse_calls, ["r0", "r1", "r2"])
        self.assertEqual(
            events,
            [
                ("pre", "r0"), ("run", "r0"),
                ("pre", "r1"), ("run", "r1"),
                ("pre", "r2"), ("run", "r2"),
            ],
        )
        self.assertTrue(all(r["call_stats"]["pairs_with_calls"] == 0 for r in result["records"]))


if __name__ == "__main__":
    unittest.main()
