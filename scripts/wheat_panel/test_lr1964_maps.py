#!/usr/bin/env python3
"""Read-only tests for the 1964 LR full-anchor map builder."""

import unittest

import lr1964_maps as maps


class TestLr1964Maps(unittest.TestCase):
    def test_gap_thresholds_are_strict(self):
        exact = (
            maps.Anchor(1, 1, 0.0, "a"),
            maps.Anchor(1, 2_000_001, 0.0, "b"),
            maps.Anchor(1, 2_000_011, 2.0, "c"),
        )
        self.assertEqual(maps.gap_intervals(exact), ())
        above_bp = (
            maps.Anchor(1, 1, 0.0, "a"),
            maps.Anchor(1, 2_000_002, 0.0, "b"),
            maps.Anchor(1, 2_000_012, 2.000001, "c"),
        )
        self.assertEqual(
            maps.gap_intervals(above_bp),
            ((1, 2_000_002, 0.0), (2_000_002, 2_000_012, 2.000001)),
        )

    def test_map_has_four_columns_no_header_and_17g_cm(self):
        anchors = (
            maps.Anchor(1, 123, 0.1, "m1"),
            maps.Anchor(1, 456, 0.12345678901234567, "m2"),
        )
        lines = maps.format_map("chr1A", anchors).splitlines()
        self.assertEqual(len(lines), 2)
        for line in lines:
            self.assertEqual(len(line.split("\t")), 4)
        self.assertEqual(lines[0].split("\t")[:2], ["chr1A", "m1"])
        self.assertEqual(lines[0].split("\t")[2], format(0.1, ".17g"))

    def test_gaps_file_header_and_delta(self):
        anchors = (
            maps.Anchor(1, 1, 0.0, "m1"),
            maps.Anchor(1, 2_000_002, 1.25, "m2"),
        )
        lines = maps.format_gaps("chr1A", anchors).splitlines()
        self.assertEqual(lines[0], "chrom\tstart_bp\tend_bp\tdelta_cm")
        self.assertEqual(lines[1], f"chr1A\t1\t2000002\t{format(1.25, '.17g')}")

    def test_interpolate_is_anchor_internal_only(self):
        anchors = (
            maps.Anchor(1, 1, 0.0, "m1"),
            maps.Anchor(1, 11, 10.0, "m2"),
        )
        self.assertAlmostEqual(maps.interpolate(anchors, 6), 5.0)
        self.assertAlmostEqual(maps.interpolate(anchors, 1), 0.0)
        self.assertAlmostEqual(maps.interpolate(anchors, 11), 10.0)
        with self.assertRaises(maps.MapBuildError):
            maps.interpolate(anchors, 0)
        with self.assertRaises(maps.MapBuildError):
            maps.interpolate(anchors, 12)

    def test_block_count_other_than_one_fails(self):
        anchors = (
            maps.Anchor(1, 10, 0.0, "m1"),
            maps.Anchor(2, 20, 1.0, "m2"),
        )
        with self.assertRaises(maps.MapBuildError):
            maps.validate_anchor_rows("chr1A", anchors, 100)

    def test_nonmonotonic_bp_and_cm_fail(self):
        candidates = {
            "duplicate_bp": (
                maps.Anchor(1, 10, 0.0, "m1"),
                maps.Anchor(1, 10, 1.0, "m2"),
            ),
            "decreasing_cm": (
                maps.Anchor(1, 10, 1.0, "m1"),
                maps.Anchor(1, 20, 0.0, "m2"),
            ),
        }
        for name, anchors in candidates.items():
            with self.subTest(name=name), self.assertRaises(maps.MapBuildError):
                maps.validate_anchor_rows("chr1A", anchors, 100)

    def test_position_outside_reference_fails(self):
        anchors = (
            maps.Anchor(1, 0, 0.0, "m1"),
            maps.Anchor(1, 10, 1.0, "m2"),
        )
        with self.assertRaises(maps.MapBuildError):
            maps.validate_anchor_rows("chr1A", anchors, 100)

    def test_existing_output_path_is_a_conflict(self):
        with self.assertRaises(maps.PathConflictError):
            maps.ensure_new_directory(maps.SOURCE_DIR)

    def test_real_sources_and_expected_totals(self):
        source_maps = maps.validate_sources(maps.SOURCE_DIR)
        self.assertEqual(len(source_maps), 21)
        self.assertEqual(sum(len(item.anchors) for item in source_maps), 79564)
        self.assertEqual(
            sum(maps.count_valid_blocks(item.anchors) for item in source_maps), 1222
        )
        self.assertTrue(all(item.anchors[0].block == 1 for item in source_maps))
        self.assertTrue(all(
            {row.block for row in item.anchors} == {1} for item in source_maps
        ))
        metrics = [maps.chromosome_metrics(item) for item in source_maps]
        self.assertEqual(sum(item["anchor_span_bp"] for item in metrics), 14042466477)
        self.assertEqual(sum(item["strict_mask_bp"] for item in metrics), 6237633902)
        self.assertEqual(sum(item["usable_bp"] for item in metrics), 7804832575)
        self.assertTrue(all(item["source_blocks"] == 1 for item in metrics))
        coverage_rows = maps.build_coverage_rows(source_maps)
        self.assertEqual(len(coverage_rows), 25)
        lookup = {(row["scope"], row["chrom"]): row for row in coverage_rows}
        for sg in "ABD":
            self.assertEqual(lookup[("subgenome", sg)]["n_chromosomes"], 7)
            self.assertGreater(lookup[("subgenome", sg)]["chrom_len_bp"], 0)
        self.assertEqual(lookup[("all", "ALL")]["n_chromosomes"], 21)
        self.assertEqual(lookup[("all", "ALL")]["n_anchors"], 79564)

    def test_built_outputs_when_present(self):
        output_dir = maps.RUN_ROOT / "maps_v1"
        if not output_dir.is_dir():
            self.skipTest("maps_v1 has not been built yet")
        files = sorted(path.name for path in output_dir.iterdir())
        self.assertEqual(len(files), 45)
        self.assertEqual(files.count("coverage.tsv"), 1)
        self.assertEqual(files.count("hashes.tsv"), 1)
        self.assertEqual(files.count("README.md"), 1)
        self.assertEqual(sum(name.endswith(".map") for name in files), 21)
        self.assertEqual(sum(name.endswith(".gaps.tsv") for name in files), 21)
        self.assertFalse(any((output_dir / name).is_symlink() for name in files))
        with (output_dir / "chr1A.map").open() as handle:
            first = handle.readline().rstrip("\n")
        self.assertEqual(len(first.split("\t")), 4)
        self.assertTrue(first.startswith("chr1A\t"))
        with (output_dir / "chr1A.gaps.tsv").open() as handle:
            self.assertEqual(
                handle.readline().rstrip("\n"),
                "chrom\tstart_bp\tend_bp\tdelta_cm",
            )
        with (output_dir / "hashes.tsv").open() as handle:
            self.assertEqual(
                handle.readline().rstrip("\n"),
                "role\tchrom\tpath\tsha256\tbytes",
            )
        with (output_dir / "coverage.tsv").open() as handle:
            self.assertTrue(handle.readline().startswith("scope\tchrom\t"))
        readme = (output_dir / "README.md").read_text()
        self.assertNotIn("{MAX_", readme)
        self.assertIn("2000000", readme)
        self.assertIn("2.0", readme)


if __name__ == "__main__":
    unittest.main()
