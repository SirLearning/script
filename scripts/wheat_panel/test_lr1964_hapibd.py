#!/usr/bin/env python3
"""Unit tests for single-chromosome LR-1964 hap-IBD execution/aggregation.

No test invokes hap-IBD.  Synthetic fixtures are left in place; cleanup is
deliberately the caller's responsibility, matching the production no-cleanup
contract for this task.
"""

from __future__ import annotations

import contextlib
import gzip
import io
import json
import os
import subprocess
import tempfile
import time
import unittest
from pathlib import Path

import lr1964_hapibd as hap


def make_temp_dir(prefix: str) -> Path:
    return Path(tempfile.mkdtemp(prefix=prefix))


def write_gzip_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(text.encode("utf-8"))


def write_map_file(path: Path, rows: list[tuple[str, str, float, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "".join(f"{chrom}\t{mid}\t{cm}\t{bp}\n" for chrom, mid, cm, bp in rows),
        encoding="utf-8",
    )


def write_gaps_file(path: Path, rows: list[tuple[str, int, int, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "chrom\tstart_bp\tend_bp\tdelta_cm\n"
    text += "".join(
        f"{chrom}\t{start}\t{end}\t{delta}\n"
        for chrom, start, end, delta in rows
    )
    path.write_text(text, encoding="utf-8")


def write_acceptance(root: Path, payload: object) -> Path:
    path = root / "phase_v1/chr6D/ACCEPTED.json"
    path.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return path


def make_1964_fixture(
    *,
    write_acceptance: bool = True,
    write_marker_manifest: bool = True,
) -> tuple[Path, tuple[str, ...]]:
    root = make_temp_dir("lr1964_hapibd_fixture_")
    for relative in ("cohort_v1", "phase_v1/chr6D", "markers_v1/chr6D", "maps_v1"):
        (root / relative).mkdir(parents=True, exist_ok=True)

    ids = tuple(f"LR{i:04d}" for i in range(1, hap.EXPECTED_SAMPLES + 1))
    ids_path = root / "cohort_v1/lr.ids"
    ids_path.write_text("\n".join(ids) + "\n", encoding="utf-8")

    marker_rows = [
        ("chr6D", "chr6D:1000", 0.0, 1000),
        ("chr6D", "chr6D:1001000", 1.0, 1001000),
    ]
    map_path = root / "markers_v1/chr6D/lr.map"
    write_map_file(map_path, marker_rows)

    vcf_path = root / "phase_v1/chr6D/lr.vcf.gz"
    header_line = "\t".join(hap.EXPECTED_VCF_COLUMNS + list(ids))
    records = []
    for chrom, marker_id, cm, bp in marker_rows:
        del cm
        records.append(
            "\t".join(
                [chrom, str(bp), marker_id, "A", "G", ".", "PASS", ".", "GT"]
                + ["0|0"] * len(ids)
            )
        )
    write_gzip_text(
        vcf_path,
        "##fileformat=VCFv4.2\n" + header_line + "\n" + "\n".join(records) + "\n",
    )

    gaps_path = root / "maps_v1/chr6D.gaps.tsv"
    write_gaps_file(gaps_path, [])

    vcf_sha = hap.sha256_file(vcf_path)
    map_sha = hap.sha256_file(map_path)
    ids_sha = hap.sha256_file(ids_path)
    gaps_sha = hap.sha256_file(gaps_path)

    (root / "phase_v1/chr6D/manifest.json").write_text(
        json.dumps(
            {
                "schema": "test_phase_manifest",
                "outputs": {
                    "vcf": {
                        "path": str(vcf_path),
                        "sha256": vcf_sha,
                        "bytes": vcf_path.stat().st_size,
                    }
                },
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    marker_manifest_path = root / "markers_v1/chr6D/lr.manifest.json"
    if write_marker_manifest:
        marker_manifest_path.write_text(
            json.dumps(
                {
                    "schema": "test_marker_manifest",
                    "outputs": {
                        "lr.map": {
                            "sha256": map_sha,
                            "bytes": map_path.stat().st_size,
                        }
                    },
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
    marker_manifest_sha = (
        hap.sha256_file(marker_manifest_path) if write_marker_manifest else "0" * 64
    )
    (root / "cohort_v1/SHA256SUMS").write_text(
        f"{ids_sha}  lr.ids\n", encoding="utf-8"
    )
    (root / "maps_v1/hashes.tsv").write_text(
        "role\tchrom\tpath\tsha256\tbytes\n"
        f"gaps\tchr6D\t{gaps_path}\t{gaps_sha}\t{gaps_path.stat().st_size}\n",
        encoding="utf-8",
    )
    if write_acceptance:
        accepted_path = root / "phase_v1/chr6D/ACCEPTED.json"
        accepted_path.write_text(
            json.dumps(
                {
                    "status": "complete",
                    "chrom": "chr6D",
                    "vcf_sha256": vcf_sha,
                    "map_sha256": map_sha,
                    "ids_sha256": ids_sha,
                    "marker_manifest_sha256": marker_manifest_sha,
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
    return root, ids


def small_input_bundle(root: Path) -> hap.InputBundle:
    ids = ("s1", "s2", "s3", "s4")
    gamap = hap.GeneticMap(
        "chr6D",
        (100, 200, 300, 400),
        (0.0, 1.0, 2.0, 3.0),
        ("chr6D:100", "chr6D:200", "chr6D:300", "chr6D:400"),
    )
    gaps = hap._build_gap_set("chr6D", gamap, ())
    return hap.InputBundle(
        chrom="chr6D",
        root=root,
        paths={},
        ids=ids,
        gamap=gamap,
        gaps=gaps,
        vcf_stats={},
        hash_checks={},
    )


def write_small_caller_outputs(result_dir: Path) -> Path:
    prefix = result_dir / "lr1964"
    ibd_rows = [
        "s1\t1\ts2\t1\tchr6D\t100\t200\t1.0",
        "s2\t2\ts1\t2\tchr6D\t200\t300\t1.0",
        "s1\t2\ts2\t1\tchr6D\t300\t400\t1.0",
        "s2\t1\ts1\t1\tchr6D\t100\t300\t2.0",
        "s1\t1\ts3\t1\tchr6D\t100\t200\t1.0",
        "s4\t1\ts3\t1\tchr6D\t200\t300\t1.0",
    ]
    hbd_rows = [
        "s1\t1\ts1\t2\tchr6D\t100\t300\t2.0",
        "s4\t1\ts4\t2\tchr6D\t100\t200\t1.0",
    ]
    write_gzip_text(Path(str(prefix) + ".ibd.gz"), "\n".join(ibd_rows) + "\n")
    write_gzip_text(Path(str(prefix) + ".hbd.gz"), "\n".join(hbd_rows) + "\n")
    Path(str(prefix) + ".log").write_text("synthetic\n", encoding="utf-8")
    return prefix


def hapibd_log_text(
    gt: str,
    map_path: str,
    out_prefix: str,
    *,
    min_output: str = "2.0",
    nthreads: int = 8,
    heap_mb: int = 32768,
    completed: bool = True,
    samples: int = 1964,
    markers: int = 2,
    ibd_segments: int = 0,
    hbd_segments: int = 0,
) -> str:
    lines = [
        "Program            :  hap-ibd.jar  [ version 1.0, 15Jun23.92f ]",
        "Start Time         :  08:46 PM CST on 19 Dec 2026",
        f"Max Memory         :  {heap_mb} MB",
        "",
        "Parameters",
        f"  gt               :  {gt}",
        f"  map              :  {map_path}",
        f"  out              :  {out_prefix}",
        "  min-seed         :  2.0",
        "  max-gap          :  1000",
        "  min-extend       :  1.0",
        f"  min-output       :  {min_output}",
        "  min-markers      :  100",
        "  min-mac          :  2",
        f"  nthreads         :  {nthreads}",
        "",
        "Statistics",
        f"  samples          :  {samples}",
        f"  markers          :  {markers}",
        f"  IBD segments     :  {ibd_segments}",
        "  IBD segs/sample  :  0.0",
        f"  HBD segments     :  {hbd_segments}",
        "  HBD segs/sample  :  0.0",
        "",
    ]
    if completed:
        lines.extend(
            [
                "Wallclock Time:    :  1 second",
                "End Time           :  08:46 PM CST on 19 Dec 2026",
            ]
        )
    return "\n".join(lines) + "\n"


class IntervalAndGapTests(unittest.TestCase):
    def test_four_combo_union_is_order_independent_and_not_double_counted(self) -> None:
        segments = [
            hap.Segment("s1", "s2", 100, 200, 0.0, 2.0, 2.0, 0, 100),
            hap.Segment("s1", "s2", 100, 200, 1.0, 3.0, 2.0, 1, 100),
            hap.Segment("s1", "s2", 300, 400, 3.0, 4.0, 1.0, 2, 100),
            hap.Segment("s1", "s2", 100, 200, 0.0, 1.0, 1.0, 3, 100),
        ]
        empty_gaps = hap.GapSet("chr6D", (), (), (), ())
        baseline = hap.pair_metrics(segments, empty_gaps, (2.0, 4.0))
        self.assertEqual(baseline["hap_combos"], 4)
        self.assertEqual(baseline["raw_segments"], 4)
        self.assertAlmostEqual(baseline["whole_total_cm"], 4.0)
        self.assertEqual(baseline["whole_union_intervals"], 1)
        for ordered in (
            list(segments),
            list(reversed(segments)),
            [segments[2], segments[0], segments[3], segments[1]],
        ):
            metric = hap.pair_metrics(ordered, empty_gaps, (2.0, 4.0))
            self.assertAlmostEqual(metric["whole_total_cm"], 4.0)
            self.assertEqual(metric["whole_union_intervals"], 1)
            self.assertEqual(metric["hap_combos"], 4)
            self.assertEqual(metric["strict_total_cm"], metric["whole_total_cm"])
            self.assertAlmostEqual(metric["threshold_cm"]["whole"][2.0], 3.0)
            self.assertAlmostEqual(metric["threshold_cm"]["whole"][4.0], 0.0)

    def test_small_input_bundle_agreement_isolates_and_zero_edges(self) -> None:
        segments = [
            hap.Segment("s1", "s2", 100, 200, 0.0, 1.0, 1.0, 0, 100),
            hap.Segment("s1", "s2", 200, 400, 1.0, 3.0, 2.0, 1, 100),
            hap.Segment("s1", "s3", 100, 200, 0.0, 1.0, 1.0, 0, 100),
        ]
        rows: list[dict] = []
        result = hap.aggregate_sorted_segments(
            segments,
            ("s1", "s2", "s3", "s4"),
            "chr6D",
            (2.0, 4.0),
            hap.GapSet("chr6D", (), (), (), ()),
            on_pair=rows.append,
        )
        self.assertEqual(result["pair_rows"], 2)
        self.assertEqual(result["possible_pairs"], 6)
        self.assertEqual(result["whole_edges"], 2)
        self.assertAlmostEqual(result["whole_total_cm"], 4.0)
        self.assertEqual(result["whole_isolated_nodes"], 1)
        self.assertEqual(result["strict_isolated_nodes"], 1)
        self.assertEqual(len(rows), 2)
        whole_at_2 = [
            row for row in result["threshold_rows"]
            if row["scheme"] == "whole" and row["min_length_cm"] == 2.0
        ][0]
        self.assertEqual(whole_at_2["edges"], 1)
        self.assertEqual(whole_at_2["zero_edge_pairs"], 5)
        self.assertEqual(whole_at_2["isolated_nodes"], 2)
        self.assertEqual(whole_at_2["nodes_with_edge"], 2)
        whole_at_4 = [
            row for row in result["threshold_rows"]
            if row["scheme"] == "whole" and row["min_length_cm"] == 4.0
        ][0]
        self.assertEqual(whole_at_4["edges"], 0)
        self.assertEqual(whole_at_4["zero_edge_pairs"], 6)
        self.assertEqual(whole_at_4["isolated_nodes"], 4)
        nodes = {row["sample"]: row for row in result["node_rows"]}
        self.assertEqual(nodes["s1"]["whole_degree"], 2)
        self.assertEqual(nodes["s2"]["whole_degree"], 1)
        self.assertEqual(nodes["s3"]["whole_degree"], 1)
        self.assertEqual(nodes["s4"]["whole_degree"], 0)
        self.assertEqual(nodes["s4"]["whole_isolated"], 1)

    def test_strict_mask_removes_crossing_segment_but_keeps_touching_segments(self) -> None:
        root = make_temp_dir("lr1964_hapibd_gap_")
        map_path = root / "chr6D.map"
        gaps_path = root / "chr6D.gaps.tsv"
        write_map_file(
            map_path,
            [
                ("chr6D", "m0", 0.0, 100),
                ("chr6D", "m1", 0.5, 200),
                ("chr6D", "m2", 3.0, 3000200),
                ("chr6D", "m3", 3.5, 3000300),
            ],
        )
        write_gaps_file(gaps_path, [("chr6D", 200, 3000200, 2.5)])
        gamap = hap.read_map(map_path, "chr6D")
        gaps = hap.read_gaps(gaps_path, "chr6D", gamap)
        self.assertEqual(len(gaps.declared), 1)
        self.assertEqual(len(gaps.marker_holes), 1)
        self.assertEqual(gaps.merged, ((200, 3000200),))
        self.assertFalse(gaps.overlaps(100, 200))
        self.assertTrue(gaps.overlaps(200, 3000200))
        self.assertFalse(gaps.overlaps(3000200, 3000300))
        segments = [
            hap.Segment("s1", "s2", 100, 200, 0.0, 0.5, 0.5, 0, 100),
            hap.Segment("s1", "s2", 200, 3000200, 0.5, 3.0, 2.5, 0, 100),
            hap.Segment("s1", "s2", 3000200, 3000300, 3.0, 3.5, 0.5, 0, 100),
        ]
        metrics = hap.pair_metrics(segments, gaps, (0.5, 2.0))
        self.assertAlmostEqual(metrics["whole_total_cm"], 3.5)
        self.assertAlmostEqual(metrics["strict_total_cm"], 1.0)
        self.assertEqual(metrics["strict_segments"], 2)
        self.assertEqual(metrics["strict_removed_segments"], 1)
        self.assertAlmostEqual(metrics["strict_removed_cm"], 2.5)
        self.assertEqual(metrics["strict_union_intervals"], 2)

    def test_declared_gap_beyond_selected_marker_span_is_clipped_not_rejected(self) -> None:
        root = make_temp_dir("lr1964_hapibd_terminal_gap_")
        map_path = root / "chr6D.map"
        write_map_file(
            map_path,
            [
                ("chr6D", "m0", 0.0, 100),
                ("chr6D", "m1", 1.0, 200),
                ("chr6D", "m2", 2.0, 300),
            ],
        )
        gaps_path = root / "chr6D.gaps.tsv"
        write_gaps_file(gaps_path, [("chr6D", 200, 500, 4.0)])
        gamap = hap.read_map(map_path, "chr6D")
        gaps = hap.read_gaps(gaps_path, "chr6D", gamap)
        self.assertEqual(len(gaps.declared), 1)
        self.assertFalse(gaps.declared[0].delta_verified)
        self.assertEqual(gaps.merged, ((200, 300),))
        self.assertTrue(gaps.overlaps(200, 300))

    def test_marker_hole_threshold_is_strictly_greater_than(self) -> None:
        exactly_2mb_2cm = hap.GeneticMap(
            "chr6D", (100, 2_000_100), (0.0, 2.0), ("a", "b")
        )
        self.assertEqual(hap._marker_holes("chr6D", exactly_2mb_2cm), ())
        bp_above = hap.GeneticMap(
            "chr6D", (100, 2_000_101), (0.0, 2.0), ("a", "b")
        )
        cm_above = hap.GeneticMap(
            "chr6D", (100, 2_000_100), (0.0, 2.0001), ("a", "b")
        )
        self.assertEqual(len(hap._marker_holes("chr6D", bp_above)), 1)
        self.assertEqual(len(hap._marker_holes("chr6D", cm_above)), 1)

    def test_read_gaps_rejects_delta_mismatch_and_subthreshold_row(self) -> None:
        root = make_temp_dir("lr1964_hapibd_gap_bad_")
        map_path = root / "chr6D.map"
        write_map_file(
            map_path,
            [
                ("chr6D", "m0", 0.0, 100),
                ("chr6D", "m1", 2.5, 3000200),
            ],
        )
        gamap = hap.read_map(map_path, "chr6D")
        bad_delta = root / "bad_delta.gaps.tsv"
        write_gaps_file(bad_delta, [("chr6D", 100, 3000200, 2.4)])
        with self.assertRaises(hap.Refusal):
            hap.read_gaps(bad_delta, "chr6D", gamap)

        exact_map = root / "exact.map"
        write_map_file(
            exact_map,
            [
                ("chr6D", "m0", 0.0, 100),
                ("chr6D", "m1", 2.0, 2_000_100),
            ],
        )
        exact_gamap = hap.read_map(exact_map, "chr6D")
        bad_threshold = root / "bad_threshold.gaps.tsv"
        write_gaps_file(
            bad_threshold, [("chr6D", 100, 2_000_100, 2.0)]
        )
        with self.assertRaises(hap.Refusal):
            hap.read_gaps(bad_threshold, "chr6D", exact_gamap)


class ParsingAndCallerContractTests(unittest.TestCase):
    def test_iter_ibd_filters_self_and_normalizes_four_combos(self) -> None:
        gamap = hap.GeneticMap(
            "chr6D", (100, 200), (0.0, 1.0), ("chr6D:100", "chr6D:200")
        )
        lines = [
            "s1\t1\ts2\t2\tchr6D\t100\t200\t1.0",
            "s2\t2\ts1\t1\tchr6D\t100\t200\t1.0",
            "s1\t1\ts1\t2\tchr6D\t100\t200\t1.0",
            "s1\t2\ts2\t1\tchr6D\t100\t200\t1.0",
        ]
        stats = hap.ParseStats()
        segments = list(
            hap.iter_ibd_segments(lines, "chr6D", ("s1", "s2"), gamap, stats)
        )
        self.assertEqual(stats.raw_lines, 4)
        self.assertEqual(stats.self_pairs_removed, 1)
        self.assertEqual(stats.kept_segments, 3)
        self.assertEqual(stats.min_marker_count, 2)
        self.assertEqual(stats.low_marker_segments, 3)
        self.assertEqual([segment.combo for segment in segments], [1, 1, 2])
        self.assertTrue(all((segment.pair1, segment.pair2) == ("s1", "s2") for segment in segments))
        self.assertTrue(all(segment.marker_count == 2 for segment in segments))

    def test_vcf_validation_rejects_missing_unphased_and_wrong_samples(self) -> None:
        gamap = hap.GeneticMap("chr6D", (100,), (0.0,), ("chr6D:100",))
        header = "\t".join(hap.EXPECTED_VCF_COLUMNS + ["a", "b"])
        good_record = "\t".join(
            ["chr6D", "100", "chr6D:100", "A", "G", ".", "PASS", ".", "GT", "0|0", "0|1"]
        )
        root = make_temp_dir("lr1964_hapibd_vcf_")
        valid = root / "valid.vcf.gz"
        write_gzip_text(valid, header + "\n" + good_record + "\n")
        stats = hap.validate_vcf(valid, "chr6D", ("a", "b"), gamap)
        self.assertEqual(stats["records"], 1)
        self.assertTrue(stats["sample_order_matches_ids"])

        unphased = root / "unphased.vcf.gz"
        write_gzip_text(
            unphased,
            header + "\n"
            + good_record.replace("0|1", "0/1")
            + "\n",
        )
        with self.assertRaises(hap.Refusal):
            hap.validate_vcf(unphased, "chr6D", ("a", "b"), gamap)

        missing = root / "missing.vcf.gz"
        write_gzip_text(
            missing,
            header + "\n"
            + good_record.replace("0|1", "0|.")
            + "\n",
        )
        with self.assertRaises(hap.Refusal):
            hap.validate_vcf(missing, "chr6D", ("a", "b"), gamap)

        wrong_samples = root / "wrong_samples.vcf.gz"
        write_gzip_text(
            wrong_samples,
            "\t".join(hap.EXPECTED_VCF_COLUMNS + ["a", "c"]) + "\n" + good_record + "\n",
        )
        with self.assertRaises(hap.Refusal):
            hap.validate_vcf(wrong_samples, "chr6D", ("a", "b"), gamap)

        two_markers = hap.GeneticMap(
            "chr6D", (100, 200), (0.0, 1.0), ("chr6D:100", "chr6D:200")
        )
        with self.assertRaises(hap.Refusal):
            hap.validate_vcf(valid, "chr6D", ("a", "b"), two_markers)

    def test_log_parser_and_default_parameter_contract(self) -> None:
        gt = "/synthetic/gt.vcf.gz"
        map_path = "/synthetic/lr.map"
        out_prefix = "/synthetic/lr1964"
        text = hapibd_log_text(gt, map_path, out_prefix)
        log = hap.parse_hapibd_log(text)
        self.assertTrue(log["completed"])
        self.assertEqual(log["samples"], 1964)
        self.assertEqual(log["markers"], 2)
        self.assertEqual(log["max_memory_mb"], 32768)
        validation = hap.validate_hapibd_log(
            log,
            gt=Path(gt),
            map_path=Path(map_path),
            out_prefix=Path(out_prefix),
            samples=1964,
            markers=2,
            nthreads=8,
        )
        self.assertTrue(validation["parameters_match_defaults"])
        self.assertTrue(validation["gt_map_out_match"])

        changed = hap.parse_hapibd_log(
            hapibd_log_text(gt, map_path, out_prefix, min_output="1.5")
        )
        with self.assertRaises(hap.Refusal):
            hap.validate_hapibd_log(
                changed,
                gt=Path(gt),
                map_path=Path(map_path),
                out_prefix=Path(out_prefix),
                samples=1964,
                markers=2,
                nthreads=8,
            )
        changed_threads = hap.parse_hapibd_log(
            hapibd_log_text(gt, map_path, out_prefix, nthreads=2)
        )
        with self.assertRaises(hap.Refusal):
            hap.validate_hapibd_log(
                changed_threads,
                gt=Path(gt),
                map_path=Path(map_path),
                out_prefix=Path(out_prefix),
                samples=1964,
                markers=2,
                nthreads=8,
            )
        incomplete = hap.parse_hapibd_log(
            hapibd_log_text(gt, map_path, out_prefix, completed=False)
        )
        self.assertFalse(incomplete["completed"])
        with self.assertRaises(hap.Refusal):
            hap.validate_hapibd_log(
                incomplete,
                gt=Path(gt),
                map_path=Path(map_path),
                out_prefix=Path(out_prefix),
                samples=1964,
                markers=2,
                nthreads=8,
            )

    def test_build_command_uses_defaults_threads_heap_and_no_threshold_overrides(self) -> None:
        command = hap.build_command(hap.ROOT, "chr6D")
        self.assertEqual(command[0], str(hap.JAVA))
        self.assertIn("-Xmx32g", command)
        self.assertIn("-XX:ActiveProcessorCount=8", command)
        self.assertIn(f"nthreads={hap.THREADS}", command)
        self.assertIn(f"out={hap.result_prefix(hap.ROOT, 'chr6D')}", command)
        self.assertFalse(
            any(argument.startswith(("min-seed=", "max-gap=", "min-extend=",
                                     "min-output=", "min-markers=", "min-mac="))
                for argument in command)
        )
        self.assertEqual(hap.verify_jar()["sha256"], hap.HAP_IBD_JAR_SHA256)
        self.assertEqual(
            hap.RESOURCE_LIMITS["child_address_space_bytes"],
            hap.MAX_ADDRESS_SPACE_BYTES,
        )
        self.assertTrue(hap.RESOURCE_LIMITS["no_cleanup"])


class SortingAndAggregationTests(unittest.TestCase):
    def test_aggregate_chrom_uses_existing_caller_outputs_without_a_call(self) -> None:
        root, _ids = make_1964_fixture()
        result_dir = root / "hapibd_v1/chr6D"
        result_dir.mkdir(parents=True)
        prefix = result_dir / "lr1964"
        ibd_rows = [
            "LR0001\t1\tLR0002\t1\tchr6D\t1000\t1001000\t1.0",
            "LR0001\t1\tLR0002\t2\tchr6D\t1000\t1001000\t1.0",
            "LR0001\t2\tLR0002\t1\tchr6D\t1000\t1001000\t1.0",
            "LR0001\t2\tLR0002\t2\tchr6D\t1000\t1001000\t1.0",
        ]
        write_gzip_text(
            Path(str(prefix) + ".ibd.gz"), "\n".join(ibd_rows) + "\n"
        )
        write_gzip_text(Path(str(prefix) + ".hbd.gz"), "")
        log_text = hapibd_log_text(
            str(root / "phase_v1/chr6D/lr.vcf.gz"),
            str(root / "markers_v1/chr6D/lr.map"),
            str(prefix),
            samples=1964,
            markers=2,
            ibd_segments=4,
            hbd_segments=0,
        )
        Path(str(prefix) + ".log").write_text(log_text, encoding="utf-8")
        result = hap.aggregate_chrom("chr6D", root)
        self.assertEqual(result["status"], "complete")
        self.assertTrue((result_dir / "pair_table.tsv").is_file())
        self.assertTrue((result_dir / "node_table.tsv").is_file())
        self.assertTrue((result_dir / "threshold_summary.tsv").is_file())
        self.assertTrue((result_dir / "length_histogram.tsv").is_file())
        self.assertTrue((result_dir / "summary.json").is_file())
        self.assertTrue((result_dir / "aggregation_manifest.json").is_file())
        summary = json.loads((result_dir / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["counts"]["pair_table_rows"], 1)
        self.assertEqual(summary["counts"]["nodes_total"], 1964)
        self.assertEqual(summary["counts"]["hbd_rows_excluded"], 0)
        node_lines = (result_dir / "node_table.tsv").read_text(
            encoding="utf-8"
        ).splitlines()
        self.assertEqual(len(node_lines), 1 + 1964)
        with self.assertRaises(FileExistsError):
            hap.aggregate_chrom("chr6D", root)

    def test_external_sort_is_ordered_retains_runs_and_matches_memory(self) -> None:
        temp_dir = make_temp_dir("lr1964_hapibd_sort_")
        ids = ("s1", "s2", "s3", "s4")
        segments = [
            hap.Segment("s1", "s2", 100, 200, 0.0, 1.0, 1.0, 0, 100),
            hap.Segment("s1", "s2", 200, 300, 1.0, 2.0, 1.0, 1, 100),
            hap.Segment("s1", "s2", 100, 300, 0.0, 2.0, 2.0, 2, 100),
            hap.Segment("s1", "s2", 300, 400, 2.0, 4.0, 2.0, 3, 100),
            hap.Segment("s1", "s3", 100, 300, 1.0, 4.0, 3.0, 0, 100),
            hap.Segment("s1", "s3", 200, 400, 2.0, 4.0, 2.0, 1, 100),
            hap.Segment("s2", "s3", 100, 200, 0.0, 1.0, 1.0, 0, 100),
            hap.Segment("s2", "s3", 300, 500, 3.0, 5.0, 2.0, 0, 100),
            hap.Segment("s1", "s4", 100, 600, 0.0, 5.0, 5.0, 0, 100),
        ]
        active, all_runs = hap.external_sort_runs(
            segments,
            temp_dir,
            chunk_rows=2,
            fanin=2,
        )
        self.assertGreater(len(all_runs), len(active))
        self.assertTrue(all(path.is_file() for path in all_runs))
        self.assertEqual(
            {path.name for path in temp_dir.iterdir()},
            {path.name for path in all_runs},
        )
        gaps = hap.GapSet("chr6D", (), (), (), ())
        memory_rows: list[dict] = []
        memory = hap.aggregate_sorted_segments(
            sorted(segments, key=lambda segment: (segment.pair1, segment.pair2)),
            ids,
            "chr6D",
            (2.0, 4.0),
            gaps,
            on_pair=memory_rows.append,
        )
        disk_rows: list[dict] = []
        disk = hap.aggregate_sorted_segments(
            hap._merge_sort_runs(active),
            ids,
            "chr6D",
            (2.0, 4.0),
            gaps,
            on_pair=disk_rows.append,
        )
        self.assertEqual(disk_rows, memory_rows)
        self.assertEqual(disk["node_rows"], memory["node_rows"])
        self.assertEqual(disk["threshold_rows"], memory["threshold_rows"])
        self.assertAlmostEqual(disk["whole_total_cm"], memory["whole_total_cm"])
        self.assertAlmostEqual(memory["whole_total_cm"], 15.0)

    def test_aggregate_caller_output_writes_tables_and_keeps_hbd_separate(self) -> None:
        result_dir = make_temp_dir("lr1964_hapibd_aggregate_")
        inputs = small_input_bundle(result_dir)
        prefix = write_small_caller_outputs(result_dir)
        hbd_rows = hap.count_gzip_lines(Path(str(prefix) + ".hbd.gz"))
        self.assertEqual(hbd_rows, 2)
        log = {
            "hbd_segments": 2,
            "ibd_segments": 6,
            "samples": 4,
            "markers": 4,
            "program": "hap-ibd.jar synthetic",
        }
        aggregation = hap.aggregate_caller_output(
            inputs,
            prefix,
            result_dir,
            log,
            hbd_rows,
            thresholds=(2.0,),
            chunk_rows=2,
            fanin=2,
            timeout_seconds=1,
        )
        grouped = aggregation["grouped"]
        self.assertEqual(grouped["pair_rows"], 3)
        self.assertEqual(grouped["whole_edges"], 3)
        self.assertAlmostEqual(grouped["whole_total_cm"], 5.0)
        self.assertEqual(grouped["whole_isolated_nodes"], 0)
        self.assertEqual(grouped["strict_isolated_nodes"], 0)
        self.assertTrue((result_dir / "pair_table.tsv").is_file())
        self.assertTrue((result_dir / "node_table.tsv").is_file())
        self.assertTrue((result_dir / "threshold_summary.tsv").is_file())
        self.assertTrue((result_dir / "length_histogram.tsv").is_file())
        self.assertTrue((result_dir / "unreliable_intervals.tsv").is_file())
        self.assertTrue((result_dir / "summary.json").is_file())
        histogram_rows = grouped["length_histogram_rows"]
        self.assertEqual(len(histogram_rows), 4)
        self.assertEqual(
            [row["range_label"] for row in histogram_rows[:2]],
            ["[0,2)", "[2,inf)"],
        )
        summary = json.loads((result_dir / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["segment_length_histogram"], histogram_rows)
        self.assertTrue(aggregation["temp_dir"].is_dir())
        self.assertGreater(len(list(aggregation["temp_dir"].iterdir())), 0)
        pair_lines = (result_dir / "pair_table.tsv").read_text(
            encoding="utf-8"
        ).splitlines()
        self.assertEqual(
            len(pair_lines), 1 + grouped["pair_rows"]
        )
        node_lines = (result_dir / "node_table.tsv").read_text(
            encoding="utf-8"
        ).splitlines()
        self.assertEqual(len(node_lines), 1 + len(inputs.ids))
        summary = json.loads(
            (result_dir / "summary.json").read_text(encoding="utf-8")
        )
        self.assertEqual(summary["counts"]["hbd_rows_excluded"], 2)
        self.assertEqual(summary["counts"]["pair_table_rows"], 3)
        self.assertEqual(summary["counts"]["isolated_nodes_whole"], 0)

    def test_open_exclusive_and_result_directory_are_no_overwrite(self) -> None:
        root = make_temp_dir("lr1964_hapibd_exclusive_")
        target = root / "exclusive.txt"
        with hap._open_exclusive(target) as handle:
            handle.write("first")
        with self.assertRaises(FileExistsError):
            hap._open_exclusive(target)
        result_dir = hap._create_result_directory(root, "chr6D")
        self.assertTrue(result_dir.is_dir())
        with self.assertRaises(FileExistsError):
            hap._create_result_directory(root, "chr6D")


class ProvenanceAndDryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.root, cls.ids = make_1964_fixture()

    def test_dry_cli_validates_inputs_without_writing_or_calling(self) -> None:
        before = sorted(str(path) for path in self.root.iterdir())
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            rc = hap.main(
                [
                    "dry",
                    "--chrom",
                    "chr6D",
                    "--run-root",
                    str(self.root),
                    "--lengths",
                    "2,4",
                ]
            )
        self.assertEqual(rc, 0)
        payload = json.loads(output.getvalue())
        self.assertEqual(payload["schema"], "lr1964_hapibd_dry_v1")
        self.assertEqual(payload["mode"], "dry")
        self.assertFalse(payload["caller_invoked"])
        self.assertFalse(payload["result_created"])
        self.assertFalse(payload["result_root_exists"])
        self.assertTrue(payload["validation"]["hash_provenance_complete"])
        acceptance = payload["accepted_sentinel"]
        self.assertTrue(acceptance["verified"])
        self.assertEqual(acceptance["fields"]["status"], "complete")
        self.assertEqual(acceptance["fields"]["chrom"], "chr6D")
        self.assertEqual(
            acceptance["fields"]["marker_manifest_sha256"],
            acceptance["actual_sha256"]["marker_manifest"],
        )
        self.assertEqual(payload["validation"]["ids"], 1964)
        self.assertTrue(
            payload["validation"]["vcf"]["fully_phased_biallelic_complete"]
        )
        self.assertEqual(payload["low_resolution"]["markers"], 2)
        self.assertEqual(payload["low_resolution"]["declared_gap_intervals"], 0)
        self.assertEqual(
            payload["output_scale_risk"]["unordered_sample_pairs"], 1927666
        )
        self.assertIn("-Xmx32g", payload["command"])
        self.assertIn("nthreads=8", payload["command"])
        self.assertFalse((self.root / "hapibd_v1").exists())
        self.assertEqual(
            sorted(str(path) for path in self.root.iterdir()), before
        )

    def test_plan_is_read_only_and_declares_scale_and_defaults(self) -> None:
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            rc = hap.main(
                [
                    "plan",
                    "--chrom",
                    "chr6D",
                    "--run-root",
                    str(self.root),
                ]
            )
        self.assertEqual(rc, 0)
        payload = json.loads(output.getvalue())
        self.assertEqual(payload["schema"], "lr1964_hapibd_plan_v1")
        self.assertFalse(payload["caller_invoked"])
        self.assertFalse(payload["result_created"])
        self.assertFalse(payload["result_root_exists"])
        self.assertEqual(payload["input_present"], {
            "vcf": True,
            "map": True,
            "ids": True,
            "gaps": True,
        })
        self.assertEqual(
            payload["output_scale_risk"]["unordered_sample_pairs"], 1927666
        )
        self.assertTrue(payload["accepted_sentinel"]["present"])
        self.assertTrue(payload["jar"]["matches_expected"])
        self.assertFalse((self.root / "hapibd_v1").exists())

    def test_missing_or_mismatched_provenance_is_refused(self) -> None:
        missing_root = make_temp_dir("lr1964_hapibd_missing_prov_")
        target = missing_root / "unknown.txt"
        target.write_text("x", encoding="utf-8")
        self.assertEqual(hap.find_expected_hashes(target, missing_root), [])
        with self.assertRaises(hap.Refusal):
            hap.hash_check(target, missing_root, "unknown", True)

        bad_root = make_temp_dir("lr1964_hapibd_bad_prov_")
        bad_target = bad_root / "target.txt"
        bad_target.write_text("x", encoding="utf-8")
        (bad_root / "SHA256SUMS").write_text(
            f"{'0' * 64}  target.txt\n", encoding="utf-8"
        )
        with self.assertRaises(hap.Refusal):
            hap.hash_check(bad_target, bad_root, "target", True)


class AcceptedSentinelTests(unittest.TestCase):
    def _accepted_payload(self, root: Path) -> dict:
        path = root / "phase_v1/chr6D/ACCEPTED.json"
        return json.loads(path.read_text(encoding="utf-8"))

    def test_missing_sentinel_stops_dry_and_approved_run(self) -> None:
        root, _ids = make_1964_fixture(write_acceptance=False)
        with self.assertRaises(hap.Refusal):
            hap.dry_payload("chr6D", root)
        with self.assertRaises(hap.Refusal):
            hap.run_chrom("chr6D", root=root, approved=True)
        self.assertFalse((root / "hapibd_v1").exists())

    def test_wrong_or_missing_sentinel_fields_are_refused(self) -> None:
        root, _ids = make_1964_fixture()
        base = self._accepted_payload(root)
        wrong_values = {
            "status": "running",
            "chrom": "chr6A",
            "vcf_sha256": "0" * 64,
            "map_sha256": "0" * 64,
            "ids_sha256": "0" * 64,
            "marker_manifest_sha256": "0" * 64,
        }
        for field, value in wrong_values.items():
            payload = dict(base)
            payload[field] = value
            write_acceptance(root, payload)
            with self.subTest(field=field):
                with self.assertRaises(hap.Refusal):
                    hap.load_inputs("chr6D", root)
        payload = dict(base)
        payload["vcf_sha256"] = "A" * 64
        write_acceptance(root, payload)
        with self.assertRaises(hap.Refusal):
            hap.load_inputs("chr6D", root)
        for field in hap.ACCEPTED_REQUIRED_FIELDS:
            payload = dict(base)
            del payload[field]
            write_acceptance(root, payload)
            with self.subTest(missing=field):
                with self.assertRaises(hap.Refusal):
                    hap.load_inputs("chr6D", root)

    def test_invalid_json_and_duplicate_keys_are_refused(self) -> None:
        root, _ids = make_1964_fixture()
        accepted = root / "phase_v1/chr6D/ACCEPTED.json"
        accepted.write_text("{not-json\n", encoding="utf-8")
        with self.assertRaises(hap.Refusal):
            hap.load_inputs("chr6D", root)
        accepted.write_text(
            '{"status": "complete", "status": "complete"}\n', encoding="utf-8"
        )
        with self.assertRaises(hap.Refusal):
            hap.load_inputs("chr6D", root)

    def test_symlink_sentinel_and_missing_marker_manifest_are_refused(self) -> None:
        root, _ids = make_1964_fixture(write_acceptance=False)
        target = root / "phase_v1/chr6D/ACCEPTED.target.json"
        target.write_text("{}\n", encoding="utf-8")
        os.symlink(target, root / "phase_v1/chr6D/ACCEPTED.json")
        with self.assertRaises(hap.Refusal):
            hap.load_inputs("chr6D", root)

        missing_root, _ids = make_1964_fixture(write_marker_manifest=False)
        with self.assertRaises(hap.Refusal):
            hap.load_inputs("chr6D", missing_root)

    def test_actual_contract_file_hash_changes_are_refused(self) -> None:
        mutators = {
            "vcf": lambda root: (
                root / "phase_v1/chr6D/lr.vcf.gz"
            ).write_bytes(
                (root / "phase_v1/chr6D/lr.vcf.gz").read_bytes() + b"\n"
            ),
            "map": lambda root: (
                root / "markers_v1/chr6D/lr.map"
            ).write_text(
                (root / "markers_v1/chr6D/lr.map").read_text(encoding="utf-8")
                + "\n",
                encoding="utf-8",
            ),
            "ids": lambda root: (
                root / "cohort_v1/lr.ids"
            ).write_text(
                (root / "cohort_v1/lr.ids").read_text(encoding="utf-8") + "\n",
                encoding="utf-8",
            ),
            "marker_manifest": lambda root: (
                root / "markers_v1/chr6D/lr.manifest.json"
            ).write_text(
                (
                    root / "markers_v1/chr6D/lr.manifest.json"
                ).read_text(encoding="utf-8")
                + "\n",
                encoding="utf-8",
            ),
        }
        for name, mutate in mutators.items():
            root, _ids = make_1964_fixture()
            mutate(root)
            with self.subTest(role=name):
                with self.assertRaises(hap.Refusal):
                    hap.dry_payload("chr6D", root)

        root, _ids = make_1964_fixture()
        ids_path = root / "cohort_v1/lr.ids"
        ids_path.write_text(
            ids_path.read_text(encoding="utf-8") + "EXTRA\n", encoding="utf-8"
        )
        with self.assertRaises(hap.Refusal):
            hap.run_chrom("chr6D", root=root, approved=True)
        self.assertFalse((root / "hapibd_v1").exists())


class SafetyAndExecutionGateTests(unittest.TestCase):
    def test_run_requires_explicit_approval_before_root_access(self) -> None:
        missing_root = Path("/path/that/does/not/exist/lr1964")
        with self.assertRaises(PermissionError):
            hap.run_chrom("chr6D", root=missing_root, approved=False)
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as error:
                hap.main(["run", "--chrom", "chr6D"])
        self.assertEqual(error.exception.code, 2)

    def test_run_refuses_existing_result_directory_without_calling_jar(self) -> None:
        root = make_temp_dir("lr1964_hapibd_existing_")
        (root / "hapibd_v1" / "chr6D").mkdir(parents=True)
        with self.assertRaises(FileExistsError):
            hap.run_chrom("chr6D", root=root, approved=True)

    def test_child_address_space_limit_is_applied(self) -> None:
        workdir = make_temp_dir("lr1964_hapibd_rlimit_")
        report = workdir / "ulimit.txt"
        with report.open("w", encoding="utf-8") as handle:
            returncode, timed_out = hap._run_bounded(
                ["/bin/sh", "-c", "ulimit -v"],
                handle,
                subprocess.DEVNULL,
                timeout_seconds=30,
                cwd=workdir,
            )
        self.assertFalse(timed_out)
        self.assertEqual(returncode, 0)
        self.assertEqual(
            int(report.read_text(encoding="utf-8").strip()),
            hap.MAX_ADDRESS_SPACE_BYTES // 1024,
        )

    def test_timeout_stops_process_group(self) -> None:
        workdir = make_temp_dir("lr1964_hapibd_timeout_")
        started = time.monotonic()
        returncode, timed_out = hap._run_bounded(
            ["/bin/sh", "-c", "sleep 30"],
            subprocess.DEVNULL,
            subprocess.DEVNULL,
            timeout_seconds=1,
            cwd=workdir,
        )
        elapsed = time.monotonic() - started
        self.assertTrue(timed_out)
        self.assertLess(elapsed, 20)
        self.assertNotEqual(returncode, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
