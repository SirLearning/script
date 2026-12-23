#!/usr/bin/env python3
"""Pure-synthetic unit tests for lr1964_markers.

No input files, output files, or temporary files are created by these tests.
"""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import io
import json
import os
import stat
import types
import unittest
from pathlib import Path, PurePosixPath
from unittest import mock

import numpy as np

import lr1964_markers as m

ROOT = Path("/data/root")


def _map_data(bps: list[int], cms: list[float]) -> m.MapData:
    return m.MapData(
        np.asarray(bps, dtype=np.int64),
        np.asarray(cms, dtype=np.float64),
        tuple(f"m{index}" for index in range(len(bps))),
    )


def _candidate(bp: int, cm: float) -> m.Candidate:
    return m.Candidate(0, bp, cm, "A", "C", f"s{bp}", 0, 0)


def _make_log_text(
    *,
    chrom: str = "chr6D",
    bed_source: str = "bed_v1",
    root: Path = ROOT,
    geno: str = "0.10",
    maf: str = "0.02",
    keep: Path | None = None,
    out: Path | None = None,
    pfile: Path | None = None,
    n_samples: int = m.EXPECTED_SAMPLES,
    n_variants: int = 491_203,
    write: bool = True,
    end: bool = True,
    error: bool = False,
) -> tuple[str, Path]:
    """Build a synthetic PLINK2 lr.log with no file access."""
    log_path = root / bed_source / chrom / "lr.log"
    keep = keep or (root / "cohort_v1" / "lr.ids")
    out = out or (root / bed_source / chrom / "lr")
    pfile = pfile or (Path("/source") / f"{chrom}.plink2")
    lines = [
        "PLINK v2.0.0-a.7.13 64-bit (15 Oct 2026)",
        "Options in effect:",
        "  --allow-extra-chr",
        f"  --geno {geno}",
        f"  --keep {keep}",
        f"  --maf {maf}",
        "  --make-bed",
        "  --max-alleles 2",
        "  --nonfounders",
        f"  --out {out}",
        f"  --pfile {pfile}",
        "  --snps-only just-acgt",
        "  --threads 4",
        "",
        "Hostname: test",
        f"Working directory: {root}",
        "Start time: Mon Dec 21 00:00:00 2026",
        "",
        "Using up to 4 compute threads.",
        f"{m.EXPECTED_SAMPLES} samples (0 females, 0 males, {m.EXPECTED_SAMPLES} ambiguous; {m.EXPECTED_SAMPLES} founders) loaded from",
        f"{pfile}.psam.",
        f"--keep: {n_samples} samples remaining.",
        f"{n_samples} samples (0 females, 0 males, {n_samples} ambiguous; {n_samples} founders) remaining",
        "after main filters.",
        "Calculating allele frequencies... done.",
        f"--geno: 1 variants removed due to missing genotype data.",
        f"1 variants removed due to allele frequency threshold(s)",
        "(--maf/--max-maf/--mac/--max-mac).",
        f"{n_variants} variants remaining after main filters.",
    ]
    if write:
        for suffix in ("fam", "bim", "bed"):
            lines.extend(
                ["Writing", str(log_path.parent / f"lr.{suffix}"), "... done."]
            )
    if error:
        lines.append("Error: synthetic failure")
    if end:
        lines.append("End time: Mon Dec 21 00:00:01 2026")
    return "\n".join(lines) + "\n", log_path


class TestBedRouting(unittest.TestCase):
    def test_chr3_is_forced_to_bed_fix_v1(self) -> None:
        self.assertEqual(len(m.VALID_CHROMS), 21)
        for chrom in sorted(m.FIXED_BED_CHROMS):
            self.assertEqual(m.bed_source_name(chrom), "bed_fix_v1")
            layout = m._interface(ROOT, chrom)
            self.assertEqual(layout["bed"], ROOT / "bed_fix_v1" / chrom / "lr.bed")
            self.assertEqual(layout["bim"], ROOT / "bed_fix_v1" / chrom / "lr.bim")
            self.assertEqual(layout["fam"], ROOT / "bed_fix_v1" / chrom / "lr.fam")
            self.assertEqual(layout["log"], ROOT / "bed_fix_v1" / chrom / "lr.log")
            self.assertEqual(layout["ids"], ROOT / "cohort_v1" / "lr.ids")
            self.assertEqual(layout["map"], ROOT / "maps_v1" / f"{chrom}.map")

    def test_other_chromosomes_stay_on_bed_v1(self) -> None:
        for chrom in m.VALID_CHROMS:
            if chrom in m.FIXED_BED_CHROMS:
                continue
            self.assertEqual(m.bed_source_name(chrom), "bed_v1")
            layout = m._interface(ROOT, chrom)
            self.assertEqual(layout["bed"], ROOT / "bed_v1" / chrom / "lr.bed")
            self.assertEqual(layout["log"], ROOT / "bed_v1" / chrom / "lr.log")

    def test_invalid_chrom_rejected_by_source_rule(self) -> None:
        with self.assertRaises(m.ValidationError):
            m.bed_source_name("chr9Z")


class TestLogAudit(unittest.TestCase):
    def test_valid_log_and_numeric_equivalents(self) -> None:
        text, log_path = _make_log_text(geno="0.1", maf=".020")
        audit = m.parse_lr_log_text(text, ROOT, "chr6D", log_path)
        self.assertEqual(audit["status"], "success")
        self.assertEqual(audit["geno"], m.EXPECTED_GENO)
        self.assertEqual(audit["maf"], m.MIN_MAF)
        self.assertEqual(audit["chrom"], "chr6D")
        self.assertEqual(audit["keep"], str(ROOT / "cohort_v1" / "lr.ids"))
        self.assertEqual(audit["source_pfile"], "/source/chr6D.plink2")
        self.assertEqual(audit["n_samples_after_keep"], m.EXPECTED_SAMPLES)
        self.assertEqual(audit["n_samples_remaining"], m.EXPECTED_SAMPLES)
        self.assertEqual(audit["n_variants_remaining"], 491_203)
        self.assertEqual(len(audit["written_outputs"]), 3)
        m.validate_log_against_inputs(audit, 491_203, m.EXPECTED_SAMPLES)
        with self.assertRaises(m.ValidationError):
            m.validate_log_against_inputs(audit, 491_204, m.EXPECTED_SAMPLES)

    def test_log_rejects_wrong_provenance_or_failure(self) -> None:
        cases = {
            "geno": _make_log_text(geno="0.12"),
            "maf": _make_log_text(maf="0.03"),
            "keep": _make_log_text(keep=ROOT / "cohort_v1" / "other.ids"),
            "out": _make_log_text(out=ROOT / "bed_v1" / "chr6D" / "old"),
            "chrom": _make_log_text(pfile=Path("/source/chr6A.plink2")),
            "samples": _make_log_text(n_samples=1963),
            "variants": _make_log_text(n_variants=0),
            "write": _make_log_text(write=False),
            "end": _make_log_text(end=False),
            "error": _make_log_text(error=True),
        }
        for label, (text, log_path) in cases.items():
            with self.subTest(label=label), self.assertRaises(m.ValidationError):
                m.parse_lr_log_text(text, ROOT, "chr6D", log_path)

    def test_fix_log_requires_fix_output_prefix(self) -> None:
        good, log_path = _make_log_text(chrom="chr3A", bed_source="bed_fix_v1")
        audit = m.parse_lr_log_text(good, ROOT, "chr3A", log_path)
        self.assertEqual(audit["out"], str(ROOT / "bed_fix_v1" / "chr3A" / "lr"))
        old_text, old_log_path = _make_log_text(
            chrom="chr3A", bed_source="bed_v1"
        )
        with self.assertRaises(m.ValidationError):
            m.parse_lr_log_text(
                old_text,
                ROOT,
                "chr3A",
                ROOT / "bed_fix_v1" / "chr3A" / "lr.log",
            )


class TestSamples(unittest.TestCase):
    def test_ids_header_and_strict_1964(self) -> None:
        ids = [f"LR{i:04d}" for i in range(m.EXPECTED_SAMPLES)]
        ids_text = "#IID\n" + "\n".join(ids) + "\n"
        self.assertEqual(m.parse_ids_text(ids_text, m.EXPECTED_SAMPLES), ids)

        fam_ids = list(reversed(ids))
        fam_text = "\n".join(f"0 {iid} 0 0 0 -9" for iid in fam_ids) + "\n"
        parsed_fam = m.parse_fam_text(fam_text, m.EXPECTED_SAMPLES)
        self.assertEqual(parsed_fam, fam_ids)
        order = m.sample_permutation(parsed_fam, ids)
        np.testing.assert_array_equal(order, np.arange(m.EXPECTED_SAMPLES - 1, -1, -1))

        short_ids = "#IID\n" + "\n".join(ids[:-1]) + "\n"
        with self.assertRaises(m.ValidationError):
            m.parse_ids_text(short_ids, m.EXPECTED_SAMPLES)
        with self.assertRaises(m.ValidationError):
            m.parse_ids_text("a\na\n", 2)
        with self.assertRaises(m.ValidationError):
            m.parse_ids_text("a\nb\n", 3)
        with self.assertRaises(m.ValidationError):
            m.sample_permutation(["a"], ["b"])

    def test_fam_requires_six_columns(self) -> None:
        with self.assertRaises(m.ValidationError):
            m.parse_fam_text("0 a 0 0 0\n", 1)


class TestMap(unittest.TestCase):
    def setUp(self) -> None:
        self.text = (
            "chr6D m1 0 1000\n"
            "chr6D m2 2 2000\n"
            "chr6D m3 2.5 3000\n"
        )
        self.map_data = m.parse_map_text(self.text, "chr6D")

    def test_interpolation_inside_only(self) -> None:
        np.testing.assert_array_equal(self.map_data.bp, [1000, 2000, 3000])
        np.testing.assert_array_equal(self.map_data.cm, [0.0, 2.0, 2.5])
        positions = np.asarray([999, 1000, 1500, 2000, 2500, 3000, 3001], dtype=np.int64)
        cm, inside = m.interpolate_cm(positions, self.map_data.bp, self.map_data.cm)
        np.testing.assert_array_equal(inside, [False, True, True, True, True, True, False])
        self.assertTrue(np.isnan(cm[0]))
        self.assertAlmostEqual(float(cm[1]), 0.0)
        self.assertAlmostEqual(float(cm[2]), 1.0)
        self.assertAlmostEqual(float(cm[3]), 2.0)
        self.assertAlmostEqual(float(cm[4]), 2.25)
        self.assertAlmostEqual(float(cm[5]), 2.5)
        self.assertTrue(np.isnan(cm[6]))

    def test_map_validation(self) -> None:
        with self.assertRaises(m.ValidationError):
            m.parse_map_text("chr6D m1 0 1000\n", "chr6D")
        with self.assertRaises(m.ValidationError):
            m.parse_map_text("chr6D m1 0 1000\nchr6D m2 1 1000\n", "chr6D")
        with self.assertRaises(m.ValidationError):
            m.parse_map_text("chr6D m1 2 1000\nchr6D m2 1 2000\n", "chr6D")
        with self.assertRaises(m.ValidationError):
            m.parse_map_text(self.text, "chr1A")
        with self.assertRaises(m.ValidationError):
            m.parse_map_text("chr6D m1 0 1000\nchr6D m1 1 2000\n", "chr6D")


class TestBedAndGenotypes(unittest.TestCase):
    def test_decode_reorder_and_gt(self) -> None:
        packed = np.asarray([[0x93, 0x6C], [0xE4, 0xE4]], dtype=np.uint8)
        order = np.asarray([7, 0, 5], dtype=np.int64)
        decoded = m.decode_bed_rows(packed, order)
        np.testing.assert_array_equal(decoded, [[1, 3, 3], [3, 0, 1]])
        self.assertEqual(m.format_gt_row(decoded[0]), "./.\t0/0\t0/0")
        self.assertEqual(
            m.format_gt_row(np.asarray([0, 1, 2, 3], dtype=np.uint8)),
            "1/1\t./.\t0/1\t0/0",
        )
        self.assertEqual(
            m.format_gt_row(np.asarray([3, 3], dtype=np.uint8)),
            "0/0\t0/0",
        )

    def test_counts(self) -> None:
        codes = np.asarray(
            [
                [0, 0, 1, 2, 3],
                [0, 0, 0, 0, 0],
            ],
            dtype=np.uint8,
        )
        counts = m.genotype_counts(codes)
        np.testing.assert_array_equal(counts.missing, [1, 0])
        np.testing.assert_array_equal(counts.het, [1, 0])
        np.testing.assert_array_equal(counts.alt, [5, 10])
        np.testing.assert_array_equal(counts.ref, [3, 0])
        np.testing.assert_array_equal(m.all_complete_homozygous(counts), [False, True])

    def test_thresholds_use_1964_sample_denominators(self) -> None:
        missing = np.asarray([196, 197, 0, 0, 0, 0, 0, 196, 0], dtype=np.int64)
        het = np.asarray([0, 0, 39, 40, 0, 0, 0, 0, 0], dtype=np.int64)
        alt = np.asarray([1964, 1964, 1964, 1964, 78, 79, 0, 3536, 1964], dtype=np.int64)
        ref = np.asarray([1964, 1964, 1964, 1964, 3850, 3849, 3928, 0, 1964], dtype=np.int64)
        counts = m.SiteCounts(missing, het, alt, ref)
        masks = m.site_filter_masks(counts, m.EXPECTED_SAMPLES)
        np.testing.assert_array_equal(
            masks["missing_ok"], [True, False, True, True, True, True, True, True, True]
        )
        np.testing.assert_array_equal(
            masks["het_ok"], [True, True, True, False, True, True, True, True, True]
        )
        np.testing.assert_array_equal(
            masks["maf_ok"], [True, True, True, True, False, True, False, False, True]
        )
        np.testing.assert_array_equal(
            masks["site_pass"],
            [True, False, True, False, False, True, False, False, True],
        )

    def test_sample_counts(self) -> None:
        codes = np.asarray(
            [
                [0, 1, 2, 3],
                [0, 0, 3, 3],
                [1, 1, 2, 2],
            ],
            dtype=np.uint8,
        )
        counts = m.SampleSiteCounts(4)
        counts.add(codes)
        result = counts.as_dict()
        self.assertEqual(result["n_sites"], 3)
        self.assertEqual(result["all_samples_complete_homozygous_sites"], 1)
        self.assertEqual(result["missing"], [1, 2, 0, 0])
        self.assertEqual(result["heterozygous"], [0, 0, 2, 1])
        self.assertEqual(result["homozygous"], [2, 1, 1, 2])
        self.assertEqual(result["called"], [2, 1, 3, 3])
        self.assertEqual(result["missing_fraction"], [1 / 3, 2 / 3, 0.0, 0.0])


class TestRecomputedQuality(unittest.TestCase):
    def test_recomputed_missing_above_ten_percent_is_fatal(self) -> None:
        ok = m.SiteCounts(
            np.asarray([196], dtype=np.int64),
            np.asarray([0], dtype=np.int64),
            np.asarray([1768], dtype=np.int64),
            np.asarray([1768], dtype=np.int64),
        )
        m.require_recomputed_site_quality(ok, m.EXPECTED_SAMPLES)
        bad = m.SiteCounts(
            np.asarray([197], dtype=np.int64),
            np.asarray([1], dtype=np.int64),
            np.asarray([1767], dtype=np.int64),
            np.asarray([1767], dtype=np.int64),
        )
        with self.assertRaisesRegex(m.ValidationError, "missing >10%"):
            m.require_recomputed_site_quality(bad, m.EXPECTED_SAMPLES)

    def test_recomputed_maf_below_two_percent_is_fatal(self) -> None:
        ok = m.SiteCounts(
            np.asarray([0], dtype=np.int64),
            np.asarray([1], dtype=np.int64),
            np.asarray([79], dtype=np.int64),
            np.asarray([3849], dtype=np.int64),
        )
        m.require_recomputed_site_quality(ok, m.EXPECTED_SAMPLES)
        bad = m.SiteCounts(
            np.asarray([0], dtype=np.int64),
            np.asarray([0], dtype=np.int64),
            np.asarray([78], dtype=np.int64),
            np.asarray([3850], dtype=np.int64),
        )
        with self.assertRaisesRegex(m.ValidationError, "MAF <2%"):
            m.require_recomputed_site_quality(bad, m.EXPECTED_SAMPLES)


class TestMaskSidecars(unittest.TestCase):
    def test_anchor_gap_counts_are_strictly_greater(self) -> None:
        counts = m.anchor_gap_threshold_counts(
            np.asarray([1000, 2_001_000, 4_002_001], dtype=np.int64),
            np.asarray([0.0, 2.0, 4.0001], dtype=np.float64),
        )
        self.assertEqual(counts["anchor_gaps_gt_2mb"], 1)
        self.assertEqual(counts["anchor_gaps_eq_2mb"], 1)
        self.assertEqual(counts["anchor_steps_gt_2cm"], 1)
        self.assertEqual(counts["anchor_steps_eq_2cm"], 1)
        self.assertNotIn("anchor_gaps_ge_2mb", counts)

    def test_resolution_boundary_anchor_and_outside(self) -> None:
        map_data = _map_data(
            [1000, 2_001_000, 4_002_001],
            [0.0, 2.0, 2.0],
        )
        sites = np.asarray(
            [1000, 1_500_000, 2_001_000, 3_000_000, 4_002_001],
            dtype=np.int64,
        )
        classified = m.classify_resolution(sites, map_data)
        np.testing.assert_array_equal(
            classified["at_anchor"], [True, False, True, False, True]
        )
        np.testing.assert_array_equal(
            classified["low_resolution"], [False, False, False, True, False]
        )
        np.testing.assert_array_equal(
            classified["left_anchor_bp"],
            [1000, 1000, 2_001_000, 2_001_000, 4_002_001],
        )
        np.testing.assert_array_equal(
            classified["right_anchor_bp"],
            [1000, 2_001_000, 2_001_000, 4_002_001, 4_002_001],
        )
        np.testing.assert_array_equal(
            classified["anchor_gap_bp"], [0, 2_000_000, 0, 2_001_001, 0]
        )
        np.testing.assert_array_equal(
            classified["anchor_gap_cm"], [0.0, 2.0, 0.0, 0.0, 0.0]
        )
        for outside in (999, 4_002_002):
            with self.subTest(outside=outside), self.assertRaises(m.ValidationError):
                m.classify_resolution(np.asarray([outside]), map_data)

        cm_only = _map_data(
            [1000, 2_001_000],
            [0.0, 2.0001],
        )
        cm_classified = m.classify_resolution(
            np.asarray([1000, 500_000, 2_001_000]), cm_only
        )
        np.testing.assert_array_equal(
            cm_classified["low_resolution"], [False, True, False]
        )

    def test_resolution_tsv_and_hole_equality(self) -> None:
        map_data = _map_data(
            [1000, 2_001_000, 4_002_001],
            [0.0, 2.0, 2.0],
        )
        selection = [
            _candidate(1000, 0.0),
            _candidate(1_500_000, 1.0),
            _candidate(2_001_000, 2.0),
            _candidate(3_000_000, 2.0),
            _candidate(4_002_001, 2.0),
        ]
        result = m.build_mask_sidecars("chr6D", selection, map_data)
        self.assertEqual(set(result["records"]), set(m.MASK_FILENAMES))
        for name, text in result["texts"].items():
            raw = text.encode("utf-8")
            self.assertEqual(result["records"][name]["bytes"], len(raw))
            self.assertEqual(
                result["records"][name]["sha256"], hashlib.sha256(raw).hexdigest()
            )
        lines = result["texts"]["lr.resolution.tsv"].splitlines()
        self.assertEqual(lines[0], "\t".join(m.RESOLUTION_HEADER))
        self.assertEqual(
            lines[2],
            "chr6D\t1500000\t1\thigh\t0\t0\t1000\t2001000\t2000000\t2",
        )
        self.assertEqual(
            lines[3],
            "chr6D\t2001000\t2\thigh\t0\t1\t2001000\t2001000\t0\t0",
        )
        self.assertEqual(
            lines[4],
            "chr6D\t3000000\t2\tlow\t1\t0\t2001000\t4002001\t2001001\t0",
        )
        summary = result["summary"]["resolution"]
        self.assertEqual(summary["n_selected_markers"], 5)
        self.assertEqual(summary["n_high_resolution"], 4)
        self.assertEqual(summary["n_low_resolution"], 1)
        self.assertEqual(summary["n_at_anchor"], 3)
        self.assertEqual(summary["anchor_gaps_gt_2mb"], 1)
        self.assertEqual(summary["anchor_gaps_eq_2mb"], 1)
        self.assertEqual(summary["anchor_steps_gt_2cm"], 0)
        self.assertEqual(summary["anchor_steps_eq_2cm"], 1)

    def test_holes_strict_threshold_and_equality(self) -> None:
        selection = [
            _candidate(1000, 0.0),
            _candidate(2_001_000, 2.0),
            _candidate(4_002_001, 4.0),
            _candidate(4_003_001, 6.25),
            _candidate(4_004_001, 8.25),
        ]
        map_data = _map_data([1000, 4_004_001], [0.0, 8.25])
        result = m.build_mask_sidecars("chr6D", selection, map_data)
        holes = result["summary"]["holes"]
        self.assertEqual(holes["n_adjacent_pairs"], 4)
        self.assertEqual(holes["n_holes"], 2)
        self.assertEqual(holes["holes_gap_bp_gt_2mb"], 1)
        self.assertEqual(holes["holes_gap_cm_gt_2cm"], 1)
        self.assertEqual(holes["holes_both_gt"], 0)
        self.assertEqual(holes["adjacent_gaps_bp_eq_2mb"], 1)
        self.assertEqual(holes["adjacent_gaps_cm_eq_2cm"], 3)
        self.assertEqual(holes["max_hole_gap_bp"], 2_001_001)
        self.assertEqual(holes["max_hole_gap_cm"], 2.25)
        lines = result["texts"]["lr.holes.tsv"].splitlines()
        self.assertEqual(lines[0], "\t".join(m.HOLES_HEADER))
        self.assertEqual(len(lines), 3)
        self.assertEqual(lines[1], "chr6D\t2001000\t4002001\t2")
        self.assertEqual(lines[2], "chr6D\t4002001\t4003001\t2.25")


class TestBimAudit(unittest.TestCase):
    def test_duplicate_groups_spanning_chunks(self) -> None:
        lines = [
            "chr6D m1 0 100 A C\n",
            "chr6D m2 0 100 A C\n",
            "chr6D m3 0 100 A G\n",
            "chr6D m4 0 200 C T\n",
        ]
        validator = m.BimValidator("chr6D")
        block1 = validator.consume(lines[:2], 0)
        self.assertEqual(block1.ids, ("m1", "m2"))
        np.testing.assert_array_equal(block1.bp, [100, 100])
        block2 = validator.consume(lines[2:], 2)
        self.assertEqual(block2.ids, ("m3", "m4"))
        np.testing.assert_array_equal(block2.bp, [100, 200])
        validator.finish()
        summary = validator.summary()
        self.assertEqual(summary["n_records"], 4)
        self.assertEqual(summary["duplicate_coordinate_records"], 2)
        self.assertEqual(summary["duplicate_coordinate_groups"], 1)
        self.assertEqual(summary["allele_conflict_groups"], 1)
        self.assertEqual(summary["first_bp"], 100)
        self.assertEqual(summary["last_bp"], 200)
        self.assertTrue(summary["examples"][0]["allele_conflict"])
        self.assertEqual(summary["examples"][0]["duplicate_records"], 2)

    def test_bim_sort_and_allele_validation(self) -> None:
        with self.assertRaises(m.ValidationError):
            m.BimValidator("chr6D").consume(
                ["chr6D m1 0 100 A C\n", "chr6D m2 0 99 A C\n"], 0
            )
        with self.assertRaises(m.ValidationError):
            m.BimValidator("chr6D").consume(["chr6D m1 0 100 A N\n"], 0)
        with self.assertRaises(m.ValidationError):
            m.BimValidator("chr6D").consume(["chr1A m1 0 100 A C\n"], 0)
        with self.assertRaises(m.ValidationError):
            m.BimValidator("chr6D").consume(["chr6D m1 0 100 A\n"], 0)


class TestGridsAndSelection(unittest.TestCase):
    def test_bin_edges_and_centres(self) -> None:
        bins = m.cm_bin_indices(np.asarray([0.001, 0.0049999, 0.005, 0.0050001]))
        np.testing.assert_array_equal(bins, [0, 0, 1, 1])
        np.testing.assert_allclose(m.cm_bin_centers(np.asarray([0, 1])), [0.0025, 0.0075])
        physical = m.physical_bin_indices(np.asarray([0, 99_999, 100_000, 150_000]))
        np.testing.assert_array_equal(physical, [0, 0, 1, 1])
        np.testing.assert_allclose(m.physical_bin_centers(np.asarray([0, 1])), [50_000, 150_000])

    def test_priority_and_union_key(self) -> None:
        bins = np.asarray([10, 10, 10, 10, 10, 10, 10, 20], dtype=np.int64)
        missing = np.asarray([1, 0, 0, 0, 0, 0, 0, 5], dtype=np.int64)
        het = np.asarray([0, 5, 0, 0, 0, 0, 0, 0], dtype=np.int64)
        distance = np.asarray([0.1, 0.2, 0.3, 0.05, 0.05, 0.05, 0.05, 0.4])
        bp = np.asarray([100, 90, 110, 120, 115, 115, 115, 50], dtype=np.int64)
        rows = np.asarray([0, 1, 2, 3, 4, 5, 6, 7], dtype=np.int64)
        chosen = m.best_per_bin_indices(bins, missing, het, distance, bp, rows)
        np.testing.assert_array_equal(chosen, [4, 7])
        empty = np.empty(0, dtype=np.int64)
        self.assertEqual(
            m.best_per_bin_indices(empty, empty, empty, empty, empty, empty).size, 0
        )

    def test_finalize_has_one_record_per_coordinate(self) -> None:
        map_best = {
            1: ((0, 0, 0.0, 100, 10), m.Candidate(10, 100, 1.0, "A", "C", "s10", 0, 0)),
            2: ((0, 0, 0.1, 300, 12), m.Candidate(12, 300, 1.5, "A", "C", "s12", 0, 0)),
        }
        physical_best = {
            1: ((1, 0, 0.0, 100, 11), m.Candidate(11, 100, 1.0, "G", "T", "s11", 1, 0)),
            3: ((0, 1, 0.2, 200, 20), m.Candidate(20, 200, 1.2, "A", "C", "s20", 0, 1)),
        }
        selected, summary = m.finalize_selection(map_best, physical_best)
        self.assertEqual([c.bp for c in selected], [100, 200, 300])
        self.assertEqual([c.row for c in selected], [10, 20, 12])
        self.assertEqual(len({c.bp for c in selected}), len(selected))
        self.assertEqual(summary["n_union_rows"], 4)
        self.assertEqual(summary["n_selected"], 3)
        self.assertEqual(summary["n_coordinate_collapses"], 1)
        self.assertEqual(summary["n_coordinate_conflicts_after_collapse"], 1)
        self.assertEqual(summary["n_selected_coordinates_with_both_grids"], 1)
        self.assertEqual(summary["n_selected_from_map_grid_only"], 2)
        self.assertEqual(summary["n_selected_from_physical_grid_only"], 1)
        self.assertEqual(summary["n_selected_from_both_grids"], 0)


class TestFormats(unittest.TestCase):
    def test_vcf_and_map_records(self) -> None:
        candidate = m.Candidate(0, 123, 0.1, "A", "G", "source", 0, 0)
        codes = np.asarray([0, 1, 2, 3], dtype=np.uint8)
        self.assertEqual(
            m.format_vcf_record("chr6D", candidate, codes),
            "chr6D\t123\tchr6D:123\tG\tA\t.\t.\t.\tGT\t1/1\t./.\t0/1\t0/0",
        )
        self.assertEqual(
            m.format_map_record("chr6D", candidate),
            "chr6D\tchr6D:123\t" + format(0.1, ".17g") + "\t123",
        )

    def test_gt_orientation_follows_bim_a1_a2(self) -> None:
        # chr6D source pvar row 35-46234 has REF=A ALT=G; lr.bim has A1=G A2=A.
        candidate = m.Candidate(0, 46234, 0.1, "G", "A", "35-46234", 0, 0)
        codes = np.asarray([0, 1, 2, 3], dtype=np.uint8)
        self.assertEqual(
            m.format_vcf_record("chr6D", candidate, codes),
            "chr6D\t46234\tchr6D:46234\tA\tG\t.\t.\t.\tGT\t1/1\t./.\t0/1\t0/0",
        )

    def test_vcf_header(self) -> None:
        ids = [f"LR{i:04d}" for i in range(m.EXPECTED_SAMPLES)]
        header = m.make_vcf_header("chr6D", 1_000_000, ids)
        self.assertEqual(header[0], "##fileformat=VCFv4.2")
        self.assertEqual(header[2], "##contig=<ID=chr6D,length=1000000>")
        fields = header[4].split("\t")
        self.assertEqual(fields[:9], ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"])
        self.assertEqual(fields[9:], ids)
        with self.assertRaises(m.ValidationError):
            m.make_vcf_header("chr6D", 1_000_000, ids[:-1])


class _FakeBytesWriter(io.BytesIO):
    def __init__(self, fs: "_FakeFS", path: str) -> None:
        super().__init__()
        self._fs = fs
        self._path = path

    def close(self) -> None:
        if not self.closed:
            self._fs.files[self._path] = self.getvalue()
        super().close()


class _FakeTextWriter(io.StringIO):
    def __init__(self, fs: "_FakeFS", path: str, encoding: str) -> None:
        super().__init__()
        self._fs = fs
        self._path = path
        self._encoding = encoding

    def close(self) -> None:
        if not self.closed:
            self._fs.files[self._path] = self.getvalue().encode(self._encoding)
        super().close()


class _FakeFS:
    def __init__(self) -> None:
        self.files: dict[str, bytes] = {}
        self.dirs: set[str] = set()

    def add_dir(self, path: object) -> None:
        pure = PurePosixPath(str(path))
        for parent in (pure, *pure.parents):
            self.dirs.add(str(parent))

    def add_file(self, path: object, data: bytes) -> None:
        pure = PurePosixPath(str(path))
        if str(pure.parent) not in self.dirs:
            raise FileNotFoundError(str(pure.parent))
        if str(pure) in self.files or str(pure) in self.dirs:
            raise FileExistsError(str(pure))
        self.files[str(pure)] = data

    def remove_file(self, path: object) -> None:
        self.files.pop(str(PurePosixPath(str(path))))

    def path(self, path: object) -> "_FakePath":
        return _FakePath(self, str(path))

    def children(self, directory: str) -> set[str]:
        directory = str(PurePosixPath(directory))
        prefix = "/" if directory == "/" else directory + "/"
        names: set[str] = set()
        for key in (*self.files, *self.dirs):
            if key.startswith(prefix) and key != directory:
                rest = key[len(prefix) :]
                if rest and "/" not in rest:
                    names.add(rest)
        return names


class _FakePath:
    def __init__(self, fs: _FakeFS, path: str) -> None:
        self._fs = fs
        self._path = str(PurePosixPath(path))

    def __str__(self) -> str:
        return self._path

    def __repr__(self) -> str:
        return f"_FakePath({self._path!r})"

    def __fspath__(self) -> str:
        return self._path

    def __truediv__(self, other: object) -> "_FakePath":
        return _FakePath(self._fs, str(PurePosixPath(self._path) / str(other)))

    def __eq__(self, other: object) -> bool:
        return isinstance(other, _FakePath) and self._path == other._path

    def __hash__(self) -> int:
        return hash(self._path)

    @property
    def parent(self) -> "_FakePath":
        return _FakePath(self._fs, str(PurePosixPath(self._path).parent))

    @property
    def name(self) -> str:
        return PurePosixPath(self._path).name

    @property
    def is_absolute(self) -> bool:
        return PurePosixPath(self._path).is_absolute()

    def exists(self) -> bool:
        return self._path in self._fs.files or self._path in self._fs.dirs

    def is_symlink(self) -> bool:
        return False

    def is_dir(self) -> bool:
        return self._path in self._fs.dirs

    def is_file(self) -> bool:
        return self._path in self._fs.files

    def stat(self):
        if self._path in self._fs.files:
            size = len(self._fs.files[self._path])
            mode = stat.S_IFREG | 0o600
        elif self._path in self._fs.dirs:
            size = 0
            mode = stat.S_IFDIR | 0o700
        else:
            raise FileNotFoundError(self._path)
        return types.SimpleNamespace(
            st_size=size,
            st_mode=mode,
            st_uid=os.getuid(),
        )

    def lstat(self):
        return self.stat()

    def resolve(self, strict: bool = False) -> "_FakePath":
        if strict and not self.exists():
            raise FileNotFoundError(self._path)
        return self

    def mkdir(self, mode: int = 0o777, parents: bool = False, exist_ok: bool = False) -> None:
        if self.exists():
            if not self.is_dir() or not exist_ok:
                raise FileExistsError(self._path)
            return
        parent = str(PurePosixPath(self._path).parent)
        if parent not in self._fs.dirs:
            if not parents:
                raise FileNotFoundError(parent)
            self._fs.add_dir(parent)
        self._fs.add_dir(self._path)

    def iterdir(self):
        if not self.is_dir():
            raise NotADirectoryError(self._path)
        for name in sorted(self._fs.children(self._path)):
            yield _FakePath(self._fs, str(PurePosixPath(self._path) / name))

    def open(
        self,
        mode: str = "r",
        buffering: int = -1,
        encoding: str | None = None,
        errors: str | None = None,
        newline: str | None = None,
    ):
        del buffering
        binary = "b" in mode
        writing = "x" in mode or "w" in mode
        if writing:
            if self.exists():
                raise FileExistsError(self._path)
            if str(PurePosixPath(self._path).parent) not in self._fs.dirs:
                raise FileNotFoundError(str(PurePosixPath(self._path).parent))
            if binary:
                return _FakeBytesWriter(self._fs, self._path)
            return _FakeTextWriter(self._fs, self._path, encoding or "utf-8")
        if self._path not in self._fs.files:
            raise FileNotFoundError(self._path)
        data = self._fs.files[self._path]
        if binary:
            return io.BytesIO(data)
        return io.TextIOWrapper(
            io.BytesIO(data),
            encoding=encoding or "utf-8",
            errors=errors,
            newline=newline,
        )

    def read_bytes(self) -> bytes:
        if self._path not in self._fs.files:
            raise FileNotFoundError(self._path)
        return self._fs.files[self._path]

    def read_text(
        self, encoding: str | None = None, errors: str | None = None
    ) -> str:
        return self.read_bytes().decode(encoding or "utf-8", errors or "strict")


def _fake_assert_owned_path(path, uid, *, directory):
    del uid, directory
    return path


def _fake_check_output(root, chrom, uid):
    del uid
    markers = root / "markers_v1"
    if markers.exists():
        raise m.ValidationError(f"fresh output required; already exists: {markers}")
    out = markers / chrom
    if out.is_symlink() or out.exists():
        raise m.ValidationError(f"fresh output required; already exists: {out}")
    return markers, out


def _fake_memmap(
    filename,
    dtype=np.uint8,
    mode="r",
    offset=0,
    shape=None,
    order="C",
):
    del mode, order
    data = filename.read_bytes()
    count = int(np.prod(shape)) if shape is not None else -1
    return np.frombuffer(data, dtype=dtype, offset=offset, count=count).reshape(shape)


class TestSyntheticEndToEnd(unittest.TestCase):
    """Run execute and recovery end to end against an in-memory filesystem."""

    chrom = "chr6D"

    def _io_stack(self):
        stack = contextlib.ExitStack()
        stack.enter_context(
            mock.patch.object(m, "_assert_owned_path", _fake_assert_owned_path)
        )
        stack.enter_context(mock.patch.object(m, "_check_output", _fake_check_output))
        stack.enter_context(mock.patch.object(m.np, "memmap", _fake_memmap))
        return stack

    def _make_inputs(self):
        fs = _FakeFS()
        root = fs.path(m.RECOVERY_ROOT)
        chrom = self.chrom
        fs.add_dir(root / "bed_v1" / chrom)
        fs.add_dir(root / "cohort_v1")
        fs.add_dir(root / "maps_v1")

        ids = [f"LR{i:04d}" for i in range(m.EXPECTED_SAMPLES)]
        ids_text = "\n".join(ids) + "\n"
        fam_text = "\n".join(f"0 {iid} 0 0 0 -9" for iid in ids) + "\n"
        fs.add_file(root / "cohort_v1" / "lr.ids", ids_text.encode("utf-8"))
        fs.add_file(
            root / "bed_v1" / chrom / "lr.fam", fam_text.encode("utf-8")
        )

        map_text = (
            f"{chrom} m1 0 1000\n"
            f"{chrom} m2 2 2001000\n"
        )
        fs.add_file(
            root / "maps_v1" / f"{chrom}.map", map_text.encode("utf-8")
        )

        bim_text = (
            f"{chrom} s1 0.5 500000 G A\n"
            f"{chrom} s2 1.0 1000000 G A\n"
            f"{chrom} s3 1.5 1500000 G A\n"
        )
        fs.add_file(
            root / "bed_v1" / chrom / "lr.bim", bim_text.encode("utf-8")
        )

        n_samples = m.EXPECTED_SAMPLES
        width = (n_samples + 3) // 4
        codes = np.full(n_samples, 3, dtype=np.uint8)
        codes[:40] = 0
        padded = np.zeros(width * 4, dtype=np.uint8)
        padded[:n_samples] = codes
        packed = np.zeros(width, dtype=np.uint8)
        for shift in range(4):
            packed |= (padded[shift::4] << (2 * shift)).astype(np.uint8)
        bed_bytes = m.BED_MAGIC + b"".join(packed.tobytes() for _ in range(3))
        fs.add_file(
            root / "bed_v1" / chrom / "lr.bed", bed_bytes
        )

        log_text, log_path = _make_log_text(
            root=root,
            chrom=chrom,
            bed_source="bed_v1",
            n_variants=3,
        )
        fs.add_file(log_path, log_text.encode("utf-8"))
        layout = m._interface(root, chrom)
        log_audit = m.audit_lr_log(layout["log"], root, chrom)
        return fs, root, ids, layout, log_audit

    def _execute_synthetic(self):
        fs, root, ids, layout, log_audit = self._make_inputs()
        with self._io_stack():
            result = m._execute(root, self.chrom, os.getuid(), layout, log_audit)
        self.assertEqual(result["status"], "complete")
        return fs, root, ids, layout, log_audit

    def _partial_recovery_state(self):
        fs, root, ids, layout, log_audit = self._execute_synthetic()
        out = root / "markers_v1" / self.chrom
        fs.remove_file(out / "lr.stats.json")
        fs.remove_file(out / "lr.manifest.json")
        return fs, root, ids, layout, log_audit

    def _input_allowlist(self, fs, root):
        layout = m._interface(root, self.chrom)
        return {
            name: {
                "sha256": m.sha256_file(path),
                "bytes": path.stat().st_size,
            }
            for name, path in layout.items()
        }

    def _output_allowlist(self, fs, root):
        out = root / "markers_v1" / self.chrom
        return {
            name: {
                "sha256": hashlib.sha256(fs.files[str(out / name)]).hexdigest(),
                "bytes": len(fs.files[str(out / name)]),
            }
            for name in m.RECOVERY_FIXED_OUTPUTS
        }

    def _recovery_stack(self, fs, root):
        stack = self._io_stack()
        stack.enter_context(
            mock.patch.object(
                m, "RECOVERY_FIXED_INPUTS", self._input_allowlist(fs, root)
            )
        )
        stack.enter_context(
            mock.patch.object(
                m, "RECOVERY_FIXED_OUTPUTS", self._output_allowlist(fs, root)
            )
        )
        return stack

    def _paths(self, root):
        out = root / "markers_v1" / self.chrom
        return {
            "out": out,
            "vcf": out / "lr.vcf.gz",
            "map": out / "lr.map",
            "resolution": out / "lr.resolution.tsv",
            "holes": out / "lr.holes.tsv",
            "stats": out / "lr.stats.json",
            "manifest": out / "lr.manifest.json",
        }

    def test_execute_writes_stats_manifest_and_ph_fields(self) -> None:
        fs, root, ids, layout, log_audit = self._execute_synthetic()
        paths = self._paths(root)
        stats = json.loads(fs.files[str(paths["stats"])].decode("utf-8"))
        manifest = json.loads(fs.files[str(paths["manifest"])].decode("utf-8"))

        self.assertEqual(stats["parameters"]["expected_log_maf"], 0.02)
        self.assertEqual(stats["n_samples"], m.EXPECTED_SAMPLES)
        self.assertEqual(stats["sample_order"], ids)
        self.assertNotIn("recovery", stats)
        self.assertEqual(manifest["schema"], "wheat_lr1964_markers.manifest.v1")
        self.assertEqual(manifest["status"], "complete")
        self.assertEqual(manifest["mode"], "execute")
        self.assertEqual(manifest["n_selected_markers"], 3)
        self.assertEqual(
            set(manifest["outputs"]),
            {
                "lr.vcf.gz",
                "lr.map",
                "lr.resolution.tsv",
                "lr.holes.tsv",
                "lr.stats.json",
            },
        )
        self.assertEqual(set(manifest["inputs"]), set(m.RECOVERY_FIXED_INPUTS))
        for name, path in layout.items():
            self.assertEqual(
                manifest["inputs"][name]["sha256"], m.sha256_file(path)
            )
            self.assertEqual(
                manifest["inputs"][name]["bytes"], path.stat().st_size
            )
        self.assertEqual(manifest["sample_order"], "cohort_v1/lr.ids")
        self.assertEqual(manifest["alignment_key"], "chrom:bp (VCF ID and MAP ID)")
        self.assertEqual(manifest["ref_alt_mapping"], "REF=BIM_A2, ALT=BIM_A1")
        for name, entry in manifest["outputs"].items():
            path = paths[
                {
                    "lr.vcf.gz": "vcf",
                    "lr.map": "map",
                    "lr.resolution.tsv": "resolution",
                    "lr.holes.tsv": "holes",
                    "lr.stats.json": "stats",
                }[name]
            ]
            self.assertEqual(
                entry["sha256"], hashlib.sha256(fs.files[str(path)]).hexdigest()
            )
            self.assertEqual(entry["bytes"], len(fs.files[str(path)]))

        with gzip.GzipFile(
            fileobj=io.BytesIO(fs.files[str(paths["vcf"])]), mode="rb"
        ) as handle:
            vcf_text = handle.read().decode("utf-8")
        lines = vcf_text.splitlines()
        self.assertEqual(len(lines), 5 + manifest["n_selected_markers"])
        header = lines[4].split("\t")
        self.assertEqual(header[9:], ids)
        for record in lines[5:]:
            fields = record.split("\t")
            self.assertEqual(len(fields), 9 + m.EXPECTED_SAMPLES)
            self.assertEqual(fields[0], self.chrom)
            self.assertEqual(fields[8], "GT")
            gt = fields[9:]
            self.assertEqual(gt.count("1/1"), 40)
            self.assertEqual(gt.count("0/0"), 1924)
            self.assertTrue(set(gt).issubset({"1/1", "0/0", "0/1", "./."}))

    def test_recover_preflight_verifies_without_any_write(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        self.assertFalse((root / "markers_v1" / self.chrom / "lr.stats.json").exists())
        self.assertFalse((root / "markers_v1" / self.chrom / "lr.manifest.json").exists())
        files_before = dict(fs.files)
        dirs_before = set(fs.dirs)
        with self._recovery_stack(fs, root):
            result = m._recover(
                root, self.chrom, os.getuid(), layout, log_audit, write=False
            )
        self.assertEqual(result["mode"], "recover_preflight")
        self.assertEqual(result["status"], "ready")
        self.assertEqual(result["writes"], 0)
        self.assertEqual(fs.files, files_before)
        self.assertEqual(fs.dirs, dirs_before)
        self.assertTrue(result["recomputed_artifacts"]["lr.vcf.gz"]["content_sha256"])
        self.assertEqual(result["vcf_line_count"], 8)
        self.assertEqual(result["vcf_content_sha256"], result["recomputed_artifacts"]["lr.vcf.gz"]["content_sha256"])
        self.assertEqual(
            result["original_runner_sha256"], m.RECOVERY_ORIGINAL_RUNNER_SHA256
        )
        self.assertNotEqual(
            result["planned_stats_sha256"], result["preview_stats_sha256"]
        )
        self.assertEqual(
            result["recovery_runner_sha256"], m.sha256_file(Path(m.__file__).resolve())
        )

    def test_recover_writes_only_stats_and_manifest_last_complete(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        paths = self._paths(root)
        original = {
            name: fs.files[str(paths[key])]
            for name, key in (
                ("lr.vcf.gz", "vcf"),
                ("lr.map", "map"),
                ("lr.resolution.tsv", "resolution"),
                ("lr.holes.tsv", "holes"),
            )
        }
        with self._recovery_stack(fs, root):
            preflight = m._recover(
                root, self.chrom, os.getuid(), layout, log_audit, write=False
            )
            writes: list[tuple[str, str | None]] = []
            real_write_json = m._write_json

            def recording_write_json(path, data):
                writes.append((path.name, data.get("status")))
                return real_write_json(path, data)

            with mock.patch.object(m, "_write_json", recording_write_json):
                result = m._recover(
                    root, self.chrom, os.getuid(), layout, log_audit, write=True
                )
            self.assertEqual(
                writes,
                [("lr.stats.json", None), ("lr.manifest.json", "complete")],
            )
            self.assertEqual(result["status"], "complete")
            self.assertEqual(result["writes"], 2)
            actual_stats_sha = hashlib.sha256(fs.files[str(paths["stats"])]).hexdigest()
            self.assertEqual(actual_stats_sha, preflight["planned_stats_sha256"])
            stats = json.loads(fs.files[str(paths["stats"])].decode("utf-8"))
            manifest = json.loads(fs.files[str(paths["manifest"])].decode("utf-8"))
            self.assertTrue(paths["stats"].exists())
            self.assertTrue(paths["manifest"].exists())
            self.assertEqual(
                stats["recovery"]["stats_written_exclusively"], True
            )
            self.assertEqual(stats["parameters"]["expected_log_maf"], 0.02)
            self.assertEqual(stats["recovery"]["content_equal"],
                             {
                                 "lr.vcf.gz": True,
                                 "lr.map": True,
                                 "lr.resolution.tsv": True,
                                 "lr.holes.tsv": True,
                             })
            self.assertEqual(
                manifest["recovery"]["original_runner"]["sha256"],
                m.RECOVERY_ORIGINAL_RUNNER_SHA256,
            )
            self.assertEqual(
                manifest["recovery"]["recovery_runner"]["sha256"],
                m.sha256_file(Path(m.__file__).resolve()),
            )
            self.assertNotEqual(
                manifest["recovery"]["original_runner"]["sha256"],
                manifest["recovery"]["recovery_runner"]["sha256"],
            )
            self.assertEqual(
                manifest["recovery"]["original_failure"]["exception"], "NameError"
            )
            self.assertFalse(manifest["recovery"]["original_artifacts_rewritten"])
            self.assertEqual(manifest["mode"], "execute")
            self.assertEqual(manifest["status"], "complete")
            self.assertEqual(manifest["recovery"]["stats_output"]["name"], "lr.stats.json")
            self.assertEqual(
                manifest["recovery"]["stats_output"]["sha256"],
                manifest["outputs"]["lr.stats.json"]["sha256"],
            )
            outputs = manifest["outputs"]
            for name in original:
                self.assertEqual(
                    outputs[name]["sha256"],
                    hashlib.sha256(original[name]).hexdigest(),
                )
            for key, raw in zip(("vcf", "map", "resolution", "holes"), original.values()):
                self.assertEqual(fs.files[str(paths[key])], raw)
            with self.assertRaises(m.ValidationError):
                m._recover(
                    root, self.chrom, os.getuid(), layout, log_audit, write=True
                )

    def _write_tampered_vcf(self, fs, root):
        paths = self._paths(root)
        raw = fs.files[str(paths["vcf"])]
        with gzip.GzipFile(fileobj=io.BytesIO(raw), mode="rb") as handle:
            text = handle.read().decode("utf-8")
        lines = text.splitlines()
        fields = lines[5].split("\t")
        fields[9] = "0/0" if fields[9] == "1/1" else "1/1"
        lines[5] = "\t".join(fields)
        buffer = io.BytesIO()
        with gzip.GzipFile(
            filename="", mode="wb", fileobj=buffer, compresslevel=6, mtime=0
        ) as handle:
            handle.write(("\n".join(lines) + "\n").encode("utf-8"))
        fs.files[str(paths["vcf"])] = buffer.getvalue()

    def test_recover_rejects_fixed_artifact_sha_change_without_writing(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        inputs = self._input_allowlist(fs, root)
        outputs = self._output_allowlist(fs, root)
        paths = self._paths(root)
        raw = fs.files[str(paths["map"])]
        fs.files[str(paths["map"])] = b"X" + raw[1:]
        with self._io_stack():
            with mock.patch.object(m, "RECOVERY_FIXED_INPUTS", inputs), mock.patch.object(
                m, "RECOVERY_FIXED_OUTPUTS", outputs
            ):
                with self.assertRaisesRegex(m.ValidationError, "artifact SHA mismatch"):
                    m._recover(
                        root, self.chrom, os.getuid(), layout, log_audit, write=True
                    )
        self.assertFalse(paths["stats"].exists())
        self.assertFalse(paths["manifest"].exists())

    def test_recover_rejects_gt_content_tamper_without_writing(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        self._write_tampered_vcf(fs, root)
        with self._recovery_stack(fs, root):
            with self.assertRaisesRegex(m.ValidationError, "content mismatch"):
                m._recover(
                    root, self.chrom, os.getuid(), layout, log_audit, write=True
                )
        self.assertFalse((root / "markers_v1" / self.chrom / "lr.stats.json").exists())
        self.assertFalse((root / "markers_v1" / self.chrom / "lr.manifest.json").exists())

    def test_recover_rejects_map_content_tamper_without_writing(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        paths = self._paths(root)
        raw = fs.files[str(paths["map"])]
        fs.files[str(paths["map"])] = b"X" + raw[1:]
        with self._recovery_stack(fs, root):
            with self.assertRaisesRegex(m.ValidationError, "lr.map content differs"):
                m._recover(
                    root, self.chrom, os.getuid(), layout, log_audit, write=True
                )
        self.assertFalse(paths["stats"].exists())
        self.assertFalse(paths["manifest"].exists())

    def test_recover_rejects_extra_or_existing_metadata_files(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        paths = self._paths(root)
        fs.add_file(paths["out"] / "lr.extra", b"x")
        with self._recovery_stack(fs, root):
            with self.assertRaisesRegex(m.ValidationError, "exactly the four"):
                m._recover(
                    root, self.chrom, os.getuid(), layout, log_audit, write=True
                )
        self.assertFalse(paths["stats"].exists())
        self.assertFalse(paths["manifest"].exists())

        fs2, root2, ids2, layout2, log_audit2 = self._partial_recovery_state()
        paths2 = self._paths(root2)
        fs2.add_file(paths2["stats"], b"partial")
        with self._recovery_stack(fs2, root2):
            with self.assertRaisesRegex(m.ValidationError, "exactly the four"):
                m._recover(
                    root2, self.chrom, os.getuid(), layout2, log_audit2, write=True
                )
        self.assertFalse(paths2["manifest"].exists())

    def test_recover_rejects_changed_input_hash_without_writing(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        inputs = self._input_allowlist(fs, root)
        fam = layout["fam"]
        lines = fs.files[str(fam)].decode("utf-8").splitlines()
        fields = lines[0].split()
        fields[4] = "1"
        lines[0] = " ".join(fields)
        fs.files[str(fam)] = ("\n".join(lines) + "\n").encode("utf-8")
        with self._recovery_stack(fs, root):
            with mock.patch.object(m, "RECOVERY_FIXED_INPUTS", inputs):
                with self.assertRaisesRegex(m.ValidationError, "input SHA mismatch"):
                    m._recover(
                        root, self.chrom, os.getuid(), layout, log_audit, write=True
                    )
        paths = self._paths(root)
        self.assertFalse(paths["stats"].exists())
        self.assertFalse(paths["manifest"].exists())

    def test_recover_is_chrom6d_only_and_never_automatic(self) -> None:
        fs, root, ids, layout, log_audit = self._partial_recovery_state()
        with self.assertRaisesRegex(m.ValidationError, "limited to chr6D"):
            m._check_recovery_state(root, "chr1A", os.getuid())
        with self._io_stack():
            with self.assertRaises(m.ValidationError):
                m._execute(root, self.chrom, os.getuid(), layout, log_audit)
        paths = self._paths(root)
        self.assertFalse(paths["stats"].exists())
        self.assertFalse(paths["manifest"].exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
