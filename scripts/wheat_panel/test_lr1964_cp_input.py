#!/usr/bin/env python3
"""In-memory synthetic tests for lr1964_cp_input.

These tests never write files and never invoke ChromoPainter or Beagle.  Run
single-core with the stats Python and bytecode writing disabled:

  taskset -c 0 env PYTHONDONTWRITEBYTECODE=1 \
    /data/home/tusr1/miniconda3/envs/stats/bin/python -B \
    /data/home/tusr1/git/script/scripts/wheat_panel/test_lr1964_cp_input.py
"""
from __future__ import annotations

import contextlib
import hashlib
import io
import json
import sys
import unittest
from pathlib import Path
from unittest import mock

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import lr1964_cp_input as lr  # noqa: E402


SAMPLES = ("S1", "S2", "S3")
ACCEPTED_HASHES = {
    "vcf_sha256": "a" * 64,
    "map_sha256": "b" * 64,
    "ids_sha256": "c" * 64,
    "marker_manifest_sha256": "d" * 64,
}

MAP_ROWS = (
    ("chr6D", "M1", "0.001", "100000"),
    ("chr6D", "M2", "0.010", "400000"),
    ("chr6D", "M3", "0.048", "600000"),
    ("chr6D", "M4", "0.055", "700000"),
    ("chr6D", "M5", "0.060", "900000"),
    ("chr6D", "M6", "0.090", "1000000"),
    ("chr6D", "M7", "0.120", "1200000"),
)

SITE_POS = (100000, 400000, 600000, 700000, 900000, 1000000, 1200000)
SITE_IDS = (".", "M2", "M3", "M4", "M5", "M6", "M7")
SITE_ALLELES = (
    ("A", "G"),
    ("C", "T"),
    ("G", "A"),
    ("T", "C"),
    ("A", "C"),
    ("C", "G"),
    ("G", "T"),
)
SITE_CALLS = (
    ("0|1", "1|0", "0|0"),
    ("1|1", "0|0", "0|1"),
    ("0|0", "1|1", "1|0"),
    ("1|0", "0|1", "0|1"),
    ("0|1", "1|0", "1|1"),
    ("0|0", "0|1", "1|0"),
    ("1|1", "0|0", "0|0"),
)


def make_map(rows=MAP_ROWS, *, header=False):
    lines = []
    if header:
        lines.append("chrom\tid\tcM\tbp")
    lines.extend("\t".join(row) for row in rows)
    return "\n".join(lines) + "\n"


def make_vcf(*, samples=SAMPLES, site_ids=SITE_IDS, calls=SITE_CALLS):
    lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
             "FORMAT", *samples]
        ),
    ]
    for index, (ref, alt) in enumerate(SITE_ALLELES):
        sample_values = [
            f"{gt}:0.5" for gt in calls[index]
        ]
        lines.append(
            "\t".join(
                [
                    "chr6D",
                    str(SITE_POS[index]),
                    site_ids[index],
                    ref,
                    alt,
                    ".",
                    "PASS",
                    ".",
                    "GT:DS",
                    *sample_values,
                ]
            )
        )
    return "\n".join(lines) + "\n"


MAP_TEXT = make_map()
VCF_TEXT = make_vcf()


class Lr1964CpInputTests(unittest.TestCase):
    def prepare_inputs(self, *, map_text=MAP_TEXT, vcf_text=VCF_TEXT, ids=SAMPLES):
        return lr.prepare_inputs(
            chrom="chr6D",
            cohort_ids=ids,
            map_factory=lambda: io.StringIO(map_text),
            vcf_handle=io.StringIO(vcf_text),
            expected_samples=len(ids),
        )

    def expect_error(self, *, map_text=MAP_TEXT, vcf_text=VCF_TEXT, ids=SAMPLES):
        with self.assertRaises(lr.InputBuildError) as context:
            self.prepare_inputs(map_text=map_text, vcf_text=vcf_text, ids=ids)
        return str(context.exception)

    def replace_once(self, text, old, new):
        self.assertIn(old, text)
        return text.replace(old, new, 1)

    def make_accepted(self, **overrides):
        payload = {
            "status": "complete",
            "chrom": "chr6D",
            **ACCEPTED_HASHES,
        }
        payload.update(overrides)
        return payload

    def accepted_bytes(self, payload):
        return json.dumps(payload).encode("utf-8")

    def test_constants_and_all_21_chromosomes(self):
        self.assertEqual(lr.EXPECTED_SAMPLES, 1964)
        self.assertEqual(2 * lr.EXPECTED_SAMPLES, 3928)
        self.assertEqual(len(lr.CHROMS), 21)
        self.assertEqual(lr.CHROMS[0], "chr1A")
        self.assertEqual(lr.CHROMS[-1], "chr7D")
        self.assertIn("chr6D", lr.CHROMS)
        self.assertEqual(
            lr.OUTPUT_FILENAMES,
            ("lr.phase", "lr.ids", "lr.rec", "markers.tsv", "summary.json",
             "SHA256SUMS"),
        )

    def test_chromosome_validation(self):
        for chrom in lr.CHROMS:
            self.assertEqual(lr.validate_chrom(chrom), chrom)
        with self.assertRaises(lr.InputBuildError):
            lr.validate_chrom("chr6")

    def test_accepted_sentinel_contract_matches_ph_hapibd(self):
        import lr1964_hapibd as hap

        self.assertEqual(lr.ACCEPTED_FILENAME, hap.ACCEPTED_FILENAME)
        self.assertEqual(lr.ACCEPTED_STATUS, hap.ACCEPTED_STATUS)
        self.assertEqual(lr.ACCEPTED_HASH_FIELDS, hap.ACCEPTED_HASH_FIELDS)
        self.assertEqual(
            lr.ACCEPTED_REQUIRED_FIELDS, hap.ACCEPTED_REQUIRED_FIELDS
        )

    def test_accepted_sentinel_accepts_required_fields_and_extra_fields(self):
        payload = self.make_accepted(extra_field={"ignored": True})
        raw = self.accepted_bytes(payload)
        result = lr.validate_accepted_sentinel(
            raw,
            chrom="chr6D",
            actual_sha256=ACCEPTED_HASHES,
        )
        self.assertTrue(result["verified"])
        self.assertEqual(
            result["fields"],
            {
                "status": "complete",
                "chrom": "chr6D",
                **ACCEPTED_HASHES,
            },
        )
        self.assertEqual(result["actual_sha256"], ACCEPTED_HASHES)
        self.assertEqual(result["sha256"], hashlib.sha256(raw).hexdigest())
        self.assertEqual(result["bytes"], len(raw))
        self.assertNotIn("extra_field", result["fields"])

    def test_accepted_sentinel_rejects_missing_and_wrong_fields(self):
        base = self.make_accepted()
        for field in lr.ACCEPTED_REQUIRED_FIELDS:
            payload = dict(base)
            del payload[field]
            with self.subTest(missing=field):
                with self.assertRaises(lr.InputBuildError):
                    lr.validate_accepted_sentinel(
                        self.accepted_bytes(payload),
                        chrom="chr6D",
                        actual_sha256=ACCEPTED_HASHES,
                    )
        for field, value in (("status", "running"), ("chrom", "chr6A")):
            payload = dict(base)
            payload[field] = value
            with self.subTest(field=field):
                with self.assertRaises(lr.InputBuildError):
                    lr.validate_accepted_sentinel(
                        self.accepted_bytes(payload),
                        chrom="chr6D",
                        actual_sha256=ACCEPTED_HASHES,
                    )

    def test_accepted_sentinel_rejects_malformed_json_and_duplicate_keys(self):
        for raw in (
            b"",
            b"{not-json\n",
            b"[]\n",
            b"null\n",
            b'"complete"\n',
            b"\xff\xfe",
        ):
            with self.subTest(raw=raw):
                with self.assertRaises(lr.InputBuildError):
                    lr.validate_accepted_sentinel(
                        raw,
                        chrom="chr6D",
                        actual_sha256=ACCEPTED_HASHES,
                    )
        raw = self.accepted_bytes(self.make_accepted())
        duplicate = raw.replace(
            b'"status": "complete"',
            b'"status": "complete", "status": "complete"',
            1,
        )
        self.assertNotEqual(raw, duplicate)
        with self.assertRaises(lr.InputBuildError) as context:
            lr.validate_accepted_sentinel(
                duplicate,
                chrom="chr6D",
                actual_sha256=ACCEPTED_HASHES,
            )
        self.assertIn("Duplicate JSON key", str(context.exception))

    def test_accepted_sentinel_rejects_bad_declared_and_actual_hashes(self):
        for field in lr.ACCEPTED_HASH_FIELDS:
            for bad in ("A" * 64, "0" * 63, "0" * 65, None, 0):
                payload = self.make_accepted(**{field: bad})
                with self.subTest(declared=field, value=bad):
                    with self.assertRaises(lr.InputBuildError):
                        lr.validate_accepted_sentinel(
                            self.accepted_bytes(payload),
                            chrom="chr6D",
                            actual_sha256=ACCEPTED_HASHES,
                        )
        for field in lr.ACCEPTED_HASH_FIELDS:
            actual = dict(ACCEPTED_HASHES)
            actual[field] = "0" * 64
            with self.subTest(mismatch=field):
                with self.assertRaises(lr.InputBuildError):
                    lr.validate_accepted_sentinel(
                        self.accepted_bytes(self.make_accepted()),
                        chrom="chr6D",
                        actual_sha256=actual,
                    )
            actual = dict(ACCEPTED_HASHES)
            del actual[field]
            with self.subTest(missing_actual=field):
                with self.assertRaises(lr.InputBuildError):
                    lr.validate_accepted_sentinel(
                        self.accepted_bytes(self.make_accepted()),
                        chrom="chr6D",
                        actual_sha256=actual,
                    )

    def test_source_paths_require_sentinel_and_marker_manifest(self):
        paths = lr._paths_for("chr6D")
        self.assertEqual(
            paths["accepted"],
            lr.RUN_ROOT / "phase_v1" / "chr6D" / lr.ACCEPTED_FILENAME,
        )
        self.assertEqual(
            paths["marker_manifest"],
            lr.RUN_ROOT
            / "markers_v1"
            / "chr6D"
            / "lr.manifest.json",
        )
        checked = []

        def fake_require_file(path, label):
            checked.append((Path(path), label))

        with (
            mock.patch.object(lr, "_require_owned_real_directory"),
            mock.patch.object(
                lr,
                "_require_owned_real_file",
                side_effect=fake_require_file,
            ),
            mock.patch.object(lr.os.path, "lexists", return_value=False),
        ):
            verified = lr._validate_source_paths("chr6D")
        self.assertEqual(verified["accepted"], paths["accepted"])
        labels = [label for _path, label in checked]
        self.assertIn("PH acceptance sentinel", labels)
        self.assertIn("marker manifest", labels)

    def test_missing_sentinel_or_marker_manifest_stops_source_validation(self):
        for missing_label in ("PH acceptance sentinel", "marker manifest"):
            def fake_require_file(path, label):
                if label == missing_label:
                    raise lr.InputBuildError(f"Missing {label}: {path}")

            with self.subTest(missing=missing_label):
                with (
                    mock.patch.object(lr, "_require_owned_real_directory"),
                    mock.patch.object(
                        lr,
                        "_require_owned_real_file",
                        side_effect=fake_require_file,
                    ),
                    mock.patch.object(
                        lr.os.path, "lexists", return_value=False
                    ),
                ):
                    with self.assertRaises(lr.InputBuildError) as context:
                        lr._validate_source_paths("chr6D")
                self.assertIn(missing_label, str(context.exception))

    def test_invalid_sentinel_stops_main_before_vcf_or_output(self):
        paths = lr._paths_for("chr6D")
        payload = self.make_accepted(status="running")
        accepted_raw = self.accepted_bytes(payload)
        reads = {
            paths["cohort_ids"]: b"S1\n",
            paths["accepted"]: accepted_raw,
        }
        actual_hashes = {
            paths["vcf"]: "1" * 64,
            paths["map"]: "2" * 64,
            paths["marker_manifest"]: "3" * 64,
        }

        def fake_read_bytes(path_self):
            return reads[Path(path_self)]

        def fake_sha256(path):
            return actual_hashes[Path(path)]

        stderr = io.StringIO()
        with (
            mock.patch.object(
                lr, "_validate_source_paths", return_value=paths
            ),
            mock.patch.object(lr, "_snapshot", return_value=(0, 0, 0, 0, 0)),
            mock.patch.object(lr.Path, "read_bytes", new=fake_read_bytes),
            mock.patch.object(lr, "_sha256_file", side_effect=fake_sha256),
            mock.patch.object(
                lr.gzip,
                "open",
                side_effect=AssertionError("VCF must not be opened"),
            ) as vcf_open,
            mock.patch.object(
                lr,
                "write_prepared",
                side_effect=AssertionError("output must not be written"),
            ) as writer,
        ):
            with contextlib.redirect_stderr(stderr):
                exit_code = lr.main(["--chrom", "chr6D"])
        self.assertEqual(exit_code, 1)
        self.assertIn("status", stderr.getvalue())
        vcf_open.assert_not_called()
        writer.assert_not_called()

    def test_main_passes_actual_file_hashes_to_sentinel_validator(self):
        paths = lr._paths_for("chr6D")
        cohort_raw = b"S1\n"
        expected_actual = {
            "vcf_sha256": "1" * 64,
            "map_sha256": "2" * 64,
            "ids_sha256": hashlib.sha256(cohort_raw).hexdigest(),
            "marker_manifest_sha256": "3" * 64,
        }
        accepted_raw = self.accepted_bytes(
            self.make_accepted(**expected_actual)
        )
        reads = {
            paths["cohort_ids"]: cohort_raw,
            paths["accepted"]: accepted_raw,
        }
        hashes = {
            paths["vcf"]: expected_actual["vcf_sha256"],
            paths["map"]: expected_actual["map_sha256"],
            paths["marker_manifest"]: expected_actual[
                "marker_manifest_sha256"
            ],
        }

        def fake_read_bytes(path_self):
            return reads[Path(path_self)]

        def fake_sha256(path):
            return hashes[Path(path)]

        stderr = io.StringIO()
        with (
            mock.patch.object(
                lr, "_validate_source_paths", return_value=paths
            ),
            mock.patch.object(lr, "_snapshot", return_value=(0, 0, 0, 0, 0)),
            mock.patch.object(lr.Path, "read_bytes", new=fake_read_bytes),
            mock.patch.object(lr, "_sha256_file", side_effect=fake_sha256),
            mock.patch.object(
                lr,
                "validate_accepted_sentinel",
                wraps=lr.validate_accepted_sentinel,
            ) as validator,
            mock.patch.object(
                lr,
                "parse_cohort_ids",
                side_effect=lr.InputBuildError("stop-after-sentinel"),
            ),
            mock.patch.object(
                lr.gzip,
                "open",
                side_effect=AssertionError("VCF must not be opened"),
            ) as vcf_open,
            mock.patch.object(
                lr,
                "write_prepared",
                side_effect=AssertionError("output must not be written"),
            ) as writer,
        ):
            with contextlib.redirect_stderr(stderr):
                exit_code = lr.main(["--chrom", "chr6D"])
        self.assertEqual(exit_code, 1)
        validator.assert_called_once()
        self.assertEqual(validator.call_args.args[0], accepted_raw)
        self.assertEqual(validator.call_args.kwargs["chrom"], "chr6D")
        self.assertEqual(
            validator.call_args.kwargs["actual_sha256"], expected_actual
        )
        self.assertIn("stop-after-sentinel", stderr.getvalue())
        vcf_open.assert_not_called()
        writer.assert_not_called()

    def test_cohort_id_parser(self):
        parsed = lr.parse_cohort_ids("S1\nS2\nS3\n", expected_count=3)
        self.assertEqual(parsed, ["S1", "S2", "S3"])
        full = "\n".join(f"LR{i:04d}" for i in range(1, 1965)) + "\n"
        self.assertEqual(len(lr.parse_cohort_ids(full)), 1964)
        with self.assertRaises(lr.InputBuildError):
            lr.parse_cohort_ids("S1\nS2\n", expected_count=3)
        with self.assertRaises(lr.InputBuildError):
            lr.parse_cohort_ids("S1\nS1\nS3\n", expected_count=3)
        with self.assertRaises(lr.InputBuildError):
            lr.parse_cohort_ids("S1\nS 2\nS3\n", expected_count=3)
        with self.assertRaises(lr.InputBuildError):
            lr.parse_cohort_ids("S1\n\nS3\n", expected_count=3)

    def test_selection_union_centers_ties_and_endpoints(self):
        with io.StringIO(MAP_TEXT) as handle:
            selection = lr.select_markers(handle, "chr6D")
        self.assertEqual(selection.n_markers, 7)
        self.assertEqual(len(selection.indices), 5)
        self.assertFalse(selection.header_present)

        prepared = self.prepare_inputs()
        self.assertEqual(
            tuple(marker.marker_id for marker in prepared.selected),
            ("M1", "M2", "M4", "M5", "M7"),
        )
        site = prepared.site_selection
        self.assertEqual(site["selected_by_genetic_grid"], 3)
        self.assertEqual(site["selected_by_physical_grid"], 3)
        self.assertEqual(site["selected_by_both"], 2)
        self.assertEqual(site["selected_by_genetic_only"], 1)
        self.assertEqual(site["selected_by_physical_only"], 1)
        self.assertEqual(site["selected_by_endpoint_force"], 1)
        self.assertEqual(
            [marker["id"] for marker in site["forced_endpoint_markers"]],
            ["M1"],
        )
        self.assertEqual(site["genetic_grid"]["occupied_bins"], 3)
        self.assertEqual(site["physical_grid"]["occupied_bins"], 3)
        self.assertEqual(site["genetic_grid"]["empty_bins"], 0)
        self.assertEqual(site["physical_grid"]["empty_bins"], 0)

    def test_map_header_is_optional(self):
        prepared = self.prepare_inputs(
            map_text=make_map(header=True)
        )
        with io.StringIO(MAP_TEXT) as handle:
            no_header = lr.select_markers(handle, "chr6D")
        with io.StringIO(make_map(header=True)) as handle:
            with_header = lr.select_markers(handle, "chr6D")
        self.assertEqual(no_header.indices, with_header.indices)
        self.assertTrue(with_header.header_present)
        self.assertTrue(prepared.map_meta["header_present"])
        self.assertEqual(
            tuple(marker.marker_id for marker in prepared.selected),
            ("M1", "M2", "M4", "M5", "M7"),
        )

    def test_phase_ids_markers_and_header(self):
        prepared = self.prepare_inputs()
        self.assertEqual(prepared.n_haplotypes, 6)
        phase_lines = prepared.phase_bytes().decode("utf-8").splitlines()
        self.assertEqual(
            phase_lines[:3],
            [
                "6",
                "5",
                "P 100000 400000 700000 900000 1200000",
            ],
        )
        self.assertEqual(
            phase_lines[3:],
            [
                "01101",
                "11011",
                "10010",
                "00100",
                "00010",
                "01110",
            ],
        )
        self.assertEqual(
            prepared.ids_bytes().decode("utf-8"),
            "S1\tS1\t1\nS2\tS2\t1\nS3\tS3\t1\n",
        )
        self.assertEqual(
            prepared.markers_bytes().decode("utf-8"),
            "chrom\tpos\tid\tref\talt\n"
            "chr6D\t100000\tM1\tA\tG\n"
            "chr6D\t400000\tM2\tC\tT\n"
            "chr6D\t700000\tM4\tT\tC\n"
            "chr6D\t900000\tM5\tA\tC\n"
            "chr6D\t1200000\tM7\tG\tT\n",
        )
        self.assertEqual(len(list(prepared.phase_chunks())), 6)
        file_chunks = list(prepared.phase_file_chunks())
        self.assertEqual(file_chunks[0], prepared.phase_header_bytes())
        self.assertEqual(len(file_chunks), 7)
        self.assertEqual(b"".join(file_chunks), prepared.phase_bytes())

    def test_full_1964_diploid_header_synthetic(self):
        n_samples = 1964
        ids = tuple(f"LR{i:04d}" for i in range(1, n_samples + 1))
        header = (
            "##fileformat=VCFv4.2\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Dosage\">\n"
            + "\t".join(
                [
                    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
                    "INFO", "FORMAT", *ids,
                ]
            )
            + "\n"
        )
        site1_calls = ["1|0:0.5", "0|1:0.5"] + ["0|0:0.0"] * (n_samples - 2)
        site2_calls = ["0|1:0.5", "1|0:0.5"] + ["1|1:1.0"] * (n_samples - 2)
        vcf = (
            header
            + "chr6D\t100000\tM1\tA\tG\t.\tPASS\t.\tGT:DS\t"
            + "\t".join(site1_calls)
            + "\n"
        )
        vcf += (
            "chr6D\t400000\tM2\tC\tT\t.\tPASS\t.\tGT:DS\t"
            + "\t".join(site2_calls)
            + "\n"
        )
        map_text = (
            "chr6D\tM1\t0.001\t100000\n"
            "chr6D\tM2\t0.010\t400000\n"
        )
        prepared = lr.prepare_inputs(
            chrom="chr6D",
            cohort_ids=ids,
            map_factory=lambda: io.StringIO(map_text),
            vcf_handle=io.StringIO(vcf),
        )
        self.assertEqual(prepared.n_haplotypes, 3928)
        self.assertEqual(prepared.cohort_ids, ids)
        self.assertEqual(
            prepared.phase_bytes().splitlines()[0], b"3928"
        )
        ids_lines = prepared.ids_bytes().decode("utf-8").splitlines()
        self.assertEqual(len(ids_lines), 1964)
        self.assertTrue(
            all(line.split("\t")[:2] == [iid, iid] for line, iid in zip(ids_lines, ids))
        )
        self.assertTrue(all(line.endswith("\t1") for line in ids_lines))
        self.assertEqual(prepared.hap_rows[:6], (
            b"10", b"01", b"01", b"10", b"01", b"01",
        ))
        self.assertEqual(prepared.phase_bytes().splitlines()[-1], b"01")
        summary = prepared.base_summary()
        self.assertEqual(
            summary["layout"]["phase_header_first_line"],
            3928,
        )
        self.assertIn("0=REF and 1=ALT", summary["genotype_checks"]["allele_code_direction"])
        self.assertTrue(summary["genotype_checks"]["phase_pair_order_matches_cohort"])
        self.assertEqual(summary["cp_mode"]["donor_individuals_per_recipient"], 1963)

    def test_rec_rates_and_precision(self):
        prepared = self.prepare_inputs()
        lines = prepared.rec_bytes().decode("utf-8").splitlines()
        self.assertEqual(lines[0], "start.pos recom.rate.perbp")
        positions = [int(line.split("\t")[0]) for line in lines[1:]]
        expected_positions = [100000, 400000, 700000, 900000, 1200000]
        self.assertEqual(positions, expected_positions)
        expected_rates = [3e-10, 1.5e-9, 2.5e-10, 2e-9, 0.0]
        for line, expected in zip(lines[1:], expected_rates):
            actual = float(line.split("\t")[1])
            self.assertAlmostEqual(actual, expected, delta=1e-22)
        self.assertEqual(lines[-1], "1200000\t0")
        self.assertAlmostEqual(
            prepared.genetic_length["map_span_cm"], 0.119, places=12
        )
        self.assertAlmostEqual(
            prepared.genetic_length["cp_rec_integrated_span_cm"],
            0.119,
            places=12,
        )
        self.assertTrue(prepared.genetic_length["endpoints_preserved"])
        self.assertTrue(prepared.genetic_length["first_and_last_forced"])

    def test_summary_records_diploid_mode_and_low_resolution(self):
        prepared = self.prepare_inputs()
        summary = prepared.base_summary()
        self.assertEqual(summary["schema"], lr.SCHEMA)
        self.assertEqual(summary["counts"]["input_markers"], 7)
        self.assertEqual(summary["counts"]["selected_markers"], 5)
        self.assertEqual(summary["layout"]["phase_header_first_line"], 6)
        self.assertEqual(summary["cp_mode"]["haps_per_individual"], 2)
        self.assertFalse(summary["cp_mode"]["haploid_flag"])
        self.assertEqual(
            summary["cp_mode"]["donor_individuals_per_recipient"], 2
        )
        self.assertEqual(
            summary["cp_mode"]["donor_haplotypes_per_recipient"], 4
        )
        self.assertFalse(summary["cp_mode"]["self_exclusion_runtime_verified"])
        self.assertEqual(
            summary["cohort"]["ids_population_field"],
            "individual ID (same in columns 1 and 2)",
        )
        self.assertEqual(summary["low_resolution"]["max_selected_gap_bp"], 300000)
        self.assertAlmostEqual(
            summary["low_resolution"]["max_selected_step_cm"], 0.060, places=12
        )
        self.assertEqual(summary["genotype_checks"]["vcf_records"], 7)
        self.assertEqual(summary["genotype_checks"]["samples"], 3)
        self.assertEqual(summary["genotype_checks"]["vcf_id_missing_dot"], 1)
        self.assertEqual(summary["genotype_checks"]["vcf_id_present"], 6)
        self.assertEqual(
            summary["genetic_length"]["map_first_marker"]["cm"], "0.001"
        )
        self.assertEqual(
            summary["genetic_length"]["selected_last_marker"]["bp"], 1200000
        )
        self.assertEqual(
            summary["cp_source_checks"]["source_root"], str(lr.CP_SOURCE_ROOT)
        )

    def test_invalid_vcf_summary_aspects(self):
        bad_order = self.replace_once(
            VCF_TEXT, "\tS1\tS2\tS3", "\tS2\tS1\tS3"
        )
        self.assertIn("sample order", self.expect_error(vcf_text=bad_order))

        bad_count = self.replace_once(VCF_TEXT, "\tS1\tS2\tS3", "\tS1\tS2")
        self.assertIn("sample column count", self.expect_error(vcf_text=bad_count))

        multiallelic = self.replace_once(VCF_TEXT, "\tA\tG\t", "\tA\tG,T\t")
        self.assertIn("multiallelic", self.expect_error(vcf_text=multiallelic))

        self_same = self.replace_once(VCF_TEXT, "\tA\tG\t", "\tA\tA\t")
        self.assertIn("REF equals ALT", self.expect_error(vcf_text=self_same))

    def test_incomplete_or_non_diploid_genotypes_rejected(self):
        unphased = self.replace_once(VCF_TEXT, "0|1:0.5", "0/1:0.5")
        self.assertIn("phased diploid", self.expect_error(vcf_text=unphased))

        missing = self.replace_once(VCF_TEXT, "0|1:0.5", ".|1:0.5")
        self.assertIn("phased diploid", self.expect_error(vcf_text=missing))

        haploid = self.replace_once(VCF_TEXT, "0|1:0.5", "0:0.5")
        self.assertIn("phased diploid", self.expect_error(vcf_text=haploid))

        bad_allele = self.replace_once(VCF_TEXT, "0|1:0.5", "0|2:0.5")
        self.assertIn("phased diploid", self.expect_error(vcf_text=bad_allele))

    def test_vcf_and_map_identity_mismatches(self):
        bad_vcf_id = self.replace_once(VCF_TEXT, "\tM2\t", "\tM2X\t")
        self.assertIn("marker ID", self.expect_error(vcf_text=bad_vcf_id))

        bad_pos = self.replace_once(VCF_TEXT, "\t400000\t", "\t400001\t")
        self.assertIn("physical position", self.expect_error(vcf_text=bad_pos))

        extra_vcf = VCF_TEXT + (
            "chr6D\t1250000\tM8\tA\tG\t.\tPASS\t.\tGT:DS\t"
            "0|0:0.5 0|0:0.5 0|0:0.5\n"
        )
        self.assertIn("more sites", self.expect_error(vcf_text=extra_vcf))

        missing_vcf = "\n".join(VCF_TEXT.splitlines()[:-1]) + "\n"
        self.assertIn("more sites", self.expect_error(vcf_text=missing_vcf))

        extra_map = MAP_TEXT + "chr6D\tM8\t0.130\t1250000\n"
        self.assertIn("lr.map has more sites", self.expect_error(map_text=extra_map))

        missing_map = "\n".join(MAP_TEXT.splitlines()[:-1]) + "\n"
        self.assertIn("VCF has more sites", self.expect_error(map_text=missing_map))

    def test_map_invariant_failures(self):
        cases = {
            "chromosome": self.replace_once(
                MAP_TEXT, "chr6D\tM1\t", "chr6A\tM1\t"
            ),
            "duplicate marker ID": self.replace_once(
                MAP_TEXT, "chr6D\tM2\t", "chr6D\tM1\t"
            ),
            "cM is not nondecreasing": self.replace_once(
                MAP_TEXT, "0.055", "0.040"
            ),
            "bp is not strictly increasing": self.replace_once(
                MAP_TEXT, "700000", "600000"
            ),
            "finite and nonnegative": self.replace_once(
                MAP_TEXT, "0.001", "nan"
            ),
        }
        for expected, map_text in cases.items():
            with self.subTest(expected=expected):
                self.assertIn(
                    expected, self.expect_error(map_text=map_text)
                )

    def test_prepare_rejects_wrong_expected_sample_count(self):
        with self.assertRaises(lr.InputBuildError) as context:
            lr.prepare_inputs(
                chrom="chr6D",
                cohort_ids=("S1", "S2"),
                map_factory=lambda: io.StringIO(MAP_TEXT),
                vcf_handle=io.StringIO(VCF_TEXT),
                expected_samples=3,
            )
        self.assertIn("Cohort ID count", str(context.exception))

    def test_cp_command_is_diploid_all_vs_all_not_haploid(self):
        input_dir = Path(
            "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
            "57run_wheat_lr1964/cp_input_v2/chr6D"
        )
        output_prefix = Path(
            "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
            "57run_wheat_lr1964/cp_shard_v1/probe/chr6D/synthetic/cp"
        )
        argv = lr.cp_command_argv(
            "chr6D",
            input_dir,
            output_prefix,
            recipient_start=1,
            recipient_end=1,
            n_samples=3,
        )
        self.assertEqual(argv[0], str(lr.CP_BIN))
        self.assertEqual(argv[1], "cp")
        self.assertNotIn("-j", argv)
        self.assertEqual(argv[argv.index("-a") + 1 : argv.index("-a") + 3], ["1", "1"])
        self.assertEqual(argv[argv.index("-g") + 1], str(input_dir / "lr.phase"))
        self.assertEqual(argv[argv.index("-t") + 1], str(input_dir / "lr.ids"))
        self.assertEqual(argv[argv.index("-r") + 1], str(input_dir / "lr.rec"))
        self.assertEqual(argv[argv.index("-o") + 1], str(output_prefix))

        full = lr.cp_command_argv(
            "chr6D",
            input_dir,
            output_prefix,
            recipient_start=0,
            recipient_end=0,
            n_samples=3,
        )
        self.assertEqual(
            full[full.index("-a") + 1 : full.index("-a") + 3], ["0", "0"]
        )
        self.assertNotIn("-j", full)

        with self.assertRaises(lr.InputBuildError):
            lr.cp_command_argv(
                "chr6D",
                input_dir,
                input_dir / "not_allowed",
                recipient_start=1,
                recipient_end=1,
                n_samples=3,
            )
        with self.assertRaises(lr.InputBuildError):
            lr.cp_command_argv(
                "chr6D",
                input_dir,
                output_prefix,
                recipient_start=0,
                recipient_end=1,
                n_samples=3,
            )

        parameterized = lr.cp_command_argv(
            "chr6D",
            input_dir,
            output_prefix,
            recipient_start=1,
            recipient_end=1,
            n_samples=3,
            ne=1000.5,
            mutation=0.001,
            k=20.0,
            seed=7,
        )
        self.assertEqual(parameterized[parameterized.index("-n") + 1], "1000.5")
        self.assertEqual(parameterized[parameterized.index("-M") + 1], "0.001")
        self.assertEqual(parameterized[parameterized.index("-k") + 1], "20")
        self.assertEqual(parameterized[parameterized.index("-S") + 1], "7")
        self.assertEqual(parameterized[parameterized.index("-i") + 1], "0")
        self.assertEqual(parameterized[parameterized.index("-s") + 1], "0")
        self.assertNotIn("-fold", parameterized)
        self.assertNotIn("-f", parameterized)

        folded = lr.cp_command_argv(
            "chr6D",
            input_dir,
            output_prefix,
            recipient_start=1,
            recipient_end=1,
            n_samples=3,
            fold=True,
        )
        self.assertIn("-fold", folded)

        for bad in (
            {"ne": 0},
            {"ne": float("nan")},
            {"mutation": 0},
            {"mutation": 1},
            {"k": 0},
            {"seed": -1},
        ):
            with self.assertRaises(lr.InputBuildError):
                lr.cp_command_argv(
                    "chr6D",
                    input_dir,
                    output_prefix,
                    recipient_start=1,
                    recipient_end=1,
                    n_samples=3,
                    **bad,
                )

    def test_runtime_prefix_is_single_core_and_no_bytecode(self):
        prefix = lr.cp_runtime_prefix()
        self.assertEqual(prefix[:4], ["taskset", "-c", "0", "env"])
        self.assertIn("PYTHONDONTWRITEBYTECODE=1", prefix)
        self.assertIn("OMP_NUM_THREADS=1", prefix)

    def test_existing_output_directory_is_never_overwritten(self):
        prepared = self.prepare_inputs()
        existing = Path(__file__).resolve()
        with self.assertRaises(lr.InputBuildError):
            lr.write_prepared(
                prepared,
                existing,
                input_records=[],
                builder_info={},
            )

    def test_phase_generator_rejects_bad_row_state(self):
        prepared = self.prepare_inputs()
        prepared.hap_rows = tuple(
            bytearray(row) for row in prepared.hap_rows
        )
        prepared.hap_rows[0].append(48)
        with self.assertRaises(lr.InputBuildError):
            list(prepared.phase_chunks())

    def test_phase_generator_rejects_rate_count_mismatch(self):
        prepared = self.prepare_inputs()
        prepared.rec_rates = prepared.rec_rates[:-1]
        with self.assertRaises(lr.InputBuildError):
            list(prepared.phase_chunks())


if __name__ == "__main__":
    unittest.main(verbosity=2)
