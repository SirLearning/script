#!/usr/bin/env python3
"""Tests for the CL-only CL1576 preparation interface.

All genotype tests use synthetic fixtures and an in-memory fake pgenlib.  The
real v4_filtered PGEN/PVAR files are never opened here.  Tests that read the
existing LR run are read-only and read no CL genotype file.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import cl1576_prepare as cl
import lr1964_markers as lr_markers
import lr1964_phase as lr_phase


def _write_text(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _write_gz(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        handle.write(text)
    return path


def _marker(pos: int, ref: str, alt: str, chrom: str = "chr1A") -> cl.LrMarker:
    return cl.LrMarker(
        chrom=chrom, pos=pos, marker_id=f"{chrom}:{pos}", ref=ref, alt=alt
    )


def _match(marker: cl.LrMarker, variant_idx: int) -> cl.PvarMatch:
    return cl.PvarMatch(
        marker=marker,
        variant_idx=variant_idx,
        pvar_id=f"v{variant_idx}",
        pvar_ref=marker.ref,
        pvar_alt=marker.alt,
    )


def _write_marker_vcf(
    path: Path, chrom: str, markers: list[cl.LrMarker], samples: list[str]
) -> None:
    lines = [
        "##fileformat=VCFv4.2",
        "\t".join(
            [
                "#CHROM",
                "POS",
                "ID",
                "REF",
                "ALT",
                "QUAL",
                "FILTER",
                "INFO",
                "FORMAT",
                *samples,
            ]
        ),
    ]
    for marker in markers:
        lines.append(
            "\t".join(
                [
                    marker.chrom,
                    str(marker.pos),
                    marker.marker_id,
                    marker.ref,
                    marker.alt,
                    ".",
                    ".",
                    ".",
                    "GT",
                    *(["0/0"] * len(samples)),
                ]
            )
        )
    _write_gz(path, "\n".join(lines) + "\n")


def _write_map(path: Path, markers: list[cl.LrMarker]) -> None:
    rows = []
    for index, marker in enumerate(markers):
        rows.append(
            f"{marker.chrom}\t{marker.marker_id}\t{index / 1000.0:.12g}\t{marker.pos}"
        )
    _write_text(path, "\n".join(rows) + "\n")


def _write_pvar(
    path: Path, chrom: str, rows: list[tuple[int, str, str, str]], *, header: str | None = None
) -> None:
    if header is None:
        header = "#CHROM\tPOS\tID\tREF\tALT\tINFO\n"
    body = "".join(
        f"{chrom}\t{pos}\t{name}\t{ref}\t{alt}\t.\n"
        for pos, name, ref, alt in rows
    )
    _write_text(path, header + body)


def _write_psam(path: Path, iids: list[str], fids: list[str] | None = None) -> None:
    if fids is None:
        lines = ["#IID\tSEX"] + [f"{iid}\tNA" for iid in iids]
    else:
        lines = ["#FID\tIID\tSEX"] + [
            f"{fid}\t{iid}\tNA" for fid, iid in zip(fids, iids)
        ]
    _write_text(path, "\n".join(lines) + "\n")


def _write_phase_vcf(
    path: Path, markers: list[cl.LrMarker], samples: list[str], rows: list[list[str]]
) -> None:
    lines = [
        "##fileformat=VCFv4.2",
        "\t".join(
            [
                "#CHROM",
                "POS",
                "ID",
                "REF",
                "ALT",
                "QUAL",
                "FILTER",
                "INFO",
                "FORMAT",
                *samples,
            ]
        ),
    ]
    for marker, genotypes in zip(markers, rows):
        lines.append(
            "\t".join(
                [
                    marker.chrom,
                    str(marker.pos),
                    marker.marker_id,
                    marker.ref,
                    marker.alt,
                    ".",
                    ".",
                    ".",
                    "GT",
                    *genotypes,
                ]
            )
        )
    _write_gz(path, "\n".join(lines) + "\n")


class FakePgenReader:
    def __init__(
        self,
        data: list[list[tuple[int, int]]],
        raw_sample_ct: int,
        sample_subset: np.ndarray,
        phase_present: bool = False,
    ) -> None:
        self.data = data
        self.raw_sample_ct = raw_sample_ct
        self.sample_subset = np.asarray(sample_subset, dtype=np.uint32)
        self.phase_present = phase_present
        self.closed = False
        self.read_calls: list[int] = []

    def get_raw_sample_ct(self) -> int:
        return self.raw_sample_ct

    def get_variant_ct(self) -> int:
        return len(self.data)

    def hardcall_phase_present(self) -> bool:
        return self.phase_present

    def read(self, variant_idx, dosages: np.ndarray, allele_idx: int = 1) -> None:
        if isinstance(variant_idx, np.ndarray) or not isinstance(variant_idx, (int, np.integer)):
            raise AssertionError(f"expected scalar variant index, got {variant_idx!r}")
        if isinstance(variant_idx, bool):
            raise AssertionError(f"expected integer variant index, got {variant_idx!r}")
        if allele_idx != 1:
            raise AssertionError(f"expected ALT allele_idx=1, got {allele_idx!r}")
        variant_idx = int(variant_idx)
        self.read_calls.append(variant_idx)
        if dosages.shape != (len(self.sample_subset),):
            raise AssertionError(f"unexpected dosage buffer shape {dosages.shape}")
        row = self.data[variant_idx]
        for out_pos, raw_pos in enumerate(self.sample_subset):
            a, b = row[int(raw_pos)]
            if a == -9 or b == -9:
                if a != b:
                    raise AssertionError(f"partially missing synthetic pair {(a, b)!r}")
                dosages[out_pos] = -9
            else:
                dosages[out_pos] = int(a) + int(b)

    def close(self) -> None:
        self.closed = True

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False


class FakePgenlib:
    def __init__(
        self,
        data: list[list[tuple[int, int]]],
        raw_sample_ct: int,
        phase_present: bool = False,
    ) -> None:
        self.data = data
        self.raw_sample_ct = raw_sample_ct
        self.phase_present = phase_present
        self.calls: list[dict[str, object]] = []
        self.readers: list[FakePgenReader] = []

    def PgenReader(self, filename, **kwargs):
        self.calls.append({"filename": filename, **kwargs})
        reader = FakePgenReader(
            self.data,
            self.raw_sample_ct,
            kwargs.get("sample_subset"),
            self.phase_present,
        )
        self.readers.append(reader)
        return reader


class FixtureCase(unittest.TestCase):
    def setUp(self):
        # Deliberately never cleaned up: preserving failed/partial evidence is
        # part of the explicit no-deletion contract for this work.
        self.tmp = Path(tempfile.mkdtemp(prefix="cl1576_prepare_test_"))

    def _psam_and_roster(
        self,
        raw_iids: list[str],
        roster: list[str],
        *,
        fids: list[str] | None = None,
    ) -> tuple[Path, cl.PsamInfo, cl.SampleSelection]:
        psam_path = self.tmp / "sample.psam"
        _write_psam(psam_path, raw_iids, fids=fids)
        psam = cl.read_psam(psam_path)
        selection = cl.select_samples(roster, psam)
        return psam_path, psam, selection


class SampleAndIdTests(FixtureCase):
    def test_psam_uses_iid_not_fid_and_preserves_suffix(self):
        raw = ["ABD_0051", "ABD_0052_P2045A", "ABD_0053"]
        fids = ["FAMILY_A", "FAMILY_A", "FAMILY_B"]
        psam_path, psam, selection = self._psam_and_roster(
            raw, ["ABD_0052_P2045A", "ABD_0051", "ABD_0053"], fids=fids
        )

        self.assertEqual(psam.iids, tuple(raw))
        self.assertEqual(psam.fid_index, 0)
        self.assertEqual(psam.iid_index, 1)
        self.assertEqual(
            selection.raw_indices,
            (1, 0, 2),
        )
        self.assertEqual(selection.subset_indices, (0, 1, 2))
        self.assertEqual(selection.roster_positions_in_subset, (1, 0, 2))
        self.assertTrue(psam_path.exists())

    def test_psam_rejects_duplicate_iid(self):
        psam_path = self.tmp / "duplicate.psam"
        _write_psam(psam_path, ["ABD_0051", "ABD_0051"])
        with self.assertRaises(cl.Refusal):
            cl.read_psam(psam_path)

    def test_id_list_rejects_header_and_duplicates(self):
        header = _write_text(self.tmp / "header.ids", "#IID\nA\nB\n")
        duplicate = _write_text(self.tmp / "duplicate.ids", "A\nB\nA\n")
        for path, count in ((header, 2), (duplicate, 3)):
            with self.assertRaises(cl.Refusal):
                cl.read_id_list(path, "test.ids", expected_count=count)

    def test_row_order_reordering_uses_sorted_nonadjacent_pgen_subset(self):
        raw = ["raw0", "raw1", "raw2", "raw3", "raw4", "raw5"]
        roster = ["raw5", "raw1", "raw3"]
        _psam_path, psam, selection = self._psam_and_roster(raw, roster)
        data = [
            [(0, 0), (0, 1), (1, 1), (-9, -9), (1, 0), (0, 0)],
            [(1, 0), (0, 0), (0, 1), (1, 1), (0, 1), (1, 1)],
        ]
        module = FakePgenlib(data, raw_sample_ct=6)
        pgen_path = self.tmp / "fake.pgen"
        pgen_path.write_bytes(b"fake")
        with cl.open_pgen(
            pgen_path,
            selection,
            pgen_module=module,
            expected_variant_ct=2,
        ) as reader:
            self.assertEqual(
                cl.read_alt_dosages(reader, selection, 0),
                [0, 1, None],
            )
            self.assertEqual(
                cl.read_alt_dosages(reader, selection, 1),
                [2, 0, 2],
            )
        self.assertEqual(module.calls[0]["sample_subset"].dtype, np.dtype("uint32"))
        self.assertEqual(
            [int(x) for x in module.calls[0]["sample_subset"]], [1, 3, 5]
        )
        self.assertEqual(module.calls[0]["raw_sample_ct"], 6)
        self.assertEqual(module.calls[0]["variant_ct"], 2)
        self.assertTrue(module.calls[0]["sample_subset"].flags.c_contiguous)

    def test_pgen_reader_rejects_phase_present(self):
        psam_path, psam, selection = self._psam_and_roster(["s0", "s1"], ["s0", "s1"])
        module = FakePgenlib([[(0, 0), (0, 1)]], raw_sample_ct=2, phase_present=True)
        pgen_path = self.tmp / "phased.pgen"
        pgen_path.write_bytes(b"fake")
        with self.assertRaises(cl.Refusal):
            with cl.open_pgen(
                pgen_path, selection, pgen_module=module, expected_variant_ct=1
            ):
                pass
        self.assertIsNotNone(psam_path)

    def test_missing_pgenlib_is_a_refusal(self):
        with mock.patch.dict(sys.modules, {"pgenlib": None}):
            with self.assertRaises(cl.Refusal):
                cl.load_pgenlib()


class PvarMatchingTests(FixtureCase):
    def test_exact_unique_match_at_same_position(self):
        markers = [_marker(100, "A", "C"), _marker(200, "A", "G")]
        pvar = self.tmp / "sites.pvar"
        _write_pvar(
            pvar,
            "chr1A",
            [
                (100, "1-100", "A", "C"),
                (150, "1-150", "A", "T"),
                (200, "1-200a", "A", "T"),
                (200, "1-200b", "A", "G"),
                (200, "1-200c", "C", "T"),
            ],
        )
        scan = cl.scan_pvar_matches(pvar, "chr1A", markers)
        self.assertEqual(scan.n_variants, 5)
        self.assertEqual([m.variant_idx for m in scan.matches], [0, 3])
        self.assertEqual(scan.matches[1].pvar_id, "1-200b")
        self.assertEqual(scan.matches[1].pvar_ref, "A")
        self.assertEqual(scan.matches[1].pvar_alt, "G")

    def test_swapped_ref_alt_is_rejected_without_flip(self):
        markers = [_marker(100, "A", "C")]
        pvar = self.tmp / "swapped.pvar"
        _write_pvar(pvar, "chr1A", [(100, "1-100", "C", "A")])
        with self.assertRaises(cl.Refusal):
            cl.scan_pvar_matches(pvar, "chr1A", markers)

    def test_duplicate_exact_record_is_ambiguous(self):
        markers = [_marker(100, "A", "C")]
        pvar = self.tmp / "duplicate.pvar"
        _write_pvar(
            pvar,
            "chr1A",
            [(100, "1-100a", "A", "C"), (100, "1-100b", "A", "C")],
        )
        with self.assertRaises(cl.Refusal):
            cl.scan_pvar_matches(pvar, "chr1A", markers)

    def test_multiallelic_target_record_is_refused(self):
        markers = [_marker(100, "A", "C")]
        pvar = self.tmp / "multi.pvar"
        _write_pvar(pvar, "chr1A", [(100, "1-100", "A", "C,G")])
        with self.assertRaises(cl.Refusal):
            cl.scan_pvar_matches(pvar, "chr1A", markers)

    def test_missing_and_unsorted_pvar_are_refused(self):
        markers = [_marker(100, "A", "C"), _marker(200, "A", "G")]
        missing = self.tmp / "missing.pvar"
        _write_pvar(missing, "chr1A", [(100, "1-100", "A", "C")])
        with self.assertRaises(cl.Refusal):
            cl.scan_pvar_matches(missing, "chr1A", markers)
        unsorted = self.tmp / "unsorted.pvar"
        _write_pvar(
            unsorted,
            "chr1A",
            [(200, "1-200", "A", "G"), (100, "1-100", "A", "C")],
        )
        with self.assertRaises(cl.Refusal):
            cl.scan_pvar_matches(unsorted, "chr1A", markers)


class MarkerAndMapTests(FixtureCase):
    def test_marker_vcf_order_ids_alleles_and_map_identity(self):
        markers = [_marker(100, "A", "C"), _marker(200, "A", "G")]
        vcf = self.tmp / "lr.vcf.gz"
        _write_marker_vcf(vcf, "chr1A", markers, ["lrA", "lrB"])
        map_path = self.tmp / "lr.map"
        _write_map(map_path, markers)
        loaded, stats = cl.load_lr_markers_and_map(
            vcf,
            map_path,
            "chr1A",
            expected_lr_ids=["lrA", "lrB"],
            expected_count=2,
        )
        self.assertEqual(loaded, markers)
        self.assertEqual(stats["n_markers"], 2)
        self.assertEqual(stats["n_lr_samples"], 2)

    def test_marker_map_position_mismatch_is_refused(self):
        markers = [_marker(100, "A", "C"), _marker(200, "A", "G")]
        vcf = self.tmp / "lr_bad.vcf.gz"
        _write_marker_vcf(vcf, "chr1A", markers, ["lrA"])
        map_path = self.tmp / "lr_bad.map"
        _write_text(map_path, "chr1A\tchr1A:100\t0.001\t101\n")
        with self.assertRaises(cl.Refusal):
            cl.load_lr_markers_and_map(
                vcf, map_path, "chr1A", expected_lr_ids=["lrA"], expected_count=1
            )


class BeagleInputTests(FixtureCase):
    def _fixture(self):
        raw = ["raw0", "raw1", "raw2", "raw3"]
        roster = ["raw2", "raw0", "raw3", "raw1"]
        _psam, _psam_info, selection = self._psam_and_roster(raw, roster)
        markers = [_marker(100, "A", "C"), _marker(200, "G", "T")]
        matches = [_match(markers[0], 0), _match(markers[1], 1)]
        data = [
            [(0, 0), (0, 1), (1, 1), (-9, -9)],
            [(1, 1), (0, 0), (0, 1), (0, 0)],
        ]
        module = FakePgenlib(data, raw_sample_ct=4)
        pgen_path = self.tmp / "fake.pgen"
        pgen_path.write_bytes(b"fake")
        return selection, matches, module, pgen_path

    def test_input_vcf_preserves_every_original_dosage_and_het(self):
        selection, matches, module, pgen_path = self._fixture()
        out_vcf = self.tmp / "input.vcf.gz"
        with cl.open_pgen(
            pgen_path, selection, pgen_module=module, expected_variant_ct=2
        ) as reader:
            counts = cl.write_unphased_beagle_vcf(
                out_vcf, [m.marker for m in matches], matches, selection, reader
            )
        self.assertEqual(counts["sites"], 2)
        self.assertEqual(counts["cells"], 8)
        self.assertEqual(counts["missing_cells"], 1)
        self.assertEqual(counts["dosage_counts"]["1"], 2)
        with gzip.open(out_vcf, "rt", encoding="utf-8") as handle:
            lines = [line.rstrip("\n") for line in handle]
        self.assertEqual(lines[-2].split("\t")[9:], ["1/1", "0/0", "./.", "0/1"])
        self.assertEqual(lines[-1].split("\t")[9:], ["0/1", "1/1", "0/0", "0/0"])
        header_line = next(line for line in lines if line.startswith("#CHROM"))
        self.assertEqual(
            header_line.split("\t")[9:], list(selection.roster_ids)
        )

        with cl.open_pgen(
            pgen_path, selection, pgen_module=module, expected_variant_ct=2
        ) as reader:
            verification = cl.verify_unphased_beagle_vcf(
                out_vcf, matches, selection, reader
            )
        self.assertEqual(verification["known_dosage_mismatches"], 0)
        self.assertEqual(verification["missing_cells"], 1)
        self.assertEqual(verification["dosage_counts"]["1"], 2)

    def test_input_vcf_does_not_overwrite(self):
        selection, matches, module, pgen_path = self._fixture()
        out_vcf = self.tmp / "already.vcf.gz"
        _write_text(out_vcf, "occupied\n")
        with cl.open_pgen(
            pgen_path, selection, pgen_module=module, expected_variant_ct=2
        ) as reader:
            with self.assertRaises(FileExistsError):
                cl.write_unphased_beagle_vcf(
                    out_vcf, [m.marker for m in matches], matches, selection, reader
                )

    def test_verifier_rejects_dosage_mismatch(self):
        selection, matches, module, pgen_path = self._fixture()
        out_vcf = self.tmp / "mismatch.vcf.gz"
        _write_phase_vcf(
            out_vcf,
            [m.marker for m in matches],
            list(selection.roster_ids),
            [
                ["0/1", "0/0", "0/0", "0/1"],
                ["1/1", "0/0", "0/0", "0/0"],
            ],
        )
        with cl.open_pgen(
            pgen_path, selection, pgen_module=module, expected_variant_ct=2
        ) as reader:
            with self.assertRaises(cl.Refusal):
                cl.verify_unphased_beagle_vcf(out_vcf, matches, selection, reader)


class PhaseValidationTests(FixtureCase):
    def _fixture(self):
        roster = ["s0", "s1", "s2", "s3"]
        _psam, _psam_info, selection = self._psam_and_roster(roster, roster)
        markers = [_marker(100, "A", "C"), _marker(200, "G", "T")]
        matches = [_match(markers[0], 0), _match(markers[1], 1)]
        data = [
            [(0, 1), (1, 0), (1, 1), (-9, -9)],
            [(0, 0), (1, 0), (0, 1), (1, 1)],
        ]
        module = FakePgenlib(data, raw_sample_ct=4)
        pgen_path = self.tmp / "phase_fake.pgen"
        pgen_path.write_bytes(b"fake")
        return selection, matches, module, pgen_path

    def _validate(self, rows):
        selection, matches, module, pgen_path = self._fixture()
        phase_vcf = self.tmp / "phase.vcf.gz"
        _write_phase_vcf(
            phase_vcf,
            [m.marker for m in matches],
            list(selection.roster_ids),
            rows,
        )
        with cl.open_pgen(
            pgen_path, selection, pgen_module=module, expected_variant_ct=2
        ) as reader:
            return cl.validate_phase_vcf(phase_vcf, matches, selection, reader)

    def test_known_dosage_het_and_phase_order_are_preserved(self):
        result = self._validate(
            [
                ["0|1", "1|0", "1|1", "0|1"],
                ["0|0", "1|0", "0|1", "1|1"],
            ]
        )
        self.assertEqual(result["sites"], 2)
        self.assertEqual(result["known_dosage_mismatches"], 0)
        self.assertEqual(result["known_cells_missing"], 0)
        self.assertEqual(result["fully_phased_violations"], 0)
        self.assertEqual(result["pre"]["known_cells"], 7)
        self.assertEqual(result["pre"]["missing_cells"], 1)
        self.assertEqual(result["pre"]["genotype_counts"]["0/1"], 4)
        self.assertEqual(result["post"]["original_missing_preserved"], 0)
        self.assertEqual(result["post"]["original_missing_imputed"], 1)
        self.assertEqual(result["post"]["known_het_cells"], 4)
        self.assertEqual(result["post"]["known_het_retained"], 4)
        self.assertEqual(result["post"]["phased_genotype_counts"]["0|1"], 3)
        self.assertEqual(result["post"]["phased_genotype_counts"]["1|0"], 2)
        self.assertEqual(result["unphased_called"], 0)

    def test_original_missing_can_be_imputed_but_is_counted(self):
        result = self._validate(
            [
                ["0|1", "1|0", "1|1", "0|1"],
                ["0|0", "1|0", "0|1", "1|1"],
            ]
        )
        self.assertEqual(result["post"]["original_missing_imputed"], 1)
        self.assertEqual(result["post"]["original_missing_preserved"], 0)
        self.assertEqual(result["pre"]["known_cells"], 7)

    def test_known_dosage_mismatch_is_refused(self):
        with self.assertRaises(cl.Refusal):
            self._validate(
                [
                    ["0|0", "1|0", "1|1", ".|."],
                    ["0|0", "1|0", "0|1", "1|1"],
                ]
            )

    def test_unphased_called_gt_is_refused(self):
        with self.assertRaises(cl.Refusal):
            self._validate(
                [
                    ["0/1", "1|0", "1|1", ".|."],
                    ["0|0", "1|0", "0|1", "1|1"],
                ]
            )

    def test_known_original_cannot_become_missing(self):
        with self.assertRaises(cl.Refusal):
            self._validate(
                [
                    ["0|1", "1|0", "1|1", ".|."],
                    ["0|0", "1|0", "0|1", ".|."],
                ]
            )

    def test_original_missing_cannot_remain_missing_in_output(self):
        with self.assertRaises(cl.Refusal):
            self._validate(
                [
                    ["0|1", "1|0", "1|1", ".|."],
                    ["0|0", "1|0", "0|1", "1|1"],
                ]
            )


class MarkerIndexTests(FixtureCase):
    def test_roundtrip_and_strict_index_order(self):
        markers = [_marker(100, "A", "C"), _marker(200, "G", "T")]
        matches = [_match(markers[0], 3), _match(markers[1], 9)]
        path = self.tmp / "marker_index.tsv"
        cl.write_marker_index(path, markers, matches)
        loaded = cl.read_marker_index(path)
        self.assertEqual(loaded, matches)
        with open(path, encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n")
            first = handle.readline().split("\t")
        self.assertEqual(header.split("\t")[0], "chrom")
        self.assertEqual(first[5], "3")

        bad = self.tmp / "bad_index.tsv"
        data = [line for line in path.read_text(encoding="utf-8").splitlines()]
        first_fields = data[1].split("\t")
        second_fields = data[2].split("\t")
        first_fields[5], second_fields[5] = second_fields[5], first_fields[5]
        bad.write_text(
            "\n".join([data[0], "\t".join(first_fields), "\t".join(second_fields)]) + "\n",
            encoding="utf-8",
        )
        with self.assertRaises(cl.Refusal):
            cl.read_marker_index(bad)


class CpProjectionTests(FixtureCase):
    def _write_projection(self, *, rec_positions=None, phase_positions=None, allele="C"):
        full = [_marker(100, "A", "C"), _marker(200, "A", "G"), _marker(300, "T", "C")]
        root = self.tmp / "run"
        cp_dir = root / "cp_input_v2" / "chr1A"
        cp_dir.mkdir(parents=True)
        _write_text(
            cp_dir / "markers.tsv",
            "chrom\tpos\tid\tref\talt\n"
            f"chr1A\t100\tchr1A:100\tA\t{allele}\n"
            "chr1A\t300\tchr1A:300\tT\tC\n",
        )
        rpos = rec_positions if rec_positions is not None else [100, 300]
        _write_text(
            cp_dir / "lr.rec",
            "start.pos recom.rate.perbp\n"
            + "\n".join(f"{pos}\t1e-8" for pos in rpos)
            + "\n",
        )
        ppos = phase_positions if phase_positions is not None else [100, 300]
        _write_text(
            cp_dir / "lr.phase",
            "4\n2\nP " + " ".join(str(pos) for pos in ppos) + "\n"
            "0000\n0000\n0000\n0000\n",
        )
        return root, full, cp_dir

    def test_projection_is_exact_subset_and_map_consistent(self):
        root, full, cp_dir = self._write_projection()
        projection = cl.load_cp_projection(
            root, "chr1A", full, expected_lr_samples=2
        )
        self.assertEqual([m.pos for m in projection], [100, 300])
        self.assertEqual([m.ref for m in projection], ["A", "T"])
        self.assertEqual(projection[0].marker_id, "chr1A:100")
        self.assertEqual(projection[1].alt, "C")

    def test_projection_rejects_allele_mismatch(self):
        root, full, _cp_dir = self._write_projection(allele="G")
        with self.assertRaises(cl.Refusal):
            cl.load_cp_projection(root, "chr1A", full, expected_lr_samples=2)

    def test_projection_rejects_rec_position_mismatch(self):
        root, full, _cp_dir = self._write_projection(rec_positions=[100, 301])
        with self.assertRaises(cl.Refusal):
            cl.load_cp_projection(root, "chr1A", full, expected_lr_samples=2)

    def test_projection_rejects_phase_header_position_mismatch(self):
        root, full, _cp_dir = self._write_projection(phase_positions=[100, 301])
        with self.assertRaises(cl.Refusal):
            cl.load_cp_projection(root, "chr1A", full, expected_lr_samples=2)


class CpChunkTests(FixtureCase):
    def _fixture(self, n_samples: int = 50):
        iids = [f"s{index:03d}" for index in range(n_samples)]
        _psam, _psam_info, selection = self._psam_and_roster(iids, iids)
        markers = [_marker(100, "A", "C"), _marker(200, "A", "G"), _marker(300, "T", "C")]
        matches = [_match(marker, index) for index, marker in enumerate(markers)]
        rows = [["0|0"] * n_samples for _ in markers]
        rows[0][0] = "1|0"
        rows[0][1] = "0|1"
        phase_vcf = self.tmp / "phase_chunk.vcf.gz"
        _write_phase_vcf(phase_vcf, markers, iids, rows)
        out_dir = self.tmp / "cp_input" / "chr1A"
        out_dir.mkdir(parents=True)
        return selection, matches, markers, phase_vcf, out_dir

    def test_chunking_preserves_two_haplotype_rows_and_pads_missing_as_9(self):
        selection, matches, markers, phase_vcf, out_dir = self._fixture()
        result = cl.write_cp_chunks(
            phase_vcf, matches, markers, selection, out_dir
        )
        self.assertEqual(result["n_chunks"], 2)
        chunk1 = out_dir / "chunk_0001"
        chunk2 = out_dir / "chunk_0002"
        self.assertTrue((chunk1 / "cl.phase").is_file())
        self.assertTrue((chunk2 / "cl.phase").is_file())
        self.assertTrue((chunk1 / "cl.ids").is_file())
        self.assertTrue((chunk2 / "cl.ids").is_file())
        with open(chunk1 / "cl.phase", encoding="ascii") as handle:
            head1 = [handle.readline().rstrip("\n") for _ in range(3)]
            rows1 = [handle.readline().rstrip("\n") for _ in range(4)]
        self.assertEqual(head1, ["96", "3", "P 100 200 300"])
        self.assertEqual(rows1[0], "100")
        self.assertEqual(rows1[1], "000")
        self.assertEqual(rows1[2], "000")
        self.assertEqual(rows1[3], "100")
        with open(chunk2 / "cl.phase", encoding="ascii") as handle:
            head2 = [handle.readline().rstrip("\n") for _ in range(3)]
            rows2 = [handle.readline().rstrip("\n") for _ in range(4)]
        self.assertEqual(head2, ["4", "3", "P 100 200 300"])
        self.assertEqual(rows2[0], "000")
        self.assertEqual(rows2[1], "000")
        self.assertEqual(rows2[2], "000")
        self.assertEqual(rows2[3], "000")
        with open(chunk1 / "cl.ids", encoding="utf-8") as handle:
            ids = [handle.readline().rstrip("\n") for _ in range(48)]
        self.assertEqual(ids[0].split("\t"), ["s000", "s000", "1"])
        self.assertEqual(len(ids), 48)
        with open(chunk2 / "cl.ids", encoding="utf-8") as handle:
            self.assertEqual(len(handle.readlines()), 2)

    def test_chunk_extraction_refuses_output_missing(self):
        selection, matches, markers, phase_vcf, out_dir = self._fixture(n_samples=2)
        bad_vcf = self.tmp / "missing_phase.vcf.gz"
        rows = [["0|0", "0|0"], ["0|0", "0|0"], ["0|0", "0|0"]]
        rows[2][1] = ".|."
        _write_phase_vcf(
            bad_vcf,
            markers,
            list(selection.roster_ids),
            rows,
        )
        with self.assertRaises(cl.Refusal):
            cl.write_cp_chunks(bad_vcf, matches, markers, selection, out_dir)

    def test_chunk_refuses_to_overwrite_existing_chunk_directory(self):
        selection, matches, markers, phase_vcf, out_dir = self._fixture()
        cl.write_cp_chunks(phase_vcf, matches, markers, selection, out_dir)
        with self.assertRaises(FileExistsError):
            cl.write_cp_chunks(phase_vcf, matches, markers, selection, out_dir)

    def test_chunk_bounds_for_1576_samples(self):
        bounds = list(cl.chunk_bounds(1576, 48))
        self.assertEqual(len(bounds), 33)
        self.assertEqual(bounds[0], (0, 48))
        self.assertEqual(bounds[-1], (1536, 1576))


class OutputSafetyTests(FixtureCase):
    def test_stage_directory_is_exclusive_and_not_overwritten(self):
        run_root = self.tmp / "run"
        run_root.mkdir()
        output_root = run_root / cl.OUTPUT_NAME
        target = cl.prepare_new_stage_dir(run_root, output_root, "input", "chr1A")
        self.assertTrue(target.is_dir())
        with self.assertRaises(FileExistsError):
            cl.prepare_new_stage_dir(run_root, output_root, "input", "chr1A")

    def test_lr_protected_output_roots_are_refused(self):
        run_root = self.tmp / "run_protected"
        run_root.mkdir()
        for bad in (
            run_root,
            run_root / "phase_v1",
            run_root / "markers_v1",
            run_root / "cp_input_v2",
        ):
            with self.assertRaises(cl.Refusal):
                cl.prepare_new_stage_dir(run_root, bad, "input", "chr1A")

    def test_output_root_must_stay_under_run_root(self):
        run_root = self.tmp / "run_inside"
        run_root.mkdir()
        outside = self.tmp / "outside"
        with self.assertRaises(cl.Refusal):
            cl.prepare_new_stage_dir(run_root, outside, "input", "chr1A")


class CommandTests(FixtureCase):
    def test_parser_requires_explicit_execute_for_mutating_stages(self):
        parser = cl.build_parser()
        for stage in ("input", "phase", "convert"):
            args = parser.parse_args([stage, "--chrom", "chr1A"])
            self.assertFalse(args.execute)
        dry = parser.parse_args(["plan", "--chrom", "chr1A"])
        self.assertEqual(dry.chrom, "chr1A")
        self.assertEqual(dry.seed, lr_phase.SEED)
        self.assertEqual(dry.timeout_seconds, lr_phase.DEFAULT_TIMEOUT_SECONDS)

    def test_beagle_command_matches_lr_options(self):
        java = Path("/tmp/java")
        jar = Path("/tmp/beagle.jar")
        input_vcf = Path("/tmp/input.vcf.gz")
        map_path = Path("/tmp/map")
        prefix = Path("/tmp/out")
        actual = cl.beagle_argv(java, jar, input_vcf, map_path, prefix, lr_phase.SEED)
        expected = lr_phase.beagle_argv(
            java, jar, input_vcf, map_path, prefix, lr_phase.SEED
        )
        self.assertEqual(actual, expected)
        self.assertIn(f"-Xmx{lr_phase.HEAP_GIB}g", actual)
        self.assertIn(f"nthreads={lr_phase.THREADS}", actual)
        self.assertIn(f"seed={lr_phase.SEED}", actual)


@unittest.skipUnless(importlib.util.find_spec("pgenlib") is not None, "pgenlib not importable")
class SyntheticActualPgenlibTests(FixtureCase):
    def test_actual_pgenlib_subset_read_and_reorder(self):
        import pgenlib as pg

        raw = ["raw0", "raw1", "raw2", "raw3", "raw4", "raw5"]
        roster = ["raw5", "raw1", "raw3"]
        _psam, _psam_info, selection = self._psam_and_roster(raw, roster)
        pgen_path = self.tmp / "synthetic_actual.pgen"
        rows = [
            [(0, 0), (0, 1), (1, 1), (-9, -9), (1, 0), (0, 0)],
            [(1, 0), (0, 0), (0, 1), (1, 1), (0, 1), (1, 1)],
        ]
        writer = pg.PgenWriter(
            str(pgen_path).encode("utf-8"),
            len(raw),
            variant_ct=len(rows),
            nonref_flags=False,
            hardcall_phase_present=False,
        )
        try:
            for row in rows:
                alleles = np.empty(2 * len(raw), dtype=np.int32)
                for index, pair in enumerate(row):
                    alleles[2 * index] = pair[0]
                    alleles[2 * index + 1] = pair[1]
                writer.append_alleles(alleles)
        finally:
            writer.close()
        with cl.open_pgen(
            pgen_path, selection, expected_variant_ct=len(rows)
        ) as reader:
            self.assertEqual(reader.get_raw_sample_ct(), len(raw))
            self.assertEqual(reader.hardcall_phase_present(), False)
            self.assertEqual(cl.read_alt_dosages(reader, selection, 0), [0, 1, None])
            self.assertEqual(cl.read_alt_dosages(reader, selection, 1), [2, 0, 2])
        out_vcf = self.tmp / "synthetic_actual.vcf.gz"
        matches = [_match(_marker(100, "A", "C"), 0), _match(_marker(200, "G", "T"), 1)]
        with cl.open_pgen(
            pgen_path, selection, expected_variant_ct=2
        ) as reader:
            counts = cl.write_unphased_beagle_vcf(
                out_vcf,
                [m.marker for m in matches],
                matches,
                selection,
                reader,
            )
        self.assertEqual(counts["missing_cells"], 1)
        self.assertEqual(counts["dosage_counts"], {"0": 2, "1": 1, "2": 2})
        with cl.open_pgen(pgen_path, selection, expected_variant_ct=2) as reader:
            verification = cl.verify_unphased_beagle_vcf(
                out_vcf, matches, selection, reader
            )
        self.assertEqual(verification["known_dosage_mismatches"], 0)

    def test_biallelic_target_after_multiallelic_record_without_offsets(self):
        import pgenlib as pg

        raw = ["raw0", "raw1", "raw2", "raw3", "raw4", "raw5"]
        roster = ["raw5", "raw1", "raw3"]
        _psam, _psam_info, selection = self._psam_and_roster(raw, roster)
        pgen_path = self.tmp / "synthetic_multi_actual.pgen"
        rows = [
            [(0, 0), (0, 1), (2, 2), (1, 2), (0, 0), (2, 2)],
            [(0, 0), (0, 1), (1, 1), (-9, -9), (0, 0), (0, 1)],
        ]
        writer = pg.PgenWriter(
            str(pgen_path).encode("utf-8"),
            len(raw),
            variant_ct=len(rows),
            nonref_flags=False,
            hardcall_phase_present=False,
            allele_ct_limit=3,
        )
        try:
            for row in rows:
                alleles = np.empty(2 * len(raw), dtype=np.int32)
                for index, pair in enumerate(row):
                    alleles[2 * index] = pair[0]
                    alleles[2 * index + 1] = pair[1]
                writer.append_alleles(alleles)
        finally:
            writer.close()
        with cl.open_pgen(
            pgen_path, selection, expected_variant_ct=len(rows)
        ) as reader:
            # The multiallelic (ALT2) record is not read.  The exact-matched
            # biallelic target after it must still read as ALT dosage.
            self.assertEqual(cl.read_alt_dosages(reader, selection, 1), [1, 1, None])


@unittest.skipUnless(importlib.util.find_spec("pgenlib") is not None, "pgenlib not importable")
class SyntheticFullPipelineTests(FixtureCase):
    def _make_pgen(self, path: Path, rows: list[list[tuple[int, int]]]) -> None:
        import pgenlib as pg

        writer = pg.PgenWriter(
            str(path).encode("utf-8"),
            len(rows[0]),
            variant_ct=len(rows),
            nonref_flags=False,
            hardcall_phase_present=False,
        )
        try:
            for row in rows:
                alleles = np.empty(2 * len(row), dtype=np.int32)
                for index, pair in enumerate(row):
                    alleles[2 * index] = pair[0]
                    alleles[2 * index + 1] = pair[1]
                writer.append_alleles(alleles)
        finally:
            writer.close()

    def test_input_phase_convert_with_synthetic_pgenlib_and_fake_beagle(self):
        run_root = self.tmp / "synthetic_run"
        v4_root = self.tmp / "synthetic_v4"
        output_root = run_root / cl.OUTPUT_NAME
        run_root.mkdir()
        v4_root.mkdir()
        chrom = "chr1A"
        cl_ids = [f"cl{index:04d}" for index in range(cl.EXPECTED_CL_SAMPLES)]
        lr_ids = [f"lr{index:04d}" for index in range(cl.EXPECTED_LR_SAMPLES)]
        cl_ids_path = _write_text(run_root / "cohort_v1" / "cl.ids", "\n".join(cl_ids) + "\n")
        lr_ids_path = _write_text(run_root / "cohort_v1" / "lr.ids", "\n".join(lr_ids) + "\n")
        cl_sha = cl.sha256_file(cl_ids_path)
        lr_sha = cl.sha256_file(lr_ids_path)

        markers = [_marker(100, "A", "C", chrom), _marker(200, "G", "T", chrom)]
        marker_dir = run_root / "markers_v1" / chrom
        marker_dir.mkdir(parents=True)
        marker_vcf = marker_dir / "lr.vcf.gz"
        marker_map = marker_dir / "lr.map"
        _write_marker_vcf(marker_vcf, chrom, markers, lr_ids)
        _write_map(marker_map, markers)
        manifest_payload = {
            "schema": "wheat_lr1964_markers.manifest.v1",
            "status": "complete",
            "chrom": chrom,
            "n_samples": cl.EXPECTED_LR_SAMPLES,
            "ref_alt_mapping": "REF=BIM_A2, ALT=BIM_A1",
            "bed_gt_code": {"0": "1/1", "1": "./.", "2": "0/1", "3": "0/0"},
            "n_selected_markers": len(markers),
            "outputs": {
                "lr.vcf.gz": {"sha256": cl.sha256_file(marker_vcf)},
                "lr.map": {"sha256": cl.sha256_file(marker_map)},
            },
        }
        (marker_dir / "lr.manifest.json").write_text(
            json.dumps(manifest_payload, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

        psam_path = v4_root / f"{chrom}.plink2.psam"
        _write_psam(psam_path, cl_ids)
        pvar_path = v4_root / f"{chrom}.plink2.pvar"
        _write_pvar(
            pvar_path,
            chrom,
            [(100, "1-100", "A", "C"), (200, "1-200", "G", "T")],
        )
        pgen_path = v4_root / f"{chrom}.plink2.pgen"
        rows = []
        for variant_idx in range(2):
            row: list[tuple[int, int]] = [(0, 0)] * len(cl_ids)
            if variant_idx == 0:
                row[0] = (0, 1)
                row[1] = (-9, -9)
            else:
                row[0] = (1, 1)
                row[1] = (0, 1)
            rows.append(row)
        self._make_pgen(pgen_path, rows)

        cp_dir = run_root / "cp_input_v2" / chrom
        cp_dir.mkdir(parents=True)
        with open(cp_dir / "markers.tsv", "w", encoding="utf-8", newline="") as handle:
            handle.write("chrom\tpos\tid\tref\talt\n")
            for marker in markers:
                handle.write(
                    f"{marker.chrom}\t{marker.pos}\t{marker.marker_id}\t{marker.ref}\t{marker.alt}\n"
                )
        with open(cp_dir / "lr.rec", "w", encoding="utf-8", newline="") as handle:
            handle.write("start.pos recom.rate.perbp\n")
            handle.write("100\t1e-8\n200\t2e-8\n")
        with open(cp_dir / "lr.phase", "w", encoding="utf-8", newline="") as handle:
            handle.write(f"{2 * cl.EXPECTED_LR_SAMPLES}\n")
            handle.write(f"{len(markers)}\n")
            handle.write("P 100 200\n")

        before_lr = {
            "vcf": cl.sha256_file(marker_vcf),
            "map": cl.sha256_file(marker_map),
            "manifest": cl.sha256_file(marker_dir / "lr.manifest.json"),
        }

        fake_toolchain = {"synthetic_toolchain": True}

        def fake_runner(argv, stdout_log, timeout_seconds):
            out_prefix = None
            input_vcf = None
            for value in argv:
                if value.startswith("gt="):
                    input_vcf = Path(value.split("=", 1)[1])
                if value.startswith("out="):
                    out_prefix = Path(value.split("=", 1)[1])
            if out_prefix is None or input_vcf is None:
                raise AssertionError("fake Beagle could not parse argv")
            output_vcf = Path(str(out_prefix) + ".vcf.gz")
            reader = lr_phase.VcfReader(input_vcf)
            try:
                sample_names = list(reader.samples)
                phase_rows: list[list[str]] = []
                phase_markers: list[cl.LrMarker] = []
                for row in reader:
                    phase_markers.append(
                        cl.LrMarker(row[0], int(row[1]), row[2], row[3], row[4])
                    )
                    called: list[str] = []
                    for gt in row[9:]:
                        if gt in ("0/0", "0/1", "1/0", "1/1"):
                            dosage = GT_TO_DOSAGE_LOCAL[gt]
                            a = "1" if dosage == 2 else "0"
                            b = "1" if dosage >= 1 else "0"
                            if dosage == 1:
                                called.append("0|1")
                            else:
                                called.append(f"{a}|{b}")
                        else:
                            called.append("0|1")
                    phase_rows.append(called)
            finally:
                reader.close()
            _write_phase_vcf(output_vcf, phase_markers, sample_names, phase_rows)
            Path(str(out_prefix) + ".log").write_text("synthetic beagle log\n", encoding="utf-8")
            stdout_log.write_text("synthetic beagle stdout\n", encoding="utf-8")
            return {
                "argv": list(argv),
                "argv_sha256": lr_phase._argv_sha256(argv),
                "returncode": 0,
                "timed_out": False,
                "start_error": None,
            }

        GT_TO_DOSAGE_LOCAL = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}

        with mock.patch.object(cl, "EXPECTED_CL_IDS_SHA256", cl_sha), mock.patch.object(
            cl, "EXPECTED_LR_IDS_SHA256", lr_sha
        ), mock.patch.object(
            cl, "_check_toolchain", lambda java, jar: fake_toolchain
        ), mock.patch.object(
            cl, "verify_global_contracts", lambda root: {"synthetic": True}
        ):
            input_manifest = cl.execute_input(
                run_root,
                chrom,
                v4_root,
                output_root=output_root,
                java=self.tmp / "fake_java",
                jar=self.tmp / "fake_beagle.jar",
                seed=cl.SEED,
                timeout_seconds=30,
            )
            self.assertEqual(input_manifest["status"], "complete")
            self.assertEqual(input_manifest["counts"]["pre_phasing"]["missing_cells"], 1)
            self.assertEqual(input_manifest["counts"]["pre_phasing"]["cells"], 3152)

            phase_manifest = cl.execute_phase(
                run_root,
                chrom,
                v4_root,
                output_root=output_root,
                java=self.tmp / "fake_java",
                jar=self.tmp / "fake_beagle.jar",
                seed=cl.SEED,
                timeout_seconds=30,
                beagle_runner=fake_runner,
            )
            self.assertEqual(phase_manifest["status"], "complete")
            self.assertEqual(phase_manifest["counts"]["known_dosage_mismatches"], 0)
            self.assertEqual(phase_manifest["counts"]["fully_phased_violations"], 0)
            self.assertEqual(
                phase_manifest["counts"]["post_phasing"]["original_missing_imputed"], 1
            )
            self.assertTrue(
                (output_root / "phase" / chrom / "ACCEPTED.json").is_file()
            )

            convert_manifest = cl.execute_convert(
                run_root, chrom, v4_root, output_root=output_root
            )
            self.assertEqual(convert_manifest["status"], "complete")
            self.assertEqual(convert_manifest["chunking"]["n_chunks"], 33)
            self.assertEqual(
                convert_manifest["projection"]["projection_marker_count"], 2
            )
            self.assertTrue(
                (output_root / "cp_input" / chrom / "ACCEPTED.json").is_file()
            )
            self.assertTrue(
                (output_root / "cp_input" / chrom / "SHA256SUMS").is_file()
            )
            last_chunk = (
                output_root / "cp_input" / chrom / "chunk_0033"
            )
            with open(last_chunk / "cl.phase", encoding="ascii") as handle:
                head = [handle.readline().rstrip("\n") for _ in range(3)]
            self.assertEqual(head, ["80", "2", "P 100 200"])
            with open(last_chunk / "cl.ids", encoding="utf-8") as handle:
                ids = handle.readlines()
            self.assertEqual(len(ids), 40)
            self.assertEqual(ids[0].rstrip("\n").split("\t"), ["cl1536", "cl1536", "1"])

        after_lr = {
            "vcf": cl.sha256_file(marker_vcf),
            "map": cl.sha256_file(marker_map),
            "manifest": cl.sha256_file(marker_dir / "lr.manifest.json"),
        }
        self.assertEqual(before_lr, after_lr)


class ExistingLrContractTests(FixtureCase):
    def test_global_contract_counts_and_frozen_hashes(self):
        result = cl.verify_global_contracts(cl.RUN_ROOT)
        self.assertEqual(result["total_lr_markers"], cl.EXPECTED_LR_MARKERS_TOTAL)
        self.assertEqual(result["total_cp_markers"], cl.EXPECTED_CP_MARKERS_TOTAL)
        self.assertEqual(result["cl_samples"], cl.EXPECTED_CL_SAMPLES)
        self.assertEqual(result["lr_samples"], cl.EXPECTED_LR_SAMPLES)

    def test_existing_lr_marker_header_and_bed_orientation(self):
        run_root = cl.RUN_ROOT
        lr_ids = cl.read_id_list(
            run_root / "cohort_v1" / "lr.ids",
            "lr.ids",
            expected_count=cl.EXPECTED_LR_SAMPLES,
            expected_sha256=cl.EXPECTED_LR_IDS_SHA256,
        )
        marker_vcf = run_root / "markers_v1" / "chr1A" / "lr.vcf.gz"
        reader = lr_phase.VcfReader(marker_vcf)
        try:
            self.assertEqual(reader.samples, lr_ids)
        finally:
            reader.close()

        self.assertEqual(lr_markers.GT_TEXT, ("1/1", "./.", "0/1", "0/0"))
        reader = lr_phase.VcfReader(marker_vcf)
        try:
            records = []
            for index, row in enumerate(reader):
                if index >= 20:
                    break
                records.append(row)
        finally:
            reader.close()
        self.assertEqual(len(records), 20)
        wanted_positions = {int(row[1]) for row in records}
        last_position = max(wanted_positions)
        bim = {}
        with open(run_root / "bed_v1" / "chr1A" / "lr.bim", encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                position = int(fields[3])
                if position in wanted_positions:
                    bim[position] = fields
                if position >= last_position:
                    break
        self.assertEqual(set(bim), wanted_positions)
        for row in records:
            fields = bim[int(row[1])]
            self.assertEqual(row[3], fields[5], "VCF REF must equal BIM A2")
            self.assertEqual(row[4], fields[4], "VCF ALT must equal BIM A1")

    def test_existing_lr_cp_input_format_and_rec_map(self):
        cp_dir = cl.RUN_ROOT / "cp_input_v2" / "chr1A"
        phase_positions = None
        with open(cp_dir / "lr.phase", encoding="utf-8") as handle:
            first = handle.readline().rstrip("\n")
            second = handle.readline().rstrip("\n")
            third = handle.readline().rstrip("\n")
            phase_positions = third[2:].split()
        self.assertEqual(first, str(2 * cl.EXPECTED_LR_SAMPLES))
        self.assertEqual(second, "3913")
        marker_positions = []
        with open(cp_dir / "markers.tsv", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n")
            for line in handle:
                marker_positions.append(line.split("\t")[1])
        self.assertEqual(header, "chrom\tpos\tid\tref\talt")
        self.assertEqual(phase_positions, marker_positions)
        rec_positions = []
        with open(cp_dir / "lr.rec", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n")
            for line in handle:
                rec_positions.append(line.split("\t")[0])
        self.assertEqual(header, "start.pos recom.rate.perbp")
        self.assertEqual(rec_positions, marker_positions)
        with open(cp_dir / "lr.ids", encoding="utf-8") as handle:
            first_id = handle.readline().rstrip("\n")
        self.assertEqual(len(first_id.split("\t")), 3)


if __name__ == "__main__":
    unittest.main()
