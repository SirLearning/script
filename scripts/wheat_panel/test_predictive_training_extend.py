#!/usr/bin/env python3
"""Synthetic tests and non-writing chr1 checks for the training-window extension."""

import gzip
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import predictive_training_extend as extend
from inventory import sha256

CHROM = "chr2A"


def _map_positions():
    records = [
        line.split()
        for line in (extend.MAP_ROOT / f"{CHROM}.map").read_text().splitlines()
        if line.strip()
    ]
    return [int(r[3]) for r in records]


def _copy_json(path):
    return json.loads(Path(path).read_text())


class _Fixture:
    def __init__(
        self,
        root,
        *,
        psam_order=None,
        raw_order=None,
        raw_header_order=None,
        final_header_order=None,
        complete_raw_order=None,
        complete_final_order=None,
        positions=None,
        bad_gt=None,
        make_complete=True,
        failed=False,
        plan_version=4,
    ):
        self.root = Path(root)
        _, self.export, _, self.roster, _ = extend._load_frozen_manifest()
        self.ids = list(self.roster)
        self.positions = _map_positions() if positions is None else positions
        self.export_root = self.root / "exports"
        self.attempt = self.export_root / CHROM
        self.attempt.mkdir(parents=True)
        self.plan_path = self.root / "plan_v4.json"
        self.plan = _copy_json(extend.V4_PLAN)
        self.plan["plan_version"] = plan_version
        self.target_plan = next(
            w for w in self.plan["windows"] if w["chromosome"] == CHROM
        )

        self.psam_order = (
            list(reversed(self.ids)) if psam_order is None else list(psam_order)
        )
        self.raw_order = (
            list(self.psam_order) if raw_order is None else list(raw_order)
        )
        self.raw_header_order = (
            list(self.raw_order)
            if raw_header_order is None
            else list(raw_header_order)
        )
        self.final_header_order = (
            list(self.ids)
            if final_header_order is None
            else list(final_header_order)
        )
        self.complete_raw_order = (
            list(self.raw_order)
            if complete_raw_order is None
            else list(complete_raw_order)
        )
        self.complete_final_order = (
            list(self.ids)
            if complete_final_order is None
            else list(complete_final_order)
        )

        self.pgen = self.attempt / "source.pgen"
        self.pvar = self.attempt / "source.pvar"
        self.psam = self.attempt / "source.psam"
        self.pgen.write_bytes(b"SYNTHETIC_PGEN\n")
        self.pvar.write_text("##fileformat=PVAR\n#CHROM\tPOS\tID\tREF\tALT\n")
        with self.psam.open("w", newline="") as handle:
            handle.write("#IID\tSEX\n")
            for iid in self.psam_order:
                handle.write(f"{iid}\tNA\n")
        self.source_files = {
            ".pgen": self.pgen,
            ".pvar": self.pvar,
            ".psam": self.psam,
        }
        self.source_hashes = {
            suffix: sha256(path) for suffix, path in self.source_files.items()
        }
        for suffix, path in self.source_files.items():
            planned = dict(self.target_plan["files"][suffix])
            info = os.lstat(path)
            planned.update(
                {
                    "path": str(path),
                    "size": info.st_size,
                    "mtime_ns": info.st_mtime_ns,
                    "inode": info.st_ino,
                    "device": info.st_dev,
                }
            )
            if "sha256" in planned:
                planned["sha256"] = self.source_hashes[suffix]
            self.target_plan["files"][suffix] = planned
        self.psam_hash = self.source_hashes[".psam"]
        self.plan_path.write_text(json.dumps(self.plan, indent=2) + "\n")
        self.plan_hash = sha256(self.plan_path)

        self.raw_vcf = self.attempt / "direct.vcf.gz"
        self.vcf = self.attempt / "output.vcf.gz"
        self._write_vcf(self.raw_vcf, self.raw_header_order, bad=None)
        self._write_vcf(self.vcf, self.final_header_order, bad=bad_gt)

        self.bed = self.attempt / "source_bed.bed"
        self.bim = self.attempt / "source_bed.bim"
        self.fam = self.attempt / "source_bed.fam"
        self.bed.write_bytes(b"\x6c\x1b\x01" + b"\x00" * 8)
        self.bim.write_text("1\t0\t0\t1\t2\t0\t0\t0\n")
        self.fam.write_text(
            "".join(f"{iid}\t{iid}\t0\t0\t0\t-9\n" for iid in self.ids)
        )

        if failed:
            (self.attempt / "failed.json").write_text(
                json.dumps({"status": "failed"}) + "\n"
            )
        if make_complete:
            complete = {
                "status": "complete",
                "command": ["plink2"],
                "bed_command": ["plink2"],
                "cwd": str(extend.RUN),
                "source_sha256": dict(self.source_hashes),
                "raw_vcf": str(self.raw_vcf),
                "raw_vcf_sha256": sha256(self.raw_vcf),
                "raw_sample_order": self.complete_raw_order,
                "source_bed": str(self.bed),
                "source_bim": str(self.bim),
                "source_fam": str(self.fam),
                "source_bed_sha256": {
                    ".bed": sha256(self.bed),
                    ".bim": sha256(self.bim),
                    ".fam": sha256(self.fam),
                },
                "vcf_sha256": sha256(self.vcf),
                "vcf_order": "training_ids_ordered",
                "samples": 45,
                "markers": len(self.positions),
                "sample_order": self.complete_final_order,
                "plan_sha256": self.plan_hash,
            }
            self.complete = self.attempt / "complete.json"
            self.complete.write_text(json.dumps(complete, indent=2) + "\n")
        else:
            self.complete = None

    def _write_vcf(self, path, order, *, bad):
        with gzip.open(path, "wt") as handle:
            handle.write("##fileformat=VCFv4.2\n")
            handle.write("\t".join(extend.VCF_HEADER + tuple(order)) + "\n")
            for site, bp in enumerate(self.positions):
                fields = [CHROM, str(bp), f"{CHROM}:{bp}", "A", "G", ".", "PASS", ".", "GT"]
                for iid in order:
                    value = "0/0" if self.roster.index(iid) % 2 == 0 else "1/1"
                    if bad is not None and site == 0 and iid == self.ids[0]:
                        value = bad
                    fields.append(value)
                handle.write("\t".join(fields) + "\n")


class PredictiveTrainingExtendTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def test_pinned_v4_plan_loads(self):
        plan = extend._load_v4_plan()
        self.assertEqual(plan["plan_version"], 4)
        self.assertEqual(len(plan["windows"]), 12)

    def test_default_extension_root_is_separate(self):
        self.assertEqual(
            extend.EXTEND_ROOT,
            extend.RUN / "cp/predictive_extend_v1",
        )
        self.assertNotEqual(extend.EXTEND_ROOT, extend.ROOT)

    def test_chr1_consistency_regression(self):
        self.assertEqual(
            check_chr1_consistency(),
            {"chr1A": True, "chr1B": True, "chr1D": True},
        )

    def _run(self, fixture, **kwargs):
        output_root = self.tmp / "training"
        output_root.mkdir(parents=True, exist_ok=True)
        with mock.patch.object(extend, "V4_PLAN_HASH", fixture.plan_hash):
            return extend._prepare_chrom(
                CHROM,
                plan_path=fixture.plan_path,
                export_root=fixture.export_root,
                output_root=output_root,
                **kwargs,
            )

    def test_success_uses_training_order_and_psam_raw_order(self):
        fixture = _Fixture(self.tmp)
        self.assertNotEqual(fixture.psam_order, fixture.ids)
        self.assertEqual(extend._vcf_sample_order(fixture.raw_vcf), fixture.psam_order)
        self.assertEqual(extend._vcf_sample_order(fixture.vcf), fixture.ids)
        complete = json.loads(fixture.complete.read_text())
        self.assertEqual(complete["raw_sample_order"], fixture.psam_order)
        self.assertEqual(complete["sample_order"], fixture.ids)
        summary, artifacts, out = self._run(fixture)
        self.assertEqual(summary["chromosome"], CHROM)
        self.assertTrue(all(c["gate_pass"] for c in summary["cohorts"].values()))
        self.assertEqual(
            {c["counts"]["retained"] for c in summary["cohorts"].values()},
            {len(fixture.positions)},
        )
        for path in (
            fixture.pgen,
            fixture.pvar,
            fixture.psam,
            fixture.raw_vcf,
            fixture.vcf,
            fixture.bed,
            fixture.bim,
            fixture.fam,
            fixture.complete,
        ):
            self.assertIn(str(path), summary["input_sha256"])
        for path in (
            fixture.pgen,
            fixture.pvar,
            fixture.psam,
            fixture.raw_vcf,
            fixture.vcf,
            fixture.bed,
            fixture.bim,
            fixture.fam,
            fixture.complete,
        ):
            self.assertEqual(summary["input_sha256"][str(path)], sha256(path))
        extend._write_outputs(out, artifacts, summary)
        self.assertEqual(json.loads((out / "summary.json").read_text()), summary)
        for key in extend.BASES:
            self.assertTrue((out / f"{key}.phase").is_file())

    def test_legal_raw_order_may_differ_from_psam_and_final(self):
        roster = list(extend._load_frozen_manifest()[3])
        psam_order = list(reversed(roster))
        raw_order = roster[1:] + roster[:1]
        fixture = _Fixture(
            self.tmp,
            psam_order=psam_order,
            raw_order=raw_order,
        )
        self.assertNotEqual(fixture.raw_order, fixture.psam_order)
        self.assertNotEqual(fixture.raw_order, fixture.ids)
        self.assertEqual(fixture.raw_header_order, fixture.raw_order)
        self.assertEqual(fixture.complete_raw_order, fixture.raw_order)
        self.assertEqual(extend._vcf_sample_order(fixture.raw_vcf), fixture.raw_order)
        self.assertEqual(extend._vcf_sample_order(fixture.vcf), fixture.ids)
        summary, _, _ = self._run(fixture)
        self.assertTrue(all(c["gate_pass"] for c in summary["cohorts"].values()))

    def test_missing_complete_rejected(self):
        fixture = _Fixture(self.tmp, make_complete=False)
        with self.assertRaisesRegex(ValueError, "Missing verified"):
            self._run(fixture)

    def test_failed_result_rejected(self):
        fixture = _Fixture(self.tmp, failed=True)
        with self.assertRaisesRegex(ValueError, "failed or partial"):
            self._run(fixture)

    def test_plan_hash_pin_rejected(self):
        fixture = _Fixture(self.tmp)
        output_root = self.tmp / "training"
        output_root.mkdir(parents=True, exist_ok=True)
        with self.assertRaisesRegex(ValueError, "Changed v4 plan"):
            extend._prepare_chrom(
                CHROM,
                plan_path=fixture.plan_path,
                export_root=fixture.export_root,
                output_root=output_root,
            )

    def test_wrong_plan_version_rejected(self):
        fixture = _Fixture(self.tmp, plan_version=3)
        with self.assertRaisesRegex(ValueError, "Unsupported plan version"):
            self._run(fixture)

    def test_plan_sha256_mismatch_rejected(self):
        fixture = _Fixture(self.tmp)
        complete = json.loads(fixture.complete.read_text())
        complete["plan_sha256"] = "0" * 64
        fixture.complete.write_text(json.dumps(complete) + "\n")
        with self.assertRaisesRegex(ValueError, "Changed v4 plan"):
            self._run(fixture)

    def test_final_header_order_mismatch_rejected(self):
        roster = list(extend._load_frozen_manifest()[3])
        fixture = _Fixture(
            self.tmp, final_header_order=list(reversed(roster))
        )
        with self.assertRaisesRegex(ValueError, "Final VCF header sample order mismatch"):
            self._run(fixture)

    def test_complete_final_order_mismatch_rejected(self):
        roster = list(extend._load_frozen_manifest()[3])
        fixture = _Fixture(
            self.tmp, complete_final_order=list(reversed(roster))
        )
        with self.assertRaisesRegex(ValueError, "Final sample order is not training_ids_ordered"):
            self._run(fixture)

    def test_forged_raw_sample_order_rejected(self):
        roster = list(extend._load_frozen_manifest()[3])
        fixture = _Fixture(self.tmp, raw_header_order=roster)
        with self.assertRaisesRegex(ValueError, "Raw VCF header sample order mismatch"):
            self._run(fixture)

    def test_filtered_psam_set_mismatch_rejected(self):
        roster = list(extend._load_frozen_manifest()[3])
        fixture = _Fixture(
            self.tmp,
            psam_order=roster[:-1] + ["NOT_A_TRAINING_ID"],
            raw_order=roster,
        )
        with self.assertRaisesRegex(ValueError, "Filtered PSAM sample set mismatch"):
            self._run(fixture)

    def test_forged_raw_sample_set_rejected(self):
        roster = list(extend._load_frozen_manifest()[3])
        fixture = _Fixture(
            self.tmp,
            complete_raw_order=roster[:-1] + ["NOT_A_TRAINING_ID"],
        )
        with self.assertRaisesRegex(ValueError, "Wrong raw sample order"):
            self._run(fixture)

    def test_raw_vcf_evidence_hash_rejected(self):
        fixture = _Fixture(self.tmp)
        complete = json.loads(fixture.complete.read_text())
        complete["raw_vcf_sha256"] = "0" * 64
        fixture.complete.write_text(json.dumps(complete) + "\n")
        with self.assertRaisesRegex(ValueError, "Changed raw VCF"):
            self._run(fixture)

    def test_bed_evidence_hash_rejected(self):
        fixture = _Fixture(self.tmp)
        complete = json.loads(fixture.complete.read_text())
        complete["source_bed_sha256"][".bed"] = "0" * 64
        fixture.complete.write_text(json.dumps(complete) + "\n")
        with self.assertRaisesRegex(ValueError, "Changed source BED"):
            self._run(fixture)

    def test_source_sha256_mismatch_rejected(self):
        for suffix in (".pgen", ".pvar", ".psam"):
            with self.subTest(suffix=suffix):
                with tempfile.TemporaryDirectory() as tmp:
                    fixture = _Fixture(tmp)
                    complete = json.loads(fixture.complete.read_text())
                    complete["source_sha256"][suffix] = "0" * 64
                    fixture.complete.write_text(json.dumps(complete) + "\n")
                    with self.assertRaisesRegex(
                        ValueError, "Extraction source hash mismatch"
                    ):
                        self._run_in_root(fixture, Path(tmp) / "training")

    def test_source_file_hash_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = _Fixture(tmp)
            info = os.lstat(fixture.pgen)
            data = bytearray(fixture.pgen.read_bytes())
            data[0] ^= 1
            fixture.pgen.write_bytes(data)
            os.utime(
                fixture.pgen,
                ns=(info.st_atime_ns, info.st_mtime_ns),
            )
            with self.assertRaisesRegex(
                ValueError, "Extraction source hash mismatch: .pgen"
            ):
                self._run_in_root(fixture, Path(tmp) / "training")

    def test_planned_psam_hash_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = _Fixture(tmp)
            info = os.lstat(fixture.psam)
            data = bytearray(fixture.psam.read_bytes())
            data[-2] = ord("B")
            fixture.psam.write_bytes(data)
            os.utime(
                fixture.psam,
                ns=(info.st_atime_ns, info.st_mtime_ns),
            )
            with self.assertRaisesRegex(
                ValueError, "Changed source file: .psam"
            ):
                self._run_in_root(fixture, Path(tmp) / "training")

    def test_source_stat_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = _Fixture(tmp)
            info = os.lstat(fixture.pvar)
            os.utime(
                fixture.pvar,
                ns=(info.st_atime_ns, info.st_mtime_ns + 1),
            )
            with self.assertRaisesRegex(
                ValueError, "Changed source stat: .pvar"
            ):
                self._run_in_root(fixture, Path(tmp) / "training")

    def test_phased_and_partial_gt_rejected(self):
        for bad_gt in ("0|0", "./0", "0/."):
            with self.subTest(bad_gt=bad_gt):
                with tempfile.TemporaryDirectory() as tmp:
                    fixture = _Fixture(tmp, bad_gt=bad_gt)
                    with self.assertRaisesRegex(ValueError, "Invalid training GT"):
                        self._run_in_root(fixture, Path(tmp) / "training")

    def _run_in_root(self, fixture, output_root):
        output_root.mkdir(parents=True, exist_ok=True)
        with mock.patch.object(extend, "V4_PLAN_HASH", fixture.plan_hash):
            return extend._prepare_chrom(
                CHROM,
                plan_path=fixture.plan_path,
                export_root=fixture.export_root,
                output_root=output_root,
            )

    def test_out_of_window_position_rejected(self):
        fixture = _Fixture(
            self.tmp,
            positions=[_map_positions()[0] - 1] + _map_positions(),
        )
        with self.assertRaisesRegex(ValueError, "Unsorted/unbracketed"):
            self._run(fixture)

    def test_short_window_gate_not_relaxed(self):
        fixture = _Fixture(self.tmp, positions=_map_positions()[:50])
        summary, artifacts, _ = self._run(fixture)
        self.assertFalse(any(c["gate_pass"] for c in summary["cohorts"].values()))
        self.assertNotIn("lr24.phase", artifacts)

    def test_map_mismatch_rejected(self):
        fixture = _Fixture(self.tmp)
        map_root = self.tmp / "maps"
        map_root.mkdir()
        rows = (extend.MAP_ROOT / f"{CHROM}.map").read_text().splitlines()
        cells = rows[10].split()
        cells[2] = "999"
        rows[10] = " ".join(cells)
        (map_root / f"{CHROM}.map").write_text("\n".join(rows) + "\n")
        with self.assertRaisesRegex(ValueError, "Map does not match"):
            self._run(fixture, map_root=map_root)

    def test_chr6_rejected_without_output(self):
        out_root = self.tmp / "training"
        with self.assertRaisesRegex(ValueError, "Only chr2-5"):
            extend._prepare_chrom("chr6A", output_root=out_root)
        self.assertFalse((out_root / "training_chr6A").exists())

    def test_existing_output_not_overwritten(self):
        fixture = _Fixture(self.tmp)
        out_root = self.tmp / "training"
        (out_root / f"training_{CHROM}").mkdir(parents=True)
        with self.assertRaises(FileExistsError):
            self._run(fixture)

    def test_missing_parent_explicit_precreate_and_overwrite_refusal(self):
        fixture = _Fixture(self.tmp)
        parent = self.tmp / "cp"
        parent.mkdir()
        output_root = parent / "predictive_extend_v1"
        self.assertFalse(output_root.exists())
        self.assertFalse(output_root.is_symlink())
        self.assertTrue(parent.is_dir())
        self.assertFalse(parent.is_symlink())

        # Deliberately prebuild the previously absent parent, as the R65d
        # workaround; never touch the production default path in this test.
        output_root.mkdir()
        self.assertTrue(output_root.is_dir())
        self.assertFalse(output_root.is_symlink())
        out = output_root / f"training_{CHROM}"
        self.assertFalse(out.exists())

        with mock.patch.object(extend, "V4_PLAN_HASH", fixture.plan_hash):
            summary, artifacts, prepared = extend._prepare_chrom(
                CHROM,
                plan_path=fixture.plan_path,
                export_root=fixture.export_root,
                output_root=output_root,
            )
            self.assertEqual(prepared, out)
            self.assertFalse(out.exists())
            extend._write_outputs(prepared, artifacts, summary)
            self.assertTrue((out / "summary.json").is_file())
            with self.assertRaises(FileExistsError):
                extend._write_outputs(prepared, artifacts, summary)
            with self.assertRaises(FileExistsError):
                extend._prepare_chrom(
                    CHROM,
                    plan_path=fixture.plan_path,
                    export_root=fixture.export_root,
                    output_root=output_root,
                )


def check_chr1_consistency():
    """Compare the extension's in-memory chr1 path with existing chr1 outputs."""
    freeze, export, map_plan, roster, _ = extend._load_frozen_manifest()
    results = {}
    for chrom in ("chr1A", "chr1B", "chr1D"):
        source = freeze["raw_chr1"][chrom]
        vcf = Path(source["vcf"])
        if sha256(vcf) != freeze["input_sha256"][str(vcf)]:
            raise AssertionError(f"Changed chr1 source VCF: {vcf}")
        anchors = extend.ANCHOR_ROOT / f"{chrom}.anchors.tsv"
        mapfile = extend.MAP_ROOT / f"{chrom}.map"
        window = next(
            w["window"] for w in export["windows"] if w["chromosome"] == chrom
        )
        bases = {key: freeze["cohorts"][key] for key in extend.BASES}
        input_sha = {
            str(vcf): sha256(vcf),
            str(anchors): sha256(anchors),
            str(mapfile): sha256(mapfile),
            str(extend.MAP_PLAN): sha256(extend.MAP_PLAN),
        }
        got, _ = extend._mask_artifacts(
            chrom,
            vcf,
            map_plan,
            anchors,
            mapfile,
            window,
            roster,
            bases,
            output_dir=extend.ROOT / f"training_{chrom}",
            input_sha256=input_sha,
            legacy_header=True,
        )
        expected = json.loads(
            (extend.ROOT / f"training_{chrom}/summary.json").read_text()
        )
        if got != expected:
            raise AssertionError(f"chr1 summary mismatch: {chrom}")
        results[chrom] = True
    return results


if __name__ == "__main__":
    unittest.main(verbosity=2)
