#!/usr/bin/env python3
"""Unit and integration contract tests for the 1964 LR phasing/masking workflow.

Tests use synthetic char genomes and a fake executable in place of Java/Beagle.
They never invoke the real official Beagle jar.  Temporary directories are
deliberately left on disk (no deletion or cleanup), matching the task policy.
"""

from __future__ import annotations

import contextlib
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lr1964_phase as phase

CHROM = "chr6D"
CLI_SAMPLES = 1964


def _new_dir(prefix: str) -> Path:
    return Path(tempfile.mkdtemp(prefix=prefix))


def _genotype(index: int, site: int, missing_step: int) -> str:
    if (index + site) % missing_step == 0:
        return "./."
    value = (index * 7 + site * 11) % 100
    if value < 15:
        return "1/1"
    if value < 45:
        return "0/1" if (index + site) % 2 == 0 else "1/0"
    return "0/0"


def _make_fixture(
    samples: int = CLI_SAMPLES,
    sites: int = 30,
    high_missing_sites: int = 5,
    missing_step: int = 50,
    high_missing_step: int = 3,
    chrom: str = CHROM,
    write_manifest: bool = True,
) -> dict[str, Path]:
    root = _new_dir("ph1964_run_")
    (root / "cohort_v1").mkdir()
    (root / "maps_v1").mkdir()
    markers = root / "markers_v1" / chrom
    markers.mkdir(parents=True)
    bed_source = "bed_fix_v1" if chrom in phase.H1964_FIXED_BED_CHROMS else "bed_v1"
    bed_dir = root / bed_source / chrom
    bed_dir.mkdir(parents=True)
    ids = [f"LR{index + 1:04d}" for index in range(samples)]
    ids_path = root / "cohort_v1" / "lr.ids"
    ids_path.write_text("\n".join(ids) + "\n", encoding="utf-8")
    vcf_path = markers / "lr.vcf.gz"
    map_path = markers / "lr.map"
    header = (
        "##fileformat=VCFv4.3\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(ids)
        + "\n"
    )
    records = []
    map_rows = []
    alleles = [("A", "C"), ("C", "G"), ("G", "T"), ("T", "A")]
    for site in range(sites):
        position = 1000 * (site + 1)
        marker_id = f"{chrom}:{position}"
        ref, alt = alleles[site % len(alleles)]
        step = high_missing_step if site < high_missing_sites else missing_step
        genotypes = [_genotype(index, site, step) for index in range(samples)]
        records.append(
            f"{chrom}\t{position}\t{marker_id}\t{ref}\t{alt}\t.\t.\t.\tGT\t"
            + "\t".join(genotypes)
        )
        map_rows.append(f"{chrom}\t{marker_id}\t{site * 0.1:.6f}\t{position}")
    with gzip.open(vcf_path, "xt", encoding="utf-8") as handle:
        handle.write(header)
        for record in records:
            handle.write(record + "\n")
    map_path.write_text("\n".join(map_rows) + "\n", encoding="utf-8")

    bed_path = bed_dir / "lr.bed"
    bim_path = bed_dir / "lr.bim"
    fam_path = bed_dir / "lr.fam"
    log_path = bed_dir / "lr.log"
    bed_path.write_bytes(b"\x6c\x1b\x01\x00" + b"\x00" * 16)
    bim_path.write_text("6D\tfake_snp\t0.0\t1000\tA\tC\n", encoding="utf-8")
    fam_path.write_text(
        "\n".join(f"FAM{index + 1}\t{ident}\t0\t0\t0\t-9" for index, ident in enumerate(ids))
        + "\n",
        encoding="utf-8",
    )
    log_path.write_text("fake H1964 BED log\n", encoding="utf-8")
    source_map_path = root / "maps_v1" / f"{chrom}.map"
    source_map_path.write_text("\n".join(map_rows) + "\n", encoding="utf-8")
    stats_path = markers / "lr.stats.json"
    stats_path.write_text("{}\n", encoding="utf-8")
    resolution_path = markers / "lr.resolution.tsv"
    resolution_path.write_text(
        "chrom\tresolution\n" + f"{chrom}\t0.005\n", encoding="utf-8"
    )
    holes_path = markers / "lr.holes.tsv"
    holes_path.write_text("chrom\tstart_bp\tend_bp\n", encoding="utf-8")
    manifest_path = markers / "lr.manifest.json"
    if write_manifest:
        input_paths = {
            "bed": bed_path,
            "bim": bim_path,
            "fam": fam_path,
            "log": log_path,
            "ids": ids_path,
            "map": source_map_path,
        }
        output_paths = {
            "lr.vcf.gz": vcf_path,
            "lr.map": map_path,
            "lr.stats.json": stats_path,
            "lr.resolution.tsv": resolution_path,
            "lr.holes.tsv": holes_path,
        }
        manifest = {
            "schema": phase.H1964_MANIFEST_SCHEMA,
            "status": "complete",
            "mode": "execute",
            "root": str(root),
            "chrom": chrom,
            "bed_source": str(bed_dir),
            "inputs": {
                name: {
                    "path": str(path),
                    "sha256": phase.sha256_file(path),
                    "bytes": path.stat().st_size,
                }
                for name, path in input_paths.items()
            },
            "outputs": {
                name: {
                    "sha256": phase.sha256_file(path),
                    "bytes": path.stat().st_size,
                }
                for name, path in output_paths.items()
            },
            "n_samples": samples,
            "n_selected_markers": sites,
            "sample_order": "cohort_v1/lr.ids",
            "alignment_key": "chrom:bp (VCF ID and MAP ID)",
        }
        manifest_path.write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    return {
        "root": root,
        "ids": ids_path,
        "vcf": vcf_path,
        "map": map_path,
        "chrom": chrom,
        "samples": samples,
        "sites": sites,
        "manifest": manifest_path,
        "resolution": resolution_path,
        "holes": holes_path,
        "stats": stats_path,
        "bed": bed_path,
        "bim": bim_path,
        "fam": fam_path,
        "log": log_path,
        "source_map": source_map_path,
        "bed_source": str(bed_dir),
    }


def _rewrite_vcf_lines(path: Path, transform) -> None:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    changed = transform(lines)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(changed) + "\n")


def _swap_vcf_header_samples(path: Path) -> None:
    def transform(lines):
        result = []
        for line in lines:
            if line.startswith("#CHROM"):
                fields = line.split("\t")
                fields[9], fields[10] = fields[10], fields[9]
                result.append("\t".join(fields))
            else:
                result.append(line)
        return result

    _rewrite_vcf_lines(path, transform)


def _phased_first_call(path: Path) -> None:
    def transform(lines):
        result = []
        replaced = False
        for line in lines:
            if line.startswith("#"):
                result.append(line)
                continue
            fields = line.split("\t")
            if not replaced:
                fields[9] = "0|1"
                replaced = True
            result.append("\t".join(fields))
        return result

    _rewrite_vcf_lines(path, transform)


STUB_TEMPLATE = r'''#!__PYTHON__
import gzip, sys, time

behavior = __BEHAVIOR__
if behavior == "slow":
    time.sleep(30)

opts = {}
for arg in sys.argv[1:]:
    if arg.startswith("-"):
        continue
    if "=" in arg:
        key, value = arg.split("=", 1)
        opts[key] = value

gt_path = opts["gt"]
out_prefix = opts["out"]


def phase_gt(gt):
    if gt == "0/0":
        return "0|0"
    if gt == "1/1":
        return "1|1"
    if gt in ("0/1", "1/0"):
        return "0|1"
    return "0|0"


with gzip.open(gt_path, "rt", encoding="utf-8") as handle:
    lines = [line.rstrip("\n").split("\t") for line in handle]

header = next(line for line in lines if line[0] == "#CHROM")
header_lines = [line for line in lines if line[0].startswith("#") and line[0] != "#CHROM"]
body = [line for line in lines if not line[0].startswith("#")]

if behavior == "bad_order":
    fields = header[:]
    fields[9], fields[10] = fields[10], fields[9]
    header = fields
    for row in body:
        row[9], row[10] = row[10], row[9]
if behavior == "bad_marker":
    body[0][2] = "WRONG_MARKER_ID"

with gzip.open(out_prefix + ".vcf.gz", "xt", encoding="utf-8") as handle:
    for line in header_lines:
        handle.write("\t".join(line) + "\n")
    handle.write("\t".join(header) + "\n")
    for row in body:
        new = row[:]
        if behavior == "bad_phase":
            new[9] = "0/0"
        if behavior == "bad_dosage":
            for index in range(9, len(new)):
                if row[index] != "./.":
                    new[index] = "0|0" if row[index] != "0/0" else "1|1"
                    break
        for index in range(9, len(new)):
            if new[index] == row[index]:
                new[index] = phase_gt(row[index])
        handle.write("\t".join(new) + "\n")

with open(out_prefix + ".log", "xt", encoding="utf-8") as handle:
    handle.write("fake Beagle log\n")
print("fake Beagle finished")
'''


def _write_stub(behavior: str = "normal") -> tuple[Path, Path]:
    tool_dir = _new_dir("ph1964_tool_")
    java = tool_dir / f"fake_java_{behavior}.py"
    jar = tool_dir / "fake_beagle.jar"
    jar.write_bytes(b"fake jar for PH1964 tests; never a real Beagle jar\n")
    source = STUB_TEMPLATE.replace("__PYTHON__", sys.executable).replace(
        "__BEHAVIOR__", repr(behavior)
    )
    java.write_text(source, encoding="utf-8")
    java.chmod(0o700)
    return java, jar


def _run_cli(argv: list[str]) -> tuple[int, str, str]:
    stdout = io.StringIO()
    stderr = io.StringIO()
    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        code = phase.main(argv)
    return code, stdout.getvalue(), stderr.getvalue()


def _run_mode(
    root: Path,
    mode: str,
    java: Path,
    jar: Path,
    timeout: int = 60,
    chrom: str = CHROM,
) -> tuple[int, str, str]:
    return _run_cli(
        [
            mode,
            "--run-root",
            str(root),
            "--chrom",
            chrom,
            "--execute",
            "--java",
            str(java),
            "--beagle-jar",
            str(jar),
            "--timeout-seconds",
            str(timeout),
        ]
    )


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _rewrite_json(path: Path, transform) -> None:
    data = _read_json(path)
    transform(data)
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _read_truth(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _read_scores(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {(row["dimension"], row["stratum"]): row for row in rows}


def _unordered(gt: str) -> str:
    if gt in ("0/0", "1/1"):
        return gt
    if gt in ("0/1", "1/0"):
        return "0/1"
    raise ValueError(gt)


def _expected_overall(truth: list[dict[str, str]], predicted: dict[tuple[str, str], str]) -> dict[str, int]:
    counts = {
        "masked": 0,
        "scorable": 0,
        "concordant": 0,
        "nonref_truth": 0,
        "nonref_called_nonref": 0,
        "het_truth": 0,
        "het_called_het": 0,
        "pred_het": 0,
        "alt_alleles_truth": 0,
        "alt_alleles_recovered": 0,
    }
    alt_copies = {"0/0": 0, "0/1": 1, "1/1": 2}
    for row in truth:
        key = (row["pos"], row["sample"])
        predicted_gt = predicted[key]
        if not re.fullmatch(r"[01]\|[01]", predicted_gt):
            predicted_unordered = None
        else:
            predicted_unordered = _unordered(predicted_gt.replace("|", "/"))
        truth_unordered = _unordered(row["original_gt"])
        counts["masked"] += 1
        counts["scorable"] += int(predicted_unordered is not None)
        counts["concordant"] += int(predicted_unordered == truth_unordered)
        counts["nonref_truth"] += int(truth_unordered != "0/0")
        counts["nonref_called_nonref"] += int(
            truth_unordered != "0/0"
            and predicted_unordered is not None
            and predicted_unordered != "0/0"
        )
        counts["het_truth"] += int(truth_unordered == "0/1")
        counts["het_called_het"] += int(
            truth_unordered == "0/1" and predicted_unordered == "0/1"
        )
        counts["pred_het"] += int(predicted_unordered == "0/1")
        truth_alt = alt_copies[truth_unordered]
        predicted_alt = 0 if predicted_unordered is None else alt_copies[predicted_unordered]
        counts["alt_alleles_truth"] += truth_alt
        counts["alt_alleles_recovered"] += min(truth_alt, predicted_alt)
    return counts


def _predicted_by_sample(vcf_path: Path) -> dict[tuple[str, str], str]:
    predicted = {}
    with phase.VcfReader(vcf_path) as reader:
        samples = reader.samples
        assert samples is not None
        for row in reader:
            for sample, value in zip(samples, row[9:]):
                predicted[(row[1], sample)] = value.split(":")[0]
    return predicted


class PathAndInputTests(unittest.TestCase):
    def test_21_chromosomes_have_a_uniform_name_contract(self) -> None:
        expected = [f"chr{index}{suffix}" for index in range(1, 8) for suffix in "ABD"]
        self.assertEqual(list(phase.CHROMS), expected)
        self.assertEqual(len(phase.CHROMS), 21)
        self.assertEqual(phase.CHROMS[0], "chr1A")
        self.assertEqual(phase.CHROMS[-1], "chr7D")

    def test_dry_missing_inputs_is_read_only(self) -> None:
        root = _new_dir("ph1964_missing_")
        (root / "cohort_v1").mkdir()
        java, jar = _write_stub("normal")
        code, stdout, stderr = _run_cli(
            [
                "dry",
                "--run-root",
                str(root),
                "--chrom",
                CHROM,
                "--java",
                str(java),
                "--beagle-jar",
                str(jar),
            ]
        )
        self.assertEqual(code, 1, stderr)
        report = json.loads(stdout)
        self.assertFalse(report["ready"])
        self.assertFalse(report["caller_invoked"])
        self.assertEqual(report["writes"], [])
        self.assertTrue(report["plans"][0]["modes"]["mask"]["failed_checks"])
        input_error = report["plans"][0]["input_error"]
        for role in ("ids", "vcf", "map"):
            self.assertIn(role + ":", input_error)
        self.assertFalse((root / "mask_v1").exists())
        self.assertFalse((root / "phase_v1").exists())
        self.assertEqual(sorted(path.name for path in root.iterdir()), ["cohort_v1"])

    def test_dry_ready_plan_has_resources_and_commands(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=6, high_missing_sites=1)
        java, jar = _write_stub("normal")
        code, stdout, stderr = _run_cli(
            [
                "dry",
                "--run-root",
                str(fixture["root"]),
                "--chrom",
                CHROM,
                "--java",
                str(java),
                "--beagle-jar",
                str(jar),
                "--timeout-seconds",
                "77",
            ]
        )
        self.assertEqual(code, 0, stderr)
        report = json.loads(stdout)
        self.assertTrue(report["ready"])
        self.assertFalse(report["caller_invoked"])
        self.assertEqual(report["writes"], [])
        modes = report["plans"][0]["modes"]
        for mode in ("mask", "full"):
            plan = modes[mode]
            self.assertTrue(plan["ready"])
            self.assertEqual(plan["resource_limits"]["threads"], 8)
            self.assertEqual(plan["resource_limits"]["heap_gib"], 32)
            self.assertEqual(plan["resource_limits"]["timeout_seconds"], 77)
            command = plan["beagle_command"]
            self.assertIn("-Xmx32g", command)
            self.assertIn("-XX:ActiveProcessorCount=8", command)
            self.assertIn("nthreads=8", command)
            self.assertIn("seed=20261219", command)
        def option(command: list[str], key: str) -> Path:
            value = next(item.split("=", 1)[1] for item in command if item.startswith(key + "="))
            return Path(value)

        self.assertEqual(option(modes["mask"]["beagle_command"], "gt").name, "lr.masked.vcf.gz")
        self.assertEqual(option(modes["full"]["beagle_command"], "gt"), fixture["vcf"])
        self.assertIn("map=" + str(fixture["map"]), modes["full"]["beagle_command"])
        self.assertEqual(Path(modes["full"]["output_vcf"]).name, "lr.vcf.gz")
        self.assertEqual(Path(modes["full"]["output_vcf"]).parent.name, CHROM)
        self.assertEqual(Path(modes["full"]["output_vcf"]).parent.parent.name, "phase_v1")
        self.assertIn("mask_v1", modes["mask"]["output_vcf"])
        self.assertEqual(
            modes["full"]["accepted_sentinel"],
            str(fixture["root"] / "phase_v1" / CHROM / "ACCEPTED.json"),
        )
        self.assertNotIn("accepted_sentinel", modes["mask"])
        input_report = report["plans"][0]["input"]
        self.assertEqual(
            input_report["h1964"]["manifest"]["sha256"],
            phase.sha256_file(fixture["manifest"]),
        )
        self.assertEqual(
            input_report["h1964"]["lr.resolution.tsv"]["sha256"],
            phase.sha256_file(fixture["resolution"]),
        )
        self.assertEqual(
            input_report["h1964"]["lr.holes.tsv"]["sha256"],
            phase.sha256_file(fixture["holes"]),
        )
        self.assertFalse((fixture["root"] / "mask_v1").exists())
        self.assertFalse((fixture["root"] / "phase_v1").exists())

    def test_rejects_header_ids(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        text = fixture["ids"].read_text(encoding="utf-8")
        fixture["ids"].write_text("#IID\n" + text, encoding="utf-8")
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(fixture["root"], CHROM, expected_samples=4)

    def test_rejects_sample_order_mismatch(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        _swap_vcf_header_samples(fixture["vcf"])
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(fixture["root"], CHROM, expected_samples=4)

    def test_rejects_wrong_marker_id(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)

        def transform(lines):
            result = []
            for line in lines:
                if line.startswith("#"):
                    result.append(line)
                    continue
                fields = line.split("\t")
                fields[2] = "WRONG_MARKER_ID"
                result.append("\t".join(fields))
                break
            result.extend(lines[len(result) :])
            return result

        _rewrite_vcf_lines(fixture["vcf"], transform)
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(fixture["root"], CHROM, expected_samples=4)

    def test_rejects_phased_input_gt(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        _phased_first_call(fixture["vcf"])
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(fixture["root"], CHROM, expected_samples=4)

    def test_rejects_map_position_mismatch_and_missing_map_rows(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        lines = fixture["map"].read_text(encoding="utf-8").splitlines()
        fields = lines[1].split()
        fields[3] = str(int(fields[3]) + 1)
        lines[1] = "\t".join(fields)
        fixture["map"].write_text("\n".join(lines) + "\n", encoding="utf-8")
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(fixture["root"], CHROM, expected_samples=4)

        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        lines = fixture["map"].read_text(encoding="utf-8").splitlines()
        fixture["map"].write_text("\n".join(lines[:2]) + "\n", encoding="utf-8")
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(fixture["root"], CHROM, expected_samples=4)

    def test_rejects_missing_input(self) -> None:
        root = _new_dir("ph1964_noinput_")
        (root / "cohort_v1").mkdir()
        with self.assertRaises(phase.Refusal):
            phase.inspect_inputs(root, CHROM, expected_samples=4)

    def test_output_paths_and_exclusive_directory(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        mask_paths = phase._output_paths(fixture["root"], CHROM, "mask")
        full_paths = phase._output_paths(fixture["root"], CHROM, "full")
        self.assertNotIn(Path("phase_v1"), mask_paths["vcf"].parts)
        self.assertNotIn("accepted", mask_paths)
        self.assertEqual(mask_paths["vcf"].parent.parent.name, "mask_v1")
        self.assertEqual(
            full_paths["vcf"],
            fixture["root"] / "phase_v1" / CHROM / "lr.vcf.gz",
        )
        self.assertEqual(
            full_paths["accepted"],
            fixture["root"] / "phase_v1" / CHROM / "ACCEPTED.json",
        )
        created = phase._prepare_new_chrom_dir(fixture["root"], "mask_v1", CHROM)
        self.assertTrue(created.is_dir())
        with self.assertRaises(FileExistsError):
            phase._prepare_new_chrom_dir(fixture["root"], "mask_v1", CHROM)


class H1964ManifestTests(unittest.TestCase):
    def _inspect(self, fixture: dict[str, object]):
        return phase.inspect_inputs(
            fixture["root"],
            fixture["chrom"],
            expected_samples=fixture["samples"],
        )

    def test_records_manifest_and_new_output_hashes(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        info = self._inspect(fixture)
        self.assertEqual(info.marker_manifest_path, fixture["manifest"])
        self.assertEqual(
            info.marker_manifest_sha256, phase.sha256_file(fixture["manifest"])
        )
        self.assertEqual(
            info.marker_source_map_sha256, phase.sha256_file(fixture["source_map"])
        )
        self.assertEqual(
            info.marker_resolution_sha256, phase.sha256_file(fixture["resolution"])
        )
        self.assertEqual(
            info.marker_holes_sha256, phase.sha256_file(fixture["holes"])
        )
        self.assertEqual(info.marker_bed_source, fixture["bed_source"])
        manifest = _read_json(fixture["manifest"])
        self.assertEqual(info.vcf_sha256, manifest["outputs"]["lr.vcf.gz"]["sha256"])
        self.assertEqual(info.map_sha256, manifest["outputs"]["lr.map"]["sha256"])

    def test_chr3BIMBED_route_uses_only_bed_fix_v1(self) -> None:
        fixture = _make_fixture(
            samples=4, sites=3, high_missing_sites=0, chrom="chr3A"
        )
        info = self._inspect(fixture)
        self.assertEqual(
            info.marker_bed_source,
            str(fixture["root"] / "bed_fix_v1" / "chr3A"),
        )
        self.assertIn("/bed_fix_v1/chr3A", info.marker_bed_source)

    def test_rejects_missing_manifest(self) -> None:
        fixture = _make_fixture(
            samples=4, sites=3, high_missing_sites=0, write_manifest=False
        )
        self.assertFalse(fixture["manifest"].exists())
        with self.assertRaises(phase.Refusal) as raised:
            self._inspect(fixture)
        self.assertIn("lr.manifest.json", str(raised.exception))

    def test_rejects_non_complete_status(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        _rewrite_json(
            fixture["manifest"], lambda data: data.update(status="incomplete")
        )
        with self.assertRaises(phase.Refusal) as raised:
            self._inspect(fixture)
        self.assertIn("status is not complete", str(raised.exception))

    def test_rejects_real_vcf_and_map_sha_mismatch(self) -> None:
        for output_name in ("lr.vcf.gz", "lr.map"):
            with self.subTest(output=output_name):
                fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
                _rewrite_json(
                    fixture["manifest"],
                    lambda data: data["outputs"][output_name].update(
                        sha256="0" * 64
                    ),
                )
                with self.assertRaises(phase.Refusal) as raised:
                    self._inspect(fixture)
                self.assertIn(
                    f"output {output_name} sha256", str(raised.exception)
                )

    def test_rejects_source_map_sha_mismatch(self) -> None:
        fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
        _rewrite_json(
            fixture["manifest"],
            lambda data: data["inputs"]["map"].update(sha256="0" * 64),
        )
        with self.assertRaises(phase.Refusal) as raised:
            self._inspect(fixture)
        self.assertIn("source map sha256", str(raised.exception))

    def test_rejects_lr_ids_provenance_mismatch(self) -> None:
        for field, expected in (
            ("sample_order", "sample_order"),
            ("ids_sha256", "LR IDs"),
            ("ids_path", "input ids path"),
        ):
            with self.subTest(field=field):
                fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)

                def mutate(data, field=field):
                    if field == "sample_order":
                        data["sample_order"] = "other/lr.ids"
                    elif field == "ids_sha256":
                        data["inputs"]["ids"]["sha256"] = "0" * 64
                    else:
                        data["inputs"]["ids"]["path"] = str(
                            fixture["root"] / "cohort_v2" / "lr.ids"
                        )

                _rewrite_json(fixture["manifest"], mutate)
                with self.assertRaises(phase.Refusal) as raised:
                    self._inspect(fixture)
                self.assertIn(expected, str(raised.exception))

    def test_rejects_chr3_bed_or_bim_outside_bed_fix_v1(self) -> None:
        for input_name in ("bed", "bim"):
            with self.subTest(input=input_name):
                fixture = _make_fixture(
                    samples=4, sites=3, high_missing_sites=0, chrom="chr3A"
                )
                bad_dir = fixture["root"] / "bed_v1" / "chr3A"

                def mutate(data, input_name=input_name):
                    data["inputs"][input_name]["path"] = str(
                        bad_dir / f"lr.{input_name}"
                    )

                _rewrite_json(fixture["manifest"], mutate)
                with self.assertRaises(phase.Refusal) as raised:
                    self._inspect(fixture)
                self.assertIn(f"input {input_name} path", str(raised.exception))

        with self.subTest(field="bed_source"):
            fixture = _make_fixture(
                samples=4, sites=3, high_missing_sites=0, chrom="chr3A"
            )
            _rewrite_json(
                fixture["manifest"],
                lambda data: data.update(
                    bed_source=str(fixture["root"] / "bed_v1" / "chr3A")
                ),
            )
            with self.assertRaises(phase.Refusal) as raised:
                self._inspect(fixture)
            self.assertIn("bed_source", str(raised.exception))

    def test_rejects_missing_resolution_or_holes_manifest_record(self) -> None:
        for output_name in ("lr.resolution.tsv", "lr.holes.tsv"):
            with self.subTest(output=output_name):
                fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
                _rewrite_json(
                    fixture["manifest"],
                    lambda data: data["outputs"].pop(output_name),
                )
                with self.assertRaises(phase.Refusal) as raised:
                    self._inspect(fixture)
                self.assertIn(
                    f"lacks required output record: {output_name}",
                    str(raised.exception),
                )

    def test_rejects_resolution_and_holes_sha_mismatch(self) -> None:
        for output_name in ("lr.resolution.tsv", "lr.holes.tsv"):
            with self.subTest(output=output_name):
                fixture = _make_fixture(samples=4, sites=3, high_missing_sites=0)
                _rewrite_json(
                    fixture["manifest"],
                    lambda data: data["outputs"][output_name].update(
                        sha256="0" * 64
                    ),
                )
                with self.assertRaises(phase.Refusal) as raised:
                    self._inspect(fixture)
                self.assertIn(
                    f"output {output_name} sha256", str(raised.exception)
                )


class MaskUnitTests(unittest.TestCase):
    def test_deterministic_mask_preserves_missing_and_known_cells(self) -> None:
        fixture = _make_fixture(samples=200, sites=50, high_missing_sites=5)
        info = phase.inspect_inputs(fixture["root"], CHROM, expected_samples=200)
        outputs = []
        for label in ("one", "two"):
            directory = _new_dir(f"ph1964_mask_{label}_")
            outputs.append(
                {
                    "masked_vcf": directory / "lr.masked.vcf.gz",
                    "truth": directory / "lr.truth.tsv",
                }
            )
        first = phase.create_mask(info, outputs[0], phase.SEED)
        second = phase.create_mask(info, outputs[1], phase.SEED)
        self.assertEqual(first, second)
        self.assertGreater(first["masked"], 0)
        masked_fraction = first["masked"] / first["observed"]
        self.assertGreater(masked_fraction, 0.01)
        self.assertLess(masked_fraction, 0.03)
        truth = _read_truth(outputs[0]["truth"])
        self.assertEqual(len(truth), first["masked"])
        self.assertEqual(
            phase.sha256_file(outputs[0]["masked_vcf"]),
            phase.sha256_file(outputs[1]["masked_vcf"]),
        )
        self.assertEqual(
            phase.sha256_file(outputs[0]["truth"]),
            phase.sha256_file(outputs[1]["truth"]),
        )

        with phase.VcfReader(outputs[0]["masked_vcf"]) as reader:
            samples = reader.samples
            self.assertEqual(samples, [f"LR{index + 1:04d}" for index in range(200)])
            masked = {}
            for row in reader:
                for sample, value in zip(samples, row[9:]):
                    masked[(row[1], sample)] = value
        with phase.VcfReader(info.vcf_path) as reader:
            original = {}
            for row in reader:
                for sample, value in zip(reader.samples, row[9:]):
                    original[(row[1], sample)] = value
        truth_keys = set()
        for row in truth:
            key = (row["pos"], row["sample"])
            truth_keys.add(key)
            self.assertEqual(original[key], row["original_gt"])
            self.assertNotEqual(row["original_gt"], "./.")
            self.assertEqual(masked[key], "./.")
            self.assertEqual(row["maf_bin"], phase._maf_bin(float(row["maf"])))
            self.assertEqual(row["site_missing_bin"], phase._missing_bin(float(row["site_missing_fraction"])))
        for key, original_gt in original.items():
            if key in truth_keys:
                continue
            self.assertEqual(masked[key], original_gt)

    def test_mask_decision_matches_sha256_threshold(self) -> None:
        for index in range(20):
            chrom = CHROM
            pos = str(1000 * (index + 1))
            marker = f"{chrom}:{pos}"
            sample = f"LR{index + 1:04d}"
            digest = hashlib.sha256(
                f"{phase.SEED}:{chrom}:{pos}:{marker}:{sample}".encode()
            ).digest()
            expected = int.from_bytes(digest[:8], "big") % 100 < phase.MASK_PERCENT
            self.assertEqual(
                phase.mask_decision(phase.SEED, chrom, pos, marker, sample), expected
            )

    def test_quality_tail_flags_are_exact_deciles(self) -> None:
        fixture = _make_fixture(samples=50, sites=20, high_missing_sites=4)
        info = phase.inspect_inputs(fixture["root"], CHROM, expected_samples=50)
        self.assertEqual(sum(info.site_missing_tail_flags), 2)
        self.assertEqual(sum(info.maf_tail_flags), 2)
        self.assertEqual(len(info.site_missing_tail_flags), info.sites)
        self.assertEqual(len(info.maf_tail_flags), info.sites)


class IntegrationTests(unittest.TestCase):
    def test_mask_success_scores_manifest_and_verification(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=30, high_missing_sites=5)
        java, jar = _write_stub("normal")
        code, stdout, stderr = _run_mode(fixture["root"], "mask", java, jar)
        self.assertEqual(code, 0, stderr)
        result = json.loads(stdout)
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["verification"], [])
        self.assertFalse((fixture["root"] / "phase_v1").exists())
        self.assertNotIn("accepted", result)

        mask_dir = fixture["root"] / "mask_v1" / CHROM
        self.assertFalse((mask_dir / "ACCEPTED.json").exists())
        manifest = _read_json(mask_dir / "manifest.json")
        verification = _read_json(mask_dir / "verification.json")
        self.assertEqual(manifest["status"], "complete")
        self.assertEqual(manifest["mode"], "mask")
        self.assertTrue(manifest["mask"]["not_production"])
        self.assertEqual(manifest["mask"]["seed"], 20261219)
        self.assertGreater(manifest["mask"]["counts"]["masked"], 0)
        self.assertEqual(manifest["inputs"]["vcf"]["sha256"], phase.sha256_file(fixture["vcf"]))
        self.assertEqual(manifest["inputs"]["ids"]["sha256"], phase.sha256_file(fixture["ids"]))
        self.assertEqual(manifest["inputs"]["map"]["sha256"], phase.sha256_file(fixture["map"]))
        self.assertEqual(
            manifest["h1964"]["manifest"]["sha256"],
            phase.sha256_file(fixture["manifest"]),
        )
        self.assertEqual(
            manifest["h1964"]["lr.resolution.tsv"]["sha256"],
            phase.sha256_file(fixture["resolution"]),
        )
        self.assertEqual(
            manifest["h1964"]["lr.holes.tsv"]["sha256"],
            phase.sha256_file(fixture["holes"]),
        )
        for role in ("masked_vcf", "truth", "vcf", "log", "stdout", "scores", "verification"):
            output = manifest["outputs"][role]
            self.assertTrue(output["exists"], role)
            self.assertEqual(output["sha256"], phase.sha256_file(Path(output["path"])), role)
        self.assertEqual(manifest["resources"]["threads"], 8)
        self.assertEqual(manifest["resources"]["heap_gib"], 32)
        self.assertTrue(manifest["resources"]["heap_flag_present"])
        self.assertTrue(manifest["resources"]["active_processor_count_flag_present"])
        self.assertTrue(manifest["resources"]["beagle_nthreads_flag_present"])
        self.assertEqual(manifest["beagle"]["returncode"], 0)
        self.assertFalse(manifest["beagle"]["timed_out"])
        self.assertGreaterEqual(manifest["resources"]["observed_max_rss_kb"], 0)
        self.assertTrue(verification["passed"])
        self.assertEqual(verification["failed"], [])
        self.assertTrue(verification["mask_definition"]["not_production"])
        self.assertTrue(verification["mask_definition"]["not_phase_validation"])
        check_names = {check["name"] for check in verification["checks"]}
        self.assertTrue(
            {
                "sample_order",
                "marker_identity_order",
                "fully_phased_no_missing",
                "known_site_dosage_concordance",
                "mask_input_integrity",
                "mask_truth_integrity",
                "h1964_manifest_contract",
            }.issubset(check_names)
        )

        scores = _read_scores(mask_dir / "scores.tsv")
        self.assertIn(("overall", "ALL"), scores)
        self.assertIn(("quality_tail", "high_site_missing_decile"), scores)
        self.assertIn(("quality_tail", "low_maf_decile"), scores)
        self.assertGreater(int(scores[("quality_tail", "high_site_missing_decile")]["masked"]), 0)
        self.assertGreater(int(scores[("quality_tail", "low_maf_decile")]["masked"]), 0)
        truth = _read_truth(mask_dir / "lr.truth.tsv")
        predicted = _predicted_by_sample(mask_dir / "beagle.vcf.gz")
        expected = _expected_overall(truth, predicted)
        overall = scores[("overall", "ALL")]
        for key in (
            "masked",
            "scorable",
            "concordant",
            "nonref_truth",
            "nonref_called_nonref",
            "het_truth",
            "het_called_het",
            "pred_het",
            "alt_alleles_truth",
            "alt_alleles_recovered",
        ):
            self.assertEqual(int(overall[key]), expected[key], key)
        self.assertEqual(int(overall["masked"]), manifest["mask"]["counts"]["masked"])

    def test_full_success_uses_production_path(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=12, high_missing_sites=2)
        java, jar = _write_stub("normal")
        code, stdout, stderr = _run_mode(fixture["root"], "full", java, jar)
        self.assertEqual(code, 0, stderr)
        result = json.loads(stdout)
        self.assertEqual(result["status"], "complete")
        self.assertFalse((fixture["root"] / "mask_v1").exists())
        output = fixture["root"] / "phase_v1" / CHROM / "lr.vcf.gz"
        self.assertTrue(output.is_file())
        accepted_path = output.parent / "ACCEPTED.json"
        self.assertEqual(result["accepted"], str(accepted_path))
        self.assertTrue(accepted_path.is_file())
        accepted = _read_json(accepted_path)
        self.assertEqual(
            set(accepted),
            {
                "status",
                "chrom",
                "vcf_sha256",
                "map_sha256",
                "ids_sha256",
                "marker_manifest_sha256",
            },
        )
        self.assertEqual(accepted["status"], "complete")
        self.assertEqual(accepted["chrom"], CHROM)
        self.assertEqual(accepted["vcf_sha256"], phase.sha256_file(output))
        self.assertEqual(accepted["map_sha256"], phase.sha256_file(fixture["map"]))
        self.assertEqual(accepted["ids_sha256"], phase.sha256_file(fixture["ids"]))
        self.assertEqual(
            accepted["marker_manifest_sha256"],
            phase.sha256_file(fixture["manifest"]),
        )
        manifest = _read_json(output.parent / "manifest.json")
        verification = _read_json(output.parent / "verification.json")
        self.assertEqual(manifest["status"], "complete")
        self.assertEqual(manifest["mode"], "full")
        self.assertEqual(manifest["outputs"]["vcf"]["path"], str(output))
        self.assertEqual(manifest["outputs"]["vcf"]["sha256"], phase.sha256_file(output))
        self.assertEqual(
            manifest["h1964"]["manifest"]["sha256"],
            phase.sha256_file(fixture["manifest"]),
        )
        self.assertTrue(manifest["resources"]["heap_flag_present"])
        self.assertTrue(verification["passed"])
        self.assertEqual(verification["failed"], [])
        check_names = {check["name"] for check in verification["checks"]}
        self.assertTrue(
            {
                "output_path_rule",
                "sample_order",
                "marker_identity_order",
                "fully_phased_no_missing",
                "known_site_dosage_concordance",
                "h1964_manifest_contract",
            }.issubset(check_names)
        )
        with phase.VcfReader(output) as reader:
            self.assertEqual(
                reader.samples, [f"LR{index + 1:04d}" for index in range(CLI_SAMPLES)]
            )
            for row in reader:
                for value in row[9:]:
                    self.assertRegex(value.split(":")[0], r"^[01]\|[01]$")

    def test_full_sentinel_is_written_after_verification_and_manifest(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=4, high_missing_sites=0)
        java, jar = _write_stub("normal")
        calls: list[str] = []
        original = phase._write_json_exclusive

        def wrapped(path: Path, payload: dict) -> None:
            calls.append(Path(path).name)
            original(path, payload)

        with mock.patch.object(
            phase, "_write_json_exclusive", side_effect=wrapped
        ):
            code, stdout, stderr = _run_mode(fixture["root"], "full", java, jar)
        self.assertEqual(code, 0, stderr)
        self.assertEqual(calls[-1], "ACCEPTED.json")
        self.assertIn("verification.json", calls[:-1])
        self.assertIn("manifest.json", calls[:-1])
        self.assertTrue(
            (fixture["root"] / "phase_v1" / CHROM / "ACCEPTED.json").is_file()
        )

    def test_mask_failure_never_writes_sentinel(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=4, high_missing_sites=0)
        java, jar = _write_stub("bad_phase")
        code, stdout, stderr = _run_mode(fixture["root"], "mask", java, jar)
        self.assertEqual(code, 1, stderr)
        result = json.loads(stdout)
        self.assertEqual(result["status"], "failed_verification")
        self.assertNotIn("accepted", result)
        self.assertFalse(
            (fixture["root"] / "mask_v1" / CHROM / "ACCEPTED.json").exists()
        )
        self.assertFalse((fixture["root"] / "phase_v1").exists())

    def test_verification_failures_are_reported_and_not_deleted(self) -> None:
        expected_failures = {
            "bad_phase": "fully_phased_no_missing",
            "bad_dosage": "known_site_dosage_concordance",
            "bad_order": "sample_order",
            "bad_marker": "marker_identity_order",
        }
        for behavior, expected in expected_failures.items():
            with self.subTest(behavior=behavior):
                fixture = _make_fixture(samples=CLI_SAMPLES, sites=6, high_missing_sites=1)
                java, jar = _write_stub(behavior)
                code, stdout, stderr = _run_mode(fixture["root"], "full", java, jar)
                self.assertEqual(code, 1, stderr)
                result = json.loads(stdout)
                self.assertEqual(result["status"], "failed_verification")
                self.assertNotEqual(result["verification"], [])
                verification = _read_json(
                    fixture["root"] / "phase_v1" / CHROM / "verification.json"
                )
                self.assertIn(expected, verification["failed"])
                self.assertFalse(verification["passed"])
                self.assertTrue(
                    (fixture["root"] / "phase_v1" / CHROM / "lr.vcf.gz").exists()
                )
                self.assertFalse(
                    (fixture["root"] / "phase_v1" / CHROM / "ACCEPTED.json").exists()
                )
                self.assertIsNone(result.get("accepted"))
                manifest = _read_json(
                    fixture["root"] / "phase_v1" / CHROM / "manifest.json"
                )
                self.assertEqual(manifest["status"], "failed_verification")

    def test_timeout_is_recorded_and_reported(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=4, high_missing_sites=0)
        java, jar = _write_stub("slow")
        started = phase.time.monotonic()
        code, stdout, stderr = _run_mode(fixture["root"], "full", java, jar, timeout=1)
        elapsed = phase.time.monotonic() - started
        self.assertEqual(code, 1, stderr)
        self.assertLess(elapsed, 20)
        result = json.loads(stdout)
        self.assertEqual(result["status"], "failed_beagle")
        self.assertFalse(
            (fixture["root"] / "phase_v1" / CHROM / "ACCEPTED.json").exists()
        )
        manifest = _read_json(fixture["root"] / "phase_v1" / CHROM / "manifest.json")
        self.assertTrue(manifest["beagle"]["timed_out"])
        self.assertEqual(manifest["status"], "failed_beagle")
        self.assertEqual(manifest["resources"]["timeout_seconds"], 1)
        verification = _read_json(
            fixture["root"] / "phase_v1" / CHROM / "verification.json"
        )
        self.assertIn("beagle_exit_zero", verification["failed"])

    def test_execute_gate_and_existing_output_refusal(self) -> None:
        fixture = _make_fixture(samples=CLI_SAMPLES, sites=4, high_missing_sites=0)
        java, jar = _write_stub("normal")
        with self.assertRaises(SystemExit):
            _run_cli(
                [
                    "mask",
                    "--run-root",
                    str(fixture["root"]),
                    "--chrom",
                    CHROM,
                    "--java",
                    str(java),
                    "--beagle-jar",
                    str(jar),
                ]
            )
        self.assertFalse((fixture["root"] / "mask_v1").exists())

        existing = fixture["root"] / "mask_v1" / CHROM
        existing.mkdir(parents=True)
        sentinel = existing / "sentinel.txt"
        sentinel.write_text("keep me\n", encoding="utf-8")
        code, stdout, stderr = _run_mode(fixture["root"], "mask", java, jar)
        self.assertEqual(code, 1)
        self.assertIn("exclusive output directory already exists", stderr)
        self.assertEqual(sentinel.read_text(encoding="utf-8"), "keep me\n")
        self.assertFalse((existing / "manifest.json").exists())


if __name__ == "__main__":
    unittest.main()
