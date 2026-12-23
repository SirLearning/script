#!/usr/bin/env python
"""Small end-to-end tests for scripts/v1_phylo_4dtv.py.

The fixture is deliberately tiny but exercises the properties that matter for
the production extraction:

* main_v1 BED allele orientation is mapped from A1/A2 back to REF/ALT (both
  orientation directions are used).
* both transitions and transversions survive; there is no Ts/Tv filter.
* out-group missing/heterozygous calls do not affect site usability, and both
  are exported as N.
* a usable site whose core alt copy count is below 5 is not removed here; the
  upstream final PVAR owns MAC/keep80/F/P filtering.
* core-only variable-site and call-rate checks (0.5 of the core after
  heterozygotes become N).
* a reference/alt mismatch, non-SNP final PVAR row, duplicate main_v1 identity,
  missing main_v1 sample, and an all-N final leaf are refused.
* an arm is resumed by hash and an existing partial output is never overwritten.
* changed raw inputs, sample lists or the SNPLIST invalidate an old completion
  marker; a group refuses an arm done.json from another run fingerprint.
* short/zero/failed pwrite results are retried or rejected, and a bad BED magic
  or payload size is refused before any arm output directory is created.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path

import pytest

from scripts import v1_phylo_4dtv as v1

RUN_NAME = "58run_v1_phylo"
CORE = {
    "A": ("A_c1", "A_c2", "A_c3", "A_c4", "A_c5", "A_c6"),
    "B": ("B_c1", "B_c2", "B_c3", "B_c4", "B_c5", "B_c6"),
    "D": ("D_c1", "D_c2", "D_c3", "D_c4", "D_c5", "D_c6"),
}
OUTGROUP = {
    "A": ("A_o1", "A_o2"),
    "B": ("B_o1", "B_o2"),
    "D": ("D_o1", "D_o2"),
}
TREE = {sg: tuple(sorted(CORE[sg] + OUTGROUP[sg])) for sg in v1.SUBGENOMES}

# Semantic codes are independent of the BIM A1/A2 orientation.
CORE_PATTERNS = {
    100: ("homref", "homalt", "homref", "homalt", "homref", "homalt"),
    200: ("homref",) * 6,
    300: ("homref", "homalt", "het", "missing", "missing", "missing"),
    400: ("homref", "het", "homalt", "homref", "homref", "homref"),
    500: ("homref", "homalt", "homref", "homalt", "homref", "homalt"),
    600: ("homref",) * 6,
}
OUTGROUP_PATTERNS = {
    100: ("homref", "homalt"),
    200: ("homalt", "homref"),
    300: ("het", "missing"),
    400: ("het", "missing"),
    500: ("homref", "homalt"),
    600: ("homref", "homref"),
}
# position -> (REF, ALT, BIM A1 is REF?, in final PFILE, in strict SNPLIST)
VARIANTS = {
    100: ("A", "G", False, True, True),
    200: ("C", "T", True, True, True),
    300: ("G", "A", False, True, True),
    400: ("A", "C", True, True, True),
    500: ("C", "G", False, True, False),
    600: ("AT", "A", False, False, False),
}
STRICT_POSITIONS = (100, 200, 300, 400, 700)
FINAL_POSITIONS = (100, 200, 300, 400, 500)
MAIN_POSITIONS = (100, 200, 300, 400, 500, 600)


def _semantic_code(semantic: str, a1_is_ref: bool) -> int:
    if semantic == "homref":
        return 0 if a1_is_ref else 3
    if semantic == "homalt":
        return 3 if a1_is_ref else 0
    if semantic == "het":
        return 2
    if semantic == "missing":
        return 1
    raise AssertionError(semantic)


def _semantic_for(
    sample: str,
    subgenome: str,
    pos: int,
    all_n_sample: str | None,
) -> str:
    if all_n_sample == sample and pos in (100, 400):
        return "missing"
    if sample in CORE[subgenome]:
        return CORE_PATTERNS[pos][CORE[subgenome].index(sample)]
    if sample in OUTGROUP[subgenome]:
        return OUTGROUP_PATTERNS[pos][OUTGROUP[subgenome].index(sample)]
    raise AssertionError(sample)


def _bed_bytes(rows: list[list[int]], n_samples: int) -> bytes:
    bytes_per_sample = (n_samples + 3) // 4
    result = bytearray(b"\x6c\x1b\x01")
    for codes in rows:
        row = bytearray(bytes_per_sample)
        for index, code in enumerate(codes):
            row[index // 4] |= code << (2 * (index % 4))
        result.extend(row)
    return bytes(result)


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def build_fixture(
    tmp_path: Path,
    *,
    arms: tuple[int, ...] = v1.TREE_ARMS,
    all_n_sample: str | None = None,
    omit_final_pvar: bool = False,
) -> dict[str, object]:
    run_dir = tmp_path / RUN_NAME
    samples_dir = run_dir / "samples"
    pfile_dir = run_dir / "v1_phylo"
    main_v1 = tmp_path / "main_v1"
    snplist = tmp_path / "wap.fourfold.strict.snplist"
    samples_dir.mkdir(parents=True)
    pfile_dir.mkdir(parents=True)
    main_v1.mkdir()
    for subgenome in v1.SUBGENOMES:
        _write_text(samples_dir / f"{subgenome}.core.txt", "\n".join(CORE[subgenome]) + "\n")
        _write_text(
            samples_dir / f"{subgenome}.outgroup.txt",
            "\n".join(OUTGROUP[subgenome]) + "\n",
        )
        _write_text(samples_dir / f"{subgenome}.tree.txt", "\n".join(TREE[subgenome]) + "\n")

    strict_lines: list[str] = []
    for number in arms:
        for pos in STRICT_POSITIONS:
            strict_lines.append(f"{number}-{pos}")
    _write_text(snplist, "\n".join(strict_lines) + "\n")

    for number in arms:
        arm = v1.arm_name(number)
        subgenome = v1.ARM_SUBGENOME[number]
        fam_ids = list(reversed(TREE[subgenome]))
        n_samples = len(fam_ids)

        # Final PFILE: core-only PSAM (outgroups are not required there) and one
        # row per strict SNP plus the non-strict pos 500.
        final_rows = ["#CHROM\tPOS\tID\tREF\tALT\n"]
        for pos in FINAL_POSITIONS:
            ref, alt, _, _, _ = VARIANTS[pos]
            final_rows.append(f"{number}\t{pos}\t{number}-{pos}\t{ref}\t{alt}\n")
        final_psam = "#IID\tSEX\n" + "".join(f"{sample}\t0\n" for sample in CORE[subgenome])
        _write_text(pfile_dir / f"{arm}.plink2.pvar", "".join(final_rows))
        _write_text(pfile_dir / f"{arm}.plink2.psam", final_psam)
        (pfile_dir / f"{arm}.plink2.pgen").write_bytes(b"PGEN")
        if omit_final_pvar and number == 1:
            (pfile_dir / f"{arm}.plink2.pvar").unlink()

        # main_v1: FAM/PSAM are deliberately in the reverse of tree order.
        _write_text(
            main_v1 / f"{arm}.plink.fam",
            "".join(f"0\t{sample}\t0\t0\t0\t-9\n" for sample in fam_ids),
        )
        _write_text(
            main_v1 / f"{arm}.plink2.psam",
            "#IID\tSEX\n" + "".join(f"{sample}\t0\n" for sample in fam_ids),
        )
        bim_lines = []
        pvar_lines = ["#CHROM\tPOS\tID\tREF\tALT\tINFO\n"]
        bed_rows: list[list[int]] = []
        for pos in MAIN_POSITIONS:
            ref, alt, a1_is_ref, _, _ = VARIANTS[pos]
            a1, a2 = (ref, alt) if a1_is_ref else (alt, ref)
            variant_id = f"{number}-{pos}"
            bim_lines.append(f"{number}\t{variant_id}\t0\t{pos}\t{a1}\t{a2}\n")
            if pos in FINAL_POSITIONS:
                pvar_lines.append(
                    f"{number}\t{pos}\t{variant_id}\t{ref}\t{alt}\tINFO\n"
                )
            elif pos == 600:
                pvar_lines.append(
                    f"{number}\t{pos}\t{variant_id}\t{ref}\t{alt}\tINFO\n"
                )
            codes = [
                _semantic_code(
                    _semantic_for(sample, subgenome, pos, all_n_sample),
                    a1_is_ref,
                )
                for sample in fam_ids
            ]
            bed_rows.append(codes)
        _write_text(main_v1 / f"{arm}.plink.bim", "".join(bim_lines))
        _write_text(main_v1 / f"{arm}.plink2.pvar", "".join(pvar_lines))
        (main_v1 / f"{arm}.plink.bed").write_bytes(_bed_bytes(bed_rows, n_samples))

    return {
        "run_dir": run_dir,
        "samples_dir": samples_dir,
        "pfile_dir": pfile_dir,
        "main_v1": main_v1,
        "snplist": snplist,
    }


def run_cli(
    fixture: dict[str, object],
    stage: str,
    *,
    arms: str | None = None,
) -> int:
    args = [
        "--run-dir",
        str(fixture["run_dir"]),
        "--stage",
        stage,
        "--pfile-dir",
        str(fixture["pfile_dir"]),
        "--samples-dir",
        str(fixture["samples_dir"]),
        "--main-v1",
        str(fixture["main_v1"]),
        "--snplist",
        str(fixture["snplist"]),
    ]
    if arms is not None:
        args.extend(["--arms", arms])
    return v1.main(args)


def _hash_tree(root: Path) -> dict[str, tuple[int, int, str]]:
    result: dict[str, tuple[int, int, str]] = {}
    if not root.exists():
        return result
    for path in sorted(root.rglob("*")):
        if path.is_file():
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            stat = path.stat()
            result[str(path.relative_to(root))] = (stat.st_size, stat.st_mtime_ns, digest)
    return result


def _site_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _check_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_all_stages_reconcile_and_keep_ts_tv_and_low_mac(tmp_path):
    fixture = build_fixture(tmp_path)
    run_dir = fixture["run_dir"]
    assert run_cli(fixture, "all") == 0

    group_a = run_dir / "fourdtv" / "by_group" / "A"
    summary = json.loads((group_a / "A.summary.json").read_text())
    assert summary["usable_sites"] == 28
    assert summary["tree_samples"] == 8
    assert summary["core_samples"] == 6
    assert summary["outgroup_samples"] == 2
    assert summary["ts_usable"] == 14
    assert summary["tv_usable"] == 14
    assert summary["all_N_leaves"] == []

    for subgenome in v1.SUBGENOMES:
        group = run_dir / "fourdtv" / "by_group" / subgenome
        group_summary = json.loads((group / f"{subgenome}.summary.json").read_text())
        assert group_summary["usable_sites"] == 28
        assert group_summary["ts_usable"] == 14
        assert group_summary["tv_usable"] == 14
        assert group_summary["tree_samples"] == 8
        assert all(row["ok"] == "True" for row in _check_rows(group / f"{subgenome}.checks.tsv"))

    # Arm 1 site audit: both Ts and Tv are usable, a variable site with low core
    # call rate is excluded, and a non-variable site is excluded.
    arm_sites = _site_rows(run_dir / "fourdtv" / "by_arm" / "chr001" / "sites.tsv")
    assert len(arm_sites) == 4
    by_pos = {int(row["pos"]): row for row in arm_sites}
    assert by_pos[100]["usable"] == "1"
    assert by_pos[100]["ts_tv"] == "Ts"
    assert by_pos[100]["core_hom_called"] == "6"
    assert by_pos[400]["usable"] == "1"
    assert by_pos[400]["ts_tv"] == "Tv"
    assert by_pos[400]["core_hom_ref"] == "4"
    assert by_pos[400]["core_het"] == "1"
    assert by_pos[400]["core_hom_alt"] == "1"
    assert by_pos[400]["core_hom_called"] == "5"
    assert by_pos[400]["core_call_frac"] == "0.833333"
    assert by_pos[400]["outgroup_het"] == "1"
    assert by_pos[400]["outgroup_missing"] == "1"
    assert by_pos[400]["outgroup_hom_ref"] == "0"
    assert by_pos[200]["usable"] == "0"
    assert by_pos[200]["reason"] == "not_variable_core"
    assert by_pos[300]["usable"] == "0"
    assert by_pos[300]["reason"] == "call_rate_below_0.5"
    assert by_pos[300]["core_call_frac"] == "0.333333"

    # Group A site list order and count.
    site_ids = [
        line.strip()
        for line in (group_a / "A.4dtv.sites.txt").read_text().splitlines()
        if line.strip()
    ]
    assert len(site_ids) == 28
    assert site_ids[:4] == ["1-100", "1-400", "2-100", "2-400"]
    assert site_ids[-1] == "38-400"
    # Group candidate audit concatenates all four strict candidates per arm.
    assert len(_site_rows(group_a / "A.site_audit.tsv")) == 56

    # Final FASTA: exact tree order, exact per-sample orientation and N encoding.
    fasta_lines = (group_a / "A.4dtv.fa").read_text().splitlines()
    assert len(fasta_lines) == 16
    headers = fasta_lines[0::2]
    sequences = fasta_lines[1::2]
    assert headers == [f">{sample}" for sample in TREE["A"]]
    assert all(len(sequence) == 28 for sequence in sequences)
    seq_by_sample = {header[1:]: sequence for header, sequence in zip(headers, sequences)}
    assert seq_by_sample["A_c1"] == "AA" * 14
    assert seq_by_sample["A_c2"] == "GN" * 14
    assert seq_by_sample["A_c3"] == "AC" * 14
    assert seq_by_sample["A_o1"] == "AN" * 14
    assert seq_by_sample["A_o2"] == "GN" * 14
    assert "N" in seq_by_sample["A_c2"]
    assert "N" in seq_by_sample["A_o1"]
    assert "N" not in seq_by_sample["A_c1"]
    assert all(seq_by_sample[sample] != "N" * 28 for sample in TREE["A"])

    # Arm done counts.
    arm_done = json.loads(
        (run_dir / "fourdtv" / "by_arm" / "chr001" / "done.json").read_text()
    )
    counts = arm_done["counts"]
    assert counts["strict_positions"] == 5
    assert counts["strict_present_in_final"] == 4
    assert counts["strict_absent_from_final"] == 1
    assert counts["final_pvar_records"] == 5
    assert counts["usable_sites"] == 2
    assert counts["not_variable_core"] == 1
    assert counts["call_rate_below_0.5"] == 1
    assert counts["ts_usable"] == 1
    assert counts["tv_usable"] == 1
    assert arm_done["final_pvar_compression"] == "plain"
    assert arm_done["samples"] == {"core": 6, "outgroup": 2, "tree": 8}
    assert len(arm_done["run_fingerprint"]) == 64
    assert arm_done["run_snapshot"]["script"]["sha256"] == arm_done["script_sha256"]
    assert len(arm_done["input_fingerprints"]) == 8
    main_bed = fixture["main_v1"] / "chr001.plink.bed"
    assert arm_done["input_fingerprints"]["main_bed"]["bytes"] == main_bed.stat().st_size
    assert arm_done["input_fingerprints"]["main_bed"]["kind"] == "sha256"
    assert arm_done["input_fingerprints"]["main_bed"]["sha256"]
    assert set(arm_done["run_snapshot"]["samples"]) == {
        f"{subgenome}.{kind}.txt"
        for subgenome in v1.SUBGENOMES
        for kind in ("core", "outgroup", "tree")
    }

    group_done = json.loads((group_a / "done.json").read_text())
    assert group_done["run_fingerprint"] == arm_done["run_fingerprint"]
    assert group_done["script_sha256"] == arm_done["script_sha256"]
    assert group_done["samples_fingerprint"] == arm_done["samples_fingerprint"]
    assert group_done["snplist_fingerprint"] == arm_done["snplist_fingerprint"]
    assert group_done["run_snapshot"] == arm_done["run_snapshot"]
    expected_arm_names = [v1.arm_name(number) for number in v1.SUBGENOME_ARMS["A"]]
    assert group_done["arms"] == expected_arm_names
    assert group_done["arm_run_fingerprints"] == {
        name: group_done["run_fingerprint"] for name in expected_arm_names
    }
    assert set(group_done["input_fingerprints"]) == set(expected_arm_names)
    for arm in expected_arm_names:
        assert group_done["input_fingerprints"][arm]["done.json"]["sha256"]
        assert group_done["input_fingerprints"][arm]["tree.fa"]["bytes"] > 0


def test_resume_hashes_and_refuses_partial_output(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1, 2))
    run_dir = fixture["run_dir"]
    assert run_cli(fixture, "arm", arms="chr001") == 0
    arm1 = run_dir / "fourdtv" / "by_arm" / "chr001"
    first = _hash_tree(arm1)
    assert "done.json" in first
    assert run_cli(fixture, "arm", arms="chr001") == 0
    assert _hash_tree(arm1) == first

    # A non-empty arm directory without a completion marker must never be reused.
    partial = run_dir / "fourdtv" / "by_arm" / "chr002"
    partial.mkdir(parents=True)
    keep = partial / "sites.tsv"
    keep.write_text("do-not-overwrite\n", encoding="utf-8")
    before = keep.read_bytes()
    assert run_cli(fixture, "arm", arms="chr002") == 2
    assert keep.read_bytes() == before
    assert not (partial / "done.json").exists()


def test_refuses_ref_alt_mismatch(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    final_pvar = fixture["pfile_dir"] / "chr001.plink2.pvar"
    lines = final_pvar.read_text().splitlines()
    for index, line in enumerate(lines):
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if int(fields[1]) == 100:
            fields[4] = "C"
            lines[index] = "\t".join(fields)
    final_pvar.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert run_cli(fixture, "arm", arms="chr001") == 2
    assert not (fixture["run_dir"] / "fourdtv" / "by_arm" / "chr001" / "done.json").exists()


def test_refuses_final_pvar_indel(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    final_pvar = fixture["pfile_dir"] / "chr001.plink2.pvar"
    lines = final_pvar.read_text().splitlines()
    for index, line in enumerate(lines):
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if int(fields[1]) == 100:
            fields[4] = "GA"
            lines[index] = "\t".join(fields)
    final_pvar.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert run_cli(fixture, "arm", arms="chr001") == 2


def test_refuses_duplicate_main_v1_identity(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    main_v1 = fixture["main_v1"]
    pvar = main_v1 / "chr001.plink2.pvar"
    bim = main_v1 / "chr001.plink.bim"
    pvar_lines = pvar.read_text().splitlines()
    bim_lines = bim.read_text().splitlines()
    pvar_at = next(i for i, line in enumerate(pvar_lines) if line.split("\t")[1] == "100")
    bim_at = next(i for i, line in enumerate(bim_lines) if line.split("\t")[3] == "100")
    pvar_lines.insert(pvar_at + 1, pvar_lines[pvar_at])
    bim_lines.insert(bim_at + 1, bim_lines[bim_at])
    pvar.write_text("\n".join(pvar_lines) + "\n", encoding="utf-8")
    bim.write_text("\n".join(bim_lines) + "\n", encoding="utf-8")
    assert run_cli(fixture, "arm", arms="chr001") == 2


def test_refuses_core_missing_from_final_psam(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    psam = fixture["pfile_dir"] / "chr001.plink2.psam"
    lines = [line for line in psam.read_text().splitlines() if line.split("\t")[0] != "A_c1"]
    psam.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert run_cli(fixture, "arm", arms="chr001") == 2


def test_refuses_main_fam_psam_order_mismatch(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    psam = fixture["main_v1"] / "chr001.plink2.psam"
    lines = psam.read_text().splitlines()
    header, data = lines[0], lines[1:]
    data[0], data[1] = data[1], data[0]
    psam.write_text("\n".join([header, *data]) + "\n", encoding="utf-8")
    assert run_cli(fixture, "arm", arms="chr001") == 2


def test_refuses_missing_main_v1_sample(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    main_v1 = fixture["main_v1"]
    fam = main_v1 / "chr001.plink.fam"
    psam = main_v1 / "chr001.plink2.psam"
    fam_lines = [
        line for line in fam.read_text().splitlines() if line.split()[1] != "A_c1"
    ]
    fam.write_text("\n".join(fam_lines) + "\n", encoding="utf-8")
    psam_lines = [line for line in psam.read_text().splitlines() if line.split()[0] != "A_c1"]
    psam.write_text("\n".join(psam_lines) + "\n", encoding="utf-8")
    assert run_cli(fixture, "arm", arms="chr001") == 2


def test_refuses_sample_tree_mismatch(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    tree = fixture["samples_dir"] / "A.tree.txt"
    lines = [line for line in tree.read_text().splitlines() if line != "A_o2"]
    tree.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert run_cli(fixture, "preflight", arms="chr001") == 2


def test_refuses_all_n_leaf(tmp_path, capsys):
    fixture = build_fixture(tmp_path, all_n_sample="A_c2")
    assert run_cli(fixture, "all") == 2
    captured = capsys.readouterr()
    assert "all-N leaves" in captured.err
    assert not (
        fixture["run_dir"] / "fourdtv" / "by_group" / "A" / "done.json"
    ).exists()


def test_preflight_reports_missing_final_pvar(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1, 2), omit_final_pvar=True)
    assert run_cli(fixture, "preflight", arms="chr001,chr002") == 2


def test_partial_final_pfile_absent_before_arm_work(tmp_path):
    # No final PVAR: the arm stage must not create any arm output.
    fixture = build_fixture(tmp_path, arms=(1,), omit_final_pvar=True)
    assert run_cli(fixture, "arm", arms="chr001") == 2
    assert not (fixture["run_dir"] / "fourdtv" / "by_arm" / "chr001").exists()


@pytest.mark.skipif(
    __import__("shutil").which("zstd") is None,
    reason="zstd executable is not available",
)
def test_zstd_final_pvar_is_detected(tmp_path):
    fixture = build_fixture(tmp_path, arms=(1,))
    final_pvar = fixture["pfile_dir"] / "chr001.plink2.pvar"
    compressed = final_pvar.with_suffix(".pvar.zst")
    import subprocess

    subprocess.run(
        ["zstd", "-q", "-f", str(final_pvar), "-o", str(compressed)],
        check=True,
    )
    final_pvar.unlink()
    assert v1.detect_compression(compressed) == "zstd"
    assert run_cli(fixture, "arm", arms="chr001") == 0
    done = json.loads(
        (fixture["run_dir"] / "fourdtv" / "by_arm" / "chr001" / "done.json").read_text()
    )
    assert done["final_pvar_compression"] == "zstd"
    assert done["inputs"]["final_pvar"].endswith(".pvar.zst")
    assert done["counts"]["usable_sites"] == 2


def test_pwrite_all_retries_short_writes(tmp_path, monkeypatch):
    target = tmp_path / "short.bin"
    fd = os.open(target, os.O_RDWR | os.O_CREAT | os.O_TRUNC, 0o600)
    real_pwrite = os.pwrite
    calls: list[int] = []

    def short_pwrite(fd: int, data: bytes, offset: int) -> int:
        calls.append(len(data))
        return real_pwrite(fd, data[:5], offset)

    monkeypatch.setattr(v1.os, "pwrite", short_pwrite)
    try:
        v1._pwrite_all(fd, b"0123456789ABCDEF", 2, label="short-write test")
    finally:
        os.close(fd)
    assert target.read_bytes() == b"\x00\x000123456789ABCDEF"
    assert calls == [16, 11, 6, 1]


def test_pwrite_all_rejects_zero_and_failed_writes(tmp_path, monkeypatch):
    target = tmp_path / "zero.bin"
    fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        monkeypatch.setattr(v1.os, "pwrite", lambda fd, data, offset: 0)
        with pytest.raises(v1.Refusal, match="returned 0"):
            v1._pwrite_all(fd, b"ACGT", 0, label="zero-write test")

        def failed_pwrite(fd: int, data: bytes, offset: int) -> int:
            raise OSError("simulated pwrite failure")

        monkeypatch.setattr(v1.os, "pwrite", failed_pwrite)
        with pytest.raises(v1.Refusal, match="pwrite failed"):
            v1._pwrite_all(fd, b"ACGT", 0, label="failed-write test")

        monkeypatch.setattr(v1.os, "pwrite", lambda fd, data, offset: None)
        with pytest.raises(v1.Refusal, match="returned None"):
            v1._pwrite_all(fd, b"ACGT", 0, label="none-write test")
    finally:
        os.close(fd)


def test_short_pwrite_is_retried_for_arm_tree_fasta(tmp_path, monkeypatch):
    fixture = build_fixture(tmp_path, arms=(1,))
    real_pwrite = os.pwrite
    calls: list[int] = []

    def short_pwrite(fd: int, data: bytes, offset: int) -> int:
        calls.append(len(data))
        return real_pwrite(fd, data[:3], offset)

    monkeypatch.setattr(v1.os, "pwrite", short_pwrite)
    assert run_cli(fixture, "arm", arms="chr001") == 0
    arm = fixture["run_dir"] / "fourdtv" / "by_arm" / "chr001"
    done = json.loads((arm / "done.json").read_text())
    checks = {check["check"]: check for check in done["checks"]}
    assert checks["tree_fasta_length"]["ok"] is True
    assert checks["tree_fasta_acgtn"]["ok"] is True
    assert max(calls) > 3
    lines = (arm / "tree.fa").read_text().splitlines()
    assert len(lines) == 2 * len(TREE["A"])
    assert all(len(sequence) == 2 for sequence in lines[1::2])
    assert set("".join(lines[1::2])) <= set("ACGTN")


@pytest.mark.parametrize("mutator", ["final_pvar", "main_bed", "sample", "snplist"])
def test_completed_arm_rejects_changed_inputs(tmp_path, mutator, capsys):
    fixture = build_fixture(tmp_path, arms=(1,))
    assert run_cli(fixture, "arm", arms="chr001") == 0
    arm = fixture["run_dir"] / "fourdtv" / "by_arm" / "chr001"
    before = _hash_tree(arm)

    if mutator == "final_pvar":
        path = fixture["pfile_dir"] / "chr001.plink2.pvar"
        with path.open("a", encoding="utf-8") as handle:
            handle.write("\n")
    elif mutator == "main_bed":
        path = fixture["main_v1"] / "chr001.plink.bed"
        with path.open("ab") as handle:
            handle.write(b"\x00")
    elif mutator == "sample":
        path = fixture["samples_dir"] / "A.tree.txt"
        with path.open("a", encoding="utf-8") as handle:
            handle.write("\n")
    else:
        path = fixture["snplist"]
        with path.open("a", encoding="utf-8") as handle:
            handle.write("\n")

    assert run_cli(fixture, "arm", arms="chr001") == 2
    assert "fingerprint" in capsys.readouterr().err
    assert _hash_tree(arm) == before
    assert (arm / "done.json").is_file()


@pytest.mark.parametrize("damage", ["magic", "size"])
def test_bad_bed_is_refused_before_any_arm_output(tmp_path, damage, capsys):
    fixture = build_fixture(tmp_path, arms=(1,))
    bed = fixture["main_v1"] / "chr001.plink.bed"
    payload = bed.read_bytes()
    if damage == "magic":
        bed.write_bytes(b"BAD" + payload[3:])
    else:
        bed.write_bytes(payload[:-1])

    assert run_cli(fixture, "arm", arms="chr001") == 2
    assert "BED" in capsys.readouterr().err
    assert not (fixture["run_dir"] / "fourdtv").exists()


def test_group_revalidates_arm_and_group_run_fingerprints(tmp_path, capsys):
    fixture = build_fixture(tmp_path)
    assert run_cli(fixture, "all") == 0
    arm_done_path = (
        fixture["run_dir"] / "fourdtv" / "by_arm" / "chr001" / "done.json"
    )
    arm_done_text = arm_done_path.read_text()
    arm_done = json.loads(arm_done_text)
    arm_done["run_fingerprint"] = "0" * 64
    arm_done_path.write_text(
        json.dumps(arm_done, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    assert run_cli(fixture, "group") == 2
    assert "run fingerprint" in capsys.readouterr().err

    arm_done_path.write_text(arm_done_text, encoding="utf-8")
    group_done_path = fixture["run_dir"] / "fourdtv" / "by_group" / "A" / "done.json"
    group_done_text = group_done_path.read_text()
    group_done = json.loads(group_done_text)
    group_done["arm_run_fingerprints"]["chr001"] = "0" * 64
    group_done_path.write_text(
        json.dumps(group_done, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    assert run_cli(fixture, "group") == 2
    assert "arm run fingerprints" in capsys.readouterr().err
