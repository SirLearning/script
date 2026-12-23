"""Tests for the WAP common-SNP extraction used by the LD atlas."""

import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "wap_atlas_ld_extract.py"
spec = importlib.util.spec_from_file_location("wap_atlas_ld_extract", MODULE_PATH)
extract = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract)

PLINK2 = shutil.which("plink2")


def test_read_keep_ids_preserves_order_and_rejects_duplicates(tmp_path):
    keep = tmp_path / "assoc.common.keep"
    keep.write_text("#IID\nS3\nS1\nS2\n", encoding="utf-8")

    assert extract.read_keep_ids(keep) == ["S3", "S1", "S2"]

    duplicate = tmp_path / "duplicate.keep"
    duplicate.write_text("#IID\nS1\nS1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate"):
        extract.read_keep_ids(duplicate)


def test_recode_pvar_uses_ref_v1_arm_offset(tmp_path):
    pvar = tmp_path / "arm.pvar"
    pvar.write_text(
        "##fileformat=VCFv4.3\n"
        "#CHROM\tPOS\tID\tREF\tALT\n"
        "2\t10\t2-10\tA\tG\n"
        "2\t20\t2-20\tC\tT\n",
        encoding="utf-8",
    )
    recoded = tmp_path / "recoded.pvar"

    n = extract.recode_pvar_file(pvar, recoded, 2)

    assert n == 2
    lines = recoded.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "##fileformat=VCFv4.3"
    assert lines[1] == "#CHROM\tPOS\tID\tREF\tALT"
    # chr1A part 2 starts at 0-based 471304005; PLINK arm coordinates are 1-based.
    assert lines[2] == "chr1A\t471304015\t2-10\tA\tG"
    assert lines[3] == "chr1A\t471304025\t2-20\tC\tT"


def test_atlas_chromosome_order_and_arms():
    expected = tuple(f"chr{n}{sg}" for n in range(1, 8) for sg in ("A", "B", "D"))
    assert extract.atlas_chromosomes() == expected
    assert extract.chromosome_arms("chr1A") == (1, 2)
    assert extract.chromosome_arms("chr7D") == (41, 42)


def test_manifest_rows_cover_chromosomes_arms_and_lengths():
    rows = extract.manifest_rows()
    assert [row["chrom"] for row in rows] == list(extract.atlas_chromosomes())
    assert len(rows) == 21
    for row in rows:
        arms = tuple(int(part) for part in str(row["arms"]).split(","))
        assert arms == extract.chromosome_arms(row["chrom"])
        assert row["length_bp"] == extract.get_ref_chromosome_length(row["chrom"])
    assert rows[0]["arms"] == "1,2"
    assert rows[-1]["arms"] == "41,42"


def test_extract_command_encodes_contract_filters():
    cmd = extract.build_extract_command(
        "plink2",
        "source/chr001.plink2",
        "assoc.common.keep",
        "out/chr001.wap.plink2",
        threads=6,
        memory_mb=24576,
    )
    assert cmd[0] == "plink2"
    assert cmd[cmd.index("--maf") + 1] == "0.05"
    assert cmd[cmd.index("--geno") + 1] == "0.1"
    assert cmd[cmd.index("--snps-only") + 1] == "just-acgt"
    assert cmd[cmd.index("--max-alleles") + 1] == "2"
    assert cmd[cmd.index("--indiv-sort") + 1] == "f"
    assert cmd[cmd.index("--threads") + 1] == "6"
    assert cmd[cmd.index("--memory") + 1] == "24576"
    assert "--indep-pairwise" not in cmd


def _vcf(path, chrom, samples, rows):
    lines = [
        "##fileformat=VCFv4.3",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for pos, ref, alt, genotypes in rows:
        lines.append(
            "\t".join(
                [chrom, str(pos), f"{chrom}-{pos}", ref, alt, ".", ".", ".", "GT"]
                + genotypes
            )
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _psam_ids(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split("\t")
    index = header.index("IID")
    return [line.split("\t")[index] for line in lines[1:] if line.strip()]


def _pvar_rows(path):
    return [
        line.split("\t")
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]


def _bim_rows(path):
    return [
        line.split("\t")
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _fam_ids(path):
    return [
        line.split()[1]
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


@pytest.mark.skipif(PLINK2 is None, reason="plink2 is not available")
def test_extract_and_merge_two_arms_end_to_end(tmp_path, monkeypatch):
    source = tmp_path / "source"
    source.mkdir()
    samples = ["S1", "S2", "S3", "S4", "X1", "X2"]
    keep = tmp_path / "assoc.common.keep"
    keep.write_text("#IID\nS3\nS1\nS2\nS4\n", encoding="utf-8")

    def genotypes(**values):
        return [values[s] for s in samples]

    arm1 = [
        (10, "A", "G", genotypes(S1="0/0", S2="0/1", S3="1/1", S4="0/1", X1="0/0", X2="1/1")),
        (20, "C", "T", genotypes(S1="0/0", S2="0/0", S3="0/0", S4="0/0", X1="1/1", X2="1/1")),
        (30, "G", "A", genotypes(S1="0/1", S2="1/1", S3="./.", S4="0/0", X1="0/0", X2="0/0")),
        (40, "AT", "A", genotypes(S1="0/0", S2="0/1", S3="0/1", S4="0/0", X1="0/0", X2="0/0")),
        (50, "G", "A,C", genotypes(S1="0/0", S2="0/1", S3="0/2", S4="0/0", X1="0/1", X2="0/0")),
    ]
    arm2 = [
        (5, "A", "G", genotypes(S1="0/0", S2="0/1", S3="1/1", S4="0/1", X1="0/0", X2="0/0")),
        (15, "C", "T", genotypes(S1="0/0", S2="0/0", S3="0/0", S4="0/0", X1="1/1", X2="1/1")),
    ]
    for arm, rows in ((1, arm1), (2, arm2)):
        vcf = tmp_path / f"arm{arm}.vcf"
        _vcf(vcf, str(arm), samples, rows)
        subprocess.run(
            [
                PLINK2,
                "--vcf",
                str(vcf),
                "--allow-extra-chr",
                "--make-pgen",
                "pvar-cols=xheader",
                "--out",
                str(source / f"chr{arm:03d}.plink2"),
            ],
            check=True,
            capture_output=True,
            text=True,
        )

    extract_dir = tmp_path / "extract"
    record1 = extract.extract_arm(
        PLINK2,
        source,
        keep,
        extract_dir,
        1,
        threads=1,
        memory_mb=4096,
        expected_samples=4,
    )
    record2 = extract.extract_arm(
        PLINK2,
        source,
        keep,
        extract_dir,
        2,
        threads=1,
        memory_mb=4096,
        expected_samples=4,
    )
    assert record1["variants"] == 1
    assert record2["variants"] == 1

    arm1_pvar = extract_dir / "arms" / "chr001" / "chr001.wap.plink2.pvar"
    arm2_pvar = extract_dir / "arms" / "chr002" / "chr002.wap.plink2.pvar"
    arm1_rows = _pvar_rows(arm1_pvar)
    arm2_rows = _pvar_rows(arm2_pvar)
    assert arm1_rows == [["chr1A", "10", "1-10", "A", "G"]]
    assert arm2_rows == [["chr1A", "471304010", "2-5", "A", "G"]]
    assert _psam_ids(arm1_pvar.with_suffix(".psam")) == ["S3", "S1", "S2", "S4"]
    assert _psam_ids(arm2_pvar.with_suffix(".psam")) == ["S3", "S1", "S2", "S4"]

    original_run = extract.run_command
    isolated_dir = tmp_path / "pgen_isolation"
    isolated_dir.mkdir()

    def run_merge_without_pgen(command):
        out_prefix = Path(command[command.index("--out") + 1])
        isolated_prefix = isolated_dir / out_prefix.name
        adjusted = list(command)
        adjusted[adjusted.index("--out") + 1] = str(isolated_prefix)
        original_run(adjusted)
        for extension in (".bed", ".bim", ".fam"):
            shutil.copyfile(str(isolated_prefix) + extension, str(out_prefix) + extension)

    monkeypatch.setattr(extract, "run_command", run_merge_without_pgen)
    record = extract.merge_chromosome(
        PLINK2,
        extract_dir,
        "chr1A",
        keep,
        threads=1,
        memory_mb=4096,
        expected_samples=4,
    )
    assert record["variants"] == 2
    merged_prefix = extract_dir / "chromosomes" / "chr1A.wap.plink2"

    merged_bed = Path(str(merged_prefix) + ".bed")
    merged_bim = Path(str(merged_prefix) + ".bim")
    merged_fam = Path(str(merged_prefix) + ".fam")
    assert merged_bed.read_bytes()[:3] == b"\x6c\x1b\x01"
    assert merged_bed.stat().st_size == 3 + 2 * ((4 + 3) // 4)
    bim_rows = _bim_rows(merged_bim)
    assert len(bim_rows) == 2
    assert [(row[0], row[1], row[2], row[3]) for row in bim_rows] == [
        ("chr1A", "1-10", "0", "10"),
        ("chr1A", "2-5", "0", "471304010"),
    ]
    assert all(len(row) == 6 and {row[4], row[5]} == {"A", "G"} for row in bim_rows)
    assert _fam_ids(merged_fam) == ["S3", "S1", "S2", "S4"]


def test_keep_count_guard_rejects_wrong_panel_size():
    with pytest.raises(ValueError, match="1993"):
        extract.check_keep_count(["S1", "S2"], expected=1993)
    extract.check_keep_count(["S1", "S2"], expected=2)
    extract.check_keep_count(["S1", "S2"], expected=None)


@pytest.mark.parametrize("arm", extract.ATLAS_ARMS)
def test_arm_offset_places_arm_on_linear_chromosome(arm):
    chrom = extract.get_ref_v1_chr_name(arm)
    expected_offset = 0 if arm % 2 else extract.get_ref_v1_plink_chr_length(arm - 1)
    arm_length = extract.get_ref_v1_plink_chr_length(arm)

    assert extract.arm_offset(arm) == expected_offset
    chromosome_length = extract.get_ref_chromosome_length(chrom)
    if arm % 2 == 0:
        assert chromosome_length == expected_offset + arm_length
    else:
        assert expected_offset == 0
        assert chromosome_length > arm_length

    mapped_chrom, ref_pos = extract.plink_segment_to_ref_position(arm, 1)
    assert mapped_chrom.removeprefix("chr") == chrom.removeprefix("chr")
    assert ref_pos == expected_offset + 1

    _, end_ref_pos = extract.plink_segment_to_ref_position(arm, arm_length)
    assert end_ref_pos == expected_offset + arm_length


def _write_bed_package(prefix, bim_rows, sample_ids):
    Path(str(prefix) + ".fam").write_text(
        "".join(f"0\t{sid}\t0\t0\t0\t-9\n" for sid in sample_ids),
        encoding="utf-8",
    )
    Path(str(prefix) + ".bim").write_text(
        "".join("\t".join(row) + "\n" for row in bim_rows),
        encoding="utf-8",
    )
    packed = len(bim_rows) * ((len(sample_ids) + 3) // 4)
    Path(str(prefix) + ".bed").write_bytes(b"\x6c\x1b\x01" + b"\x00" * packed)


def test_bed_package_rejects_duplicate_positions(tmp_path):
    prefix = tmp_path / "chr1A"
    _write_bed_package(
        prefix,
        [
            ["chr1A", "1-10", "0", "10", "A", "G"],
            ["chr1A", "1-10b", "0", "10", "C", "T"],
        ],
        ["S1", "S2"],
    )

    with pytest.raises(ValueError, match="strictly increasing"):
        extract.validate_bed_package(prefix, "chr1A", ["S1", "S2"], 2)


def test_bed_package_rejects_wrong_chromosome(tmp_path):
    prefix = tmp_path / "chr1A"
    _write_bed_package(
        prefix,
        [
            ["chr1B", "1-10", "0", "10", "A", "G"],
            ["chr1A", "1-20", "0", "20", "C", "T"],
        ],
        ["S1", "S2"],
    )

    with pytest.raises(ValueError, match="chromosome chr1B != chr1A"):
        extract.validate_bed_package(prefix, "chr1A", ["S1", "S2"], 2)
