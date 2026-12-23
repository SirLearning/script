"""Synthetic tests for the run-local V1_phylo filter driver."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault(
    "NUMBA_CACHE_DIR",
    str(Path(tempfile.gettempdir()) / "v1_phylo_filter_test_numba_cache"),
)
sys.dont_write_bytecode = True

import pytest  # noqa: E402
from scipy.stats import binom  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
for _path in (REPO_ROOT, REPO_ROOT / "src" / "python"):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

from genetics.genomics.variant import (  # noqa: E402
    panel_site_filter as panel_site_filter_module,
)
from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial  # noqa: E402
from genetics.genomics.variant.panel_site_filter import filter_gcount_panel  # noqa: E402
from scripts import v1_phylo_filter as v1f  # noqa: E402

SCRIPT = Path(v1f.__file__).resolve()
PLINK2 = Path(v1f.DEFAULT_PLINK2)

SAMPLES = tuple(f"S{i}" for i in range(1, 11)) + ("X1", "X2")
CORE = SAMPLES[:10]

SINGLE_ARM_ROWS = [
    ("1", 100, "v100", "A", "C", ["0/1"] * 5 + ["0/0"] * 5 + ["1/1", "1/1"]),
    ("1", 101, "v101", "A", "C", ["0/1"] * 5 + ["0/0"] * 5 + ["1/1", "1/1"]),
    ("1", 110, "v110", "A", "C", ["1/1", "1/1"] + ["0/0"] * 8 + ["1/1", "1/1"]),
    ("1", 120, "v120", "A", "C", ["1/1", "0/1", "0/1", "0/1"] + ["0/0"] * 6 + ["1/1", "1/1"]),
    ("1", 130, "v130", "A", "C", ["0/1"] * 10 + ["0/0", "0/0"]),
    ("1", 140, "v140", "A", "AT", ["0/1"] * 10 + ["0/0", "0/0"]),
    ("1", 200, "v200", "A", "C", ["0/1"] * 5 + ["0/0"] * 5 + ["1/1", "1/1"]),
    ("1", 201, "v201", "A", "C", ["0/1"] * 5 + ["0/0"] * 5 + ["1/1", "1/1"]),
]


def _run_plink(args: list[str]) -> None:
    completed = subprocess.run(
        [str(PLINK2), *args, "--threads", "1"],
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
    )
    assert completed.returncode == 0, (
        f"plink2 failed: {' '.join(args)}\n{completed.stdout}\n{completed.stderr}"
    )


def _write_vcf(path: Path, rows: list[tuple]) -> None:
    alt_symbols: list[str] = []
    for _chrom, _pos, _variant_id, _ref, alt, _genotypes in rows:
        for allele in str(alt).split(","):
            if allele in ("D", "I") and allele not in alt_symbols:
                alt_symbols.append(allele)
    alt_descriptions = {"D": "Deletion", "I": "Insertion"}
    contig = str(rows[0][0]) if rows else "1"
    lines = [
        "##fileformat=VCFv4.2",
        *[
            f'##ALT=<ID={allele},Description="{alt_descriptions[allele]}">'
            for allele in alt_symbols
        ],
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        f"##contig=<ID={contig},length=1000>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(SAMPLES),
    ]
    for chrom, pos, variant_id, ref, alt, genotypes in rows:
        assert len(genotypes) == len(SAMPLES)
        lines.append(
            "\t".join(
                [str(chrom), str(pos), variant_id, ref, alt, ".", ".", ".", "GT"]
                + list(genotypes)
            )
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _inject_stale_info(pvar: Path) -> None:
    lines = pvar.read_text(encoding="utf-8").splitlines()
    header_index = next(i for i, line in enumerate(lines) if line.startswith("#CHROM"))
    header = lines[header_index].split("\t")
    assert "INFO" not in header
    lines = [
        *lines[:header_index],
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="stale all-sample AC">',
        '##INFO=<ID=HT,Number=1,Type=Integer,Description="stale">',
        '##INFO=<ID=NZ,Number=1,Type=Integer,Description="stale">',
        "\t".join([*header, "INFO"]),
        *[line + "\tAC=24,0;HT=0;NZ=12" for line in lines[header_index + 1 :]],
    ]
    pvar.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _make_case(
    tmp_path: Path,
    rows: list[tuple],
    *,
    max_alleles: bool,
    write_keep: bool = True,
    inject_stale_info: bool = True,
) -> dict[str, Path]:
    main_dir = tmp_path / "main"
    popdep_dir = tmp_path / "popdep"
    run_dir = tmp_path / "58run_v1_phylo"
    samples_dir = run_dir / "samples"
    for directory in (main_dir, popdep_dir, samples_dir):
        directory.mkdir(parents=True, exist_ok=True)
    vcf = tmp_path / "input.vcf"
    _write_vcf(vcf, rows)
    source_prefix = main_dir / "chr001.plink2"
    args = [
        "--vcf",
        str(vcf),
        "--allow-extra-chr",
        "--make-pgen",
        "--out",
        str(source_prefix),
    ]
    if max_alleles:
        args.extend(["--max-alleles", "2"])
    _run_plink(args)
    if inject_stale_info:
        _inject_stale_info(Path(f"{source_prefix}.pvar"))
    if write_keep:
        (samples_dir / "A.core.txt").write_text("\n".join(CORE) + "\n", encoding="utf-8")
    with gzip.open(
        popdep_dir / "chr001.popdep.cv_reliable.keep80.bed.gz",
        "wt",
        encoding="utf-8",
    ) as handle:
        handle.write("1\t100\t200\n")
    return {
        "tmp": tmp_path,
        "main_dir": main_dir,
        "popdep_dir": popdep_dir,
        "run_dir": run_dir,
    }


def _add_arm_to_case(
    case: dict[str, Path],
    arm: str,
    rows: list[tuple],
    *,
    max_alleles: bool = True,
    inject_stale_info: bool = True,
) -> None:
    main_dir = case["main_dir"]
    popdep_dir = case["popdep_dir"]
    samples_dir = case["run_dir"] / "samples"
    vcf = case["tmp"] / f"{arm}.input.vcf"
    _write_vcf(vcf, rows)
    source_prefix = main_dir / f"{arm}.plink2"
    args = [
        "--vcf",
        str(vcf),
        "--allow-extra-chr",
        "--make-pgen",
        "--out",
        str(source_prefix),
    ]
    if max_alleles:
        args.extend(["--max-alleles", "2"])
    _run_plink(args)
    if inject_stale_info:
        _inject_stale_info(Path(f"{source_prefix}.pvar"))
    keep_source = v1f._keep_source_for_arm(v1f._arm_number(arm))
    keep_labels = ("A", "B") if keep_source == "AB" else (keep_source,)
    for label in keep_labels:
        (samples_dir / f"{label}.core.txt").write_text(
            "\n".join(CORE) + "\n", encoding="utf-8"
        )
    with gzip.open(
        popdep_dir / f"{arm}.popdep.cv_reliable.keep80.bed.gz",
        "wt",
        encoding="utf-8",
    ) as handle:
        handle.write(f"{rows[0][0]}\t100\t200\n")


def _run_driver(case: dict[str, Path], *args: str) -> subprocess.CompletedProcess[str]:
    command = [
        sys.executable,
        "-B",
        str(SCRIPT),
        "--run-dir",
        str(case["run_dir"]),
        "--main-dir",
        str(case["main_dir"]),
        "--popdep-dir",
        str(case["popdep_dir"]),
        "--plink2",
        str(PLINK2),
        *args,
    ]
    env = os.environ.copy()
    env["NUMBA_DISABLE_JIT"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        env[key] = "1"
    return subprocess.run(
        command,
        cwd=case["tmp"],
        env=env,
        capture_output=True,
        text=True,
        check=False,
        timeout=180,
    )


def _json_stdout(result: subprocess.CompletedProcess[str]) -> dict:
    assert result.stdout.strip(), f"empty stdout; stderr={result.stderr}"
    return json.loads(result.stdout)


def _sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_counts(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


def _read_variant_ids(pvar: Path) -> list[str]:
    return [
        line.split("\t")[2]
        for line in pvar.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]


def test_arm_mapping_matches_linear_reference_pairs() -> None:
    assert len(v1f.A_ARMS) == len(v1f.B_ARMS) == len(v1f.D_ARMS) == 14
    assert set(v1f.A_ARMS) == {
        1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38
    }
    assert set(v1f.B_ARMS) == {
        3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40
    }
    assert set(v1f.D_ARMS) == {
        5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42
    }
    assert not (set(v1f.A_ARMS) & set(v1f.B_ARMS))
    assert not (set(v1f.A_ARMS) & set(v1f.D_ARMS))
    assert not (set(v1f.B_ARMS) & set(v1f.D_ARMS))
    assert set(v1f.OTHER_ARMS) == {0, 43, 44}
    assert set(v1f.ALL_ARMS) == set(range(45))
    assert v1f.SUBGENOME_BY_ARM[1] == "A"
    assert v1f.SUBGENOME_BY_ARM[3] == "B"
    assert v1f.SUBGENOME_BY_ARM[5] == "D"
    assert v1f.SUBGENOME_BY_ARM[0] == "Others"


def test_all_targets_need_a_matching_keep80_for_others(tmp_path: Path) -> None:
    popdep = tmp_path / "keep80"
    popdep.mkdir()
    for arm in ("chr000", "chr043"):
        (popdep / f"{arm}.popdep.cv_reliable.keep80.bed.gz").write_bytes(b"")
    target, skipped = v1f._parse_arm_selection("all", popdep)
    assert skipped == ["chr044"]
    assert len(target) == 44
    assert sum(arm in target for arm in ("chr000", "chr043", "chr044")) == 2
    assert len([arm for arm in target if 1 <= int(arm[3:]) <= 42]) == 42
    explicit, explicit_skipped = v1f._parse_arm_selection("chr044", popdep)
    assert explicit == ["chr044"]
    assert explicit_skipped == []


def test_worker_caps_and_fixed_thresholds() -> None:
    v1f._run_limits(4, 2, 19, 8000)
    with pytest.raises(ValueError):
        v1f._run_limits(5, 2, 19, 8000)
    with pytest.raises(ValueError):
        v1f._run_limits(1, 3, 19, 8000)
    with pytest.raises(ValueError):
        v1f._run_limits(1, 2, 20, 8000)
    with pytest.raises(ValueError):
        v1f._run_limits(1, 2, 19, 512)
    assert (v1f.MIN_MAC, v1f.F_PANEL, v1f.HET_ALPHA) == (5, 0.6, 1e-6)
    assert v1f.HET_HELPER_ALPHA == math.nextafter(v1f.HET_ALPHA, 0.0)
    assert math.nextafter(v1f.HET_HELPER_ALPHA, math.inf) == v1f.HET_ALPHA
    assert v1f.HET_HELPER_ALPHA < v1f.HET_ALPHA
    assert v1f.HET_KEEP_RULE == "drop if P < 1e-6; keep if P >= 1e-6"
    assert v1f._rule_params()["het_helper_alpha"] == v1f.HET_HELPER_ALPHA


def test_plink_commands_do_not_add_old_thresholds(tmp_path: Path) -> None:
    layout = v1f.Layout(
        run_dir=tmp_path / "run",
        main_dir=tmp_path / "main",
        popdep_dir=tmp_path / "popdep",
        plink2=PLINK2,
        samples_dir=tmp_path / "run" / "samples",
        out_dir=tmp_path / "run" / "v1_phylo",
        audit_dir=tmp_path / "run" / "v1_phylo" / "audit",
        work_dir=tmp_path / "run" / "v1_phylo_work",
    )
    settings = v1f.Settings(jobs=1, threads=2, nice=19, memory_mb=8000, only_incomplete=False)
    gcount = v1f._plink_command(
        layout,
        settings,
        tmp_path / "main" / "chr001.plink2",
        tmp_path / "A.core.txt",
        "geno-counts",
        tmp_path / "scratch" / "chr001.gcount",
    )
    final = v1f._plink_command(
        layout,
        settings,
        tmp_path / "main" / "chr001.plink2",
        tmp_path / "A.core.txt",
        "final-pfile",
        tmp_path / "scratch" / "final" / "chr001.plink2",
        tmp_path / "scratch" / "pass.ids",
    )
    for command in (gcount, final):
        assert "--keep" in command
        assert "--snps-only" in command
        assert "--allow-extra-chr" in command
        assert "--maf" not in command
        assert "--geno" not in command
        assert "--max-alleles" not in command
    assert "--geno-counts" in gcount
    assert "--extract" in final
    assert "--make-pgen" in final
    assert "pvar-cols=xheader" in final


def test_excess_het_upper_tail_and_strict_boundary(tmp_path: Path) -> None:
    gcount = tmp_path / "site.gcount"
    gcount.write_text(
        "#CHROM\tPOS\tID\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS\n"
        "1\t150\tsite\t96\t3\t1\n",
        encoding="utf-8",
    )
    bed = tmp_path / "keep80.bed"
    bed.write_text("1\t100\t200\n", encoding="utf-8")
    p_value = float(p_excess_het_binomial(3, 5, 0.6, n_diploid=100))
    expected = float(binom.sf(2, 5, (1.0 - 5.0 / 200.0) * (1.0 - 0.6)))
    assert math.isclose(p_value, expected, rel_tol=1e-12, abs_tol=1e-15)

    dropped = filter_gcount_panel(
        gcount,
        bed,
        f_panel=0.6,
        output_ids=tmp_path / "drop.ids",
        output_counts=tmp_path / "drop.counts.tsv",
        min_mac=5,
        alpha=p_value,
    )
    assert dropped["n_pass"] == 0
    kept = filter_gcount_panel(
        gcount,
        bed,
        f_panel=0.6,
        output_ids=tmp_path / "keep.ids",
        output_counts=tmp_path / "keep.counts.tsv",
        min_mac=5,
        alpha=math.nextafter(p_value, 0.0),
    )
    assert kept["n_pass"] == 1


def test_requested_het_threshold_keeps_equal_and_uses_previous_float(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    gcount = tmp_path / "boundary.gcount"
    gcount.write_text(
        "#CHROM\tPOS\tID\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS\n"
        "1\t150\tsite\t94\t5\t1\n",
        encoding="utf-8",
    )
    bed = tmp_path / "keep80.bed"
    bed.write_text("1\t100\t200\n", encoding="utf-8")
    assert v1f.HET_HELPER_ALPHA == math.nextafter(v1f.HET_ALPHA, 0.0)
    assert math.nextafter(v1f.HET_HELPER_ALPHA, math.inf) == v1f.HET_ALPHA

    def run(name: str, p_value: float, alpha: float) -> int:
        monkeypatch.setattr(
            panel_site_filter_module,
            "p_excess_het_binomial",
            lambda *args, **kwargs: p_value,
        )
        stats = filter_gcount_panel(
            gcount,
            bed,
            f_panel=0.6,
            output_ids=tmp_path / f"{name}.ids",
            output_counts=tmp_path / f"{name}.counts.tsv",
            min_mac=5,
            alpha=alpha,
        )
        return int(stats["n_pass"])

    equal = 1e-6
    below = math.nextafter(equal, 0.0)
    above = math.nextafter(equal, math.inf)
    assert below == v1f.HET_HELPER_ALPHA
    assert run("equal", equal, v1f.HET_HELPER_ALPHA) == 1
    assert run("below", below, v1f.HET_HELPER_ALPHA) == 0
    assert run("above", above, v1f.HET_HELPER_ALPHA) == 1
    # The unchanged shared helper still uses its strict ``p > alpha`` test.
    assert run("helper-equal", equal, v1f.HET_ALPHA) == 0


def test_final_variant_count_log_parser_requires_exactly_one_line() -> None:
    log = "header\n3 variants remaining after main filters.\nfooter\n"
    assert v1f._parse_final_variant_count(log) == 3
    assert v1f._parse_final_variant_count(
        "header\n1 variant remaining after main filters.\nfooter\n"
    ) == 1
    with pytest.raises(v1f.FilterError):
        v1f._parse_final_variant_count("header\nno count here\n")
    with pytest.raises(v1f.FilterError):
        v1f._parse_final_variant_count(
            "1 variants remaining after main filters.\n"
            "2 variants remaining after main filters.\n"
        )


def test_single_arm_end_to_end_audit_and_no_overwrite(tmp_path: Path) -> None:
    case = _make_case(tmp_path, SINGLE_ARM_ROWS, max_alleles=True)
    source_pvar = case["main_dir"] / "chr001.plink2.pvar"
    assert "##INFO=<ID=AC" in source_pvar.read_text(encoding="utf-8")

    preflight = _run_driver(case, "--preflight-only", "--arms", "chr001")
    assert preflight.returncode == 0, preflight.stderr
    report = _json_stdout(preflight)
    assert report["status"] == "ok"
    assert report["target_arms"] == ["chr001"]
    assert report["arms_to_process"] == ["chr001"]
    assert report["params"] == v1f._rule_params()
    assert report["params"]["het_keep_rule"] == "drop if P < 1e-6; keep if P >= 1e-6"
    assert report["skip_validation"]["enabled"] is False
    assert report["skip_validation"]["large_input_hash_policy"] == v1f.INPUT_VALIDATION_POLICY
    assert not (case["run_dir"] / "v1_phylo").exists()
    assert not (case["run_dir"] / "v1_phylo_work").exists()

    completed = _run_driver(
        case,
        "--execute",
        "--arms",
        "chr001",
        "--jobs",
        "1",
        "--threads",
        "1",
        "--nice",
        "19",
        "--memory-mb",
        "640",
    )
    assert completed.returncode == 0, completed.stderr
    run_report = _json_stdout(completed)
    assert run_report["status"] == "ok"
    assert run_report["counts"] == {"succeeded": 1, "empty": 0, "failed": 0}
    result = run_report["results"][0]
    assert result == {
        "arm": "chr001",
        "status": "succeeded",
        "empty": False,
        "n_pass": 3,
        "n_final_variants": 3,
        "elapsed_s": result["elapsed_s"],
    }

    out_dir = case["run_dir"] / "v1_phylo"
    pgen = out_dir / "chr001.plink2.pgen"
    pvar = out_dir / "chr001.plink2.pvar"
    psam = out_dir / "chr001.plink2.psam"
    assert pgen.is_file() and pvar.is_file() and psam.is_file()
    assert not (out_dir / "chr001.plink2.pvar.zst").exists()
    pvar_lines = pvar.read_text(encoding="utf-8").splitlines()
    assert not any(line.startswith("##INFO=") for line in pvar_lines)
    assert next(line for line in pvar_lines if line.startswith("#CHROM")).split("\t") == [
        "#CHROM", "POS", "ID", "REF", "ALT"
    ]
    assert set(_read_variant_ids(pvar)) == {"v101", "v120", "v200"}
    psam_ids = {
        line.split("\t")[0]
        for line in psam.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    }
    assert psam_ids == set(CORE)

    counts_path = out_dir / "audit" / "chr001.filter.tsv"
    counts = _read_counts(counts_path)
    assert counts["arm"] == "chr001"
    assert counts["sub_genome"] == "A"
    assert counts["keep_source"] == "A"
    assert counts["keep_n"] == "10"
    assert counts["old_info_used"] == "false"
    assert counts["pvar_zst"] == "false"
    assert int(counts["n_rows"]) == 7
    assert int(counts["n_polymorphic"]) == 7
    assert int(counts["n_mac"]) == 6
    assert int(counts["n_mac_popdep"]) == 4
    assert int(counts["n_pass"]) == 3
    assert counts["n_final_variants"] == "3"
    assert counts["empty"] == "false"
    assert counts["pvar_extract_guard_ok"] == "true"
    assert counts["site_rule_version"] == v1f.SITE_RULE_VERSION
    assert counts["het_keep_rule"] == "drop if P < 1e-6; keep if P >= 1e-6"
    assert counts["het_alpha_requested"] == repr(1e-6)
    assert counts["het_alpha_requested_hex"] == (1e-6).hex()
    assert counts["het_helper_alpha"] == repr(v1f.HET_HELPER_ALPHA)
    assert counts["het_helper_alpha_hex"] == v1f.HET_HELPER_ALPHA.hex()
    success = json.loads((out_dir / "audit" / "chr001.success.json").read_text(encoding="utf-8"))
    assert success["schema"] == v1f.SUCCESS_SCHEMA
    assert success["status"] == "success"
    assert success["empty"] is False
    assert success["pvar_zst"] is False
    assert set(success["outputs"]) == {"pgen", "pvar", "psam"}
    assert success["params"] == v1f._rule_params()
    assert success["input_validation_policy"] == v1f.INPUT_VALIDATION_POLICY
    assert success["counts"]["alpha"] == v1f.HET_HELPER_ALPHA
    assert success["counts"]["n_final_variants"] == 3
    assert success["counts"]["het_keep_rule"] == "drop if P < 1e-6; keep if P >= 1e-6"
    assert success["plink2_version"] == report["plink2"]["version"]
    assert success["inputs"]["source"]["pgen"]["size"] == (case["main_dir"] / "chr001.plink2.pgen").stat().st_size
    assert success["inputs"]["keep"] == success["keep"]
    assert success["counts_file"]["size"] == counts_path.stat().st_size
    assert success["counts_sha256"] == _sha(counts_path)
    for entry in success["outputs"].values():
        assert set(entry) == {"path", "size", "mtime_ns", "device", "inode"}
    assert not list(out_dir.rglob("*.gcount"))
    assert not list(out_dir.rglob("*.ids"))
    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []

    tracked = [pgen, pvar, psam, out_dir / "audit" / "chr001.filter.tsv", out_dir / "audit" / "chr001.success.json"]
    before = {str(path): _sha(path) for path in tracked}
    refused = _run_driver(case, "--execute", "--arms", "chr001", "--jobs", "1", "--threads", "1")
    assert refused.returncode == 2
    refused_report = _json_stdout(refused)
    assert refused_report["status"] == "blocked"
    assert any(issue["code"] == "complete_output_present" for issue in refused_report["issues"])
    assert {str(path): _sha(path) for path in tracked} == before

    skipped = _run_driver(
        case, "--execute", "--arms", "chr001", "--only-incomplete", "--jobs", "1", "--threads", "1"
    )
    assert skipped.returncode == 0, skipped.stderr
    skipped_report = _json_stdout(skipped)
    assert skipped_report["status"] == "ok"
    assert skipped_report["skipped_complete_arms"] == ["chr001"]
    assert skipped_report["processed"] == []
    assert {str(path): _sha(path) for path in tracked} == before


def test_two_arms_parallel_have_isolated_logs_and_clean_stdout(tmp_path: Path) -> None:
    case = _make_case(tmp_path, SINGLE_ARM_ROWS, max_alleles=True)
    chr003_rows = [("3", *row[1:]) for row in SINGLE_ARM_ROWS[:2]]
    _add_arm_to_case(case, "chr003", chr003_rows, max_alleles=True)
    result = _run_driver(
        case,
        "--execute",
        "--arms",
        "chr001,chr003",
        "--jobs",
        "2",
        "--threads",
        "1",
        "--nice",
        "19",
        "--memory-mb",
        "640",
    )
    assert result.returncode == 0, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "ok"
    assert report["processed"] == ["chr001", "chr003"]
    assert report["counts"] == {"succeeded": 2, "empty": 0, "failed": 0}
    assert [item["arm"] for item in report["results"]] == ["chr001", "chr003"]

    out_dir = case["run_dir"] / "v1_phylo"
    success = {
        arm: json.loads(
            (out_dir / "audit" / f"{arm}.success.json").read_text(encoding="utf-8")
        )
        for arm in ("chr001", "chr003")
    }
    assert success["chr001"]["filter_log"] == (
        "gcount panel filter: rows=7 polymorphic=7 mac=6 popdep=4 pass=3"
    )
    assert success["chr003"]["filter_log"] == (
        "gcount panel filter: rows=2 polymorphic=2 mac=2 popdep=1 pass=1"
    )
    assert "\n" not in success["chr001"]["filter_log"]
    assert "\n" not in success["chr003"]["filter_log"]
    assert success["chr001"]["worker_pid"] != success["chr003"]["worker_pid"]
    for arm in ("chr001", "chr003"):
        assert (out_dir / f"{arm}.plink2.pgen").is_file()
        assert (out_dir / f"{arm}.plink2.pvar").is_file()
        assert (out_dir / f"{arm}.plink2.psam").is_file()
    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []


def test_only_incomplete_validates_marker_inputs_outputs_and_params(tmp_path: Path) -> None:
    case = _make_case(tmp_path, SINGLE_ARM_ROWS, max_alleles=True)
    completed = _run_driver(
        case,
        "--execute",
        "--arms",
        "chr001",
        "--jobs",
        "1",
        "--threads",
        "1",
    )
    assert completed.returncode == 0, completed.stderr
    out_dir = case["run_dir"] / "v1_phylo"
    pgen = out_dir / "chr001.plink2.pgen"
    pvar = out_dir / "chr001.plink2.pvar"
    psam = out_dir / "chr001.plink2.psam"
    counts_path = out_dir / "audit" / "chr001.filter.tsv"
    success_path = out_dir / "audit" / "chr001.success.json"
    keep_path = case["run_dir"] / "samples" / "A.core.txt"
    tracked = [pgen, pvar, psam, counts_path]
    original_shas = {str(path): _sha(path) for path in tracked}
    original_success = success_path.read_bytes()
    original_keep = keep_path.read_bytes()

    def blocked_run() -> dict:
        result = _run_driver(
            case,
            "--execute",
            "--only-incomplete",
            "--arms",
            "chr001",
            "--jobs",
            "1",
            "--threads",
            "1",
        )
        assert result.returncode == 2, result.stderr
        report = _json_stdout(result)
        assert report["status"] == "blocked"
        assert report["arms_to_process"] == []
        assert report["skipped_complete_arms"] == ["chr001"]
        assert {str(path): _sha(path) for path in tracked} == original_shas
        return report

    payload = json.loads(original_success)
    payload["params"]["het_helper_alpha"] = 0.5
    success_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    report = blocked_run()
    assert {issue["code"] for issue in report["issues"]} >= {"marker_params_mismatch"}
    success_path.write_bytes(original_success)

    payload = json.loads(original_success)
    payload["script"]["sha256"] = "0" * 64
    success_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    report = blocked_run()
    assert {issue["code"] for issue in report["issues"]} >= {"marker_script_mismatch"}
    success_path.write_bytes(original_success)

    payload = json.loads(original_success)
    payload["input_validation_policy"] = "metadata only for everything"
    success_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    report = blocked_run()
    assert {issue["code"] for issue in report["issues"]} >= {"marker_policy_mismatch"}
    success_path.write_bytes(original_success)

    payload = json.loads(original_success)
    payload["counts"]["n_final_variants"] = 2
    success_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    report = blocked_run()
    codes = {issue["code"] for issue in report["issues"]}
    assert "marker_counts_mismatch" in codes or "marker_empty_consistency" in codes
    success_path.write_bytes(original_success)

    payload = json.loads(original_success)
    payload["counts_sha256"] = "0" * 64
    success_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    report = blocked_run()
    assert {issue["code"] for issue in report["issues"]} >= {
        "marker_counts_metadata_mismatch"
    }
    success_path.write_bytes(original_success)

    source_pgen = case["main_dir"] / "chr001.plink2.pgen"
    source_stat = source_pgen.stat()
    os.utime(
        source_pgen,
        ns=(source_stat.st_atime_ns, source_stat.st_mtime_ns + 1_000_000_000),
    )
    report = blocked_run()
    assert {issue["code"] for issue in report["issues"]} >= {"marker_inputs_mismatch"}
    os.utime(source_pgen, ns=(source_stat.st_atime_ns, source_stat.st_mtime_ns))

    keep_path.write_bytes(original_keep + b"\n")
    report = blocked_run()
    assert {issue["code"] for issue in report["issues"]} >= {"marker_keep_mismatch"}
    keep_path.write_bytes(original_keep)

    original_pgen_size = pgen.stat().st_size
    with pgen.open("ab") as handle:
        handle.write(b"\0")
    result = _run_driver(
        case,
        "--execute",
        "--only-incomplete",
        "--arms",
        "chr001",
        "--jobs",
        "1",
        "--threads",
        "1",
    )
    assert result.returncode == 2, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "blocked"
    assert "marker_output_changed" in {issue["code"] for issue in report["issues"]}
    assert pgen.stat().st_size == original_pgen_size + 1
    assert pvar.is_file() and psam.is_file() and counts_path.is_file()
    assert success_path.read_bytes() == original_success


def test_partial_output_refuses_overwrite(tmp_path: Path) -> None:
    case = _make_case(tmp_path, SINGLE_ARM_ROWS, max_alleles=True)
    out_dir = case["run_dir"] / "v1_phylo"
    out_dir.mkdir()
    partial = out_dir / "chr001.plink2.pgen"
    partial.write_bytes(b"existing partial pgen")
    result = _run_driver(case, "--execute", "--arms", "chr001", "--jobs", "1", "--threads", "1")
    assert result.returncode == 2
    report = _json_stdout(result)
    assert report["status"] == "blocked"
    assert any(issue["code"] == "partial_output_present" for issue in report["issues"])
    assert partial.read_bytes() == b"existing partial pgen"
    assert not (out_dir / "chr001.plink2.pvar").exists()
    assert not (out_dir / "audit" / "chr001.filter.tsv").exists()
    assert not (out_dir / "audit" / "chr001.success.json").exists()


def test_missing_core_list_blocks_preflight(tmp_path: Path) -> None:
    case = _make_case(tmp_path, SINGLE_ARM_ROWS, max_alleles=True, write_keep=False)
    result = _run_driver(case, "--preflight-only", "--arms", "chr001")
    assert result.returncode == 2
    report = _json_stdout(result)
    assert report["status"] == "blocked"
    assert any(issue["code"] == "core_file_missing" for issue in report["issues"])
    assert not (case["run_dir"] / "v1_phylo").exists()


def test_zero_pass_arm_is_explicit_empty_success(tmp_path: Path) -> None:
    # Core MAC is 4 here: the arm has a gcount row but no site passes MAC >= 5.
    rows = [("1", 100, "v_mac4", "A", "C", ["1/1", "1/1"] + ["0/0"] * 8 + ["1/1", "1/1"])]
    case = _make_case(
        tmp_path,
        rows,
        max_alleles=True,
        inject_stale_info=False,
    )
    result = _run_driver(
        case, "--execute", "--arms", "chr001", "--jobs", "1", "--threads", "1"
    )
    assert result.returncode == 0, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "ok"
    assert report["counts"] == {"succeeded": 0, "empty": 1, "failed": 0}
    assert report["results"][0]["status"] == "empty"
    assert report["results"][0]["n_pass"] == 0
    assert report["results"][0]["n_final_variants"] == 0

    out_dir = case["run_dir"] / "v1_phylo"
    pgen = out_dir / "chr001.plink2.pgen"
    pvar = out_dir / "chr001.plink2.pvar"
    psam = out_dir / "chr001.plink2.psam"
    assert not pgen.exists()
    assert not pvar.exists()
    assert not psam.exists()
    assert not (out_dir / "chr001.plink2.pvar.zst").exists()
    counts = _read_counts(out_dir / "audit" / "chr001.filter.tsv")
    assert counts["n_rows"] == "1"
    assert counts["n_mac"] == "0"
    assert counts["n_pass"] == "0"
    assert counts["n_final_variants"] == "0"
    assert counts["empty"] == "true"
    assert counts["pvar_extract_guard_ok"] == "not_applicable_empty"
    assert counts["het_keep_rule"] == "drop if P < 1e-6; keep if P >= 1e-6"
    success = json.loads((out_dir / "audit" / "chr001.success.json").read_text(encoding="utf-8"))
    assert success["empty"] is True
    assert success["outputs"] == {}
    assert success["counts"]["n_final_variants"] == 0
    assert success["counts"]["pvar_extract_guard_ok"] == "not_applicable_empty"
    assert success["params"] == v1f._rule_params()
    assert not list((out_dir / "audit").glob("chr001.failed.*.json"))
    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []


def test_real_plink_snps_only_excludes_di_and_preserves_missing_gt(tmp_path: Path) -> None:
    snp_genotypes = ["0/1"] * 5 + ["0/0"] * 3 + ["./."] * 2 + ["0/0", "0/0"]
    rows = [
        ("1", 120, "snp_missing", "A", "C", snp_genotypes),
        ("1", 140, "del_sym", "A", "D", ["0/1"] * 12),
        ("1", 160, "ins_sym", "A", "I", ["0/1"] * 12),
    ]
    case = _make_case(
        tmp_path,
        rows,
        max_alleles=True,
        inject_stale_info=False,
    )
    source_pvar = case["main_dir"] / "chr001.plink2.pvar"
    source_text = source_pvar.read_text(encoding="utf-8")
    assert '##ALT=<ID=D,Description="Deletion">' in source_text
    assert '##ALT=<ID=I,Description="Insertion">' in source_text
    source_rows = {
        fields[2]: (fields[3], fields[4])
        for line in source_text.splitlines()
        if not line.startswith("#")
        for fields in [line.split("\t")]
    }
    assert source_rows == {
        "snp_missing": ("A", "C"),
        "del_sym": ("A", "D"),
        "ins_sym": ("A", "I"),
    }

    result = _run_driver(
        case, "--execute", "--arms", "chr001", "--jobs", "1", "--threads", "1"
    )
    assert result.returncode == 0, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "ok"
    assert report["counts"] == {"succeeded": 1, "empty": 0, "failed": 0}
    assert report["results"][0]["n_pass"] == 1
    assert report["results"][0]["n_final_variants"] == 1
    out_dir = case["run_dir"] / "v1_phylo"
    counts = _read_counts(out_dir / "audit" / "chr001.filter.tsv")
    assert counts["n_rows"] == "1"
    assert counts["n_polymorphic"] == "1"
    assert counts["n_mac"] == "1"
    assert counts["n_mac_popdep"] == "1"
    assert counts["n_pass"] == "1"
    assert counts["n_final_variants"] == "1"

    final_pvar = out_dir / "chr001.plink2.pvar"
    final_text = final_pvar.read_text(encoding="utf-8")
    final_rows = [
        line.split("\t")
        for line in final_text.splitlines()
        if not line.startswith("#")
    ]
    assert [(row[2], row[3], row[4]) for row in final_rows] == [
        ("snp_missing", "A", "C")
    ]
    assert "del_sym" not in final_text
    assert "ins_sym" not in final_text

    final_prefix = out_dir / "chr001.plink2"
    query_prefix = case["tmp"] / "final.gcount"
    _run_plink(
        [
            "--pfile",
            str(final_prefix),
            "--allow-extra-chr",
            "--geno-counts",
            "cols=chrom,pos,homref,refalt,altxy",
            "--out",
            str(query_prefix),
        ]
    )
    query_counts = _read_counts(Path(f"{query_prefix}.gcount"))
    assert query_counts["ID"] == "snp_missing"
    assert query_counts["HOM_REF_CT"] == "3"
    assert query_counts["HET_REF_ALT_CTS"] == "5"
    assert query_counts["TWO_ALT_GENO_CTS"] == "0"

    export_prefix = case["tmp"] / "final.export"
    _run_plink(
        [
            "--pfile",
            str(final_prefix),
            "--allow-extra-chr",
            "--export",
            "vcf",
            "--out",
            str(export_prefix),
        ]
    )
    export_lines = Path(f"{export_prefix}.vcf").read_text(encoding="utf-8").splitlines()
    export_header = next(
        line for line in export_lines if line.startswith("#CHROM")
    ).split("\t")
    export_row = next(
        line for line in export_lines if not line.startswith("#")
    ).split("\t")
    assert export_header[9:] == list(CORE)
    export_genotypes = dict(zip(export_header[9:], export_row[9:]))
    assert export_genotypes["S1"] == "0/1"
    assert export_genotypes["S9"] == "./."
    assert export_genotypes["S10"] == "./."
    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []


def test_duplicate_pvar_id_extraction_fails_before_commit(tmp_path: Path) -> None:
    genotypes = ["0/1"] * 5 + ["0/0"] * 5 + ["1/1", "1/1"]
    rows = [
        ("1", 100, "dup", "A", "C", genotypes),
        ("1", 101, "dup", "A", "C", genotypes),
    ]
    case = _make_case(tmp_path, rows, max_alleles=True)
    result = _run_driver(
        case, "--execute", "--arms", "chr001", "--jobs", "1", "--threads", "1"
    )
    assert result.returncode == 1, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "failed"
    assert report["counts"] == {"succeeded": 0, "empty": 0, "failed": 1}
    out_dir = case["run_dir"] / "v1_phylo"
    assert not (out_dir / "chr001.plink2.pgen").exists()
    assert not (out_dir / "chr001.plink2.pvar").exists()
    assert not (out_dir / "chr001.plink2.psam").exists()
    assert not (out_dir / "audit" / "chr001.filter.tsv").exists()
    assert not (out_dir / "audit" / "chr001.success.json").exists()
    failures = list((out_dir / "audit").glob("chr001.failed.*.json"))
    assert len(failures) == 1
    failure = json.loads(failures[0].read_text(encoding="utf-8"))
    assert failure["stage"] == "verify-final-count"
    assert "produced 2 records" in failure["error"]
    assert "passed 1" in failure["error"]
    assert "duplicate pvar IDs" in failure["error"]
    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []


def test_multiallelic_counts_fail_explicitly(tmp_path: Path) -> None:
    rows = [
        (
            "1",
            100,
            "v_multi",
            "A",
            "C,G",
            ["0/1", "0/2", "1/2", "1/2", "0/0", "1/1", "0/1", "0/2", "1/1", "0/0", "1/2", "0/0"],
        )
    ]
    case = _make_case(
        tmp_path,
        rows,
        max_alleles=False,
        inject_stale_info=False,
    )
    result = _run_driver(
        case, "--execute", "--arms", "chr001", "--jobs", "1", "--threads", "1"
    )
    assert result.returncode == 1
    report = _json_stdout(result)
    assert report["status"] == "failed"
    assert report["counts"]["failed"] == 1
    out_dir = case["run_dir"] / "v1_phylo"
    assert not (out_dir / "chr001.plink2.pgen").exists()
    assert not (out_dir / "chr001.plink2.pvar").exists()
    assert not (out_dir / "chr001.plink2.psam").exists()
    assert not (out_dir / "audit" / "chr001.success.json").exists()
    failures = list((out_dir / "audit").glob("chr001.failed.*.json"))
    assert len(failures) == 1
    failure = json.loads(failures[0].read_text(encoding="utf-8"))
    assert failure["schema"] == v1f.FAILURE_SCHEMA
    assert failure["status"] == "failed"
    assert "multi-allelic" in failure["error"]
