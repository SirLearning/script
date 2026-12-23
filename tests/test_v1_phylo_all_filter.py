"""Synthetic real-PLINK tests for the all-sample V1_phylo filter entry."""

from __future__ import annotations

import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault(
    "NUMBA_CACHE_DIR",
    str(Path(tempfile.gettempdir()) / "v1_phylo_all_filter_test_numba_cache"),
)
Path(os.environ["NUMBA_CACHE_DIR"]).mkdir(parents=True, exist_ok=True)
# A pytest plugin may have imported Numba before this module runs.  Numba reads
# its cache root at import time, so set the config object explicitly as well.
try:
    import numba as _numba

    _numba.config.CACHE_DIR = Path(os.environ["NUMBA_CACHE_DIR"])
except ImportError:
    pass
sys.dont_write_bytecode = True

import pytest  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
for _path in (REPO_ROOT, REPO_ROOT / "src" / "python"):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

from scripts import v1_phylo_all_filter as v1a  # noqa: E402
from scripts import v1_phylo_filter as v1f  # noqa: E402
from scripts import v1_phylo_samples as v1s  # noqa: E402

SCRIPT = Path(v1a.ENTRY_PATH).resolve()
PLINK2 = Path(v1a.DEFAULT_PLINK2)
RUN_NAME = "59run_v1_phylo_all"

ABD_WRONG = tuple(v1s.AABBDD_LIBRARY_WRONG_PLOIDY)
AB_WRONG = tuple(v1s.AABB_LIBRARY_WRONG_PLOIDY)
CORE_SOURCE = (
    "ABD_1001",
    "ABD_1002",
    "ABD_1003",
    "ABD_1004",
    "ABD_1005",
    "CS_mp_2018_8X",
    *ABD_WRONG,
)
AABB_SOURCE = ("AB_1001", "AB_1002", *AB_WRONG)
A_OUT_SOURCE = ("A_1001", "A_1002", "A_1003", "A_1004", "A_1005")
B_OUT_SOURCE = ("S_1001", "S_1002")
DD_SOURCE = (
    "D_1001",
    "D_1002",
    "D_1003",
    "D_1004",
    "D_1005",
    "D_0084",
    "D_0341",
    "D_0368",
    "D_0394",
    "D_0549",
)
A_SOURCE = CORE_SOURCE + AABB_SOURCE + A_OUT_SOURCE
B_SOURCE = CORE_SOURCE + AABB_SOURCE + B_OUT_SOURCE
D_SOURCE = CORE_SOURCE + DD_SOURCE
OTHERS_SOURCE = CORE_SOURCE + AABB_SOURCE + A_OUT_SOURCE + B_OUT_SOURCE + DD_SOURCE
EXCLUDED = set(v1s.EXPLICIT_EXCLUSIONS) | {"ABD_1005", "CS_mp_2018_8X"}
A_PANEL = tuple(name for name in A_SOURCE if name not in EXCLUDED)
B_PANEL = tuple(name for name in B_SOURCE if name not in EXCLUDED)
D_PANEL = tuple(name for name in D_SOURCE if name not in EXCLUDED)
OTHERS_PANEL = tuple(name for name in OTHERS_SOURCE if name not in EXCLUDED)
A_OUTGROUP = ("A_1001", "A_1002", "A_1003", "A_1005")
A_INGROUP = tuple(name for name in A_PANEL if name not in A_OUTGROUP)
B_OUTGROUP = ("S_1001", "S_1002")
B_INGROUP = tuple(name for name in B_PANEL if name not in B_OUTGROUP)
D_OUTGROUP = ("D_1001", "D_1002")
D_INGROUP = tuple(name for name in D_PANEL if name not in D_OUTGROUP)

# name, ploidy_group, evolution_classified, depth, ddLineage
BASE_SPECS = (
    ("ABD_1001", "AABBDD", "hexaploid", 2.0, ""),
    ("ABD_1002", "AABBDD", "hexaploid", 2.0, ""),
    ("ABD_1003", "AABBDD", "hexaploid", 2.0, ""),
    ("ABD_1004", "AABBDD", "hexaploid", 2.0, ""),
    ("ABD_1005", "AABBDD", "hexaploid", 0.5, ""),
    ("CS_mp_2018_8X", "AABBDD", "hexaploid", 2.0, ""),
    ("AB_1001", "AABB", "tetraploid", 2.0, ""),
    ("AB_1002", "AABB", "tetraploid", 2.0, ""),
    ("A_1001", "AA", "wild einkorn", 2.0, ""),
    ("A_1002", "AA", "domesticated einkorn", 2.0, ""),
    ("A_1003", "AA", "wild einkorn", 2.0, ""),
    ("A_1004", "AA", "urartu", 2.0, ""),
    ("A_1005", "AA", "wild einkorn", 2.0, ""),
    ("S_1001", "SS", "speltoides", 2.0, ""),
    ("S_1002", "SS", "speltoides", 2.0, ""),
    ("D_1001", "DD", "strangulata (L2)", 2.0, "L1"),
    ("D_1002", "DD", "strangulata (L2)", 2.0, "L1E"),
    ("D_1003", "DD", "strangulata (L2)", 2.0, "L2"),
    ("D_1004", "DD", "strangulata (L2)", 2.0, "L2W"),
    ("D_1005", "DD", "strangulata (L2)", 2.0, "L2W"),
    ("D_0084", "DD", "strangulata (L2)", 2.0, "L3"),
    ("D_0341", "DD", "strangulata (L2)", 2.0, "L1/L2"),
    ("D_0368", "DD", "strangulata (L2)", 2.0, "L1/L2"),
    ("D_0394", "DD", "strangulata (L2)", 2.0, "L1/L2"),
    ("D_0549", "DD", "strangulata (L2)", 2.0, "L1/L2"),
)
SPECS = (
    *BASE_SPECS,
    *((name, "AABB", "corrected AABB", 2.0, "") for name in ABD_WRONG),
    *((name, "AA", "corrected AA", 2.0, "") for name in AB_WRONG),
)

EXPECTED_FILES = {
    "A.panel.txt",
    "A.tree.txt",
    "A.ingroup.txt",
    "A.outgroup.txt",
    "B.panel.txt",
    "B.tree.txt",
    "B.ingroup.txt",
    "B.outgroup.txt",
    "D.panel.txt",
    "D.tree.txt",
    "D.ingroup.txt",
    "D.outgroup.txt",
    "Others.panel.txt",
    "all_samples.tsv",
    "excluded.tsv",
    "manifest.json",
    "SHA256SUMS",
}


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


def _write_vcf(path: Path, samples: tuple[str, ...], rows: list[tuple]) -> None:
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
        + "\t".join(samples),
    ]
    for chrom, pos, variant_id, ref, alt, genotypes in rows:
        assert len(genotypes) == len(samples)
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


def _metadata() -> tuple[dict[str, float], list[dict]]:
    coverage: dict[str, float] = {}
    records: list[dict] = []
    for name, ploidy, evolution, depth, dd_lineage in SPECS:
        coverage[name] = depth
        attributes = [
            {"attribute_name": "ploidy_classified", "value": ploidy},
            {"attribute_name": "evolution_classified", "value": evolution},
        ]
        if dd_lineage:
            attributes.append({"attribute_name": "ddLineage", "value": dd_lineage})
        records.append(
            {
                "merged_taxon": name,
                "population": "VMap3",
                "ploidy_group": ploidy,
                "source_taxa": [name],
                "bams": [name],
                "bam_count": 1,
                "germplasm": {"attribute_values": attributes},
            }
        )
    return coverage, records


def _write_metadata(case_paths: dict[str, Path]) -> None:
    coverage, records = _metadata()
    taxa_map = case_paths["taxa_map"]
    taxa_map.write_text(
        "Taxa\tCoverage-Of-All-Bams\n"
        + "".join(f"{name}\t{depth}\n" for name, depth in sorted(coverage.items())),
        encoding="utf-8",
    )
    germplasm = case_paths["germplasm"]
    germplasm.write_text(
        json.dumps({"count": len(records), "germplasms": records}, indent=2)
        + "\n",
        encoding="utf-8",
    )


def _genotypes(
    samples: tuple[str, ...], overrides: dict[str, str] | None = None
) -> list[str]:
    overrides = overrides or {}
    return [overrides.get(name, "0/0") for name in samples]


def _row(
    chrom: str,
    pos: int,
    variant_id: str,
    ref: str,
    alt: str,
    samples: tuple[str, ...],
    overrides: dict[str, str] | None = None,
) -> tuple:
    return (
        chrom,
        pos,
        variant_id,
        ref,
        alt,
        _genotypes(samples, overrides),
    )


def _write_psam(path: Path, ids: list[str]) -> None:
    rows = ["#IID\tSEX"] + [f"{name}\tNA" for name in ids]
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def _make_case(tmp_path: Path, *, run_name: str = RUN_NAME) -> dict[str, Path]:
    main_dir = tmp_path / "main"
    popdep_dir = tmp_path / "popdep"
    run_dir = tmp_path / run_name
    for directory in (main_dir, popdep_dir, run_dir):
        directory.mkdir(parents=True, exist_ok=True)
    case: dict[str, Path] = {
        "tmp": tmp_path,
        "main_dir": main_dir,
        "popdep_dir": popdep_dir,
        "run_dir": run_dir,
        "samples_dir": run_dir / "samples",
        "taxa_map": tmp_path / "taxa.tsv",
        "germplasm": tmp_path / "germplasm.json",
    }
    _write_metadata(case)

    a_rows = [
        _row(
            "1",
            100,
            "dip_mac6",
            "A",
            "C",
            A_SOURCE,
            {"A_1001": "1/1", "A_1002": "1/1", "A_1003": "1/1"},
        ),
        _row(
            "1",
            110,
            "het_mac5",
            "A",
            "C",
            A_SOURCE,
            {
                "A_1001": "0/1",
                "A_1002": "0/1",
                "A_1003": "0/1",
                "A_1004": "0/1",
                "ABD_1001": "0/1",
            },
        ),
        _row(
            "1",
            120,
            "all_het_drop",
            "A",
            "C",
            A_SOURCE,
            {name: "0/1" for name in A_PANEL},
        ),
        _row(
            "1",
            130,
            "mac4",
            "A",
            "C",
            A_SOURCE,
            {"A_1001": "1/1", "A_1002": "1/1"},
        ),
        _row(
            "1",
            140,
            "del_sym",
            "A",
            "D",
            A_SOURCE,
            {"A_1001": "1/1", "A_1002": "1/1", "A_1003": "1/1"},
        ),
        _row(
            "1",
            150,
            "ins_sym",
            "A",
            "I",
            A_SOURCE,
            {"A_1001": "1/1", "A_1002": "1/1", "A_1003": "1/1"},
        ),
        _row("1", 160, "info_stale", "A", "C", A_SOURCE),
    ]
    b_rows = [
        _row(
            "3",
            100,
            "b_pass",
            "A",
            "C",
            B_SOURCE,
            {
                "ABD_1001": "1/1",
                "ABD_1002": "1/1",
                "ABD_1003": "1/1",
            },
        ),
        _row(
            "3",
            110,
            "b_het",
            "A",
            "C",
            B_SOURCE,
            {
                "ABD_1001": "0/1",
                "ABD_1002": "0/1",
                "AB_1001": "0/1",
                "AB_1002": "0/1",
                "S_1001": "0/1",
            },
        ),
    ]
    d_rows = [_row("5", 100, "d_ref", "A", "C", D_SOURCE)]
    chr044_rows = [
        _row(
            "44",
            100,
            "o44_mac4",
            "A",
            "C",
            OTHERS_SOURCE,
            {"ABD_1001": "1/1", "ABD_1002": "1/1"},
        )
    ]
    builds = [
        ("chr001", "1", A_SOURCE, a_rows, True),
        ("chr003", "3", B_SOURCE, b_rows, False),
        ("chr005", "5", D_SOURCE, d_rows, False),
        ("chr044", "44", OTHERS_SOURCE, chr044_rows, False),
    ]
    for arm, _chrom, samples, rows, inject in builds:
        vcf = tmp_path / f"{arm}.input.vcf"
        _write_vcf(vcf, samples, rows)
        prefix = main_dir / f"{arm}.plink2"
        _run_plink(
            [
                "--vcf",
                str(vcf),
                "--chr-set",
                "95",
                "no-xy",
                "--allow-extra-chr",
                "--make-pgen",
                "--max-alleles",
                "2",
                "--out",
                str(prefix),
            ]
        )
        if inject:
            _inject_stale_info(Path(f"{prefix}.pvar"))

    source_psams = {
        "A": main_dir / "chr001.plink2.psam",
        "B": main_dir / "chr003.plink2.psam",
        "D": main_dir / "chr005.plink2.psam",
        "Others": main_dir / "chr044.plink2.psam",
    }
    for group, source in source_psams.items():
        ids = list(v1f._read_psam_ids(source))
        for arm in v1a.GROUP_ARMS[group]:
            target = main_dir / f"{arm}.plink2.psam"
            if not target.exists():
                _write_psam(target, ids)
    assert len(list(main_dir.glob("chr*.plink2.psam"))) == 45

    for arm, chrom in (("chr001", "1"), ("chr003", "3"), ("chr044", "44")):
        with gzip.open(
            popdep_dir / f"{arm}.popdep.cv_reliable.keep80.bed.gz",
            "wt",
            encoding="utf-8",
        ) as handle:
            handle.write(f"{chrom}\t80\t200\n")
    return case


def _run_driver(
    case: dict[str, Path],
    *args: str,
    run_dir: Path | None = None,
) -> subprocess.CompletedProcess[str]:
    command = [
        sys.executable,
        "-B",
        str(SCRIPT),
        "--run-dir",
        str(run_dir or case["run_dir"]),
        "--main-dir",
        str(case["main_dir"]),
        "--popdep-dir",
        str(case["popdep_dir"]),
        "--plink2",
        str(PLINK2),
        "--taxa-map",
        str(case["taxa_map"]),
        "--germplasm",
        str(case["germplasm"]),
        *args,
    ]
    env = os.environ.copy()
    env.update(
        {
            "PYTHONDONTWRITEBYTECODE": "1",
            "NUMBA_DISABLE_JIT": "1",
            "NUMBA_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }
    )
    return subprocess.run(
        command,
        cwd=case["tmp"],
        env=env,
        capture_output=True,
        text=True,
        check=False,
        timeout=300,
    )


def _json_stdout(result: subprocess.CompletedProcess[str]) -> dict:
    assert result.stdout.strip(), f"no JSON stdout; stderr={result.stderr}"
    payload = json.loads(result.stdout)
    assert isinstance(payload, dict)
    return payload


def _sha(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read_ids(path: Path) -> list[str]:
    return v1f._read_keep_ids(path)


def _read_tsv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _read_one_tsv(path: Path) -> dict[str, str]:
    rows = _read_tsv_rows(path)
    assert len(rows) == 1
    return rows[0]


def test_panels_are_psam_minus_only_the_specified_exclusions(tmp_path: Path) -> None:
    case = _make_case(tmp_path)
    result = _run_driver(case, "--prepare-samples")
    assert result.returncode == 0, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "ok"
    assert report["samples_written"] is True
    assert report["schema"] == v1a.PREPARE_SCHEMA
    assert report["sample_bundle_schema"] == v1a.SAMPLE_SCHEMA
    assert report["sample_generator"]["sha256"] == v1a.SAMPLE_GENERATOR_SHA
    assert report["reused_filter"]["sha256"] == v1a.REUSED_FILTER_SHA
    samples_dir = case["samples_dir"]
    assert {path.name for path in samples_dir.iterdir()} == EXPECTED_FILES
    assert not any(path.name.endswith(".core.txt") for path in samples_dir.iterdir())

    a_psam = list(v1f._read_psam_ids(case["main_dir"] / "chr001.plink2.psam"))
    b_psam = list(v1f._read_psam_ids(case["main_dir"] / "chr003.plink2.psam"))
    d_psam = list(v1f._read_psam_ids(case["main_dir"] / "chr005.plink2.psam"))
    o_psam = list(v1f._read_psam_ids(case["main_dir"] / "chr044.plink2.psam"))
    expected_panels = {
        "A": [name for name in a_psam if name not in EXCLUDED],
        "B": [name for name in b_psam if name not in EXCLUDED],
        "D": [name for name in d_psam if name not in EXCLUDED],
        "Others": [name for name in o_psam if name not in EXCLUDED],
    }
    assert expected_panels["A"] == list(A_PANEL)
    assert expected_panels["B"] == list(B_PANEL)
    assert expected_panels["D"] == list(D_PANEL)
    assert expected_panels["Others"] == list(OTHERS_PANEL)
    for group, expected in expected_panels.items():
        panel = list(_read_ids(samples_dir / f"{group}.panel.txt"))
        assert panel == expected
        assert panel
        assert not any(line.startswith("#") or "\t" in line for line in panel)
        assert (samples_dir / f"{group}.panel.txt").read_text().endswith("\n")
    for group in ("A", "B", "D"):
        assert (samples_dir / f"{group}.tree.txt").read_bytes() == (
            samples_dir / f"{group}.panel.txt"
        ).read_bytes()
        ingroup = set(_read_ids(samples_dir / f"{group}.ingroup.txt"))
        outgroup = set(_read_ids(samples_dir / f"{group}.outgroup.txt"))
        assert ingroup | outgroup == set(expected_panels[group])
        assert not (ingroup & outgroup)
    assert set(_read_ids(samples_dir / "A.outgroup.txt")) == set(A_OUTGROUP)
    assert set(_read_ids(samples_dir / "A.ingroup.txt")) == set(A_INGROUP)
    assert "A_1004" in _read_ids(samples_dir / "A.ingroup.txt")
    assert "A_1005" in _read_ids(samples_dir / "A.outgroup.txt")
    assert set(_read_ids(samples_dir / "B.outgroup.txt")) == set(B_OUTGROUP)
    assert set(_read_ids(samples_dir / "B.ingroup.txt")) == set(B_INGROUP)
    assert set(_read_ids(samples_dir / "D.outgroup.txt")) == set(D_OUTGROUP)
    assert set(_read_ids(samples_dir / "D.ingroup.txt")) == set(D_INGROUP)
    for known in ("D_0084", "D_1005", "D_0341", "D_0368", "D_0394", "D_0549"):
        assert known in _read_ids(samples_dir / "D.ingroup.txt")
    for name in EXCLUDED:
        for group in ("A", "B", "D", "Others"):
            assert name not in expected_panels[group]
    assert "ABD_0042" in EXCLUDED and "AB_0043" in EXCLUDED
    assert "A_1004" not in EXCLUDED and "D_1005" not in EXCLUDED

    manifest = json.loads((samples_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema"] == v1a.SAMPLE_SCHEMA
    assert manifest["run_dir"] == str(case["run_dir"])
    assert manifest["script"]["path"] == str(v1a.SAMPLE_GENERATOR_PATH)
    assert manifest["script"]["sha256"] == v1a.SAMPLE_GENERATOR_SHA
    assert manifest["inputs"]["taxa_bam_map"]["sha256"] == _sha(case["taxa_map"])
    assert manifest["inputs"]["germplasm"]["sha256"] == _sha(case["germplasm"])
    assert len(manifest["inputs"]["main_v1"]["psams"]) == 45
    assert manifest["inputs"]["main_v1"]["psam_count"] == 45

    checks = manifest["checks"]
    assert checks["all_inputs_accounted"] is True
    assert checks["psam_arm_count"] == 45
    assert checks["tree_equals_panel"] is True
    assert checks["explicit_18_present"] is True
    assert checks["explicit_18_excluded"] is True
    assert checks["explicit_18_source_libraries"] is True
    assert checks["diploids_kept_except_explicit"] is True
    assert checks["urartu_in_A_ingroup"] is True
    assert checks["outgroup_A_einkorn"] is True
    assert checks["outgroup_B_S"] is True
    assert checks["outgroup_D_pure_L1"] is True
    assert checks["psam_union_equals_others"] is True
    assert checks["psam_union_equals_annotation"] is True
    assert checks["output_duplicate_ids"] == 0
    assert checks.get("expected_counts_verified", False) is False

    counts = manifest["counts"]
    assert counts["input"] == 43
    assert counts["kept"] == 23
    assert counts["excluded_total"] == 20
    assert counts["panels"] == {"A": 11, "B": 8, "D": 14, "Others": 23}
    assert counts["trees"] == {"A": 11, "B": 8, "D": 14}
    assert counts["ingroup"] == {"A": 7, "B": 6, "D": 12}
    assert counts["outgroup"] == {"A": 4, "B": 2, "D": 2}
    assert counts["arms"] == {
        "A": {"input": 31, "excluded": 20, "kept": 11},
        "B": {"input": 28, "excluded": 20, "kept": 8},
        "D": {"input": 29, "excluded": 15, "kept": 14},
        "Others": {"input": 43, "excluded": 20, "kept": 23},
    }
    assert counts["source_libraries"] == {
        "AABBDD": {"total": 19, "kept": 4, "excluded": 15},
        "AABB": {"total": 7, "kept": 2, "excluded": 5},
        "outgroup_A": {"total": 5, "kept": 5, "excluded": 0},
        "outgroup_B": {"total": 2, "kept": 2, "excluded": 0},
        "outgroup_D": {"total": 10, "kept": 10, "excluded": 0},
    }
    assert counts["reasons"] == {
        "wrong_ploidy": 18,
        "low_depth": 1,
        "excluded_sample": 1,
    }
    assert counts["diploid"] == {"total": 22, "kept": 17, "excluded": 5}
    assert counts["dd"] == {
        "total": 10,
        "classes": {"L1": 2, "L2": 3, "L3": 1, "L1/L2": 4},
        "ingroup": 8,
        "outgroup": 2,
    }
    assert counts["urartu_in_ingroup"] == 1

    rules = manifest["selection_rules"]
    assert len(rules["wrong_ploidy"]["AABBDD_library"]) == 13
    assert len(rules["wrong_ploidy"]["AABB_library"]) == 5
    assert rules["no_reassignment"] is True
    assert "retained" in rules["diploids"].lower()
    assert "old 58run" in rules["history"].lower()
    site = manifest["site_policy_downstream"]
    assert site["mac_filter"]["minimum"] == 5
    assert site["old_info"] == "not used"
    assert site["indels"] == "removed"
    assert site["excess_heterozygosity_filter"]["F"] == 0.6
    assert site["excess_heterozygosity_filter"]["P"] == 1e-6
    assert site["extra_filters"].startswith("no additional MAF")
    fasta = manifest["fasta_policy_downstream"]
    assert fasta["min_non_N_fraction"] == 0.5
    assert fasta["missing_or_heterozygous"] == "N"
    assert fasta["tree_tips"].endswith("no core-only tip set")
    assert manifest["downstream_layout"]["pfile"]["dir"] == "v1_phylo"
    assert manifest["downstream_layout"]["fasta"]["dir"] == "fourdtv"
    assert manifest["downstream_layout"]["trees"]["dir"] == "trees"

    all_rows = _read_tsv_rows(samples_dir / "all_samples.tsv")
    assert len(all_rows) == 43
    by_name = {row["sample"]: row for row in all_rows}
    assert by_name["A_1004"]["A_role"] == "ingroup"
    assert by_name["A_1005"]["A_role"] == "outgroup"
    assert by_name["D_1005"]["D_role"] == "ingroup"
    assert by_name["ABD_0042"]["status"] == "excluded"
    assert by_name["ABD_0042"]["source_library"] == "AABBDD"
    assert by_name["AB_0043"]["source_library"] == "AABB"
    excluded_rows = _read_tsv_rows(samples_dir / "excluded.tsv")
    assert len(excluded_rows) == 20
    assert {row["sample"] for row in excluded_rows} == EXCLUDED
    assert sum(row["reason"] == "wrong_ploidy" for row in excluded_rows) == 18
    assert sum(row["reason"] == "low_depth" for row in excluded_rows) == 1
    assert sum(row["reason"] == "excluded_sample" for row in excluded_rows) == 1

    assert len(manifest["files"]) == 15
    checksum_lines = (samples_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert len(checksum_lines) == 16
    for line in checksum_lines:
        digest, name = line.split("  ", 1)
        assert _sha(samples_dir / name) == digest
    assert _sha(samples_dir / "manifest.json") == report["manifest"]["sha256"]
    assert len(report["outputs"]) == 17


def test_real_plink_counts_all_gt_het_indels_stale_info_and_diploid_mac(
    tmp_path: Path,
) -> None:
    case = _make_case(tmp_path)
    source_pvar = case["main_dir"] / "chr001.plink2.pvar"
    source_text = source_pvar.read_text(encoding="utf-8")
    assert "##INFO=<ID=AC" in source_text
    assert '##ALT=<ID=D,Description="Deletion">' in source_text
    assert '##ALT=<ID=I,Description="Insertion">' in source_text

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
        "0",
        "--memory-mb",
        "640",
    )
    assert completed.returncode == 0, completed.stderr
    run_report = _json_stdout(completed)
    assert run_report["status"] == "ok"
    assert run_report["counts"] == {"succeeded": 1, "empty": 0, "failed": 0}
    assert run_report["samples_prepared_before_execution"] is True
    result = run_report["results"][0]
    assert result["arm"] == "chr001"
    assert result["status"] == "succeeded"
    assert result["empty"] is False
    assert result["n_pass"] == 2
    assert result["n_final_variants"] == 2
    assert (case["samples_dir"] / "A.panel.txt").is_file()

    out_dir = case["run_dir"] / "v1_phylo"
    counts = _read_one_tsv(out_dir / "audit" / "chr001.filter.tsv")
    assert counts["arm"] == "chr001"
    assert counts["sub_genome"] == "A"
    assert counts["keep_source"] == "A"
    assert counts["keep_n"] == "11"
    assert counts["panel_rule_version"] == v1a.PANEL_RULE_VERSION
    assert counts["sample_panel_file"] == "A.panel.txt"
    assert counts["site_threshold_scope"] == "all_panel_samples_including_outgroups"
    assert counts["retain_all_diploids"] == "true"
    assert counts["old_58run_outputs_read"] == "false"
    assert counts["sample_bundle_schema"] == v1a.SAMPLE_SCHEMA
    assert counts["sample_generator_sha256"] == v1a.SAMPLE_GENERATOR_SHA
    assert counts["old_info_used"] == "false"
    assert counts["n_rows"] == "5"
    assert counts["n_polymorphic"] == "4"
    assert counts["n_mac"] == "3"
    assert counts["n_mac_popdep"] == "3"
    assert counts["n_pass"] == "2"
    assert counts["n_final_variants"] == "2"
    assert counts["empty"] == "false"

    success = json.loads(
        (out_dir / "audit" / "chr001.success.json").read_text(encoding="utf-8")
    )
    assert success["schema"] == v1a.SUCCESS_SCHEMA
    assert success["schema"] != v1f.SUCCESS_SCHEMA
    assert success["status"] == "success"
    assert success["params"] == v1a._new_rule_params()
    assert success["params"]["panel_rule_version"] == v1a.PANEL_RULE_VERSION
    assert success["params"]["site_threshold_scope"].startswith("all panel")
    assert success["params"]["retain_all_diploids"] is True
    assert success["params"]["old_58run_outputs_read"] is False
    assert success["params"]["reused_filter_sha256"] == v1a.REUSED_FILTER_SHA
    assert success["params"]["sample_generator_sha256"] == v1a.SAMPLE_GENERATOR_SHA
    assert success["params"] != v1f._rule_params()
    assert success["input_validation_policy"] == v1a.INPUT_VALIDATION_POLICY
    assert success["input_validation_policy"] != v1f.INPUT_VALIDATION_POLICY
    assert success["script"]["path"] == str(SCRIPT)
    assert success["script"]["sha256"] == v1a.SCRIPT_SHA
    assert success["keep"]["label"] == "A"
    assert success["keep"]["path"].endswith("/samples/A.panel.txt")
    assert success["keep"]["n"] == 11
    assert success["worker_pid"] != run_report["driver_pid"]
    assert success["inputs"]["sample_bundle"]["manifest"]["sha256"] == _sha(
        case["samples_dir"] / "manifest.json"
    )
    assert success["inputs"]["sample_bundle"]["sample_generator_sha256"] == (
        v1a.SAMPLE_GENERATOR_SHA
    )
    assert success["counts"]["n_rows"] == 5
    assert success["counts"]["n_mac"] == 3
    assert success["counts"]["n_pass"] == 2
    assert success["counts"]["n_final_variants"] == 2

    final_pvar = out_dir / "chr001.plink2.pvar"
    final_text = final_pvar.read_text(encoding="utf-8")
    assert not any(line.startswith("##INFO=") for line in final_text.splitlines())
    final_header = next(
        line for line in final_text.splitlines() if line.startswith("#CHROM")
    ).split("\t")
    assert final_header == ["#CHROM", "POS", "ID", "REF", "ALT"]
    final_ids = {
        line.split("\t")[2]
        for line in final_text.splitlines()
        if not line.startswith("#")
    }
    assert final_ids == {"dip_mac6", "het_mac5"}
    assert "del_sym" not in final_text and "ins_sym" not in final_text
    assert "all_het_drop" not in final_text and "mac4" not in final_text
    assert "info_stale" not in final_text

    final_psam = out_dir / "chr001.plink2.psam"
    final_samples = [
        line.split("\t")[0]
        for line in final_psam.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]
    assert final_samples == list(A_PANEL)
    assert set(final_samples) == set(A_PANEL)
    assert "A_1005" in final_samples

    query_prefix = tmp_path / "final.gcount"
    _run_plink(
        [
            "--pfile",
            str(out_dir / "chr001.plink2"),
            "--allow-extra-chr",
            "--geno-counts",
            "cols=chrom,pos,homref,refalt,altxy",
            "--out",
            str(query_prefix),
        ]
    )
    query = {
        row["ID"]: row for row in _read_tsv_rows(Path(f"{query_prefix}.gcount"))
    }
    assert query["dip_mac6"]["HOM_REF_CT"] == "8"
    assert query["dip_mac6"]["HET_REF_ALT_CTS"] == "0"
    assert query["dip_mac6"]["TWO_ALT_GENO_CTS"] == "3"
    assert query["het_mac5"]["HOM_REF_CT"] == "6"
    assert query["het_mac5"]["HET_REF_ALT_CTS"] == "5"
    assert query["het_mac5"]["TWO_ALT_GENO_CTS"] == "0"

    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []
    assert not any(path.name.endswith(".core.txt") for path in case["samples_dir"].iterdir())


def test_parallel_workers_resume_and_new_input_fingerprint(tmp_path: Path) -> None:
    case = _make_case(tmp_path)
    prepared = _run_driver(case, "--prepare-samples")
    assert prepared.returncode == 0, prepared.stderr

    preflight = _run_driver(
        case,
        "--preflight-only",
        "--arms",
        "chr001,chr003,chr044",
        "--jobs",
        "4",
        "--threads",
        "2",
        "--memory-mb",
        "8000",
    )
    assert preflight.returncode == 0, preflight.stderr
    pre_report = _json_stdout(preflight)
    assert pre_report["status"] == "ok"
    assert pre_report["target_arms"] == ["chr001", "chr003", "chr044"]
    assert pre_report["arms_to_process"] == ["chr001", "chr003", "chr044"]
    assert pre_report["settings"]["jobs"] == 4
    assert pre_report["settings"]["threads"] == 2
    assert pre_report["params"] == v1a._new_rule_params()
    assert pre_report["schema"] == v1a.PREFLIGHT_SCHEMA
    assert pre_report["sample_bundle"]["schema"] == v1a.SAMPLE_SCHEMA
    assert pre_report["sample_bundle"]["source_psam_count"] == 45
    assert pre_report["sample_bundle"]["checks"]["psam_arm_count"] == 45
    assert not (case["run_dir"] / "v1_phylo").exists()

    completed = _run_driver(
        case,
        "--execute",
        "--arms",
        "chr001,chr003,chr044",
        "--jobs",
        "2",
        "--threads",
        "1",
        "--nice",
        "0",
        "--memory-mb",
        "640",
    )
    assert completed.returncode == 0, completed.stderr
    run_report = _json_stdout(completed)
    assert run_report["status"] == "ok"
    assert run_report["processed"] == ["chr001", "chr003", "chr044"]
    assert run_report["counts"] == {"succeeded": 2, "empty": 1, "failed": 0}
    events = [
        line
        for line in completed.stderr.splitlines()
        if line.startswith("[v1_phylo_all_filter] start ")
        or line.startswith("[v1_phylo_all_filter] done ")
    ]
    assert events[:2] == [
        "[v1_phylo_all_filter] start chr001",
        "[v1_phylo_all_filter] start chr003",
    ], completed.stderr
    assert events[2].startswith("[v1_phylo_all_filter] done ")
    assert len([line for line in events if " start " in line]) == 3
    assert len([line for line in events if " done " in line]) == 3

    out_dir = case["run_dir"] / "v1_phylo"
    success_arms = ("chr001", "chr003", "chr044")
    markers = {
        arm: json.loads(
            (out_dir / "audit" / f"{arm}.success.json").read_text(encoding="utf-8")
        )
        for arm in success_arms
    }
    assert {marker["schema"] for marker in markers.values()} == {v1a.SUCCESS_SCHEMA}
    assert len({marker["worker_pid"] for marker in markers.values()}) == 3
    assert markers["chr001"]["empty"] is False
    assert markers["chr003"]["empty"] is False
    assert markers["chr044"]["empty"] is True
    assert markers["chr044"]["status"] == "success"
    assert markers["chr044"]["counts"]["n_pass"] == 0
    assert markers["chr044"]["outputs"] == {}
    assert not (out_dir / "chr044.plink2.pgen").exists()
    assert not (out_dir / "chr044.plink2.pvar").exists()
    assert not (out_dir / "chr044.plink2.psam").exists()
    assert markers["chr003"]["keep"]["label"] == "B"
    assert markers["chr044"]["keep"]["label"] == "Others"
    assert not any(path.name.endswith(".core.txt") for path in case["samples_dir"].iterdir())
    assert list((case["run_dir"] / "v1_phylo_work").iterdir()) == []

    snapshot = {
        str(path): _sha(path)
        for path in sorted(case["run_dir"].rglob("*"))
        if path.is_file()
    }
    resume_preflight = _run_driver(
        case,
        "--preflight-only",
        "--arms",
        "chr001,chr003,chr044",
        "--only-incomplete",
        "--jobs",
        "4",
        "--threads",
        "2",
    )
    assert resume_preflight.returncode == 0, resume_preflight.stderr
    resume_pre = _json_stdout(resume_preflight)
    assert resume_pre["status"] == "ok"
    assert resume_pre["skipped_complete_arms"] == ["chr001", "chr003", "chr044"]
    assert resume_pre["arms_to_process"] == []
    assert resume_pre["skip_validation"]["enabled"] is True
    assert resume_pre["skip_validation"]["validated_complete_arms"] == [
        "chr001",
        "chr003",
        "chr044",
    ]
    assert resume_pre["skip_validation"]["large_input_hash_policy"] == (
        v1a.INPUT_VALIDATION_POLICY
    )
    assert {
        str(path): _sha(path)
        for path in sorted(case["run_dir"].rglob("*"))
        if path.is_file()
    } == snapshot

    resume = _run_driver(
        case,
        "--execute",
        "--arms",
        "chr001,chr003,chr044",
        "--only-incomplete",
        "--jobs",
        "4",
        "--threads",
        "2",
        "--nice",
        "0",
    )
    assert resume.returncode == 0, resume.stderr
    resume_report = _json_stdout(resume)
    assert resume_report["status"] == "ok"
    assert resume_report["processed"] == []
    assert resume_report["skipped_complete_arms"] == [
        "chr001",
        "chr003",
        "chr044",
    ]
    assert resume_report["counts"] == {"succeeded": 0, "empty": 0, "failed": 0}
    assert {
        str(path): _sha(path)
        for path in sorted(case["run_dir"].rglob("*"))
        if path.is_file()
    } == snapshot

    source_psam = case["main_dir"] / "chr001.plink2.psam"
    stat = source_psam.stat()
    os.utime(
        source_psam,
        ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000),
    )
    tampered = _run_driver(
        case,
        "--preflight-only",
        "--arms",
        "chr001,chr003,chr044",
        "--only-incomplete",
        "--jobs",
        "4",
        "--threads",
        "2",
    )
    assert tampered.returncode == 2, tampered.stderr
    tampered_report = _json_stdout(tampered)
    assert tampered_report["status"] == "blocked"
    assert any(
        issue["code"] == "marker_inputs_mismatch"
        for issue in tampered_report["issues"]
    )
    assert {
        str(path): _sha(path)
        for path in sorted(case["run_dir"].rglob("*"))
        if path.is_file()
    } == snapshot


def test_preflight_missing_samples_is_read_only_and_old_58run_is_rejected(
    tmp_path: Path,
) -> None:
    case = _make_case(tmp_path)
    result = _run_driver(
        case,
        "--preflight-only",
        "--arms",
        "chr001,chr044",
        "--jobs",
        "1",
        "--threads",
        "2",
    )
    assert result.returncode == 2, result.stderr
    report = _json_stdout(result)
    assert report["status"] == "blocked"
    assert report["schema"] == v1a.PREFLIGHT_SCHEMA
    assert report["old_58run_outputs_read"] is False
    assert report["sample_plan_error"] is None
    assert report["sample_bundle"]["schema"] == v1a.SAMPLE_SCHEMA
    assert report["sample_bundle"]["source_psam_count"] == 45
    assert report["sample_bundle"]["counts"]["panels"] == {
        "A": 11,
        "B": 8,
        "D": 14,
        "Others": 23,
    }
    assert report["sample_bundle"]["counts"]["kept"] == 23
    assert report["sample_bundle"]["checks"]["psam_arm_count"] == 45
    assert any(
        issue["code"] == "sample_bundle_dir_missing"
        for issue in report["issues"]
    )
    assert not case["samples_dir"].exists()
    assert not (case["run_dir"] / "v1_phylo").exists()

    old_run = tmp_path / "58run_v1_phylo"
    old_run.mkdir()
    refused = _run_driver(
        case,
        "--preflight-only",
        "--arms",
        "chr001",
        run_dir=old_run,
    )
    assert refused.returncode == 2
    assert refused.stdout.strip() == ""
    assert "NNrun_v1_phylo_all" in refused.stderr
    assert list(old_run.iterdir()) == []


def test_prepare_refuses_partial_bundle_without_overwriting(tmp_path: Path) -> None:
    case = _make_case(tmp_path)
    samples_dir = case["samples_dir"]
    samples_dir.mkdir()
    existing = samples_dir / "A.panel.txt"
    existing.write_text("partial-existing-content\n", encoding="utf-8")
    before = existing.read_bytes()

    result = _run_driver(case, "--prepare-samples")
    assert result.returncode == 2
    assert "partial or differs" in result.stderr or "refusing to overwrite" in result.stderr
    assert existing.read_bytes() == before
    assert not (samples_dir / "manifest.json").exists()
    assert not (samples_dir / "SHA256SUMS").exists()
    assert not (samples_dir / "all_samples.tsv").exists()
    assert not (case["run_dir"] / "v1_phylo").exists()
