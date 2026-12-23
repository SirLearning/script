"""Merged-sample coverage vs sample missing-rate scatter."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.germplasm.sample.process import load_df_from_tbm, load_df_from_tbm_ragged
from genetics.germplasm.sample.study_anno import (
    STUDY_DETAIL_ORDER,
    STUDY_FAMILY_ORDER,
    annotate_with_studies,
    load_germplasm_study_table,
)
from genetics.genomics.sample.cov import coverage_vs_missing_scatter
from genetics.genomics.sample.cov import _subgenome_status


def _write_merged_tbm(path: Path) -> None:
    """Four-sample merged map; some rows list several member BAMs (ragged rows)."""
    path.write_text(
        "Taxa\tCoverage-Of-All-Bams\tBams(A list of bams of the taxon, seperated by the delimiter of Tab)\n"
        "M1\t12.5\t/a/M1a.bam\t/a/M1b.bam\n"
        "M2\t3.0\t/a/M2.bam\n"
        "M3\t6.0\t/a/M3.bam\t/a/M3b.bam\ta/M3c.bam\n"
        "M4\t1.5\t/a/M4.bam\n",
        encoding="utf-8",
    )


def test_ragged_tbm_loader_sums_members(tmp_path: Path):
    tbm = tmp_path / "final.ALL.taxaBamMap.txt"
    _write_merged_tbm(tbm)
    df = load_df_from_tbm(str(tbm))
    assert df["Sample"].tolist() == ["M1", "M2", "M3", "M4"]
    assert np.allclose(df["Coverage"].to_numpy(), [12.5, 3.0, 6.0, 1.5])
    assert [len(b) for b in df["Bam_Path"]] == [2, 1, 3, 1]

    ragged = load_df_from_tbm_ragged(str(tbm))
    assert ragged["Sample"].tolist() == df["Sample"].tolist()
    assert np.allclose(ragged["Coverage"].to_numpy(), df["Coverage"].to_numpy())


def _write_smiss(path: Path, samples: list[str], f_miss: list[float]) -> None:
    lines = ["#IID\tMISSING_CT\tOBS_CT\tF_MISS"]
    for sample, frac in zip(samples, f_miss):
        lines.append(f"{sample}\t{int(round(frac * 100))}\t100\t{frac:.6g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_coverage_vs_missing_scatter_writes_tables_and_plots(tmp_path: Path):
    n = 20
    samples = [f"S{i:02d}" for i in range(n)]
    coverage = np.linspace(1.0, 20.0, n)
    f_miss = np.linspace(0.95, 0.02, n)

    tbm = tmp_path / "final.ALL.taxaBamMap.txt"
    tbm_lines = [
        "Taxa\tCoverage-Of-All-Bams\tBams(A list of bams of the taxon, seperated by the delimiter of Tab)"
    ]
    for i, (sample, cov) in enumerate(zip(samples, coverage)):
        # Every other row is a two-member merged sample.
        bams = f"/a/{sample}a.bam\t/a/{sample}b.bam" if i % 2 == 0 else f"/a/{sample}.bam"
        tbm_lines.append(f"{sample}\t{cov:.4f}\t{bams}")
    tbm.write_text("\n".join(tbm_lines) + "\n", encoding="utf-8")

    smiss = tmp_path / "A.info.smiss"
    _write_smiss(smiss, samples, list(f_miss))
    group = tmp_path / "sample_group.txt"
    group.write_text("\n".join(f"{s} ABD" for s in samples) + "\n", encoding="utf-8")

    prefix = str(tmp_path / "A.sample.covmiss")
    merged = coverage_vs_missing_scatter(
        str(tbm),
        str(smiss),
        prefix,
        group_file=str(group),
        high_miss_thresholds=(0.5, 0.8),
    )

    assert merged is not None and len(merged) == n
    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    assert info["Sample"].tolist() == samples
    assert np.allclose(info["Coverage"].to_numpy(), coverage, rtol=1e-4)
    assert set(info["Group"]) == {"ABD"}

    th = pd.read_csv(f"{prefix}.th.tsv", sep="\t").iloc[0]
    assert int(th["n_samples"]) == n
    assert int(th["n_F_MISS_gt_0.5"]) == int((f_miss > 0.5).sum())
    assert int(th["n_F_MISS_gt_0.8"]) == int((f_miss > 0.8).sum())
    assert float(th["pearson_r_coverage_F_MISS"]) < -0.99

    high = pd.read_csv(f"{prefix}.high_miss.info.tsv", sep="\t")
    assert high["Sample"].tolist() == [s for s, f in zip(samples, f_miss) if f > 0.5]
    assert bool(high["gt_0.5"].all()) is True

    assert (tmp_path / "A.sample.covmiss.reg_vs_miss.png").exists()
    assert (tmp_path / "A.sample.covmiss.reg_vs_miss.logdepth.png").exists()


def _write_study_json(path: Path, records: list[dict]) -> None:
    payload = {
        "count": len(records),
        "attribute": "evolution_classified",
        "germplasms": records,
    }
    path.write_text(json.dumps(payload), encoding="utf-8")


def _study(code: str, kind: str) -> dict:
    return {
        "study_id": f"id-{code}",
        "study_name": f"{code} ({kind})",
        "study_code": code,
        "study_type": kind,
    }


def _record(sample: str, studies: list[dict], evolution: str = "Cultivar (CL)") -> dict:
    return {
        "merged_taxon": sample,
        "ploidy_group": "AABBDD",
        "population": "VMap3",
        "bam_count": 1,
        "studies": studies,
        "germplasm": {
            "attribute_values": [
                {"attribute_name": "evolution_classified", "value": evolution}
            ]
        },
    }


def test_study_table_assigns_families_and_vmap3_detail(tmp_path: Path):
    study_json = tmp_path / "anno.json"
    _write_study_json(
        study_json,
        [
            _record("S_VMAP3", [_study("VMap3", "omics"), _study("VMap_overall", "omics")]),
            _record(
                "S_HENU",
                [_study("VMap3", "omics"), _study("VMap3_HENU", "omics")],
            ),
            _record(
                "S_MULTI",
                [
                    _study("VMap3", "omics"),
                    _study("VMap3_HENU", "omics"),
                    _study("VMap3_JIC", "omics"),
                ],
            ),
            _record("S_WAP", [_study("WAP_PQ", "phenotype")]),
            _record(
                "S_WAP3",
                [_study("VMap3", "omics"), _study("WAP_PQ", "phenotype")],
            ),
            _record("S_WAT", [_study("Watkins_CRA012590", "omics")]),
            _record("S_IPK", [_study("IPK", "omics")]),
            _record("S_HZAU", [_study("VMap4_HZAU_JZ", "omics")]),
            _record("S_SHW", [_study("WAP_SHW_12", "omics"), _study("WAP_add", "phenotype")]),
            _record("S_VMAP1", [_study("VMap3", "omics"), _study("VMap1_Jiao", "omics")]),
        ],
    )

    table = load_germplasm_study_table(study_json).set_index("Sample")
    assert table.loc["S_VMAP3", "Study"] == "VMap3"
    # The VMap_overall umbrella never becomes the family.
    assert table.loc["S_VMAP3", "Study_detail"] == "VMap3 (unspecified)"
    assert table.loc["S_HENU", "Study_detail"] == "VMap3_HENU"
    assert table.loc["S_MULTI", "Study_detail"] == "VMap3 (multi-institution)"
    assert table.loc["S_WAP", "Study"] == "WAP_PQ"
    assert table.loc["S_WAP", "Study_types"] == "phenotype"
    assert table.loc["S_WAP3", "Study"] == "VMap3"
    assert table.loc["S_WAT", "Study"] == "Watkins"
    assert table.loc["S_IPK", "Study"] == "IPK"
    assert table.loc["S_HZAU", "Study"] == "VMap4_HZAU"
    assert table.loc["S_SHW", "Study"] == "WAP_SHW"
    assert table.loc["S_VMAP1", "Study_detail"] == "VMap1_Jiao"
    assert table.loc["S_VMAP3", "Evolution_class"] == "Cultivar (CL)"

    # Every produced label must be in the colour order used by the plots.
    assert set(table["Study"]) <= set(STUDY_FAMILY_ORDER)
    assert set(table["Study_detail"]) <= set(STUDY_DETAIL_ORDER)


def test_study_annotation_marks_unmatched_samples(tmp_path: Path):
    study_json = tmp_path / "anno.json"
    _write_study_json(study_json, [_record("S1", [_study("IPK", "omics")])])
    table = load_germplasm_study_table(study_json)

    df = pd.DataFrame({"Sample": ["S1", "S2"], "Coverage": [5.0, 3.0], "F_MISS": [0.1, 0.2]})
    merged = annotate_with_studies(df, table)
    assert merged["Study"].tolist() == ["IPK", "no study"]
    assert merged["Study_detail"].tolist() == ["IPK", "no study"]


def test_coverage_scatter_colors_by_study(tmp_path: Path):
    n = 20
    samples = [f"S{i:02d}" for i in range(n)]
    coverage = np.linspace(1.0, 20.0, n)
    f_miss = np.linspace(0.9, 0.05, n)

    tbm = tmp_path / "final.ALL.taxaBamMap.txt"
    lines = ["Taxa\tCoverage-Of-All-Bams\tBams"]
    for sample, cov in zip(samples, coverage):
        lines.append(f"{sample}\t{cov:.4f}\t/a/{sample}.bam")
    tbm.write_text("\n".join(lines) + "\n", encoding="utf-8")

    smiss = tmp_path / "A.info.smiss"
    _write_smiss(smiss, samples, list(f_miss))

    study_json = tmp_path / "anno.json"
    _write_study_json(
        study_json,
        [_record(sample, [_study("IPK" if i % 2 else "Watkins_CRA012590", "omics")])
         for i, sample in enumerate(samples)],
    )

    prefix = str(tmp_path / "A.sample.covmiss")
    merged = coverage_vs_missing_scatter(
        str(tbm),
        str(smiss),
        prefix,
        study_json=str(study_json),
    )
    assert merged is not None
    assert set(merged["Study"]) == {"IPK", "Watkins"}
    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    assert {"Study", "Study_detail", "Population", "Studies_all"} <= set(info.columns)
    assert (tmp_path / "A.sample.covmiss.reg_vs_miss.logdepth.png").exists()
    assert (tmp_path / "A.sample.covmiss.by_study_detail.logdepth.png").exists()

    summary = pd.read_csv(f"{prefix}.by_study.info.tsv", sep="\t")
    assert set(summary["Level"]) == {"Study", "Study_detail"}
    study_rows = summary[summary["Level"] == "Study"]
    assert set(study_rows["Label"]) == {"IPK", "Watkins"}
    assert int(study_rows["n_samples"].sum()) == n


def test_subgenome_status_uses_corrected_ploidy():
    # AA carries A only, AABB A+B, AABBDD A+B+D, DD D only.
    assert _subgenome_status("AA", "A") == "present"
    assert _subgenome_status("AA", "B") == "absent_by_ploidy"
    assert _subgenome_status("AA", "D") == "absent_by_ploidy"
    assert _subgenome_status("AABB", "B") == "present"
    assert _subgenome_status("AABB", "D") == "absent_by_ploidy"
    assert _subgenome_status("AABBDD", "D") == "present"
    assert _subgenome_status("DD", "A") == "absent_by_ploidy"
    assert _subgenome_status("DD", "D") == "present"
    # Unplaced contigs and unknown ploidy are not judged.
    assert _subgenome_status("AABBDD", "Others") == "not_applicable"
    assert _subgenome_status("", "A") == "unknown_ploidy"


def test_coverage_scatter_flags_ploidy_absent(tmp_path: Path):
    n = 20
    samples = [f"S{i:02d}" for i in range(n)]
    coverage = np.linspace(2.0, 20.0, n)
    f_miss = np.linspace(0.9, 0.05, n)

    tbm = tmp_path / "final.ALL.taxaBamMap.txt"
    lines = ["Taxa\tCoverage-Of-All-Bams\tBams"]
    for sample, cov in zip(samples, coverage):
        lines.append(f"{sample}\t{cov:.4f}\t/a/{sample}.bam")
    tbm.write_text("\n".join(lines) + "\n", encoding="utf-8")

    smiss = tmp_path / "D.info.smiss"
    _write_smiss(smiss, samples, list(f_miss))

    # Half the samples are corrected AABB, so they must be flagged on the D panel.
    study_json = tmp_path / "anno.json"
    records = []
    for i, sample in enumerate(samples):
        rec = _record(sample, [_study("VMap3", "omics")])
        rec["ploidy_group"] = "AABB" if i % 2 == 0 else "AABBDD"
        records.append(rec)
    _write_study_json(study_json, records)

    prefix = str(tmp_path / "D.sample.covmiss")
    merged = coverage_vs_missing_scatter(
        str(tbm),
        str(smiss),
        prefix,
        study_json=str(study_json),
        subgenome="D",
    )
    assert merged is not None
    assert set(merged["Subgenome_status"]) == {"present", "absent_by_ploidy"}
    assert int((merged["Subgenome_status"] == "absent_by_ploidy").sum()) == n // 2

    th = pd.read_csv(f"{prefix}.th.tsv", sep="\t").iloc[0]
    assert int(th["n_absent_by_ploidy"]) == n // 2
    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    assert "Subgenome_status" in info.columns
    assert (tmp_path / "D.sample.covmiss.ploidy_absent.logdepth.png").exists()
