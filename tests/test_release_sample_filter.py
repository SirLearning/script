"""Release sample filter: depth, explicit exclusion and cohort classes."""

from pathlib import Path

import pandas as pd
import pytest

from genetics.genomics.sample.release_sample_filter import (
    build_sample_filter_tables,
    classify_source,
    ploidy_class_ids,
    summarize_sample_filter,
    write_sample_filter_outputs,
)

LINEAGE = {"D_0001": "L2E", "D_0002": "L1/L2", "D_0003": "L3"}


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("ABD_0001", ("VMap3", "hexaploid")),
        ("AB_0001", ("VMap3", "tetraploid")),
        ("A_0001", ("VMap3", "urartu")),
        ("IDE017A", ("VMap3", "hexaploid")),
        ("DE048A", ("VMap3", "tetraploid")),
        ("wj_1A", ("VMap3", "hexaploid")),
        ("CRR875549", ("Watkins", "hexaploid")),
        ("SAMEA10944401", ("IPK", "hexaploid")),
        ("JZ159", ("HZAU", "hexaploid")),
        ("P0361", ("WAP", "hexaploid")),
        ("D_0001", ("VMap3", "strangulata")),
        ("D_0002", ("VMap3", "tauschii_other")),
        ("D_0003", ("VMap3", "tauschii_other")),
        ("D_9999", ("VMap3", "tauschii_other")),
    ],
)
def test_classify_source(name, expected):
    assert classify_source(name, LINEAGE) == expected


def test_classify_source_rejects_unknown_prefix():
    with pytest.raises(Exception, match="no cohort prefix"):
        classify_source("XYZ_1", LINEAGE)


def _write_maps(root: Path, sub_genome: str, rows: list[tuple[str, float, list[str]]]) -> None:
    merge = ["#merged_taxon\tcoverage\tsource_taxa"]
    bam = ["Taxa\tCoverage-Of-All-Bams\tBams"]
    for merged, depth, sources in rows:
        merge.append("\t".join([merged, "."] + sources))
        bam.append(f"{merged}\t{depth}\t/bam/{merged}.bam")
    (root / f"final.{sub_genome}.taxaMergeMap.txt").write_text("\n".join(merge) + "\n", encoding="utf-8")
    (root / f"final.{sub_genome}.taxaBamMap.txt").write_text("\n".join(bam) + "\n", encoding="utf-8")


def test_sample_filter_tables_and_keep_files(tmp_path: Path):
    taxonomy = tmp_path / "taxonomy.tsv"
    taxonomy.write_text(
        "d_token\tdd_lineage\n" + "".join(f"{k}\t{v}\n" for k, v in LINEAGE.items()),
        encoding="utf-8",
    )
    rows = [
        ("ABD_0451_P0361", 30.0, ["ABD_0451", "P0361"]),
        ("CS_mp_2018_8X", 8.0, ["CS_mp_2018_8X"]),
        ("P0002", 0.8, ["P0002"]),
        ("A_0004", 10.0, ["A_0004"]),
        ("AB_0043", 5.0, ["AB_0043"]),
        ("D_0001", 5.0, ["D_0001"]),
        ("D_0002", 5.0, ["D_0002"]),
    ]
    _write_maps(tmp_path, "A", rows)
    _write_maps(tmp_path, "ALL", rows)

    tables = build_sample_filter_tables(tmp_path, taxonomy, sub_genomes=("A", "ALL"))
    assert set(tables) == {"A", "Others"}
    table = tables["A"].set_index("merged_taxon")
    assert table.loc["ABD_0451_P0361", "cohorts"] == "VMap3|WAP"
    assert table.loc["CS_mp_2018_8X", "drop_reason"] == "excluded_sample"
    assert table.loc["P0002", "drop_reason"] == "low_depth"
    assert table.loc["A_0004", "drop_reason"] == "cohort"
    assert table.loc["D_0002", "drop_reason"] == "cohort"
    assert table.loc[["ABD_0451_P0361", "AB_0043", "D_0001"], "keep"].all()

    steps = summarize_sample_filter(tables)
    a_steps = steps[steps["sub_genome"] == "A"].set_index("step")
    assert a_steps["n_remaining"].tolist() == [7, 6, 5, 3]

    out = tmp_path / "out"
    write_sample_filter_outputs(tables, out)
    keep = (out / "A.keep").read_text(encoding="utf-8").split()
    assert keep == ["#IID", "ABD_0451_P0361", "AB_0043", "D_0001"]
    assert (out / "Others.keep").exists()
    composition = pd.read_csv(out / "all.sample_filter.kept_composition.tsv", sep="\t")
    assert int(composition["n_samples"].sum()) == 6


def test_ploidy_class_ids_keeps_panel_hexaploids():
    table = pd.DataFrame(
        {
            "merged_taxon": ["H1", "T1", "H2", "H3"],
            "ploidy_class": ["hexaploid", "tetraploid", "hexaploid", "hexaploid"],
        }
    )
    assert ploidy_class_ids(table, "hexaploid", {"H1", "T1", "H2"}) == ["H1", "H2"]


def test_ploidy_class_ids_rejects_empty_panel():
    table = pd.DataFrame({"merged_taxon": ["T1"], "ploidy_class": ["tetraploid"]})
    with pytest.raises(ValueError, match="hexaploid"):
        ploidy_class_ids(table, "hexaploid", {"T1"})


def test_mixed_ploidy_column_fails(tmp_path: Path):
    taxonomy = tmp_path / "taxonomy.tsv"
    taxonomy.write_text("d_token\tdd_lineage\n", encoding="utf-8")
    _write_maps(tmp_path, "A", [("ABD_1_A_2", 5.0, ["ABD_1", "A_2"])])
    with pytest.raises(Exception, match="mixes ploidy"):
        build_sample_filter_tables(tmp_path, taxonomy, sub_genomes=("A",))
