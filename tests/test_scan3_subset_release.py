"""Release keep list: VMap3 ABD_/AB_/D_ with L2-only D, plus HZAU and Watkins."""

import pandas as pd

from genetics.genomics.sample.scan3_subset import (
    build_listed_keep_tables,
    build_release_keep_table,
    release_signature,
)


def _curation() -> dict[str, set[str]]:
    return {
        "ABD_0001": {"VMap3"},
        "ABD_0002": {"VMap3"},
        "AB_0001": {"VMap3"},
        "D_0001": {"VMap3"},
        "D_0002": {"VMap3"},
        "D_0003": {"VMap3"},
        "A_0001": {"VMap3"},
        "S_0001": {"VMap3"},
        "Du001": {"VMap3"},
        "P0001": {"WAP"},
        "JZ001": {"HZAU"},
        "CRR1": {"Watkins"},
    }


def _lineage() -> dict[str, str]:
    return {"D_0001": "L1", "D_0002": "L2", "D_0003": "L3"}


def _row(merged: str, *members: str) -> dict:
    return {"merged_taxon": merged, "sources": list(members)}


def test_release_signature_keeps_prefixes_and_drops_non_l2():
    curation = _curation()
    lineage = _lineage()
    assert release_signature(["ABD_0001"], curation, lineage) == {"VMap3"}
    assert release_signature(["AB_0001"], curation, lineage) == {"VMap3"}
    assert release_signature(["D_0002"], curation, lineage) == {"VMap3"}
    assert release_signature(["D_0001"], curation, lineage) is None
    assert release_signature(["D_0003"], curation, lineage) is None
    assert release_signature(["A_0001"], curation, lineage) is None
    assert release_signature(["S_0001"], curation, lineage) is None
    assert release_signature(["Du001"], curation, lineage) is None
    assert release_signature(["ABD_0001", "D_0001"], curation, lineage) is None
    assert release_signature(["JZ001"], curation, lineage) == {"HZAU"}
    assert release_signature(["CRR1"], curation, lineage) == {"Watkins"}
    assert release_signature(["ABD_0002", "P0001"], curation, lineage) == {"VMap3", "WAP"}


def test_release_table_renames_wap_duplicate():
    frame = pd.DataFrame(
        [
            _row("ABD_0002_P0001", "ABD_0002", "P0001"),
            _row("D_0002", "D_0002"),
            _row("JZ001", "JZ001"),
            _row("SAMC1", "CRR1"),
            _row("A_0001", "A_0001"),
        ]
    )
    table = build_release_keep_table(frame, _curation(), _lineage())
    reported = dict(zip(table["merged_taxon"], table["reported_name"]))
    assert reported["ABD_0002_P0001"] == "ABD_0002_merged"
    assert reported["D_0002"] == "D_0002"
    assert reported["JZ001"] == "JZ001"
    assert reported["SAMC1"] == "SAMC1"
    assert "A_0001" not in reported
    assert len(table) == 4


def test_listed_keep_uses_reported_names(tmp_path):
    name_map = tmp_path / "maps"
    name_map.mkdir()
    (name_map / "keep.A.tsv").write_text(
        "ABD_0001\tABD_0001\nABD_0002_P0001\tABD_0002_merged\nAB_0001\tAB_0001\n"
    )
    (name_map / "keep.D.tsv").write_text("D_0002\tD_0002\nABD_0001\tABD_0001\n")
    sample_list = tmp_path / "list.tsv"
    sample_list.write_text("merged_taxon\nABD_0002_P0001\nD_0002\n")
    tables = build_listed_keep_tables(name_map, sample_list, sub_genomes=("A", "D"))
    assert tables["A"]["merged_taxon"].tolist() == ["ABD_0002_merged"]
    assert tables["A"]["reported_name"].tolist() == ["ABD_0002_merged"]
    assert tables["D"]["merged_taxon"].tolist() == ["D_0002"]
