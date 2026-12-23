"""Unit tests for v1_phylo_all subset sample selection."""

from __future__ import annotations

from genetics.genomics.sample.phylo_subset import (
    classify_v1_phylo_sample,
    select_subset_samples,
)


def _mock_index() -> dict[str, dict]:
    return {
        "ABD_0001": {"merged_taxon": "ABD_0001", "ploidy_group": "AABBDD"},
        "AB_0001": {"merged_taxon": "AB_0001", "ploidy_group": "AABB"},
        "DE001": {"merged_taxon": "DE001", "ploidy_group": "AABB"},
        "Du001": {"merged_taxon": "Du001", "ploidy_group": "AABB"},
        "WE001": {"merged_taxon": "WE001", "ploidy_group": "AABB"},
        "D_0001": {
            "merged_taxon": "D_0001",
            "ploidy_group": "DD",
            "germplasm": {"attribute_values": [{"attribute_name": "ddLineage", "value": "L2E"}]},
        },
        "D_0084": {
            "merged_taxon": "D_0084",
            "ploidy_group": "DD",
            "germplasm": {"attribute_values": [{"attribute_name": "ddLineage", "value": "L3"}]},
        },
        "D_0341": {
            "merged_taxon": "D_0341",
            "ploidy_group": "DD",
            "germplasm": {"attribute_values": [{"attribute_name": "ddLineage", "value": "L1/L2"}]},
        },
        "D_0999": {
            "merged_taxon": "D_0999",
            "ploidy_group": "DD",
            "germplasm": {"attribute_values": [{"attribute_name": "ddLineage", "value": "L1"}]},
        },
        "A_0001": {"merged_taxon": "A_0001", "ploidy_group": "AA"},
        "S_0001": {"merged_taxon": "S_0001", "ploidy_group": "SS"},
    }


def test_classify_v1_phylo_sample() -> None:
    idx = _mock_index()
    assert classify_v1_phylo_sample("ABD_0001", idx.get("ABD_0001")) == "hexaploid"
    assert classify_v1_phylo_sample("wj_1A", None) == "hexaploid"
    assert classify_v1_phylo_sample("AB_0001", idx.get("AB_0001")) == "tetraploid"
    assert classify_v1_phylo_sample("DE001", idx.get("DE001")) == "tetraploid"
    assert classify_v1_phylo_sample("Du001", idx.get("Du001")) == "tetraploid"
    assert classify_v1_phylo_sample("WE001", idx.get("WE001")) == "tetraploid"
    assert classify_v1_phylo_sample("D_0001", idx.get("D_0001")) == "strangulata_L23"
    assert classify_v1_phylo_sample("D_0084", idx.get("D_0084")) == "strangulata_L23"
    assert classify_v1_phylo_sample("D_0341", idx.get("D_0341")) is None
    assert classify_v1_phylo_sample("D_0999", idx.get("D_0999")) is None
    assert classify_v1_phylo_sample("A_0001", idx.get("A_0001")) is None
    assert classify_v1_phylo_sample("S_0001", idx.get("S_0001")) is None


def test_select_subset_samples() -> None:
    idx = _mock_index()
    psam_ids = [
        "ABD_0001", "wj_1A", "AB_0001", "DE001", "Du001", "WE001",
        "D_0001", "D_0084", "D_0341", "D_0999", "A_0001", "S_0001",
    ]
    cross_kept, cross_counts = select_subset_samples(psam_ids, idx, "v1_1_cross")
    assert cross_kept == [
        "ABD_0001", "wj_1A", "AB_0001", "DE001", "Du001", "WE001", "D_0001", "D_0084"
    ]
    assert cross_counts["hexaploid"] == 2
    assert cross_counts["tetraploid"] == 4
    assert cross_counts["strangulata_L23"] == 2
    assert cross_counts["excluded"] == 4

    hex_kept, hex_counts = select_subset_samples(psam_ids, idx, "v1_2_hex")
    assert hex_kept == ["ABD_0001", "wj_1A"]
    assert hex_counts["hexaploid"] == 2
    assert hex_counts["excluded"] == 10
