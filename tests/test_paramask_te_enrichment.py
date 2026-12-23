"""ParaMask multicopy TE enrichment: bed loading and 2x2 table logic."""

from pathlib import Path

import numpy as np

from genetics.genomics.variant.paramask_te_enrichment import (
    _enrichment_row,
    load_paramask_multicopy,
    multicopy_linear_index,
    multicopy_te_bp,
)


def _write_bed(path: Path) -> Path:
    path.write_text(
        "\n".join(
            [
                "Chromosome\tStart\tEnd\ttype:0-single-copy;1-multi-copy\tnSNPs\tCluster",
                "2\t1\t100\t0\t10\t0",
                "2\t101\t200\t1\t2\t1",
                "2\t201\t300\t0\t5\t0",
                "2\t301\t400\t1\t3\t2",
                "",
            ]
        )
    )
    return path


def test_load_keeps_only_multicopy_rows(tmp_path):
    bed = _write_bed(tmp_path / "chr002_EMresults.finalClass.bed")
    table = load_paramask_multicopy([bed])
    assert table["start"].tolist() == [101, 301]
    assert table["end"].tolist() == [200, 400]
    assert table["contig"].unique().tolist() == ["2"]


def test_contig_coordinates_become_linear_chr1a(tmp_path):
    bed = _write_bed(tmp_path / "chr002_EMresults.finalClass.bed")
    table = load_paramask_multicopy([bed])
    index = multicopy_linear_index(table)
    # Contig 2 is the second part of chr1A, whose ref_start is 471304005.
    assert list(index) == ["chr1A"]
    starts, ends = index["chr1A"]
    assert starts.tolist() == [471304106, 471304306]
    assert ends.tolist() == [471304205, 471304405]


def test_enrichment_fold_and_odds_ratio():
    multicopy = np.array([True, True, True, True, False, False, False, False])
    feature = np.array([True, True, False, False, True, False, False, False])
    row = _enrichment_row("all_te", "all_sites", multicopy, feature, np.ones(8, dtype=bool))
    assert row["n_multicopy"] == 4
    assert row["n_multicopy_in_feature"] == 2
    assert row["frac_multicopy_in_feature"] == 0.5
    assert row["frac_singlecopy_in_feature"] == 0.25
    assert row["fold_multicopy_over_singlecopy"] == 2.0
    assert row["odds_ratio"] == 3.0


def test_enrichment_respects_the_tested_mask():
    multicopy = np.array([True, True, False, False])
    feature = np.array([True, False, True, False])
    tested = np.array([True, False, True, True])
    row = _enrichment_row("all_te", "all_sites", multicopy, feature, tested)
    assert row["n_multicopy"] == 1
    assert row["n_singlecopy"] == 2
    assert row["n_multicopy_in_feature"] == 1
    assert row["n_singlecopy_in_feature"] == 1


def test_multicopy_bp_counts_the_intersection():
    multicopy_index = {"chr1A": (np.array([100, 500]), np.array([200, 600]))}
    single_index = {"chr1A": (np.array([1000]), np.array([1100]))}
    te_index = {"all_te": {"chr1A": (np.array([150, 1050]), np.array([560, 1060]))}}
    table = multicopy_te_bp(multicopy_index, single_index, te_index)
    # 51 bp from the first multicopy segment, 61 bp from the second; 11 bp single.
    assert table.loc[0, "multicopy_bp"] == 202
    assert table.loc[0, "multicopy_bp_in_feature"] == 112
    assert table.loc[0, "frac_multicopy_bp_in_feature"] == 112 / 202
    assert table.loc[0, "singlecopy_bp"] == 101
    assert table.loc[0, "singlecopy_bp_in_feature"] == 11
    assert table.loc[0, "fold_multicopy_over_singlecopy_bp"] == (112 / 202) / (11 / 101)
