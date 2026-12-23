"""Per-pair IBS plot inputs built from an arbitrary published pair table."""

import pandas as pd
import pytest

from genetics.genomics.sample.combine_low_ibs_segments import (
    PAIR_PLOT_COLUMNS,
    prepare_pair_plot_inputs,
)


def _pairs(path, rows):
    pd.DataFrame(
        rows,
        columns=["sample1", "sample2", "ploidy1", "ploidy2", "subgenomes", "hom_ibs"],
    ).to_csv(path, sep="\t", index=False)
    return path


def test_threshold_selects_pairs_and_writes_keep_lists(tmp_path):
    table = _pairs(
        tmp_path / "pairs.tsv",
        [
            ["P0001", "P0002", "AABBDD", "AABBDD", "ABD/ABD", 0.998],
            ["P0003", "P0004", "AABBDD", "AABBDD", "ABD/ABD", 0.94],
            ["P0005", "P0006", "AABBDD", "AABBDD", "ABD/ABD", 0.96],
        ],
    )
    out = prepare_pair_plot_inputs(table, tmp_path / "work", min_hom_ibs=0.95)
    selected = pd.read_csv(out, sep="\t")
    assert len(selected) == 2
    assert set(selected["sample1"]) == {"P0001", "P0005"}
    assert selected["hom_ibs"].tolist() == sorted(selected["hom_ibs"], reverse=True)
    assert set(PAIR_PLOT_COLUMNS).issubset(set(selected.columns))
    assert selected["set"].eq("selected").all()
    for sg in ("A", "B", "D"):
        keep = (tmp_path / "work" / f"keep.{sg}.txt").read_text().split()
        assert len(keep) == 8  # four samples, FID + IID per line


def test_pairs_without_subgenome_column_get_all_requested(tmp_path):
    table = tmp_path / "pairs.tsv"
    pd.DataFrame(
        {"sample1": ["P0001"], "sample2": ["P0002"], "hom_ibs": [0.99]}
    ).to_csv(table, sep="\t", index=False)
    out = prepare_pair_plot_inputs(
        table, tmp_path / "work", min_hom_ibs=0.95, subgenomes=("A", "B", "D")
    )
    selected = pd.read_csv(out, sep="\t", keep_default_na=False)
    assert selected.loc[0, "subgenomes"] == "ABD"
    assert selected.loc[0, "germplasm_name"] == ""


def test_empty_selection_fails_loudly(tmp_path):
    table = _pairs(
        tmp_path / "pairs.tsv",
        [["P0001", "P0002", "AABBDD", "AABBDD", "ABD/ABD", 0.90]],
    )
    with pytest.raises(Exception):
        prepare_pair_plot_inputs(table, tmp_path / "work", min_hom_ibs=0.95)


def test_extra_pairs_add_below_threshold_rows_with_their_ploidy(tmp_path):
    table = _pairs(
        tmp_path / "pairs.tsv",
        [
            ["P0001", "P0002", "AABBDD", "AABBDD", "ABD/ABD", 0.998],
            ["P0003", "P0004", "AABBDD", "AABBDD", "ABD/ABD", 0.88],
            ["P0001", "P0004", "AABBDD", "AABBDD", "ABD/ABD", 0.87],
        ],
    )
    out = prepare_pair_plot_inputs(
        table,
        tmp_path / "work",
        min_hom_ibs=0.95,
        extra_pairs=["P0004:P0003", "P0001:P0004"],
    )
    selected = pd.read_csv(out, sep="\t")
    assert len(selected) == 3
    requested = selected.loc[selected["set"] == "requested"]
    assert len(requested) == 2
    assert set(requested["hom_ibs"]) == {0.88, 0.87}
    # Ploidy comes from the source table, not from a guess.
    assert set(requested["ploidy1"]) == {"AABBDD"}
    # Reversed spec order still resolves to the stored row.
    assert set(zip(requested["sample1"], requested["sample2"])) == {
        ("P0003", "P0004"),
        ("P0001", "P0004"),
    }


def test_extra_pairs_only_skips_threshold_selection(tmp_path):
    table = _pairs(
        tmp_path / "pairs.tsv",
        [
            ["P0001", "P0002", "AABBDD", "AABBDD", "ABD/ABD", 0.998],
            ["P0003", "P0004", "AABBDD", "AABBDD", "ABD/ABD", 0.88],
        ],
    )
    out = prepare_pair_plot_inputs(
        table,
        tmp_path / "work",
        min_hom_ibs=0.95,
        extra_pairs=["P0003:P0004"],
        include_threshold=False,
    )
    selected = pd.read_csv(out, sep="\t")
    assert len(selected) == 1
    assert selected.loc[0, "set"] == "requested"
    assert selected.loc[0, "sample1"] == "P0003"


def test_extra_pair_absent_from_the_table_needs_a_ploidy(tmp_path):
    table = _pairs(
        tmp_path / "pairs.tsv",
        [["P0001", "P0002", "AABBDD", "AABBDD", "ABD/ABD", 0.998]],
    )
    out = prepare_pair_plot_inputs(
        table,
        tmp_path / "work",
        min_hom_ibs=0.95,
        extra_pairs=["P0100:P0101:AABBDD"],
        include_threshold=False,
    )
    selected = pd.read_csv(out, sep="\t", keep_default_na=False)
    assert len(selected) == 1
    assert selected.loc[0, "ploidy1"] == "AABBDD"
    assert selected.loc[0, "subgenomes"] == "ABD"
    assert selected.loc[0, "hom_ibs"] == ""
