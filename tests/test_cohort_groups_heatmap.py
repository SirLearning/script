"""Cohort group loading and grouped heatmap labels."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd

from genetics.genomics.sample.combine_ibs_validate import (
    load_cohort_groups,
    plot_cohort_ibs_heatmap,
)

from infra.utils import graph


def _cohort(path, rows):
    pd.DataFrame(
        rows,
        columns=["dict_bam_iid", "germplasm_combine_name", "cohort_group"],
    ).to_csv(path, sep="\t", index=False)
    return path


def test_groups_are_read_through_the_id_columns(tmp_path):
    path = _cohort(
        tmp_path / "cohort.tsv",
        [
            ["P0037", "P0037", "CK"],
            ["ABD_0748", "济麦22", "jimai22"],
            ["P0332", "济麦22", "jimai22"],
        ],
    )
    mapping = load_cohort_groups(path, ["P0037", "ABD_0748", "P0332", "P9999"])
    assert mapping == {"P0037": "CK", "ABD_0748": "jimai22", "P0332": "jimai22"}


def test_table_without_the_column_returns_an_empty_map(tmp_path):
    path = tmp_path / "plain.tsv"
    pd.DataFrame({"dict_bam_iid": ["P0037"]}).to_csv(path, sep="\t", index=False)
    assert load_cohort_groups(path, ["P0037"]) == {}


def test_heatmap_writes_grouped_ticks(tmp_path):
    rows = []
    for first, second, value in [
        ("P0037", "P0247", 0.995),
        ("P0037", "ABD_0748", 0.996),
        ("P0247", "ABD_0748", 0.996),
    ]:
        rows.append(
            {
                "sample1": first,
                "sample2": second,
                "hom_ibs": value,
                "plink_ibs": value - 0.02,
            }
        )
    pairs = pd.DataFrame(rows)
    prefix = tmp_path / "grp"
    plot_cohort_ibs_heatmap(
        pairs,
        prefix,
        cohort_label="CK + Jimai22",
        metric="hom_ibs",
        cutoff=0.99,
        group_map={"P0037": "CK", "P0247": "CK", "ABD_0748": "jimai22"},
    )
    assert (tmp_path / "grp.hom_ibs.heatmap.png").is_file()


def test_heatmap_labels_every_sample_on_both_axes(tmp_path, monkeypatch):
    samples = [f"P{index:04d}" for index in range(12)]
    rows = [
        {
            "sample1": first,
            "sample2": second,
            "hom_ibs": 0.995,
            "plink_ibs": 0.975,
        }
        for i, first in enumerate(samples)
        for second in samples[i + 1 :]
    ]
    prefix = tmp_path / "all_labels"
    # Keep the figure open so the rendered tick labels can be inspected.
    monkeypatch.setattr(graph.plt, "close", lambda *args, **kwargs: None)
    plot_cohort_ibs_heatmap(
        pd.DataFrame(rows),
        prefix,
        cohort_label="12 samples",
        metric="hom_ibs",
        cutoff=0.99,
    )
    axes = plt.gcf().axes[0]
    for labels in (axes.get_xticklabels(), axes.get_yticklabels()):
        texts = [label.get_text() for label in labels]
        assert len(texts) == len(samples)
        # Plain sample IDs only: the group belongs in the title, not the axis.
        assert all("[" not in text and "]" not in text for text in texts)
    monkeypatch.undo()
    plt.close("all")

