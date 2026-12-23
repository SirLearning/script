"""Named-cohort internal-pair IBS against the random pair reference."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.sample.combine_ibs_validate import (
    build_cohort_sample_pairs,
    cohort_ibs_clusters,
    cohort_pair_ibs_summary,
    cohort_sample_summary,
    plot_cohort_ibs_heatmap,
    plot_cohort_pair_ibs,
)


def _cohort(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def test_cohort_pairs_use_trailing_a_and_collapse_duplicates(tmp_path):
    cohort = _cohort(
        tmp_path / "cohort.tsv",
        [
            {"dict_bam_iid": "P0037", "germplasm_combine_name": "P0037"},
            {"dict_bam_iid": "P0441A", "germplasm_combine_name": "P0441"},
            {"dict_bam_iid": "P9999", "germplasm_combine_name": "P9999"},
            # Same accession listed twice under the two name forms.
            {"dict_bam_iid": "P0441", "germplasm_combine_name": "P0441"},
        ],
    )
    pairs, stats = build_cohort_sample_pairs(
        cohort,
        {"P0037", "P0441A", "P2083A"},
    )
    assert stats["cohort_rows"] == 4
    assert stats["cohort_rows_matched"] == 3
    assert stats["cohort_rows_unmatched"] == 1
    assert stats["unmatched_ids"] == "P9999"
    assert stats["cohort_duplicate_rows"] == 1
    assert stats["cohort_samples"] == 2
    assert len(pairs) == 1
    assert list(pairs[["sample1", "sample2"]].iloc[0]) == ["P0037", "P0441A"]


def test_cohort_with_one_match_is_rejected(tmp_path):
    cohort = _cohort(
        tmp_path / "one.tsv",
        [{"dict_bam_iid": "P0037", "germplasm_combine_name": "P0037"}],
    )
    with pytest.raises(Exception):
        build_cohort_sample_pairs(cohort, {"P0037"})


def test_summary_detects_a_shifted_cohort():
    rng = np.random.default_rng(5)
    random_abd = pd.DataFrame(
        {
            "ploidy": "AABBDD",
            "plink_ibs": rng.normal(0.93, 0.02, size=4000),
            "hom_ibs": rng.normal(0.97, 0.01, size=4000),
        }
    )
    n = 171
    pairs = pd.DataFrame(
        {
            "ploidy1": "AABBDD",
            "ploidy2": "AABBDD",
            "ploidy": "AABBDD/AABBDD",
            "plink_ibs": rng.normal(0.995, 0.002, size=n),
            "hom_ibs": rng.normal(0.998, 0.001, size=n),
        }
    )
    summary, headline = cohort_pair_ibs_summary(pairs, random_abd)
    hom = summary.set_index("metric").loc["hom_ibs"]
    assert hom["frac_above_p99"] > 0.9
    assert hom["mannwhitney_greater_p"] < 1e-6
    assert hom["ks_statistic"] > 0.8
    assert headline["hom_ibs_frac_above_p99"] > 0.9


def test_plots_write_kde_hist_scatter_and_subgenome_panels(tmp_path):
    rng = np.random.default_rng(6)
    random_abd = pd.DataFrame(
        {
            "ploidy": "AABBDD",
            "plink_ibs": rng.normal(0.93, 0.02, size=500),
            "hom_ibs": rng.normal(0.97, 0.01, size=500),
            "hom_ibs_A": rng.normal(0.97, 0.01, size=500),
            "hom_ibs_B": rng.normal(0.96, 0.01, size=500),
            "hom_ibs_D": rng.normal(0.95, 0.01, size=500),
        }
    )
    pairs = random_abd.drop(columns=["ploidy"]).head(20).copy()
    pairs["sample1"] = [f"S{i:02d}" for i in range(len(pairs))]
    pairs["sample2"] = [f"T{i:02d}" for i in range(len(pairs))]
    prefix = tmp_path / "cohort"
    plot_cohort_pair_ibs(
        pairs,
        random_abd,
        prefix,
        cohort_label="CK remap",
        bins=20,
    )
    for suffix in (
        "vs_random.plink_ibs.kde.png",
        "vs_random.plink_ibs.hist.png",
        "vs_random.hom_ibs.kde.png",
        "vs_random.hom_ibs.hist.png",
        "vs_random.scatter.png",
        "vs_random.hom.A.hist.png",
        "vs_random.hom.B.hist.png",
        "vs_random.hom.D.hist.png",
    ):
        assert (tmp_path / f"cohort.{suffix}").is_file(), suffix
    plot_cohort_ibs_heatmap(
        pairs,
        prefix,
        cohort_label="CK remap",
        metric="hom_ibs",
        cutoff=0.99,
    )
    assert (tmp_path / "cohort.hom_ibs.heatmap.png").is_file()


def test_clusters_recover_a_duplicate_block():
    samples = [f"S{i:02d}" for i in range(6)]
    rows = []
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        rows.append({"sample1": samples[i], "sample2": samples[j], "hom_ibs": 0.997, "plink_ibs": 0.965})
    for i in range(3):
        for j in range(3, 6):
            rows.append({"sample1": samples[i], "sample2": samples[j], "hom_ibs": 0.88, "plink_ibs": 0.86})
    rows.append({"sample1": samples[3], "sample2": samples[4], "hom_ibs": 0.996, "plink_ibs": 0.95})
    rows.append({"sample1": samples[3], "sample2": samples[5], "hom_ibs": 0.87, "plink_ibs": 0.85})
    pairs = pd.DataFrame(rows)
    edges, clusters = cohort_ibs_clusters(pairs, metric="hom_ibs", cutoff=0.99)
    assert len(edges) == 4
    assert set(clusters["samples"]) == {"S00,S01,S02", "S03,S04"}
    per_sample = cohort_sample_summary(pairs)
    top = per_sample.iloc[0]
    assert top["n_partners"] == 5
    assert top["mean_hom_ibs"] < 0.99
