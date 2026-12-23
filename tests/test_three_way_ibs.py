"""Combine-map pair expansion and the three-way IBS comparison."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd

from genetics.genomics.sample.combine_ibs_validate import (
    COHORT_GROUP,
    COMBINE_GROUP,
    build_combine_map_pairs,
    plot_three_way_ibs,
    three_way_ibs_summary,
)


def _write_combine_map(path, rows):
    frame = pd.DataFrame(
        rows,
        columns=[
            "germplasm_id",
            "germplasm_name",
            "germplasm_name_cn",
            "final_name",
            "members",
            "n_members",
            "sources",
            "n_pairs",
            "n_pairs_merged",
            "n_pairs_blocked",
            "blocked_pairs",
            "n_low_coverage_members",
            "low_coverage_members",
            "merge_basis",
        ],
    )
    frame.to_csv(path, sep="\t", index=False)
    return path


def test_combine_map_expands_members_and_resolves_trailing_a(tmp_path):
    csv = _write_combine_map(
        tmp_path / "combine_map.tsv",
        [
            # 4 members -> 6 pairs, one blocked.
            ["g1", "", "", "a_b_c_d", "ABD_0001|ABD_0002|ABD_0003|P0361", 4,
             "VMap3:3|WAP:1", 6, 5, 1, "ABD_0003-P0361(0.9987)", 0, "", "hom_ibs>0.999"],
            # Singleton row contributes nothing.
            ["g2", "", "", "solo", "ABD_0009", 1, "VMap3:1", 0, 0, 0, "", 0, "", "singleton"],
        ],
    )
    pairs, stats = build_combine_map_pairs(
        csv, {"ABD_0001", "ABD_0002", "ABD_0003", "P0361A"}
    )
    assert stats["combine_groups_multi_member"] == 1
    assert stats["combine_pairs"] == 6
    assert stats["combine_pairs_merged"] == 5
    assert stats["combine_pairs_blocked"] == 1
    assert "P0361A" in set(pairs["sample1"]) | set(pairs["sample2"])
    blocked = pairs.loc[pairs["merge_status"] == "blocked"]
    assert len(blocked) == 1
    assert {blocked.iloc[0]["sample1"], blocked.iloc[0]["sample2"]} == {"ABD_0003", "P0361A"}


def test_blocked_entry_for_a_dropped_member_is_ignored(tmp_path):
    csv = _write_combine_map(
        tmp_path / "combine_map.tsv",
        [
            # The blocked list still mentions ABD_0005, which is not a member.
            ["g1", "", "", "a_b", "ABD_0001|ABD_0002", 2, "VMap3:2", 1, 1, 2,
             "ABD_0005-ABD_0001(0.98)|ABD_0005-ABD_0002(0.97)", 0, "", "hom_ibs>0.999"],
        ],
    )
    pairs, stats = build_combine_map_pairs(csv, {"ABD_0001", "ABD_0002", "ABD_0005"})
    assert stats["combine_stale_blocked_entries"] == 2
    assert stats["combine_pairs_blocked"] == 0
    assert list(pairs["merge_status"]) == ["merged"]


def test_group_with_one_mappable_member_is_skipped(tmp_path):
    csv = _write_combine_map(
        tmp_path / "combine_map.tsv",
        [
            ["g1", "", "", "a_x", "ABD_0001|NOT_A_SAMPLE", 2, "VMap3:1", 1, 1, 0,
             "", 0, "", "hom_ibs>0.999"],
        ],
    )
    pairs, stats = build_combine_map_pairs(csv, {"ABD_0001"})
    assert stats["combine_groups_unmapped"] == 1
    assert pairs.empty


def test_three_way_summary_orders_the_three_groups():
    rng = np.random.default_rng(11)
    random_abd = pd.DataFrame(
        {
            "ploidy": "AABBDD",
            "plink_ibs": rng.normal(0.80, 0.03, size=3000),
            "hom_ibs": rng.normal(0.82, 0.03, size=3000),
        }
    )
    combine = pd.DataFrame(
        {
            "plink_ibs": rng.normal(0.97, 0.006, size=900),
            "hom_ibs": rng.normal(0.99, 0.004, size=900),
        }
    )
    cohort = pd.DataFrame(
        {
            "plink_ibs": rng.normal(0.969, 0.006, size=171),
            "hom_ibs": rng.normal(0.993, 0.004, size=171),
        }
    )
    summary, headline = three_way_ibs_summary(
        {COHORT_GROUP: cohort, COMBINE_GROUP: combine}, random_abd
    )
    hom = summary.loc[summary["metric"] == "hom_ibs"].set_index("group")
    assert hom.loc["random", "median"] < hom.loc[COHORT_GROUP, "median"]
    assert hom.loc["random", "median"] < hom.loc[COMBINE_GROUP, "median"]
    assert hom.loc[COHORT_GROUP, "frac_above_p99"] > 0.9
    assert headline["hom_ibs_cohort_vs_combine_ks_p"] >= 0.0


def test_three_way_plots_write_kde_and_hist_for_each_metric(tmp_path):
    rng = np.random.default_rng(12)
    columns = {
        "plink_ibs": rng.normal(0.80, 0.03, size=400),
        "hom_ibs": rng.normal(0.82, 0.03, size=400),
        "hom_ibs_A": rng.normal(0.82, 0.03, size=400),
        "hom_ibs_B": rng.normal(0.81, 0.03, size=400),
        "hom_ibs_D": rng.normal(0.80, 0.03, size=400),
    }
    random_abd = pd.DataFrame(columns)
    small = random_abd.head(30).copy()
    prefix = tmp_path / "three"
    plot_three_way_ibs(
        {COHORT_GROUP: small, COMBINE_GROUP: small},
        random_abd,
        prefix,
        bins=20,
        zoom_low=0.79,
    )
    for name in (
        "three.three_way.plink_ibs.kde.png",
        "three.three_way.plink_ibs.kde.zoom.png",
        "three.three_way.plink_ibs.ecdf.png",
        "three.three_way.plink_ibs.hist.png",
        "three.three_way.hom_ibs.kde.png",
        "three.three_way.hom_ibs.kde.zoom.png",
        "three.three_way.hom_ibs.ecdf.png",
        "three.three_way.hom_ibs.hist.png",
        "three.three_way.hom.A.kde.png",
        "three.three_way.hom.B.kde.png",
        "three.three_way.hom.D.kde.png",
    ):
        assert (tmp_path / name).is_file(), name
