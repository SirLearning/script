"""CK-remap phenotype consistency: id matching and size-matched tightness."""

import matplotlib

matplotlib.use("Agg")

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.phenotype.cohort_consistency import (
    compare_multivariate,
    compare_univariate,
    load_group_assignment,
    match_remap_to_phenotype,
    run_cohort_phenotype_consistency,
    run_cohort_phenotype_groups,
    year_token,
)


def test_year_token_ignores_digits_inside_the_trait_name():
    assert year_token("GW_M_g1000grn_2018") == "2018"
    assert year_token("DTH_2019") == "2019"
    assert year_token("PH_M_cm_2020") == "2020"


def test_bam_id_with_suffix_matches_when_combine_name_does_not():
    remap = pd.DataFrame(
        {
            "dict_bam_iid": ["P0441A", "P0037"],
            "germplasm_combine_name": ["P0441", "P0037"],
        }
    )
    matched = match_remap_to_phenotype(
        remap,
        {"P0441A", "P0037"},
        ("dict_bam_iid", "germplasm_combine_name"),
    )
    assert matched["phenotype_iid"].tolist() == ["P0441A", "P0037"]


def test_unmatched_row_is_left_blank():
    remap = pd.DataFrame({"dict_bam_iid": ["P9999"], "germplasm_combine_name": ["P9999"]})
    matched = match_remap_to_phenotype(remap, {"P0001"}, ("dict_bam_iid", "germplasm_combine_name"))
    assert matched["phenotype_iid"].tolist() == [""]


def test_duplicate_phenotype_match_is_rejected():
    remap = pd.DataFrame(
        {
            "dict_bam_iid": ["P0001", "P0001"],
            "germplasm_combine_name": ["P0001", "P0001A"],
        }
    )
    try:
        match_remap_to_phenotype(remap, {"P0001"}, ("dict_bam_iid", "germplasm_combine_name"))
    except ValueError as exc:
        assert "P0001" in str(exc)
    else:
        raise AssertionError("duplicate phenotype IID was accepted")


def test_tight_centered_group_is_tighter_but_not_shifted():
    rng = np.random.default_rng(1)
    panel = rng.normal(0.0, 5.0, size=400)
    focal = rng.normal(0.0, 0.05, size=25)
    summary, _null_sd, _null_mean = compare_univariate(focal, panel, n_perm=400, rng=rng)
    assert summary["tighter_p"] < 0.01
    assert summary["sd_ratio_vs_panel"] < 0.1
    assert summary["location_p"] > 0.05


def test_shifted_constant_group_is_tight_and_displaced():
    rng = np.random.default_rng(2)
    panel = rng.normal(0.0, 5.0, size=400)
    focal = np.full(25, 20.0)
    summary, _null_sd, _null_mean = compare_univariate(focal, panel, n_perm=300, rng=rng)
    assert summary["tighter_p"] < 0.01
    assert summary["mean_shift_z"] > 3.0
    assert summary["location_p"] < 0.01


def test_joint_tight_group_has_a_small_pairwise_distance():
    rng = np.random.default_rng(3)
    panel = rng.normal(0.0, 3.0, size=(250, 2))
    focal = np.column_stack([np.full(20, 4.0), np.full(20, -2.0)])
    summary, _scatter, _centroid = compare_multivariate(focal, panel, n_perm=200, rng=rng)
    assert summary["tighter_p"] < 0.02
    assert summary["location_p"] < 0.02


def _write_pheno(path: Path, rows: list[tuple[str, float, float]]) -> None:
    frame = pd.DataFrame(rows, columns=["IID", "TRAIT_mean", "TRAIT_2018"])
    frame.to_csv(path, sep="\t", index=False)


def test_runner_matches_suffix_ids_and_writes_tables(tmp_path: Path):
    rng = np.random.default_rng(4)
    panel_ids = [f"P{i:04d}" for i in range(1, 81)]
    phenotype_ids = ["P0002A" if iid == "P0002" else "P0003A" if iid == "P0003" else iid for iid in panel_ids]
    focal_ids = ["P0001", "P0002A", "P0003A", "P0004"]
    heading = []
    height = []
    for iid in phenotype_ids:
        if iid in focal_ids:
            heading.append((iid, 200.0 + float(rng.normal(0, 0.1)), 199.0))
            height.append((iid, 70.0 + float(rng.normal(0, 0.2)), 69.0))
        else:
            heading.append((iid, float(rng.normal(210, 8)), float(rng.normal(210, 8))))
            height.append((iid, float(rng.normal(110, 20)), float(rng.normal(110, 20))))
    heading_path = tmp_path / "heading.pheno.tsv"
    height_path = tmp_path / "height.pheno.tsv"
    _write_pheno(heading_path, heading)
    _write_pheno(height_path, height)
    remap_path = tmp_path / "remap.tsv"
    pd.DataFrame(
        {
            "dict_bam_iid": focal_ids + ["P9999"],
            "germplasm_combine_name": ["P0001", "P0002", "P0003", "P0004", "P9999"],
            "current_germplasm_name_cn": ["甲", "乙", "丙", "丁", "戊"],
        }
    ).to_csv(remap_path, sep="\t", index=False)

    prefix = tmp_path / "ck_remap"
    headline = run_cohort_phenotype_consistency(
        str(remap_path),
        [
            {
                "trait_id": "days_to_heading",
                "label": "Days to heading",
                "path": str(heading_path),
                "value_col": "TRAIT_mean",
                "year_cols": ["TRAIT_2018"],
            },
            {
                "trait_id": "plant_height",
                "label": "Plant height (cm)",
                "path": str(height_path),
                "value_col": "TRAIT_mean",
            },
        ],
        str(prefix),
        n_perm=80,
        seed=4,
    )
    assert headline["n_focal_listed"] == 5
    assert headline["n_focal_matched"] == 4
    assert headline["unmatched_ids"] == "P9999"
    assert headline["days_to_heading_tighter_p"] < 0.05
    assert headline["plant_height_tighter_p"] < 0.05
    assert (tmp_path / "ck_remap.dispersion.tsv").is_file()
    assert (tmp_path / "ck_remap.days_to_heading.kde.png").is_file()
    assert (tmp_path / "ck_remap.multivariate.pairwise_null.png").is_file()
    samples = pd.read_csv(tmp_path / "ck_remap.sample.tsv", sep="\t")
    assert set(samples.loc[samples["group"] == "ck_remap", "phenotype_iid"]) == set(focal_ids)


def test_group_assignment_reads_cluster_cells(tmp_path):
    clusters = tmp_path / "clusters.tsv"
    pd.DataFrame(
        {
            "metric": ["hom_ibs", "hom_ibs"],
            "cutoff": [0.99, 0.99],
            "cluster_id": [1, 2],
            "n_samples": [3, 2],
            "samples": ["A_1,A_2,A_3", "B_1,B_2"],
        }
    ).to_csv(clusters, sep="\t", index=False)
    mapping = load_group_assignment(str(clusters))
    assert mapping["A_2"] == "cluster_1"
    assert mapping["B_2"] == "cluster_2"


def test_subgroups_that_are_phenotypically_identical_do_not_separate(tmp_path):
    """Three genetically distinct groups with one phenotype must not split."""
    rng = np.random.default_rng(21)
    panel_ids = [f"Q{i:04d}" for i in range(200)]
    cohort = ["G1_1", "G1_2", "G1_3", "G2_1", "G2_2", "G3_1"]
    rows = []
    for iid in panel_ids:
        rows.append((iid, float(rng.normal(200, 6))))
    for iid in cohort:
        rows.append((iid, float(rng.normal(200, 0.4))))
    pheno = tmp_path / "pheno.tsv"
    pd.DataFrame(rows, columns=["IID", "T_mean"]).to_csv(pheno, sep="\t", index=False)

    remap = tmp_path / "remap.tsv"
    pd.DataFrame(
        {"dict_bam_iid": cohort, "germplasm_combine_name": cohort}
    ).to_csv(remap, sep="\t", index=False)
    groups = tmp_path / "groups.tsv"
    pd.DataFrame(
        {
            "Sample": cohort,
            "group": ["G1", "G1", "G1", "G2", "G2", "G3"],
        }
    ).to_csv(groups, sep="\t", index=False)

    prefix = tmp_path / "sub"
    summary = run_cohort_phenotype_groups(
        str(remap),
        str(groups),
        [{"trait_id": "t", "label": "Trait", "path": str(pheno), "value_col": "T_mean"}],
        str(prefix),
        n_perm=200,
        seed=21,
    )
    focal = summary.loc[summary["group"] != "panel"]
    assert len(focal) == 3
    # Every group sits within a fraction of a panel SD of the panel mean.
    assert focal["z_mean"].abs().max() < 0.5
    assert focal["z_mean"].max() - focal["z_mean"].min() < 0.5
    assert (tmp_path / "sub.groups.summary.tsv").is_file()
    assert (tmp_path / "sub.groups.t.strip.png").is_file()
    assert (tmp_path / "sub.groups.zscore_strip.png").is_file()
