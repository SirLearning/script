import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "mac_null_ad_depth.py"
spec = importlib.util.spec_from_file_location("mac_null_ad_depth", MODULE_PATH)
mac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mac)


def test_mac_group_boundaries():
    values = pd.Series([1, 2, 4, 5, 10, 11, np.nan])
    got = mac.mac_group_series(values).tolist()
    assert got[:5] == ["1", "2-4", "2-4", "5-10", "5-10"]
    assert got[5] == ">10"
    assert pd.isna(got[6])


def test_truncated_binomial_reference_values():
    assert mac.truncated_minor_one_probability(2) == pytest.approx(1.0)
    assert mac.truncated_minor_one_probability(3) == pytest.approx(0.5)
    assert mac.truncated_minor_one_probability(4) == pytest.approx(2 / 7)
    assert mac.truncated_minor_one_probability(5) == pytest.approx(1 / 6)
    assert mac.truncated_minor_one_probability(6) == pytest.approx(6 / 62)
    with pytest.raises(ValueError):
        mac.truncated_minor_one_probability(1)


def test_wilson_interval_bounds():
    low, high = mac.wilson_interval(0, 10)
    assert low == pytest.approx(0.0)
    assert 0.0 < high < 0.32
    low, high = mac.wilson_interval(10, 10)
    assert 0.72 < low < 0.73
    assert high == pytest.approx(1.0)
    low, high = mac.wilson_interval(1, 1)
    assert 0.20 < low < 0.21
    assert high == pytest.approx(1.0)
    assert all(np.isnan(x) for x in mac.wilson_interval(0, 0))


def test_minor_orientation_and_genotype_classes():
    # ALT is minor: ALT copies are the minor copies.
    assert mac.minor_copy_count("0/1", True) == 1
    assert mac.minor_copy_count("1/1", True) == 2
    assert mac.minor_copy_count("0/0", True) == 0
    # REF is minor: REF copies are the minor copies.
    assert mac.minor_copy_count("0/1", False) == 1
    assert mac.minor_copy_count("1/1", False) == 0
    assert mac.minor_copy_count("0/0", False) == 2
    assert mac.minor_copy_class(1) == "heterozygote"
    assert mac.minor_copy_class(2) == "hom_minor"
    assert mac.minor_copy_class(0) == "hom_major"


def test_parse_ad_and_weighted_statistics():
    assert mac.parse_ad("3,1") == (3, 1)
    assert mac.parse_ad("0,2") == (0, 2)
    with pytest.raises(ValueError):
        mac.parse_ad("3")
    assert mac.weighted_mean([0.0, 1.0], [1.0, 3.0]) == pytest.approx(0.75)
    assert mac.weighted_median([1, 2, 3], [1, 1, 1]) == pytest.approx(2)
    assert mac.weighted_median([1, 2, 3], [0, 0, 1]) == pytest.approx(3)


def test_standardized_difference_global_arm_strata_and_global_strata():
    rows = [
        ("a", 0, "1", "a|H", 1.0),
        ("a", 0, "2-4", "a|H", 0.0),
        ("a", 0, "1", "a|L", 1.0),
        ("a", 0, "2-4", "a|L", 1.0),
        ("b", 0, "1", "b|H", 1.0),
        ("b", 0, "2-4", "b|H", 0.0),
        ("b", 0, "1", "b|L", 0.0),
        ("b", 0, "2-4", "b|L", 0.0),
        ("c", 0, "1", "c|H", 1.0),
    ]
    df = pd.DataFrame(rows, columns=["arm", "block", "group", "stratum", "y"])
    df["weight"] = 1.0
    arm_result = mac.standardized_difference_global(
        df, ref_group="1", alt_group="2-4", y_col="y", stratum_col="stratum",
        arm_col="arm", block_col="block", repetitions=20, seed=7,
    )
    assert arm_result["diff"] == pytest.approx(0.5)
    assert arm_result["coverage_ref"] == pytest.approx(0.8)
    assert arm_result["coverage_alt"] == pytest.approx(1.0)
    assert arm_result["common_support_share"] == pytest.approx(8 / 9)
    assert arm_result["n_ref_common"] == 4
    assert arm_result["n_alt_common"] == 4
    assert arm_result["ci_status"] == "degenerate_constant"
    assert np.isnan(arm_result["ci_low"]) and np.isnan(arm_result["ci_high"])

    df_global = df.copy()
    df_global["stratum"] = df_global["stratum"].str.split("|").str[-1]
    global_result = mac.standardized_difference_global(
        df_global, ref_group="1", alt_group="2-4", y_col="y", stratum_col="stratum",
        arm_col="arm", block_col="block", repetitions=20, seed=7,
    )
    # Global H: ref mean 1, alt mean 0; global L: both means 0.5.
    assert global_result["diff"] == pytest.approx(5 / 9)
    assert global_result["coverage_ref"] == pytest.approx(1.0)
    assert global_result["coverage_alt"] == pytest.approx(1.0)
    assert global_result["n_common_strata"] == 2
    assert global_result["ci_status"] == "degenerate_constant"
    assert np.isnan(global_result["ci_low"]) and np.isnan(global_result["ci_high"])


def _constant_bootstrap_frame(ref_value: float, alt_value: float) -> pd.DataFrame:
    rows = []
    for arm in ("a", "b"):
        for stratum in ("H", "L"):
            rows.append((arm, 0, "1", f"{arm}|{stratum}", ref_value))
            rows.append((arm, 0, "2-4", f"{arm}|{stratum}", alt_value))
    df = pd.DataFrame(rows, columns=["arm", "block", "group", "stratum", "y"])
    df["weight"] = 1.0
    return df


@pytest.mark.parametrize(
    ("ref_value", "alt_value", "expected"),
    [(0.5, 0.5, 0.0), (1.0, 0.0, 1.0)],
)
def test_standardized_difference_global_marks_degenerate_constant(
    ref_value: float, alt_value: float, expected: float
):
    df = _constant_bootstrap_frame(ref_value, alt_value)
    result = mac.standardized_difference_global(
        df, ref_group="1", alt_group="2-4", y_col="y", stratum_col="stratum",
        arm_col="arm", block_col="block", repetitions=20, seed=7,
    )
    assert result["diff"] == pytest.approx(expected)
    assert result["ci_status"] == "degenerate_constant"
    assert np.isnan(result["ci_low"])
    assert np.isnan(result["ci_high"])


def test_standardized_difference_global_normal_interval_status():
    rows = [
        ("a", 0, "1", "H", 1.0),
        ("a", 0, "2-4", "H", 0.0),
        ("a", 1, "1", "H", 1.0),
        ("a", 1, "2-4", "H", 1.0),
    ]
    df = pd.DataFrame(rows, columns=["arm", "block", "group", "stratum", "y"])
    df["weight"] = 1.0
    result = mac.standardized_difference_global(
        df, ref_group="1", alt_group="2-4", y_col="y", stratum_col="stratum",
        arm_col="arm", block_col="block", repetitions=20, seed=7,
    )
    assert result["diff"] == pytest.approx(0.5)
    assert result["ci_status"] == "ok"
    assert np.isfinite(result["ci_low"]) and np.isfinite(result["ci_high"])


def test_standardized_difference_global_marks_insufficient_bootstrap():
    df = _constant_bootstrap_frame(0.5, 0.5)
    result = mac.standardized_difference_global(
        df, ref_group="1", alt_group="2-4", y_col="y", stratum_col="stratum",
        arm_col="arm", block_col="block", repetitions=19, seed=7,
    )
    assert result["ci_status"] == "insufficient_bootstrap"
    assert np.isnan(result["ci_low"])
    assert np.isnan(result["ci_high"])


def _mock_run(tmp_path: Path) -> Path:
    run = tmp_path / "run"
    arm_dir = run / "format_all" / "a"
    arm_dir.mkdir(parents=True)
    (run / "analysis_supplement").mkdir()
    format_sites = pd.DataFrame(
        [
            {
                "split": "heldout", "arm": "a", "subgenome": "A", "chrom": "chr1",
                "pos": 10000001, "id": "s1", "mac": 1, "ac": 1, "an": 10,
                "tie": 0, "carrier": "h1", "carrier_gt": "0/1", "site_weight": 1.0,
            },
            {
                "split": "heldout", "arm": "a", "subgenome": "A", "chrom": "chr1",
                "pos": 20000001, "id": "s2", "mac": 2, "ac": 8, "an": 10,
                "tie": 0, "carrier": "h2", "carrier_gt": "0/0", "site_weight": 1.0,
            },
            {
                "split": "heldout", "arm": "a", "subgenome": "A", "chrom": "chr1",
                "pos": 30000001, "id": "s3", "mac": 3, "ac": 3, "an": 10,
                "tie": 0, "carrier": "h3", "carrier_gt": "1/1", "site_weight": 1.0,
            },
            {
                "split": "heldout", "arm": "a", "subgenome": "A", "chrom": "chr1",
                "pos": 40000001, "id": "s4", "mac": 4, "ac": 6, "an": 10,
                "tie": 0, "carrier": "h4", "carrier_gt": "0/1", "site_weight": 1.0,
            },
            {
                "split": "heldout", "arm": "a", "subgenome": "A", "chrom": "chr1",
                "pos": 50000001, "id": "s5", "mac": 5, "ac": 5, "an": 12,
                "tie": 0, "carrier": "h5", "carrier_gt": "0/1", "site_weight": 1.0,
            },
        ]
    )
    # s1: ALT minor, D=2, minor=1. s2: REF minor, GT 0/0, D=1, minor=1.
    # s3: ALT minor, GT 1/1, D=2, minor=2. s4: REF minor, D=3, minor=1.
    # s5: ALT minor, D=4, minor=3.
    carriers = pd.DataFrame(
        [
            {"id": "s1", "sample": "h1", "expected_gt": "0/1", "vcf_gt": "0/1", "ad": "1,1", "minor_reads": 1, "status": "valid"},
            {"id": "s2", "sample": "h2", "expected_gt": "0/0", "vcf_gt": "0/0", "ad": "1,0", "minor_reads": 1, "status": "valid"},
            {"id": "s3", "sample": "h3", "expected_gt": "1/1", "vcf_gt": "1/1", "ad": "0,2", "minor_reads": 2, "status": "valid"},
            {"id": "s4", "sample": "h4", "expected_gt": "0/1", "vcf_gt": "0/1", "ad": "1,2", "minor_reads": 1, "status": "valid"},
            {"id": "s5", "sample": "h5", "expected_gt": "0/1", "vcf_gt": "0/1", "ad": "1,3", "minor_reads": 3, "status": "valid"},
        ]
    )
    sites = pd.DataFrame(
        [
            {"id": "s1", "fixed1_status": "valid", "fixed1_minor_reads": 1, "valid_ad": 1},
            {"id": "s2", "fixed1_status": "valid", "fixed1_minor_reads": 1, "valid_ad": 1},
            {"id": "s3", "fixed1_status": "valid", "fixed1_minor_reads": 2, "valid_ad": 1},
            {"id": "s4", "fixed1_status": "valid", "fixed1_minor_reads": 1, "valid_ad": 1},
            {"id": "s5", "fixed1_status": "valid", "fixed1_minor_reads": 3, "valid_ad": 1},
        ]
    )
    format_sites.to_csv(run / "format_sites.tsv", sep="\t", index=False)
    carriers.to_csv(arm_dir / "carriers.tsv.gz", sep="\t", index=False, compression="gzip")
    sites.to_csv(arm_dir / "sites.tsv", sep="\t", index=False)
    pd.DataFrame(
        [
            {"split": "heldout", "subgenome": "all", "rule": "mac_ge_1", "category": "het_low1", "known_n": 3, "supported_n": 2, "support_fraction_retained": 2 / 3},
            {"split": "heldout", "subgenome": "all", "rule": "mac_ge_1", "category": "hom_minor_low1", "known_n": 2, "supported_n": 1, "support_fraction_retained": 1 / 2},
        ]
    ).to_csv(run / "analysis_supplement" / "pair_and_gt_rules.tsv", sep="\t", index=False)
    return run


def test_load_mock_run_selection_orientation_and_crosscheck(tmp_path):
    run = _mock_run(tmp_path)
    first, valid, checks, status = mac.load_heldout_fixed_carriers(run)
    assert len(first) == 5
    assert len(valid) == 3
    assert status == "match"
    assert checks["first_carrier_gt_0_0"] == 1
    assert checks["first_carrier_gt_0_1"] == 3
    assert checks["first_carrier_gt_1_1"] == 1
    assert checks["first_carrier_hom_minor"] == 2
    assert checks["first_carrier_hom_major"] == 0
    assert checks["first_carrier_ad_total_lt2"] == 1
    assert checks["valid_het_ad_total_lt2"] == 0
    assert checks["minor_reads_zero"] == 0
    assert checks["minor_reads_one"] == 2
    assert checks["minor_reads_le1"] == 2
    assert checks["hom_minor_minor_reads_le1"] == 1
    assert set(valid["minor_reads"].tolist()) == {1, 3}
    s2 = first[first["id"] == "s2"].iloc[0]
    assert bool(s2["alt_is_minor"]) is False
    assert s2["minor_copy_count"] == 2
    assert s2["minor_copy_class"] == "hom_minor"
    s4 = valid[valid["id"] == "s4"].iloc[0]
    assert bool(s4["alt_is_minor"]) is False
    assert s4["minor_reads"] == 1
    assert s4["minor_ad_le1"] == 1.0


def test_selection_and_truncated_tables_on_mock_run(tmp_path):
    run = _mock_run(tmp_path)
    first, valid, checks, _ = mac.load_heldout_fixed_carriers(run)
    by_group = mac.selection_by_group_table(first)
    assert by_group.loc[by_group["mac_group"] == "1", "n_valid_het"].item() == 1
    assert by_group.loc[by_group["mac_group"] == "2-4", "n_valid_het"].item() == 1
    assert by_group.loc[by_group["mac_group"] == "2-4", "n_hom_minor"].item() == 2
    assert by_group.loc[by_group["mac_group"] == "5-10", "n_valid_het"].item() == 1
    assert by_group["n_valid_het"].sum() == 3
    t = mac.truncated_table(valid)
    all_rows = t[t["mac_group"] == "all"].set_index("total_depth")
    assert all_rows.loc[2, "n_both_alleles_ge1"] == 1
    assert all_rows.loc[2, "observed_fraction_minor1"] == 1.0
    assert all_rows.loc[2, "theory_fraction_minor1"] == 1.0
    assert all_rows.loc[3, "n_both_alleles_ge1"] == 1
    assert all_rows.loc[3, "observed_fraction_minor1"] == 1.0
    assert all_rows.loc[3, "theory_fraction_minor1"] == 0.5


def test_write_tsv_refuses_overwrite(tmp_path):
    frame = pd.DataFrame([{"a": 1}])
    path = tmp_path / "new.tsv"
    mac.write_tsv(frame, path)
    assert path.exists()
    with pytest.raises(FileExistsError):
        mac.write_tsv(frame, path)
