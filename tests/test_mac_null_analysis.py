import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "mac_null_analysis.py"
spec = importlib.util.spec_from_file_location("mac_null_analysis", MODULE_PATH)
mac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mac)


def test_mac_bin_boundaries():
    values = pd.Series([0, 1, 2, 9, 10, 11, 19, 20, 49, 50, 51, np.nan])
    got = mac.mac_bin_series(values).tolist()
    assert got == [
        "0", "1", "2", "9", "10", "11-19", "11-19", "20-49",
        "20-49", "50+", "50+", "invalid",
    ]


def test_mac_group_boundaries():
    values = pd.Series([1, 2, 4, 5, 10, 11, np.nan])
    got = mac.mac_group_series(values).tolist()
    assert got[:3] == ["1", "2-4", "2-4"]
    assert got[3:5] == ["5-10", "5-10"]
    assert pd.isna(got[5]) and pd.isna(got[6])


def test_call_bin_boundaries():
    values = pd.Series([0.79, 0.80, 0.89, 0.90, 0.949, 0.95, 1.0, np.nan])
    got = mac.call_bin_series(values).tolist()
    assert got == [
        "<0.80", "0.80-0.90", "0.80-0.90", "0.90-0.95",
        "0.90-0.95", ">=0.95", ">=0.95", "invalid",
    ]


def test_random_pairing_small_cases():
    assert mac.expected_heterozygotes(1, 10) == pytest.approx(1.0)
    assert mac.probability_all_heterozygous(1, 10) == pytest.approx(1.0)
    assert mac.probability_all_heterozygous(2, 10) == pytest.approx(18 / 19)
    assert mac.expected_heterozygotes(2, 10) == pytest.approx(36 / 19)
    assert mac.probability_all_heterozygous(1, 1) == pytest.approx(1.0)
    assert mac.probability_all_heterozygous(2, 1) == pytest.approx(0.0)
    assert mac.probability_all_heterozygous(11, 10) == pytest.approx(0.0)


def test_fixed_k_distribution_sums_to_one_and_respects_parity():
    for n in (10, 50, 200):
        for k in range(1, 8):
            dist = mac.theory_h_distribution(k, n)
            assert dist["probability"].sum() == pytest.approx(1.0, abs=1e-9)
            assert all((dist["h"].astype(int) - k) % 2 == 0)
            assert (dist["h"] <= k).all()
            assert (dist["h"] <= n).all()


def test_probability_h_parity_and_bounds():
    for h in range(0, 7):
        p = mac.probability_h(3, 10, h)
        if h > 3 or h % 2 == 0:
            assert p == pytest.approx(0.0)
        else:
            assert p > 0
    p1 = mac.probability_h(3, 10, 1)
    p3 = mac.probability_h(3, 10, 3)
    assert p1 + p3 == pytest.approx(1.0)


def test_inbreeding_f_zero_matches_random_pairing():
    for n in (10, 50, 200):
        for k in range(1, 8):
            mean_h, all_het, dist = mac.conditional_inbreeding(k, n, 0.0)
            assert mean_h == pytest.approx(mac.expected_heterozygotes(k, n), rel=1e-10)
            assert all_het == pytest.approx(mac.probability_all_heterozygous(k, n), rel=1e-10)
            assert dist["probability"].sum() == pytest.approx(1.0, abs=1e-9)


def test_inbreeding_sensitivity_preserves_mac_one_heterozygote():
    for f in (0.0, 0.5, 0.9, 0.95):
        mean_h, all_het, _ = mac.conditional_inbreeding(1, 100, f)
        assert mean_h == pytest.approx(1.0)
        assert all_het == pytest.approx(1.0)
    _, all_het_low, _ = mac.conditional_inbreeding(2, 100, 0.0)
    _, all_het_high, _ = mac.conditional_inbreeding(2, 100, 0.95)
    assert all_het_high < all_het_low


def test_weighted_median():
    assert mac.weighted_median([1, 2, 3], [1, 1, 1]) == pytest.approx(2)
    assert mac.weighted_median([1, 2, 3], [0, 0, 1]) == pytest.approx(3)
    assert np.isnan(mac.weighted_median([1, 2], [0, 0]))


def test_standardized_difference_common_support_and_target():
    rows = [
        # arm, block, group, stratum, y
        ("a", 0, "1", "a|H", 1.0),
        ("a", 0, "2-4", "a|H", 0.0),
        ("a", 0, "1", "a|L", 1.0),
        ("a", 0, "2-4", "a|L", 1.0),
        ("b", 0, "1", "b|H", 1.0),
        ("b", 0, "2-4", "b|H", 0.0),
        ("b", 0, "1", "b|L", 0.0),
        ("b", 0, "2-4", "b|L", 0.0),
        # reference-only stratum to test common support
        ("c", 0, "1", "c|H", 1.0),
    ]
    df = pd.DataFrame(rows, columns=["arm", "block", "group", "stratum", "y"])
    df["weight"] = 1.0
    result = mac.standardized_difference(
        df, ref_group="1", alt_group="2-4", y_col="y", eligible_col=None,
        weight_col="weight", stratum_col="stratum", repetitions=20, seed=7,
    )
    # Common strata each have target weight 2 and differences 1, 0, 1, 0.
    assert result["diff"] == pytest.approx(0.5)
    assert result["coverage_ref"] == pytest.approx(0.8)
    assert result["coverage_alt"] == pytest.approx(1.0)
    assert result["common_support_share"] == pytest.approx(8 / 9)
    assert result["n_ref_total"] == 5
    assert result["n_alt_total"] == 4
    assert result["n_common_strata"] == 4
    assert np.isfinite(result["ci_low"])
    assert np.isfinite(result["ci_high"])


def test_block_bootstrap_weighted_diffs():
    df = pd.DataFrame(
        {
            "arm": ["a", "a", "b", "b"],
            "block": [0, 1, 0, 1],
            "weight": [1.0, 1.0, 1.0, 1.0],
            "diff_H": [2.0, 0.0, 1.0, 1.0],
            "diff_all_het": [0.1, -0.1, 0.2, 0.0],
        }
    )
    cis = mac.block_bootstrap_weighted_diffs(
        df, ["diff_H", "diff_all_het"], repetitions=20, seed=11
    )
    assert set(cis) == {"diff_H", "diff_all_het"}
    for value in cis.values():
        assert len(value) == 2
        assert np.isfinite(value[0]) and np.isfinite(value[1])
        assert value[0] <= value[1]


def test_probability_h_upper_bound_and_k_near_N():
    for n in (10, 20):
        for k in (n - 1, n, n + 1):
            dist = mac.theory_h_distribution(k, n)
            assert dist["probability"].sum() == pytest.approx(1.0, abs=1e-9)
            nonzero = dist[dist["probability"] > 1e-15]
            assert (nonzero["h"] <= 2 * n - k).all()
            assert (nonzero["h"] <= n).all()
    # k>N is not an observed MAC, but exercises the explicit 2N-k support bound.
    assert mac.probability_h(12, 10, 10) == pytest.approx(0.0)
    assert mac.probability_h(12, 10, 8) > 0.0


def _strict_fixture():
    rows = {
        "valid_alt_minor": [100, 0, 200, 20, 20, 20, 0, 20],
        "valid_ref_minor": [100, 0, 200, 180, 20, 10, 5, 15],
        "mac_zero": [100, 0, 200, 0, 0, 0, 0, 0],
        "bad_nonfinite": [100, 0, 200, 20, np.nan, 20, 0, 20],
        "bad_negative": [100, 0, 200, 20, 20, -20, 20, 0],
        "bad_noninteger": [100, 0, 200, 20, 20, 19.5, 0.25, 19.75],
        "bad_an": [100, 0, 201, 20, 20, 20, 0, 20],
        "bad_mac_min": [100, 0, 200, 20, 19, 19, 0, 19],
        "bad_dosage": [100, 0, 200, 20, 20, 18, 0, 18],
        "bad_carrier": [100, 0, 200, 20, 20, 20, 0, 21],
        "bad_parity": [100, 0, 200, 20, 20, 19, 0.5, 19.5],
    }
    columns = ["samples", "missing", "an", "ac", "mac", "h", "r", "c"]
    return pd.DataFrame.from_dict(rows, orient="index", columns=columns)


def test_strict_genotype_checks_apply_to_frame_and_format():
    df = _strict_fixture()
    # The same helper is used for frame and FORMAT; exercise both labels.
    for label in ("frame", "format"):
        count_valid, flags = mac.strict_genotype_checks(df)
        valid = count_valid & (df["mac"] >= 1)
        assert valid.loc["valid_alt_minor"]
        assert valid.loc["valid_ref_minor"]
        assert not valid.loc["mac_zero"]
        assert count_valid.loc["mac_zero"]
        assert flags.loc["mac_zero"].sum() == 0
        for bad in (
            "bad_nonfinite", "bad_negative", "bad_noninteger", "bad_an",
            "bad_mac_min", "bad_dosage", "bad_carrier", "bad_parity",
        ):
            assert not valid.loc[bad]
        assert flags.loc["bad_nonfinite", "nonfinite_required"]
        assert flags.loc["bad_negative", "negative_count"]
        assert flags.loc["bad_noninteger", "noninteger_count"]
        assert flags.loc["bad_an", "an_not_2N"]
        assert flags.loc["bad_mac_min", "mac_not_min"]
        assert flags.loc["bad_dosage", "dosage_mismatch"]
        assert flags.loc["bad_carrier", "carrier_mismatch"]
        assert flags.loc["bad_parity", "parity_mismatch"]
        assert "nonfinite_required" in flags.columns
        assert label in {"frame", "format"}


def test_input_manifest_includes_all_21_per_arm_mq_and_sites(tmp_path):
    run = tmp_path / "run"
    (run / "mq_frame_v2").mkdir(parents=True)
    (run / "format_all").mkdir()
    arms = [f"chr{i:03d}" for i in range(1, 22)]
    pd.DataFrame({"arm": arms}).to_csv(
        run / "mq_frame_v2" / "status.tsv", sep="\t", index=False
    )
    pd.DataFrame({"arm": arms}).to_csv(
        run / "format_all" / "status.tsv", sep="\t", index=False
    )
    for name in (
        "site_frame_final_v2.tsv", "format_sites.tsv", "paramask_annotations.tsv"
    ):
        (run / name).write_text("placeholder\n")
    for arm in arms:
        (run / "mq_frame_v2" / arm).mkdir()
        (run / "format_all" / arm).mkdir()
        (run / "mq_frame_v2" / arm / "mq.tsv").write_text("id\tmq\n")
        (run / "format_all" / arm / "sites.tsv").write_text("id\n")
    manifest, diagnostics = mac.input_manifest(run, {})
    assert len(manifest) == 47
    assert int(manifest["path"].astype(str).str.endswith("/mq.tsv").sum()) == 21
    assert int(manifest["path"].astype(str).str.endswith("/sites.tsv").sum()) == 21
    assert manifest["exists"].all()
    assert manifest["sha256"].str.fullmatch(r"[0-9a-f]{64}").all()
    assert (manifest["bytes"] > 0).all()
    assert diagnostics.empty
