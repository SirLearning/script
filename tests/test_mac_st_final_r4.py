"""Focused unit checks for R4 duplicate removal and BH recomputation."""

from __future__ import annotations

import math

import pandas as pd

from scripts.mac_st_final_r4 import assert_eq_pairs, dedupe_tests


def test_dedupe_tests_drops_gt_alias_and_recomputes_family_and_within_bh():
    rows = [
        ("P1", "ad_missing_rate", 1.0, 0.01, 0.99, 0.99),
        ("P1", "bed_gt_missing_rate", 1.0, 0.01, 0.99, 0.99),
        ("P1", "single_alt_support_rate", 1.0, 0.04, 0.99, 0.99),
        ("P1", "low_mac_carrier_rate", math.nan, math.nan, math.nan, math.nan),
        ("P2", "ad_missing_rate", 1.0, 0.03, 0.99, 0.99),
        ("P2", "bed_gt_missing_rate", 1.0, 0.03, 0.99, 0.99),
        ("P2", "single_alt_support_rate", 1.0, 0.20, 0.99, 0.99),
    ]
    tests = pd.DataFrame(rows, columns=[
        "platform", "metric", "F", "p", "q_bh_family", "q_bh_within_platform",
    ])
    kept, dropped, summary = dedupe_tests(tests, "unit")
    assert summary["n_tests_attempted_before"] == 7
    assert summary["n_finite_before"] == 6
    assert summary["n_duplicate_finite_dropped"] == 2
    assert summary["n_finite_after_unique"] == 4
    assert summary["bh_family_m"] == 4
    assert summary["bh_within_platform_m_by_platform"] == {"P1": 2, "P2": 2}
    assert summary["n_q_family_le_0_05"] == 1
    assert summary["n_q_within_platform_le_0_05"] == 2
    assert len(dropped) == 2
    assert "ad_missing_rate" in set(kept["metric"])
    assert "bed_gt_missing_rate" not in set(kept["metric"])
    assert "q_bh_family_old_deprecated" in kept.columns


def test_dedupe_tests_without_platform_keeps_one_bh_family():
    rows = [
        ("ad_missing_rate", 44.0, 1e-10, 1e-9),
        ("bed_gt_missing_rate", 44.0, 1e-10, 1e-9),
        ("depth_mean_valid", 125.0, 1e-20, 1e-19),
        ("single_alt_support_rate", 4.9, 0.002, 0.003),
    ]
    tests = pd.DataFrame(rows, columns=["metric", "F", "p", "q"])
    kept, dropped, summary = dedupe_tests(tests, "unit_fallback")
    assert summary["n_finite_before"] == 4
    assert summary["n_duplicate_finite_dropped"] == 1
    assert summary["n_finite_after_unique"] == 3
    assert summary["bh_within_platform_m_by_platform"] == {}
    assert len(dropped) == 1
    assert "q_bh_family_new" in kept.columns
    assert "platform" not in kept.columns


def test_assert_eq_pairs_rejects_nonidentical_statistics():
    equal = pd.DataFrame({"F": [1.0, 1.0], "p": [0.01, 0.01]})
    unequal = pd.DataFrame({"F": [1.0, 1.0], "p": [0.01, 0.02]})
    assert assert_eq_pairs(equal, "ad_missing_rate", "bed_gt_missing_rate", "equal") is True
    assert assert_eq_pairs(unequal, "ad_missing_rate", "bed_gt_missing_rate", "unequal") is False
