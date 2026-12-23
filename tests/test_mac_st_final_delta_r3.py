"""Focused tests for the chr001 final-delta bin and BH-boundary helpers."""

from __future__ import annotations

import numpy as np
import pandas as pd

from scripts.mac_st_batch import _bh
from scripts.mac_st_final_delta_r3 import bh_boundary, bin_summary, mac_bin


def test_mac_bin_edges():
    expected = {
        3: "3", 4: "4", 5: "5-9", 9: "5-9", 10: "10-19", 19: "10-19",
        20: "20-49", 49: "20-49", 50: "50+", 3152: "50+",
    }
    for value, label in expected.items():
        assert mac_bin(value) == label


def test_bin_summary_separates_counts_and_ad_missing():
    base = {
        "mac_bin": ["3", "3", "4"],
        "common_testable": [True, True, True],
        "common_p": [0.01, 0.50, 0.02],
        "common_q": [0.02, 0.60, 0.03],
        "common_n_total": [20, 20, 20],
        "common_n_valid_ad": [18, 17, 19],
        "common_n_positive_depth": [18, 17, 19],
        "common_n_ad_missing": [2, 3, 1],
        "common_n_gt_missing_ad_present": [0, 0, 0],
        "common_n_gt_present_ad_missing": [0, 0, 0],
        "common_n_gt_missing_ad_missing": [2, 3, 1],
        "common_n_zero_depth_ad_present": [0, 0, 0],
        "common_n_gt_code4": [0, 0, 0],
        "common_n_carrier_alt": [1, 2, 3],
        "subgenome": ["A", "A", "B"],
    }
    out = bin_summary(pd.DataFrame(base)).set_index("mac_bin")
    assert out.loc["3", "n_sites"] == 2
    assert out.loc["3", "n_p_le_0.01"] == 1
    assert out.loc["3", "n_q_le_0.05"] == 1
    assert out.loc["3", "n_ad_missing_cells"] == 5
    assert np.isclose(out.loc["3", "ad_missing_rate"], 5 / 40)
    assert out.loc["4", "n_subgenome_B"] == 1
    assert out.loc["4", "n_p_and_q"] == 0


def test_bh_boundary_reports_m_and_local_sensitivity():
    p = [0.001, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10]
    q = _bh(np.asarray(p, dtype=float))
    rows = []
    for i, (pv, qv) in enumerate(zip(p, q)):
        rows.append({
            "id": f"site{i}", "chrom": "chr001", "pos": i + 1,
            "subgenome": "A", "split": "discovery", "mac_bin": "3",
            "common_mac": 3, "common_p": pv, "common_q": qv,
        })
    summary, sites = bh_boundary(pd.DataFrame(rows), 999, 999)
    assert summary["bh_m_tests"] == 10
    assert summary["n_p_le_0.01"] == 1
    assert summary["q_boundary"]["rank_max_q_le_0.05"] <= 10
    assert "local_sensitivity_max_q_le" in summary["q_boundary"]
    assert len(sites) == 10
    assert {"rank", "common_p", "common_q", "mc_se_p_approx"} <= set(sites.columns)
