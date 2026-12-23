import importlib.util
from pathlib import Path

import pandas as pd

MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "mac_null_r1_review.py"
spec = importlib.util.spec_from_file_location("mac_null_r1_review", MODULE_PATH)
review = importlib.util.module_from_spec(spec)
spec.loader.exec_module(review)


def test_selected_summary_returns_only_requested_heldout_bins():
    rows = []
    for mac_bin in ("1", "2", "3", "4", "5", "10", "11-19"):
        rows.append(
            {
                "split": "heldout",
                "subgenome": "all",
                "mac_bin": mac_bin,
                "n_sites": 1,
                "MAF": 0.1,
                "Ho": 0.2,
                "H_C": 0.3,
                "H_MAC": 0.4,
            }
        )
    rows.append(
        {
            "split": "discovery",
            "subgenome": "all",
            "mac_bin": "1",
            "n_sites": 1,
            "MAF": 0.1,
            "Ho": 0.2,
            "H_C": 0.3,
            "H_MAC": 0.4,
        }
    )
    out = review.selected_summary(pd.DataFrame(rows))
    assert out["mac_bin"].tolist() == ["1", "2", "3", "4", "5", "10"]
    assert set(out["scope_note"]) == {review.SCOPE_NOTE}
    assert list(out.columns) == [
        "split", "subgenome", "mac_bin", "n_sites", "MAF", "Ho", "H_C",
        "scope_note",
    ]


def test_selected_technical_returns_requested_outcomes():
    rows = []
    for outcome in ("mq_low30", "paramask_multi", "call_fail80", "call_rate_mean", "mq_unknown"):
        rows.append(
            {
                "source": "frame",
                "split": "heldout",
                "subgenome": "all",
                "comparison": "1_vs_5-10",
                "outcome": outcome,
                "diff_pp": 1.0,
                "ci_low_pp": 0.0,
                "ci_high_pp": 2.0,
                "coverage_ref": 1.0,
                "coverage_alt": 1.0,
                "common_support_share": 1.0,
                "n_ref_total": 1,
                "n_alt_total": 2,
            }
        )
    out = review.selected_technical(pd.DataFrame(rows))
    assert out["outcome"].tolist() == [
        "mq_low30", "paramask_multi", "call_fail80", "call_rate_mean"
    ]
    assert set(out["scope_note"]) == {review.SCOPE_NOTE}


def test_exclusion_diagnostics_counts_are_explicit():
    mac = review._load_main()
    df = pd.DataFrame(
        [
            [100, 0, 200, 20, 20, 20, 0, 20],
            [100, 0, 200, 0, 0, 0, 0, 0],
            [100, 0, 200, 20, float("nan"), 20, 0, 20],
        ],
        columns=["samples", "missing", "an", "ac", "mac", "h", "r", "c"],
        index=["valid", "zero", "bad"],
    )
    count_valid, flags = mac.strict_genotype_checks(df)
    table = review.exclusion_diagnostics(
        flags, count_valid, df, "frame", mac.STRICT_CHECK_DESCRIPTIONS
    )
    metrics = dict(zip(table["metric"], table["n_rows"]))
    assert metrics["rows_total"] == 3
    assert metrics["count_valid_rows"] == 2
    assert metrics["count_invalid_rows"] == 1
    assert metrics["mac_zero_rows"] == 1
    assert metrics["valid_mac_ge1_rows"] == 1
    assert metrics["fail_nonfinite_required"] == 1
    assert set(table["scope_note"]) == {review.SCOPE_NOTE}


def test_compare_tables_detects_identical_and_changed_values():
    old = pd.DataFrame(
        {"split": ["heldout"], "subgenome": ["all"], "mac_bin": ["1"],
         "MAF": [0.1], "flag": [True]}
    )
    new = old.copy()
    result = review._compare_tables(old, new, ["split", "subgenome", "mac_bin"])
    assert result["match"]
    assert result["max_abs_diff"] == 0.0
    changed = old.copy()
    changed.loc[0, "MAF"] = 0.11
    result = review._compare_tables(changed, new, ["split", "subgenome", "mac_bin"])
    assert not result["match"]
    assert result["max_abs_diff"] > 0.0
