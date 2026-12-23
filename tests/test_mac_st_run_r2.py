import pandas as pd

from scripts.mac_st_batch_run_r2 import (
    add_group_columns,
    exact_lane_group_table,
    source_platform_table,
    token_sharing_table,
)


def _frame():
    rows = [
        # two comparable single-run samples in the same source/platform/run
        dict(sample="a", study_source="ABD", platform_norm="BGI", run_combo="R1",
             run_lane_combo="R1_L1;R1_L2", n_run_lanes=2, run_combo_eligible=True,
             mixed_run=False, run_lane_primary_eligible=True, has_run_lane=True,
             has_pu=True),
        dict(sample="b", study_source="ABD", platform_norm="BGI", run_combo="R1",
             run_lane_combo="R1_L3;R1_L4", n_run_lanes=2, run_combo_eligible=True,
             mixed_run=False, run_lane_primary_eligible=True, has_run_lane=True,
             has_pu=True),
        # same source but a different platform
        dict(sample="c", study_source="ABD", platform_norm="MGISEQ", run_combo="R1",
             run_lane_combo="R1_L1;R1_L2", n_run_lanes=2, run_combo_eligible=True,
             mixed_run=False, run_lane_primary_eligible=True, has_run_lane=True,
             has_pu=True),
        # same source/platform but a different single run
        dict(sample="d", study_source="ABD", platform_norm="BGI", run_combo="R2",
             run_lane_combo="R2_L1;R2_L2", n_run_lanes=2, run_combo_eligible=True,
             mixed_run=False, run_lane_primary_eligible=True, has_run_lane=True,
             has_pu=True),
        # two mixed-run samples sharing the complete run set; excluded primary
        dict(sample="e", study_source="ABD", platform_norm="BGI",
             run_combo="R3;R4", run_lane_combo="R3_L1;R4_L2", n_run_lanes=2,
             run_combo_eligible=True, mixed_run=True,
             run_lane_primary_eligible=False, has_run_lane=True, has_pu=True),
        dict(sample="f", study_source="ABD", platform_norm="BGI",
             run_combo="R3;R4", run_lane_combo="R3_L3;R4_L4", n_run_lanes=2,
             run_combo_eligible=True, mixed_run=True,
             run_lane_primary_eligible=False, has_run_lane=True, has_pu=True),
        # no parsed run-lane
        dict(sample="g", study_source="ABD", platform_norm="BGI", run_combo="",
             run_lane_combo="", n_run_lanes=0, run_combo_eligible=False,
             mixed_run=False, run_lane_primary_eligible=False, has_run_lane=False,
             has_pu=False),
    ]
    return add_group_columns(pd.DataFrame(rows))


def test_primary_groups_require_same_source_platform_and_single_run():
    df = _frame().set_index("sample")
    assert df.loc["a", "primary_group"] == df.loc["b", "primary_group"]
    assert df.loc["a", "primary_group_size"] == 2
    assert bool(df.loc["a", "primary_comparable"])
    assert df.loc["c", "primary_group"] != df.loc["a", "primary_group"]
    assert df.loc["c", "primary_group_size"] == 1
    assert not bool(df.loc["c", "primary_comparable"])
    assert not bool(df.loc["d", "primary_comparable"])
    assert not bool(df.loc["g", "primary_eligible"])


def test_mixed_run_is_excluded_primary_but_kept_in_complete_run_set_group():
    df = _frame().set_index("sample")
    assert not bool(df.loc["e", "primary_eligible"])
    assert df.loc["e", "primary_group"] == ""
    assert bool(df.loc["e", "sensitivity_eligible"])
    assert df.loc["e", "sensitivity_group"] == df.loc["f", "sensitivity_group"]
    assert df.loc["e", "sensitivity_group_size"] == 2
    assert bool(df.loc["e", "sensitivity_comparable"])
    # Single-run groups are also complete run-set groups in this frame.
    assert df.loc["a", "sensitivity_group"] == "ABD|BGI|R1"
    assert df.loc["a", "sensitivity_group_size"] == 2


def test_exact_lane_sets_are_singletons_even_when_primary_run_group_is_shared():
    df = _frame().set_index("sample")
    assert df.loc["a", "exact_lane_group"] != df.loc["b", "exact_lane_group"]
    assert not bool(df.loc["a", "exact_lane_comparable"])
    assert bool(df.loc["a", "primary_comparable"])
    assert not bool(df.loc["a", "single_lane_eligible"])
    groups = exact_lane_group_table(_frame())
    assert not groups["comparable_n_ge_2"].any()


def test_source_platform_denominator_table_counts_primary_and_sensitivity():
    df = _frame()
    table = source_platform_table(df)
    bgi = table[(table["study_source"] == "ABD") & (table["platform"] == "BGI")].iloc[0]
    assert bgi["n_primary_eligible"] == 3  # a,b,d + mixed excluded
    assert bgi["n_primary_comparable"] == 2  # a,b
    assert bgi["n_sensitivity_comparable"] == 4  # a,b + e,f
    assert bgi["n_exact_lane_comparable"] == 0


def test_token_table_ignores_empty_missing_tokens():
    df = _frame()
    tokens = token_sharing_table(df)
    assert (tokens["run_lane_token"] == "nan").sum() == 0
    assert set(tokens["run_lane_token"]) >= {"R1_L1", "R3_L1"}
    shared = tokens.set_index("run_lane_token")["n_samples"]
    assert shared["R1_L1"] == 2  # a and c
    assert shared["R3_L1"] == 1
    # No missing sentinel is counted.
    assert tokens["n_samples"].sum() == 12
