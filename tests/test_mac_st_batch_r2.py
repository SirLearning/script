import math

from scripts.mac_st_batch_scan_r2 import (
    parse_run_lane_token,
    split_list,
    summarize_sample,
)


def _summary(**overrides):
    base = dict(
        sample="S1",
        bam="/bam1/ABD/S1.bam",
        coverage=3.5,
        study_source_value="ABD",
        rg_count=2,
        platforms=["DNBSEQ"],
        run_lanes=["R1_L1", "R1_L2"],
        sm_ids=["S1"],
        pu_raw=["R1_L1_libA", "R1_L2_libA"],
    )
    base.update(overrides)
    return summarize_sample(**base)


def test_run_lane_token_parser():
    assert parse_run_lane_token("R1_L3") == ("R1", 3)
    assert parse_run_lane_token("EXC_PE_300bp_AB061DABXX_CGATGT_L6") == (
        "EXC_PE_300bp_AB061DABXX_CGATGT", 6
    )
    assert parse_run_lane_token("R1_Lx") is None
    assert parse_run_lane_token("R1") is None


def test_split_list_handles_missing_and_deduplicates():
    assert split_list(None) == []
    assert split_list(float("nan")) == []
    assert split_list("b;a;a") == ["a", "b"]


def test_multi_lane_same_run_is_complete_run_lane_group_not_mixed():
    one = _summary()
    two = _summary(sample="S2")
    assert one["n_runs"] == 1
    assert one["n_run_lanes"] == 2
    assert one["multi_run_lane"] is True
    assert one["mixed_run"] is False
    assert one["run_lane_primary_eligible"] is True
    assert one["run_combo_eligible"] is True
    assert one["run_lane_primary_group"] == "ABD|R1_L1;R1_L2"
    assert one["run_combo_group"] == "ABD|R1"
    assert one["run_lane_primary_group"] == two["run_lane_primary_group"]


def test_mixed_run_is_excluded_primary_but_stratified_by_complete_run_set():
    mixed = _summary(
        sample="S3", run_lanes=["R1_L1", "R2_L2"],
        pu_raw=["R1_L1_libA", "R2_L2_libA"],
    )
    assert mixed["n_runs"] == 2
    assert mixed["mixed_run"] is True
    assert mixed["run_lane_primary_eligible"] is False
    assert mixed["run_combo_eligible"] is True
    assert mixed["run_lane_primary_group"] == ""
    assert mixed["run_combo_group"] == "ABD|R1;R2"
    # A different complete set is a different stratum.
    other = _summary(
        sample="S4", run_lanes=["R1_L1", "R3_L3"],
        pu_raw=["R1_L1_libA", "R3_L3_libA"],
    )
    assert other["run_combo_group"] != mixed["run_combo_group"]


def test_unparsed_pu_and_multi_source_are_ineligible():
    unparsed = _summary(
        sample="S5", run_lanes=["R1_L1"],
        pu_raw=["R1_L1_libA", "not-a-run-lane"],
    )
    assert unparsed["has_unparsed_pu"] is True
    assert unparsed["run_lane_primary_eligible"] is False
    assert unparsed["run_combo_eligible"] is False

    multi_platform = _summary(
        sample="S6", platforms=["DNBSEQ", "ILLUMINA"],
        run_lanes=["R1_L1"], pu_raw=["R1_L1_libA"],
    )
    assert multi_platform["multi_platform"] is True
    assert multi_platform["run_lane_primary_eligible"] is False
    multi_sm = _summary(
        sample="S7", sm_ids=["S7", "S7_other"],
        run_lanes=["R1_L1"], pu_raw=["R1_L1_libA"],
    )
    assert multi_sm["multi_sm"] is True
    assert multi_sm["run_lane_primary_eligible"] is False


def test_source_is_part_of_the_comparability_group():
    abd = _summary(sample="S8", study_source_value="ABD")
    nature = _summary(sample="S9", study_source_value="Nature")
    assert abd["run_lane_primary_group"] == "ABD|R1_L1;R1_L2"
    assert nature["run_lane_primary_group"] == "Nature|R1_L1;R1_L2"
    assert abd["run_lane_primary_group"] != nature["run_lane_primary_group"]


def test_no_pu_is_not_evaluated_as_run_lane():
    none = _summary(
        sample="S10", run_lanes=[], pu_raw=[], sm_ids=["S10"],
        rg_count=1,
    )
    assert none["has_pu"] is False
    assert none["has_run_lane"] is False
    assert none["run_lane_primary_eligible"] is False
    assert none["run_combo_eligible"] is False
    assert math.isnan(none["coverage"]) is False
