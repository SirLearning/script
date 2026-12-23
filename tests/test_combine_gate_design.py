"""Unit tests for the combine merge-gate design helpers.

These cover the pure pieces: subgenome reduction, the segment caller, the AUC /
best-bar statistics, and the bar-sweep bookkeeping. The report writers only add
file I/O and plotting on top of them.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.sample.combine_gate_design import (
    _quantile_guides,
    bad_breadth_report,
    bad_breadth_table,
    coverage_filtered_scan_report,
    prepare_cohort_scan_inputs,
    bar_relaxation_drilldown,
    judged_bad_share_report,
    threshold_relaxation_report,
    _auc,
    _best_bar,
    _has_segment,
    _linear_frame_values,
    aggregate_identical_runs,
    bad_length_stacked_figure,
    bar_sweep_table,
    density_crossover,
    identical_run_summary,
    ploidy_bar_sweep_table,
    segment_rate_table,
    subgenome_ibs,
    summarise_distribution,
    three_gate_decision_report,
    window_density_ratio_table,
)


def test_subgenome_ibs_reduces_over_shared_subgenomes():
    text = "A:0.9990;B:0.9994;D:0.9900"
    assert subgenome_ibs(text, "ABD", reduce="min") == pytest.approx(0.9900)
    assert subgenome_ibs(text, "AB", reduce="min") == pytest.approx(0.9990)
    assert subgenome_ibs(text, "AB", reduce="mean") == pytest.approx(0.9992)
    assert np.isnan(subgenome_ibs("", "AB"))
    assert np.isnan(subgenome_ibs("A:notanumber", "A"))


def test_has_segment_needs_length_sites_and_coverage():
    # Twelve consecutive 1 Mb low windows: 12 Mb, well above a 5 Mb floor.
    positions = np.arange(0, 12 * 1_000_000, 1_000_000, dtype=np.int64)
    comp = np.full(positions.size, 120, dtype=np.int64)
    low = np.full(positions.size, 0.90, dtype=np.float64)
    arrays = (positions, comp, low)

    assert _has_segment(
        arrays, low=0.95, min_run_mb=5.0, min_comp=100,
        min_sites=500, skip=1, min_covered=0.5,
    )
    # One long run is not required to reach the site floor twice over.
    assert not _has_segment(
        arrays, low=0.95, min_run_mb=20.0, min_comp=100,
        min_sites=500, skip=1, min_covered=0.5,
    )
    # A window with too few informative sites cannot start a segment.
    sparse = (positions, np.full(positions.size, 10, dtype=np.int64), low)
    assert not _has_segment(
        sparse, low=0.95, min_run_mb=5.0, min_comp=100,
        min_sites=500, skip=1, min_covered=0.5,
    )
    # The IBS floor is respected.
    assert not _has_segment(
        (positions, comp, np.full(positions.size, 0.99)),
        low=0.95, min_run_mb=5.0, min_comp=100,
        min_sites=500, skip=1, min_covered=0.5,
    )


def test_has_segment_joins_one_missing_window_but_not_two():
    positions = np.array([0, 1_000_000, 3_000_000, 4_000_000], dtype=np.int64)
    comp = np.full(4, 120, dtype=np.int64)
    low = np.full(4, 0.90, dtype=np.float64)
    # Windows at 0 and 1 Mb, then a 1 Mb hole, then 3 and 4 Mb: one run of 5 Mb.
    assert _has_segment(
        (positions, comp, low), low=0.95, min_run_mb=5.0, min_comp=100,
        min_sites=400, skip=1, min_covered=0.4,
    )
    # Skip 0 forbids bridging the hole.
    assert not _has_segment(
        (positions, comp, low), low=0.95, min_run_mb=5.0, min_comp=100,
        min_sites=400, skip=0, min_covered=0.4,
    )


def test_auc_and_best_bar_are_separated_and_tie_safe():
    positive = np.array([0.9995, 0.9998])
    negative = np.array([0.50, 0.9994, 0.9996])
    # 0.9995 beats 0.50 and 0.9994 but not 0.9996; 0.9998 beats all three.
    assert _auc(positive, negative) == pytest.approx(5.0 / 6.0)
    assert np.isnan(_auc(np.array([np.nan]), negative))

    bar, accuracy = _best_bar(
        np.array([0.9990, 0.9995]), np.array([0.50, 0.9980])
    )
    assert bar == pytest.approx(0.9990)
    assert accuracy == pytest.approx(1.0)

    # Perfectly separable tie: the bar can sit on the lowest duplicate.
    bar, accuracy = _best_bar(np.array([0.999, 0.999]), np.array([0.99]))
    assert bar == pytest.approx(0.999)
    assert accuracy == pytest.approx(1.0)


def _genome_table() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "window_set": ["dup", "dup", "dup", "fail", "fail"],
            "pair": ["a", "b", "c", "d", "e"],
            "worst": [0.9995, 0.9992, 0.9900, 0.9989, 0.5000],
        }
    )


def test_bar_sweep_counts_duplicates_lost_and_reference_merged():
    sweep = bar_sweep_table(
        _genome_table(), mod="inter", bars=(0.990, 0.999, 0.9995)
    ).set_index("bar")

    assert sweep.loc[0.990, "dup_lost"] == 0
    assert sweep.loc[0.999, "dup_lost"] == 1
    assert sweep.loc[0.999, "dup_total"] == 3
    assert sweep.loc[0.9995, "dup_lost"] == 2
    # The one released keep-apart pair that clears 0.99 stops clearing 0.999.
    assert sweep.loc[0.990, "keep_merged"] == 1
    assert sweep.loc[0.999, "keep_merged"] == 0


def test_bar_sweep_records_random_and_watkins_columns():
    sweep = bar_sweep_table(
        _genome_table(),
        mod="inter",
        bars=(0.999,),
        random_values=np.array([0.5, 0.9991]),
        watkins_values=np.array([0.995, 0.9999]),
    )
    assert sweep.loc[0, "random_above_frac"] == pytest.approx(0.5)
    assert sweep.loc[0, "watkins_below_frac"] == pytest.approx(0.5)


def test_segment_rate_table_counts_pairs_per_set():
    rows = []
    for pair, tag, low in (("p1", "dup", 0.90), ("p2", "fail", 0.90),
                           ("p3", "fail", 0.99)):
        for index in range(6):
            rows.append(
                {
                    "window_set": tag,
                    "pair": pair,
                    "subgenome": "A",
                    "bin_start": index * 1_000_000,
                    "n_comp": 120,
                    "n_match": 120 if low > 0.95 else 100,
                    "hom_ibs": low,
                    "is_tested": True,
                }
            )
    table = segment_rate_table(
        pd.DataFrame(rows),
        mod="inter",
        lows=(0.95, 0.89),
        min_runs=(5.0,),
        min_sites=100,
    ).set_index("low")

    # At 0.95 only the 0.90 windows are low: one duplicate and one failed pair.
    assert table.loc[0.95, "dup_pairs_with_segment"] == 1
    assert table.loc[0.95, "fail_pairs_with_segment"] == 1
    assert table.loc[0.95, "dup_total"] == 1
    # At 0.89 nothing reaches the floor.
    assert table.loc[0.89, "dup_pairs_with_segment"] == 0
    assert table.loc[0.89, "fail_pairs_with_segment"] == 0


def test_segment_rate_counts_a_pair_once_across_subgenomes():
    """A pair with a segment on both A and D is one pair, not two."""
    rows = []
    for subgenome in ("A", "D"):
        for index in range(6):
            rows.append(
                {
                    "window_set": "dup",
                    "pair": "p1",
                    "subgenome": subgenome,
                    "bin_start": index * 1_000_000,
                    "n_comp": 120,
                    "n_match": 100,
                    "hom_ibs": 0.90,
                    "is_tested": True,
                }
            )
    table = segment_rate_table(
        pd.DataFrame(rows), mod="inter", lows=(0.95,), min_runs=(5.0,),
        min_sites=100,
    )
    assert table.loc[0, "dup_pairs_with_segment"] == 1
    assert table.loc[0, "dup_total"] == 1
    assert table.loc[0, "dup_frac"] == pytest.approx(1.0)


def _ratio_bins() -> pd.DataFrame:
    """Two populations whose densities swap rank at 0.9940."""
    rows = []
    # A duplicate-dominated band just below 1.0 and a keep-apart-dominated one
    # further down; exact 1.0 dominates both and must be excluded from bins.
    for low, dup_n, fail_n in (
        (0.9940, 120, 80),   # duplicates denser
        (0.9935, 80, 120),   # keep-apart denser
    ):
        for tag, count in (("dup", dup_n), ("fail", fail_n)):
            for _ in range(count):
                rows.append(
                    {
                        "window_set": tag,
                        "pair": "p",
                        "subgenome": "A",
                        "bin_start": 0,
                        "n_comp": 100,
                        "n_match": 100,
                        "hom_ibs": low,
                        "is_tested": True,
                    }
                )
    for tag, count in (("dup", 400), ("fail", 400)):
        for _ in range(count):
            rows.append(
                {
                    "window_set": tag,
                    "pair": "p",
                    "subgenome": "A",
                    "bin_start": 0,
                    "n_comp": 100,
                    "n_match": 100,
                    "hom_ibs": 1.0,
                    "is_tested": True,
                }
            )
    return pd.DataFrame(rows)


def test_density_ratio_ignores_identical_windows_and_finds_crossover():
    table = window_density_ratio_table(
        _ratio_bins(),
        mod="only",
        low_edge=0.9900,
        high_edge=1.0,
        band_width=0.0005,
    )
    # Shares are over all windows, so the 400 identical windows stay in the
    # denominator even though they are excluded from the bins.
    dup_total = 400 + 120 + 80
    band = table.loc[table["band_low"].round(4) == 0.9940]
    assert band["dup_n"].iloc[0] == 120
    assert band["dup_share"].iloc[0] == pytest.approx(120 / dup_total)
    assert density_crossover(table) == pytest.approx(0.9940, abs=1e-4)


def test_density_crossover_is_nan_when_duplicates_never_dominate():
    table = pd.DataFrame(
        {
            "band_low": [0.9980, 0.9975, 0.9970],
            "band_high": [0.9985, 0.9980, 0.9975],
            "band_mid": [0.99825, 0.99775, 0.99725],
            "dup_n": [10, 20, 30],
            "fail_n": [20, 40, 60],
            "dup_share": [0.01, 0.02, 0.03],
            "fail_share": [0.02, 0.04, 0.06],
            "ratio": [2.0, 2.0, 2.0],
            "dup_cum_below": [0.0, 0.01, 0.03],
            "fail_cum_below": [0.0, 0.01, 0.03],
        }
    )
    assert np.isnan(density_crossover(table))


def test_density_crossover_skips_empty_top_bands():
    """A band with no data is not evidence and must not stop the walk."""
    table = pd.DataFrame(
        {
            "band_low": [0.9990, 0.9985, 0.9980],
            "band_high": [0.9995, 0.9990, 0.9985],
            "band_mid": [0.99925, 0.99875, 0.99825],
            "dup_n": [0, 50, 40],
            "fail_n": [0, 40, 60],
            "dup_share": [0.0, 0.02, 0.016],
            "fail_share": [0.0, 0.016, 0.024],
            "ratio": [np.nan, 0.8, 1.5],
            "dup_cum_below": [0.0, 0.0, 0.02],
            "fail_cum_below": [0.0, 0.0, 0.016],
        }
    )
    assert density_crossover(table) == pytest.approx(0.9985)


def test_identical_runs_bridge_one_gap_but_not_two():
    def frame(ibs_by_index: dict[int, float], n: int = 10) -> pd.DataFrame:
        rows = []
        for index in range(n):
            bad = index in ibs_by_index
            rows.append(
                {
                    "window_set": "dup",
                    "pair": "p1",
                    "subgenome": "A",
                    "chrom": "1A",
                    "bin_start": index * 1_000_000,
                    "n_comp": 10 if bad else 120,
                    "n_match": 9 if bad else 120,
                    "hom_ibs": ibs_by_index[index] if bad else 1.0,
                    "is_tested": True,
                }
            )
        return pd.DataFrame(rows)

    # A single gap that still reaches the bridge floor keeps one run.
    bridged = identical_run_summary(frame({4: 0.99}), bridge_min=0.985)
    assert bridged.loc[0, "n_runs"] == 1
    assert bridged.loc[0, "longest_run_mb"] == pytest.approx(10.0)
    assert bridged.loc[0, "n_bad_segments"] == 0

    # The same gap below the floor splits the pair.
    split = identical_run_summary(frame({4: 0.98}), bridge_min=0.985)
    assert split.loc[0, "n_runs"] == 2
    assert split.loc[0, "longest_run_mb"] == pytest.approx(5.0)
    assert split.loc[0, "n_bad_segments"] == 1
    assert split.loc[0, "total_bad_mb"] == pytest.approx(1.0)

    # Two consecutive gaps cannot both be tolerated.
    two = identical_run_summary(frame({4: 0.99, 5: 0.99}, n=11), bridge_min=0.985)
    assert two.loc[0, "n_runs"] == 2
    assert two.loc[0, "n_bad_segments"] == 1
    assert two.loc[0, "total_bad_mb"] == pytest.approx(2.0)


def test_identical_runs_count_large_bad_stretches_only():
    rows = []
    # 20 identical windows, then a 6-window (6 Mb) bad block, then 5 identical.
    for index in range(31):
        bad = 20 <= index < 26
        rows.append(
            {
                "window_set": "dup",
                "pair": "p1",
                "subgenome": "A",
                "chrom": "1A",
                "bin_start": index * 1_000_000,
                "n_comp": 50 if bad else 120,
                "n_match": 40 if bad else 120,
                "hom_ibs": 0.9 if bad else 1.0,
                "is_tested": True,
            }
        )
    summary = identical_run_summary(pd.DataFrame(rows), bridge_min=0.985)
    assert summary.loc[0, "n_bad_segments"] == 1
    assert summary.loc[0, "n_bad_ge_2mb"] == 1
    assert summary.loc[0, "n_bad_ge_5mb"] == 1
    assert summary.loc[0, "longest_bad_mb"] == pytest.approx(6.0)


def test_aggregate_identical_runs_sums_across_subgenomes():
    per_sg = pd.DataFrame(
        {
            "window_set": ["dup", "dup"],
            "pair": ["p1", "p1"],
            "subgenome": ["A", "D"],
            "n_windows": [10, 10],
            "n_identical_windows": [9, 8],
            "span_mb": [10.0, 10.0],
            "n_tested_windows": [9, 10],
            "judged_mb": [9.0, 10.0],
            "n_bad_judged_windows": [1, 2],
            "bad_judged_mb": [1.0, 2.0],
            "longest_bad_judged_mb": [1.0, 2.0],
            "n_runs": [2, 3],
            "total_run_mb": [9.0, 8.0],
            "longest_run_mb": [5.0, 4.0],
            "n_bad_segments": [1, 2],
            "n_bad_ge_2mb": [0, 1],
            "n_bad_ge_5mb": [0, 0],
            "total_bad_mb": [1.0, 2.0],
            "longest_bad_mb": [1.0, 2.0],
            "bad_frac": [0.1, 0.2],
        }
    )
    pairs = aggregate_identical_runs(per_sg)
    assert len(pairs) == 1
    row = pairs.iloc[0]
    assert row["n_runs"] == 5
    assert row["n_bad_segments"] == 3
    assert row["n_bad_ge_2mb"] == 1
    assert row["longest_bad_mb"] == pytest.approx(2.0)
    assert row["total_bad_mb"] == pytest.approx(3.0)
    assert row["bad_frac"] == pytest.approx(3.0 / 20.0)
    assert row["judged_mb"] == pytest.approx(19.0)
    assert row["bad_judged_mb"] == pytest.approx(3.0)
    assert row["bad_frac_judged"] == pytest.approx(3.0 / 19.0)
    assert row["identical_frac_judged"] == pytest.approx(1 - 3.0 / 19.0)


def test_good_min_relaxes_the_window_floor():
    """Two consecutive noisy windows break a run at floor 1.0, not at 0.985."""
    rows = []
    for index in range(10):
        noisy = index in (4, 5)
        rows.append(
            {
                "window_set": "dup",
                "pair": "p1",
                "subgenome": "A",
                "chrom": "1A",
                "bin_start": index * 1_000_000,
                "n_comp": 130,
                "n_match": 129 if noisy else 130,
                "hom_ibs": 0.99 if noisy else 1.0,
                "is_tested": True,
            }
        )
    frame = pd.DataFrame(rows)

    # Two gaps in a row cannot be bridged, so the strict floor splits the pair.
    strict = identical_run_summary(frame, bridge_min=0.985, good_min=1.0)
    assert strict.loc[0, "n_runs"] == 2
    assert strict.loc[0, "longest_bad_mb"] == pytest.approx(2.0)

    # At the measured noise floor the same windows are continuous.
    relaxed = identical_run_summary(frame, bridge_min=0.985, good_min=0.985)
    assert relaxed.loc[0, "n_runs"] == 1
    assert relaxed.loc[0, "longest_bad_mb"] == pytest.approx(0.0)


def test_close_bad_gap_absorbs_a_lone_identical_island():
    """A single identical window between two bad stretches joins them."""
    rows = []
    for index in range(11):
        bad = index in (2, 3, 5, 6, 7)
        rows.append(
            {
                "window_set": "dup",
                "pair": "p1",
                "subgenome": "A",
                "chrom": "1A",
                "bin_start": index * 1_000_000,
                "n_comp": 40 if bad else 130,
                "n_match": 30 if bad else 130,
                "hom_ibs": 0.90 if bad else 1.0,
                "is_tested": True,
            }
        )
    frame = pd.DataFrame(rows)

    plain = identical_run_summary(frame, bridge_min=0.985, good_min=1.0)
    assert plain.loc[0, "n_bad_segments"] == 2
    assert plain.loc[0, "longest_bad_mb"] == pytest.approx(3.0)

    closed = identical_run_summary(
        frame, bridge_min=0.985, good_min=1.0, close_bad_gap_windows=1
    )
    assert closed.loc[0, "n_bad_segments"] == 1
    # The absorbed island is inside the stretch: 2,3 + island 4 + 5,6,7 = 6 Mb.
    assert closed.loc[0, "longest_bad_mb"] == pytest.approx(6.0)


def test_close_bad_gap_keeps_edge_islands():
    """A short run at the chromosome start has no second stretch to merge with."""
    rows = []
    for index in range(6):
        bad = index != 0
        rows.append(
            {
                "window_set": "dup",
                "pair": "p1",
                "subgenome": "A",
                "chrom": "1A",
                "bin_start": index * 1_000_000,
                "n_comp": 40 if bad else 130,
                "n_match": 30 if bad else 130,
                "hom_ibs": 0.90 if bad else 1.0,
                "is_tested": True,
            }
        )
    closed = identical_run_summary(
        pd.DataFrame(rows), bridge_min=0.985, good_min=1.0,
        close_bad_gap_windows=1,
    )
    assert closed.loc[0, "n_bad_segments"] == 1
    assert closed.loc[0, "longest_bad_mb"] == pytest.approx(5.0)


def test_good_max_mismatch_is_scale_free():
    """One mismatch in 60 sites and one in 600 both count as 1."""
    rows = []
    for index in range(10):
        quiet = index in (4, 5)
        rows.append(
            {
                "window_set": "dup",
                "pair": "p1",
                "subgenome": "A",
                "chrom": "1A",
                "bin_start": index * 1_000_000,
                # Same one-mismatch window at two very different site counts:
                # IBS 0.983 vs 0.998, yet both are one mismatched call.
                "n_comp": 60 if quiet else 600,
                "n_match": 59 if quiet else 600,
                "hom_ibs": 59 / 60 if quiet else 1.0,
                "is_tested": True,
            }
        )
    frame = pd.DataFrame(rows)

    by_mismatch = identical_run_summary(
        frame, bridge_min=0.985, max_gap_windows=1, good_max_mismatch=1
    )
    assert by_mismatch.loc[0, "n_runs"] == 1
    assert by_mismatch.loc[0, "longest_bad_mb"] == pytest.approx(0.0)

    # The IBS floor cannot express the same rule: 0.99 rejects the sparse window
    # (0.9833) while accepting nothing else about it that differs.
    by_floor = identical_run_summary(
        frame, bridge_min=0.90, max_gap_windows=1, good_min=0.99
    )
    assert by_floor.loc[0, "n_runs"] == 2


def test_ploidy_bar_sweep_reports_precision_per_class():
    genome = pd.DataFrame(
        {
            "window_set": ["dup", "dup", "fail", "fail", "dup", "fail"],
            "pair": ["a", "b", "c", "d", "e", "f"],
            "ploidy": ["AABBDD", "AABBDD", "AABBDD", "AABBDD", "DD", "DD"],
            "worst": [0.9995, 0.9970, 0.9980, 0.9000, 0.9999, 0.5000],
        }
    )
    table = ploidy_bar_sweep_table(
        genome, mod="only", bars=(0.997,), ploidies=("AABBDD", "DD")
    )
    row = table.loc[table["ploidy"] == "AABBDD"].iloc[0]
    assert row["dup_kept"] == 2
    assert row["dup_total"] == 2
    assert row["fail_admitted"] == 1
    assert row["fail_total"] == 2
    assert row["precision"] == pytest.approx(2.0 / 3.0)
    # A class absent from one side still reports its own totals.
    dd = table.loc[table["ploidy"] == "DD"].iloc[0]
    assert dd["dup_kept"] == 1
    assert dd["fail_admitted"] == 0
    assert dd["precision"] == pytest.approx(1.0)


def test_bad_length_stacked_figure_separates_the_populations(tmp_path):
    pairs = pd.DataFrame(
        {
            "rule": ["mismatch<=1"] * 6,
            "window_set": ["dup", "dup", "dup", "fail", "fail", "fail"],
            "total_bad_mb": [10.0, 20.0, 400.0, 900.0, 2000.0, 9000.0],
        }
    )
    path = bad_length_stacked_figure(
        pairs,
        metric="total_bad_mb",
        label="inter",
        rule="mismatch<=1",
        out=tmp_path,
        prefix="test",
        bin_width=1.0,
        max_value=20_000.0,
    )
    assert path.exists()
    assert path.stat().st_size > 0


def test_bad_length_stacked_figure_rejects_an_empty_rule(tmp_path):
    pairs = pd.DataFrame(
        {
            "rule": ["mismatch<=1"],
            "window_set": ["dup"],
            "total_bad_mb": [10.0],
        }
    )
    with pytest.raises(ValueError):
        bad_length_stacked_figure(
            pairs,
            metric="total_bad_mb",
            label="inter",
            rule="mismatch<=0",
            out=tmp_path,
            prefix="test",
            bin_width=1.0,
            max_value=100.0,
        )


def test_bad_length_stacked_figure_axis_variants_write_distinct_files(tmp_path):
    pairs = pd.DataFrame(
        {
            "rule": ["mismatch<=1"] * 6,
            "window_set": ["dup", "dup", "dup", "fail", "fail", "fail"],
            "total_bad_mb": [10.0, 20.0, 400.0, 900.0, 2000.0, 9000.0],
        }
    )
    written = set()
    for suffix, x_log, log_y in (
        ("", True, True),
        (".linear", False, False),
        (".xlog", True, False),
        (".ylog", False, True),
    ):
        path = bad_length_stacked_figure(
            pairs,
            metric="total_bad_mb",
            label="inter",
            rule="mismatch<=1",
            out=tmp_path,
            prefix="test",
            bin_width=1.0,
            max_value=20_000.0,
            x_log=x_log,
            log_y=log_y,
            suffix=suffix,
        )
        written.add(path.name)
        assert path.exists() and path.stat().st_size > 0
    assert written == {
        "test.ibs1_runs.total_bad_mb.stacked.png",
        "test.ibs1_runs.total_bad_mb.stacked.linear.png",
        "test.ibs1_runs.total_bad_mb.stacked.xlog.png",
        "test.ibs1_runs.total_bad_mb.stacked.ylog.png",
    }


def test_bad_length_stacked_figure_pools_the_linear_tail(tmp_path):
    """A linear frame ends at the quantile, so the tail is pooled, not dropped."""
    pairs = pd.DataFrame(
        {
            "rule": ["mismatch<=1"] * 200,
            "window_set": ["dup"] * 100 + ["fail"] * 100,
            "total_bad_mb": list(np.linspace(1.0, 100.0, 100))
            + list(np.linspace(100.0, 20_000.0, 100)),
        }
    )
    # The ceiling is far above the 99.5th percentile, so a linear frame that kept
    # it would leave every bar in the first two slots; the function must shrink
    # the frame instead.
    path = bad_length_stacked_figure(
        pairs,
        metric="total_bad_mb",
        label="inter",
        rule="mismatch<=1",
        out=tmp_path,
        prefix="tail",
        bin_width=1.0,
        max_value=20_000.0,
        x_log=False,
        log_y=False,
    )
    assert path.exists() and path.stat().st_size > 0


def test_bad_length_stacked_figure_explicit_linear_band(tmp_path):
    """A 1-1000 Mb band pools both tails into the edge bins instead of dropping."""
    pairs = pd.DataFrame(
        {
            "rule": ["mismatch<=1"] * 7,
            "window_set": ["dup", "dup", "dup", "fail", "fail", "fail", "fail"],
            "total_bad_mb": [0.0, 50.0, 500.0, 5.0, 900.0, 5000.0, 9000.0],
        }
    )
    path = bad_length_stacked_figure(
        pairs,
        metric="total_bad_mb",
        label="inter",
        rule="mismatch<=1",
        out=tmp_path,
        prefix="band",
        bin_width=1.0,
        max_value=20_000.0,
        x_log=False,
        log_y=False,
        linear_xlim=(1.0, 1000.0),
        suffix=".linear.1_1000mb",
    )
    assert path.name == "band.ibs1_runs.total_bad_mb.stacked.linear.1_1000mb.png"
    assert path.exists() and path.stat().st_size > 0

    # A non-increasing band is rejected rather than silently drawn backwards.
    with pytest.raises(ValueError):
        bad_length_stacked_figure(
            pairs,
            metric="total_bad_mb",
            label="inter",
            rule="mismatch<=1",
            out=tmp_path,
            prefix="band",
            bin_width=1.0,
            max_value=20_000.0,
            x_log=False,
            log_y=False,
            linear_xlim=(1000.0, 1.0),
        )


def test_linear_frame_values_keeps_the_band_when_dropping():
    """Only in-band values survive, so a pooled edge bar cannot set the axis."""
    values = pd.Series([0.0, 0.5, 9.9, 10.0, 12.0, 75.0])
    kept = _linear_frame_values(values, lower=0.0, upper=10.0, drop_outside=True)
    assert list(kept) == [0.0, 0.5, 9.9, 10.0]


def test_linear_frame_values_pools_the_tail_when_not_dropping():
    """The default keeps every pair, clipped onto the edge bins."""
    values = pd.Series([0.0, 0.5, 9.9, 12.0, 75.0])
    pooled = _linear_frame_values(values, lower=0.0, upper=10.0, drop_outside=False)
    assert len(pooled) == len(values)
    # Pooled values sit just under the ceiling, inside the last bin.
    assert float(pooled.max()) < 10.0
    assert float(pooled.max()) > 9.9


def test_judged_linear_zoom_drops_the_tail(tmp_path):
    """The linear-count zoom leaves the pairs above its ceiling out of the frame."""
    pairs = pd.DataFrame(
        {
            "rule": ["mismatch<=2"] * 8,
            "ploidy": ["AABBDD"] * 8,
            "window_set": ["dup", "dup", "fail", "fail", "fail", "fail", "fail", "fail"],
            "bad_frac_judged": [0.0, 0.005, 0.01, 0.02, 0.03, 0.2, 0.4, 0.6],
            "bad_frac": [0.0, 0.005, 0.01, 0.02, 0.03, 0.2, 0.4, 0.6],
            "total_bad_mb": [0.0, 1.0, 2.0, 3.0, 4.0, 50.0, 90.0, 200.0],
            "longest_bad_mb": [0.0, 1.0, 1.0, 1.0, 1.0, 10.0, 20.0, 40.0],
            "genome_pooled": [1.0, 0.999, 0.998, 0.997, 0.996, 0.98, 0.97, 0.95],
        }
    )
    written = judged_bad_share_report(
        pairs,
        label="only",
        out_dir=tmp_path,
        prefix="drop",
        rules=["mismatch<=2"],
        ploidies=["AABBDD"],
        candidate_share=0.03,
        share_is_gate=True,
        zoom_linear_drop_outside=True,
    )
    zoom = written["AABBDD_stacked.zoom.linear_y"]
    assert zoom.name == "drop.judged_bad_share.AABBDD.ibs1_runs.bad_pct_judged.stacked.zoom.linear_y.png"
    assert zoom.exists() and zoom.stat().st_size > 0

    # The same frame with everything outside the band raises instead of drawing
    # an empty histogram.
    all_out = pairs.assign(bad_frac_judged=0.5)
    with pytest.raises(ValueError):
        bad_length_stacked_figure(
            all_out,
            metric="bad_frac_judged",
            label="only",
            rule="mismatch<=2",
            out=tmp_path,
            prefix="empty",
            bin_width=0.01,
            max_value=0.1,
            x_log=False,
            linear_bin_width=0.01,
            linear_xlim=(0.0, 0.1),
            drop_outside=True,
        )


def test_summarise_distribution_reports_upper_tail():
    summary = summarise_distribution(
        pd.Series([0.5, 0.99, 0.999, 0.9995]),
        mod="inter",
        population="random",
        metric="worst",
    )
    assert summary["n"] == 4
    assert summary["max"] == pytest.approx(0.9995)
    assert summary["frac_ge_0p999"] == pytest.approx(0.5)


def test_summarise_distribution_handles_all_nan():
    assert summarise_distribution(
        pd.Series([np.nan]),
        mod="inter",
        population="random",
        metric="worst",
    ) == {}


def _three_gate_pairs() -> pd.DataFrame:
    rows = []
    for pair, window_set, total, longest, genome in (
        ("P1", "dup", 100.0, 3.0, 0.9980),
        ("P2", "dup", 250.0, 4.0, 0.9965),
        ("P3", "dup", 380.0, 12.0, 0.9950),
        ("P4", "fail", 260.0, 3.0, 0.9958),
        ("P5", "fail", 900.0, 40.0, 0.9800),
    ):
        for rule in ("mismatch<=2", "mismatch<=1"):
            rows.append(
                {
                    "pair": pair,
                    "window_set": window_set,
                    "ploidy": "AABBDD",
                    "rule": rule,
                    "total_bad_mb": total,
                    "longest_bad_mb": longest,
                    # The bar is read on the pooled reduction by default; the
                    # fixture keeps all three so any of them can be selected.
                    "genome_pooled": genome,
                    "genome_mean": genome,
                    "genome_worst": genome,
                }
            )
    return pd.DataFrame(rows)


def test_three_gate_report_writes_every_artefact(tmp_path):
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
    )
    assert set(written) >= {"view1", "grid", "bins"}
    for path in written.values():
        assert path.exists() and path.stat().st_size > 0


def test_three_gate_report_only_scores_the_requested_rule_and_ploidy(tmp_path):
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=1",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
    )
    grid = pd.read_csv(written["grid"], sep="\t")
    assert len(grid) == 2  # one merge row, one keep row
    assert set(grid["rule"]) == {"mismatch<=1"}
    assert grid.loc[grid["population"] == "released_merge", "n_total"].iloc[0] == 3


def test_three_gate_grid_requires_all_three_caps(tmp_path):
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
    )
    grid = pd.read_csv(written["grid"], sep="\t").set_index("population")
    # P1 (0.9980) and P2 (0.9965) clear every cap; P3 is short on both the bar
    # (0.9950) and the longest block (12 Mb).
    assert grid.loc["released_merge", "n_pass"] == 2
    # P4 has a low total but the same low bar, so it fails on identity.
    assert grid.loc["released_keep", "n_pass"] == 0


def test_three_gate_bins_split_by_reference_label(tmp_path):
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
    )
    bins = pd.read_csv(written["bins"], sep="\t")
    genome_bins = bins.loc[bins["axis"] == "genome"]
    assert genome_bins["n"].sum() == 5
    assert (genome_bins["n_merge"] + genome_bins["n_keep"] == genome_bins["n"]).all()


def test_three_gate_report_rejects_an_absent_combination(tmp_path):
    with pytest.raises(ValueError, match="no pairs"):
        three_gate_decision_report(
            _three_gate_pairs(),
            label="only",
            rule="mismatch<=2",
            ploidy="BB",
            out_dir=tmp_path,
            prefix="demo",
        )


def test_three_gate_report_accepts_candidate_gate(tmp_path):
    """The plotted gate is a parameter, so the panels can be re-cut without a code edit."""
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        candidate_total_mb=250.0,
        candidate_longest_mb=3.0,
        candidate_bar=0.997,
        total_display_max_mb=500.0,
        longest_display_max_mb=None,
    )
    for key in ("view1", "total_bad_mb_vs_genome_worst"):
        assert written[key].exists() and written[key].stat().st_size > 0


def test_three_gate_display_window_pools_instead_of_dropping(tmp_path):
    """A windowed linear axis must keep out-of-range pairs visible at its edge."""
    written = three_gate_decision_report(
        _three_gate_pairs(),  # includes a keep pair at 900 Mb
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        total_display_max_mb=500.0,
        longest_display_max_mb=100.0,
    )
    # The figure must still be written with a pair beyond each window in the data.
    assert written["view1"].stat().st_size > 0
    assert written["total_bad_mb_vs_longest_bad_mb"].stat().st_size > 0


def test_each_cutoff_lands_on_the_axis_it_is_plotted_on(tmp_path, monkeypatch):
    """Regression: the longest ceiling once ran along the genome axis.

    The candidate dicts were keyed by 3-D axis, so reusing them in a 2-D panel
    always attached the cutoff to its 3-D axis. Here the panels are checked one
    by one: in ``longest vs genome`` the longest ceiling belongs on x.
    """
    from genetics.genomics.sample import combine_gate_design as module

    captured: dict[str, list] = {}
    real = module.plot_scatter_two_categories

    def spy(data, x_col, y_col, **kwargs):
        captured[(x_col, y_col)] = kwargs["reference_lines"]
        return real(data, x_col, y_col, **kwargs)

    monkeypatch.setattr(module, "plot_scatter_two_categories", spy)
    three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
    )

    def axes_by_label(lines):
        return {line["label"]: line["axis"] for line in lines}

    total_vs_longest = axes_by_label(captured[("total_disp", "longest_disp")])
    assert total_vs_longest["total <= 400 Mb"] == "x"
    assert total_vs_longest["longest <= 5 Mb"] == "y"

    longest_vs_genome = axes_by_label(captured[("longest_disp", "genome_disp")])
    assert longest_vs_genome["longest <= 5 Mb"] == "x"
    assert longest_vs_genome["genome >= 0.996 (pooled)"] == "y"

    total_vs_genome = axes_by_label(captured[("total_disp", "genome_disp")])
    assert total_vs_genome["total <= 400 Mb"] == "x"
    assert total_vs_genome["genome >= 0.996 (pooled)"] == "y"


def test_three_gate_genome_axis_window(tmp_path):
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        genome_display_min=0.8,
    )
    assert written["view1"].stat().st_size > 0
    assert written["longest_bad_mb_vs_genome_worst"].stat().st_size > 0


def test_three_gate_emits_gate_coloured_variants(tmp_path):
    """Each projection gets a second copy coloured by pass/fail, not by v1."""
    written = three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
    )
    for panel in (
        "total_bad_mb_vs_longest_bad_mb",
        "total_bad_mb_vs_genome_worst",
        "longest_bad_mb_vs_genome_worst",
    ):
        for suffix in ("", "_final_gate"):
            assert written[f"{panel}{suffix}"].stat().st_size > 0


def test_gate_colouring_matches_the_drawn_candidates(tmp_path, monkeypatch):
    """The pass/fail colouring must use the same caps as the guide lines."""
    from genetics.genomics.sample import combine_gate_design as module

    captured: dict[str, object] = {}
    real = module.plot_scatter_two_categories

    def spy(data, x_col, y_col, **kwargs):
        if kwargs["category_col"] == "gate_state":
            captured["gate_state"] = data["gate_state"].to_list()
            captured["gate_pass"] = data["gate_pass"].to_list()
        return real(data, x_col, y_col, **kwargs)

    monkeypatch.setattr(module, "plot_scatter_two_categories", spy)
    three_gate_decision_report(
        _three_gate_pairs(),
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        candidate_total_mb=300.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
    )
    # P1 (100/3/0.998) and P2 (250/4/0.9965) pass at these caps; P3 (380/12) and
    # both keep-apart pairs do not - P4 sits at 0.9958, below the bar.
    states = captured["gate_state"]
    assert states.count("passes gate") == 2
    assert states.count("fails gate") == 3
    assert sum(captured["gate_pass"]) == 2

def _relax_pairs() -> pd.DataFrame:
    rows = []
    for pair, window_set, total, longest, genome in (
        # Two duplicates that only clear the gate once the longest cap is loose.
        ("D1", "dup", 100.0, 3.0, 0.9980),
        ("D2", "dup", 150.0, 12.0, 0.9970),
        # One near-miss keep that the bar alone is holding out.
        ("K1", "fail", 120.0, 4.0, 0.9950),
    ):
        rows.append(
            {
                "pair": pair,
                "window_set": window_set,
                "ploidy": "AABBDD",
                "rule": "mismatch<=2",
                "total_bad_mb": total,
                "longest_bad_mb": longest,
                "genome_pooled": genome,
                "genome_mean": genome,
                "genome_worst": genome,
            }
        )
    return pd.DataFrame(rows)


def test_relaxation_sweep_holds_the_other_two_caps(tmp_path):
    threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
        longest_caps=(5, 20),
        bar_caps=(0.995, 0.996),
    )
    sweep = pd.read_csv(tmp_path / "demo.relaxation.AABBDD.sweep.tsv", sep="\t")

    longest = sweep.loc[
        (sweep["metric"] == "longest_bad_mb") & (sweep["cap"] == 20.0)
    ].iloc[0]
    # D2 has a 12 Mb block, so it exists only at the relaxed cap; K1 is held out
    # by the bar at both caps, which is what makes this a one-knob sweep.
    assert int(longest["n_merge"]) == 2
    assert int(longest["n_keep"]) == 0

    tight = sweep.loc[
        (sweep["metric"] == "longest_bad_mb") & (sweep["cap"] == 5.0)
    ].iloc[0]
    assert int(tight["n_merge"]) == 1
    assert int(tight["n_keep"]) == 0

    bar_low = sweep.loc[
        (sweep["metric"] == "genome_pooled") & (sweep["cap"] == 0.995)
    ].iloc[0]
    # Lowering the bar buys no duplicate at all and admits the near-miss keep.
    assert int(bar_low["n_merge"]) == 1
    assert int(bar_low["n_keep"]) == 1


def test_relaxation_report_marks_the_candidate_cap(tmp_path):
    threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
        longest_caps=(1, 5, 20),
        bar_caps=(0.995, 0.996),
    )
    sweep = pd.read_csv(tmp_path / "demo.relaxation.AABBDD.sweep.tsv", sep="\t")
    flagged = sweep.loc[sweep["is_candidate"].astype(bool)]
    assert sorted(zip(flagged["metric"], flagged["cap"])) == [
        ("genome_pooled", 0.996),
        ("longest_bad_mb", 5.0),
    ]


def test_relaxation_report_writes_figures_with_the_candidate_lines(tmp_path):
    written = threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
        longest_caps=(5, 20),
        bar_caps=(0.995, 0.996),
    )
    for kind in ("AABBDD_longest_zoom", "AABBDD_bar_zoom"):
        assert written[kind].exists() and written[kind].stat().st_size > 0
    # Both deciding-subset figures are drawn, even though the longest residual
    # holds only the two duplicates: "every duplicate clears it and no keep-apart
    # pair does" is the finding, and skipping the panel hid it. The title has to
    # say the other class is absent so the single colour is not read as a near-miss.
    assert "AABBDD_bar_is_deciding" in written
    assert "AABBDD_longest_is_deciding" in written


def _single_population_pairs() -> pd.DataFrame:
    """AA as it actually exists: no released merge, two keep-apart pairs."""
    return pd.DataFrame(
        [
            {
                "pair": "K1",
                "window_set": "fail",
                "ploidy": "AA",
                "rule": "mismatch<=2",
                "total_bad_mb": 10.0,
                "longest_bad_mb": 1.0,
                "genome_pooled": 0.990,
                "genome_mean": 0.990,
                "genome_worst": 0.990,
                "bad_frac_judged": 0.006,
                "bad_frac": 0.006,
            },
            {
                "pair": "K2",
                "window_set": "fail",
                "ploidy": "AA",
                "rule": "mismatch<=2",
                "total_bad_mb": 20.0,
                "longest_bad_mb": 2.0,
                "genome_pooled": 0.995,
                "genome_mean": 0.995,
                "genome_worst": 0.995,
                "bad_frac_judged": 0.0046,
                "bad_frac": 0.0046,
            },
        ]
    )


def test_relaxation_report_draws_a_ploidy_with_one_population(tmp_path):
    """AA is excluded by policy, so it can never have a released-merge class.

    Requiring both populations dropped it from every panel, which read as "no
    data" when the measurements exist. The panels are drawn from what is there,
    and the sweep carries the rows a caller needs to see where AA sits.
    """
    written = threshold_relaxation_report(
        _single_population_pairs(),
        label="inter",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AA",),
        candidate_total_mb=400.0,
        candidate_longest_mb=8.0,
        candidate_bar=0.996,
        longest_caps=(1, 5),
        bar_caps=(0.99, 0.996),
    )
    for kind in ("AA_longest_zoom", "AA_bar_zoom"):
        assert written[kind].exists() and written[kind].stat().st_size > 0
    sweep = pd.read_csv(written["relaxation_sweep"], sep="\t")
    assert not sweep.empty
    # With no merge class every count of kept duplicates is zero, and the totals
    # still say how many pairs the ploidy has.
    assert (sweep["n_merge_total"] == 0).all()
    assert (sweep["n_keep_total"] == 2).all()


def test_relaxation_figures_name_the_absent_population(tmp_path, monkeypatch):
    """A single-colour histogram must not look like a two-class one."""
    from genetics.genomics.sample import combine_gate_design as module

    titles: list[str] = []

    def fake_plot(edges, counts, title, filename, **kwargs):
        titles.append(title)
        Path(filename).write_text("x")

    monkeypatch.setattr(module, "plot_stacked_hist_counts", fake_plot)
    module.threshold_relaxation_report(
        _single_population_pairs(),
        label="inter",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AA",),
        longest_caps=(1,),
        bar_caps=(0.99,),
    )
    assert titles
    assert any("no released merge exists for this ploidy" in title for title in titles)


def test_relaxation_sweep_scope_is_in_the_file_name(tmp_path):
    # Several Nextflow tasks publish into one directory, so the sweep name has to
    # carry the scope or ploidies overwrite each other.
    threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        longest_caps=(5,),
        bar_caps=(0.996,),
    )
    assert (tmp_path / "demo.relaxation.AABBDD.sweep.tsv").exists()

def test_relaxation_longest_candidate_is_per_ploidy(tmp_path):
    """Hexaploids take 8 Mb, tetraploids stay at 5 Mb."""
    rows = []
    for ploidy in ("AABBDD", "AABB"):
        for pair, window_set, longest in (
            ("D1", "dup", 3.0),
            ("D2", "dup", 7.0),
            ("K1", "fail", 4.0),
        ):
            rows.append(
                {
                    "pair": pair,
                    "window_set": window_set,
                    "ploidy": ploidy,
                    "rule": "mismatch<=2",
                    "total_bad_mb": 100.0,
                    "longest_bad_mb": longest,
                    "genome_pooled": 0.998,
                    "genome_mean": 0.998,
                    "genome_worst": 0.998,
                }
            )
    threshold_relaxation_report(
        pd.DataFrame(rows),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD", "AABB"),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_longest_by_ploidy={"AABBDD": 8.0},
        candidate_bar=0.996,
        longest_caps=(3, 5, 8),
        bar_caps=(0.996,),
    )
    sweep = pd.read_csv(tmp_path / "demo.relaxation.AABBDD-AABB.sweep.tsv", sep="\t")
    flagged = {
        row.ploidy: float(row.cap)
        for row in sweep.loc[
            (sweep["metric"] == "longest_bad_mb") & sweep["is_candidate"].astype(bool)
        ].itertuples()
    }
    assert flagged == {"AABBDD": 8.0, "AABB": 5.0}

    # The 7 Mb duplicate counts only under the relaxed hexaploid ceiling.
    hexa = sweep.loc[
        (sweep["ploidy"] == "AABBDD") & (sweep["metric"] == "longest_bad_mb")
    ].set_index("cap")
    assert int(hexa.loc[8.0, "n_merge"]) == 2
    tetra = sweep.loc[
        (sweep["ploidy"] == "AABB") & (sweep["metric"] == "longest_bad_mb")
    ].set_index("cap")
    assert int(tetra.loc[5.0, "n_merge"]) == 1
    # 8 Mb is never even evaluated for the tetraploid row, so the duplicate stays
    # out of its verdict.
    assert int(tetra.loc[3.0, "n_merge"]) == 1


def test_bar_figures_also_ship_a_linear_count_copy(tmp_path):
    written = threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        candidate_total_mb=400.0,
        candidate_longest_mb=8.0,
        candidate_bar=0.996,
        longest_caps=(5, 8),
        bar_caps=(0.996,),
    )
    # 0.99-1 and the wide frame each get a log-count and a linear-count copy: one
    # shows the merge bars at all, the other shows where the mass actually is.
    for kind in ("bar_wide", "bar_wide_linear_y", "bar_zoom", "bar_zoom_linear_y"):
        assert written[f"AABBDD_{kind}"].exists()
    assert "linear_y" in written["AABBDD_bar_zoom_linear_y"].name
    assert "linear_y" not in written["AABBDD_bar_zoom"].name

def _write_pair_bundle(root: Path, folder: str, pair: str, ibs_by_sg: dict) -> None:
    """Write the bins.{SG}.tsv a published pair bundle carries."""
    target = root / folder / pair
    target.mkdir(parents=True, exist_ok=True)
    for sg, values in ibs_by_sg.items():
        rows = []
        for i, value in enumerate(values):
            rows.append(
                {
                    "chrom": "1A",
                    "bin_id": i,
                    "n_comp": 130,
                    "n_match": int(round(130 * value)),
                    "n_sites": 140,
                    "bg_frac_low": 0.5,
                    "bin_start": i * 1_000_000,
                    "pos_mb": i + 0.5,
                    "hom_ibs": value,
                    "is_tested": True,
                }
            )
        pd.DataFrame(rows).to_csv(target / f"bins.{sg}.tsv", sep="\t", index=False)


def _drill_pairs() -> pd.DataFrame:
    rows = []
    for pair, window_set, genome in (
        ("D1", "dup", 0.9980),   # passes the current bar
        ("D2", "dup", 0.9950),   # only passes the relaxed bar
        ("K1", "fail", 0.9945),  # only passes the relaxed bar
        ("K2", "fail", 0.9900),  # passes neither
    ):
        rows.append(
            {
                "pair": pair,
                "window_set": window_set,
                "ploidy": "AABBDD",
                "rule": "mismatch<=2",
                "total_bad_mb": 200.0,
                "longest_bad_mb": 4.0,
                "genome_pooled": genome,
                "genome_mean": genome,
                "genome_worst": genome,
            }
        )
    return pd.DataFrame(rows)


def test_drilldown_lists_only_the_newly_admitted_pairs(tmp_path):
    root = tmp_path / "plots"
    for pair in ("D1", "D2", "K1", "K2"):
        folder = "pair_plots_negctrl" if pair.startswith("D") else "pair_plots"
        _write_pair_bundle(
            root, folder, pair, {"A": [1.0, 0.99, 0.98], "B": [1.0, 1.0, 0.97]}
        )
    written = bar_relaxation_drilldown(
        _drill_pairs(),
        label="only",
        ploidy="AABBDD",
        rule="mismatch<=2",
        pair_root=root,
        pair_folders={"dup": "pair_plots_negctrl", "fail": "pair_plots"},
        out_dir=tmp_path,
        prefix="demo",
        candidate_total_mb=400.0,
        candidate_longest_mb=8.0,
        candidate_bar=0.996,
        relaxed_bar=0.994,
        subgenomes=("A", "B"),
    )
    listed = pd.read_csv(written["pairs"], sep="\t")
    # The table is the whole admitted set at the relaxed bar, flagged so the new
    # arrivals stand out; K2 is below 0.994 and never appears.
    assert sorted(listed["pair"]) == ["D1", "D2", "K1"]
    new = listed.loc[~listed["passes_current_bar"].astype(bool)]
    assert sorted(new["pair"]) == ["D2", "K1"]
    # Figures are drawn for the new arrivals only.
    assert "D2_A" in written and "K1_A" in written
    assert "D1_A" not in written


def test_drilldown_writes_zoom_and_full_frames_per_group(tmp_path):
    root = tmp_path / "plots"
    _write_pair_bundle(
        root, "pair_plots", "K1", {"A": [1.0, 1.0, 0.96], "B": [1.0, 0.99, 0.95]}
    )
    written = bar_relaxation_drilldown(
        _drill_pairs().loc[lambda d: d["pair"] == "K1"],
        label="only",
        ploidy="AABBDD",
        rule="mismatch<=2",
        pair_root=root,
        pair_folders={"fail": "pair_plots"},
        out_dir=tmp_path,
        prefix="demo",
        candidate_bar=0.996,
        relaxed_bar=0.994,
        subgenomes=("A", "B"),
    )
    for group in ("A", "B", "genome"):
        assert written[f"K1_{group}"].exists()
        assert written[f"K1_{group}_full"].exists()
        assert written[f"K1_{group}_full"].name.endswith(".full.png")

    stats = pd.read_csv(written["window_ibs"], sep="\t").set_index("subgenome")
    assert set(stats.index) == {"A", "B", "genome"}
    # A has 2 of 3 identical windows; B has 1 of 3.
    assert stats.loc["A", "identical_frac"] == pytest.approx(2 / 3)
    assert stats.loc["B", "identical_frac"] == pytest.approx(1 / 3)
    assert stats.loc["genome", "n_windows"] == 6
    # The pool is site-weighted over the bins' own n_match / n_comp, so it is not
    # the mean of the per-window IBS values.
    assert stats.loc["genome", "sites_pooled_ibs"] == pytest.approx(768 / 780)


def test_drilldown_skips_a_pair_without_a_published_bundle(tmp_path, caplog):
    root = tmp_path / "plots"
    (root / "pair_plots").mkdir(parents=True)
    with caplog.at_level("WARNING"):
        written = bar_relaxation_drilldown(
            _drill_pairs().loc[lambda d: d["pair"] == "K1"],
            label="only",
            ploidy="AABBDD",
            rule="mismatch<=2",
            pair_root=root,
            pair_folders={"fail": "pair_plots"},
            out_dir=tmp_path,
            prefix="demo",
            candidate_bar=0.996,
            relaxed_bar=0.994,
            subgenomes=("A",),
        )
    # The listing still names the pair: the table is the contract, the figures
    # are the extra that needs a bundle.
    listed = pd.read_csv(written["pairs"], sep="\t")
    assert listed["pair"].tolist() == ["K1"]
    assert "window_ibs" not in written
    assert any("bundle missing" in record.message for record in caplog.records)


def test_drilldown_rejects_an_absent_ploidy(tmp_path):
    with pytest.raises(ValueError):
        bar_relaxation_drilldown(
            _drill_pairs(),
            label="only",
            ploidy="AA",
            rule="mismatch<=2",
            pair_root=tmp_path,
            pair_folders={"fail": "pair_plots"},
            out_dir=tmp_path,
            prefix="demo",
        )

def _coverage_bins(untested: set[int], *, base: int = 100) -> pd.DataFrame:
    """Ten 1 Mb windows on one chromosome; ``untested`` names the thin ones.

    Windows 0-3 are identical, 4-9 are bad (half their sites mismatch). An
    untested window carries only 5 comparable sites, which is the situation the
    judged share exists for: too few sites to score, yet still occupying a slot
    in the geometric span.
    """
    rows = []
    for index in range(10):
        tested = index not in untested
        n_comp = base if tested else 5
        n_match = n_comp if index <= 3 else n_comp // 2
        rows.append(
            {
                "chrom": "1A",
                "bin_start": index * 1_000_000,
                "n_comp": n_comp,
                "n_match": n_match,
                "hom_ibs": n_match / n_comp,
                "is_tested": tested,
                "window_set": "dup",
                "pair": "p1",
                "subgenome": "A",
            }
        )
    return pd.DataFrame(rows)


def test_judged_share_excludes_unscored_windows():
    # Window 4 sits in the bad stretch but is too thin to score.
    summary = identical_run_summary(
        _coverage_bins({4}),
        bridge_min=0.99,
        good_max_mismatch=2,
    )
    row = summary.iloc[0]
    # The span-based length keeps it: 4-9 is one 6 Mb stretch over a 10 Mb span.
    assert row["span_mb"] == pytest.approx(10.0)
    assert row["total_bad_mb"] == pytest.approx(6.0)
    assert row["bad_frac"] == pytest.approx(0.6)
    # The judged share drops it from both sides of the ratio: 5 bad of 9 scored.
    assert row["n_tested_windows"] == 9
    assert row["judged_mb"] == pytest.approx(9.0)
    assert row["bad_judged_mb"] == pytest.approx(5.0)
    assert row["bad_frac_judged"] == pytest.approx(5.0 / 9.0)


def test_judged_share_drops_an_unscored_bad_window():
    # Windows 4 and 7 sit inside the bad stretch but cannot be scored.
    summary = identical_run_summary(
        _coverage_bins({4, 7}),
        bridge_min=0.99,
        good_max_mismatch=2,
    )
    row = summary.iloc[0]
    assert row["judged_mb"] == pytest.approx(8.0)
    assert row["bad_judged_mb"] == pytest.approx(4.0)
    assert row["bad_frac_judged"] == pytest.approx(0.5)
    # A single unscored window is tolerated, the way the chaining rule tolerates
    # it, so 5-6-(7)-8-9 is still one block of four judged windows.
    assert row["longest_bad_judged_mb"] == pytest.approx(4.0)

    # Two unscored windows in a row exceed that tolerance and break the block.
    wider = identical_run_summary(
        _coverage_bins({4, 7, 8}),
        bridge_min=0.99,
        good_max_mismatch=2,
    ).iloc[0]
    assert wider["longest_bad_judged_mb"] == pytest.approx(2.0)


def test_judged_columns_reach_the_aggregated_table():
    per_sg = pd.DataFrame(
        {
            "window_set": ["dup", "dup"],
            "pair": ["p1", "p1"],
            "subgenome": ["A", "B"],
            "n_windows": [10, 10],
            "n_identical_windows": [9, 8],
            "span_mb": [10.0, 10.0],
            "n_tested_windows": [9, 10],
            "judged_mb": [9.0, 10.0],
            "n_bad_judged_windows": [1, 2],
            "bad_judged_mb": [1.0, 2.0],
            "longest_bad_judged_mb": [1.0, 2.0],
            "n_runs": [2, 3],
            "total_run_mb": [9.0, 8.0],
            "longest_run_mb": [5.0, 4.0],
            "n_bad_segments": [1, 2],
            "n_bad_ge_2mb": [0, 1],
            "n_bad_ge_5mb": [0, 0],
            "total_bad_mb": [1.0, 2.0],
            "longest_bad_mb": [1.0, 2.0],
            "bad_frac": [0.1, 0.2],
        }
    )
    row = aggregate_identical_runs(per_sg).iloc[0]
    assert row["judged_mb"] == pytest.approx(19.0)
    assert row["bad_frac_judged"] == pytest.approx(3.0 / 19.0)
    assert row["identical_frac_judged"] == pytest.approx(16.0 / 19.0)


def _judged_pairs() -> pd.DataFrame:
    rows = []
    for pair, window_set, total, longest, genome, judge_share in (
        ("D1", "dup", 100.0, 3.0, 0.9980, 0.010),
        ("D2", "dup", 200.0, 4.0, 0.9970, 0.025),
        ("K1", "fail", 300.0, 3.0, 0.9965, 0.030),
        ("K2", "fail", 900.0, 40.0, 0.9800, 0.400),
    ):
        rows.append(
            {
                "pair": pair,
                "window_set": window_set,
                "ploidy": "AABBDD",
                "rule": "mismatch<=2",
                "total_bad_mb": total,
                "longest_bad_mb": longest,
                "genome_pooled": genome,
                "genome_mean": genome,
                "genome_worst": genome,
                "bad_frac_judged": judge_share,
                "bad_frac": judge_share * 0.9,
            }
        )
    return pd.DataFrame(rows)


def test_judged_share_report_writes_both_frames_and_the_comparison(tmp_path):
    written = judged_bad_share_report(
        _judged_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        caps=(0.01, 0.02, 0.03, 0.05),
        candidate_total_mb=400.0,
        candidate_longest_mb=8.0,
        candidate_bar=0.996,
        candidate_share=0.03,
        display_max_pct=20.0,
        bin_width_pct=0.5,
    )
    for key in (
        "AABBDD_stacked",
        "AABBDD_stacked.zoom",
        "AABBDD_stacked.zoom.linear_y",
        "AABBDD_vs_span_share",
    ):
        assert written[key].exists() and written[key].stat().st_size > 0
    assert "zoom" in written["AABBDD_stacked.zoom"].name
    # The linear-count twin is a separate file, not an overwrite of the log one.
    assert written["AABBDD_stacked.zoom"].name != written[
        "AABBDD_stacked.zoom.linear_y"
    ].name
    assert written["sweep"].exists()

    sweep = pd.read_csv(written["sweep"], sep="\t")
    # total/longest/bar held: K2 is out on all three, K1 is in.
    row = sweep.loc[sweep["cap_pct"] == 3.0].iloc[0]
    assert int(row["n_merge"]) == 2
    assert int(row["n_keep"]) == 1
    flagged = sweep.loc[sweep["is_candidate"].astype(bool)]
    assert flagged["cap_pct"].tolist() == [3.0]


def test_judged_share_report_draws_a_ploidy_without_released_merges(tmp_path):
    """AA has only keep-apart pairs, and its distribution is still worth drawing.

    The old contract was a header-only sweep and no panels, which is why AA had
    no bad-share distribution at all in either test set. The measurements exist;
    only the comparison does not.
    """
    pairs = _judged_pairs()
    pairs = pairs.loc[pairs["window_set"] == "fail"].assign(ploidy="AA")
    written = judged_bad_share_report(
        pairs,
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AA",),
    )
    sweep = pd.read_csv(written["sweep"], sep="\t")
    assert not sweep.empty
    assert (sweep["n_merge_total"] == 0).all()
    assert (sweep["n_keep_total"] == len(pairs)).all()
    for kind in ("AA_stacked", "AA_vs_span_share"):
        assert written[kind].exists() and written[kind].stat().st_size > 0


def test_judged_share_report_still_needs_some_rows(tmp_path):
    written = judged_bad_share_report(
        _judged_pairs().iloc[0:0],
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AA",),
    )
    sweep = pd.read_csv(written["sweep"], sep="\t")
    assert sweep.empty
    assert list(sweep.columns)[:4] == ["mod", "ploidy", "rule", "cap_share"]


def test_judged_share_report_names_the_missing_column(tmp_path):
    pairs = _judged_pairs().drop(columns=["bad_frac_judged"])
    with pytest.raises(KeyError, match="bad_frac_judged"):
        judged_bad_share_report(
            pairs,
            label="only",
            out_dir=tmp_path,
            prefix="demo",
            ploidies=("AABBDD",),
        )

def test_judged_share_zoom_uses_the_finer_bin_width(tmp_path, monkeypatch):
    """The zoom frames bin at ``zoom_bin_pct``, not the coarser full-frame width.

    Each figure states its bin width in the axis label, so the label is the check:
    reusing the full-frame width would silently merge adjacent values that differ
    by less than one bar.
    """
    labelled: dict[str, str] = {}
    from genetics.genomics.sample import combine_gate_design as module

    real = module.plot_stacked_hist_counts

    def spy(bin_edges, counts, title, filename, **kwargs):
        labelled[Path(filename).name] = kwargs["x_label"]
        return real(bin_edges, counts, title, filename, **kwargs)

    monkeypatch.setattr(module, "plot_stacked_hist_counts", spy)
    written = judged_bad_share_report(
        _judged_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        caps=(0.02, 0.04),
        candidate_longest_mb=8.0,
        display_max_pct=20.0,
        bin_width_pct=0.5,
        zoom_max_pct=10.0,
        zoom_bin_pct=0.1,
    )
    zoom_log = labelled[written["AABBDD_stacked.zoom"].name]
    zoom_linear = labelled[written["AABBDD_stacked.zoom.linear_y"].name]
    full = labelled[written["AABBDD_stacked"].name]
    assert "bin width 0.1 %" in zoom_log
    assert "bin width 0.1 %" in zoom_linear
    assert "bin width 1 %" in full

def test_share_gate_replaces_total_but_keeps_longest(tmp_path):
    """The share displaces the total ceiling only; the block ceiling still applies."""
    written = judged_bad_share_report(
        _judged_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        caps=(0.02, 0.03, 0.04),
        candidate_total_mb=1.0,      # impossible, proving the total is not held
        candidate_longest_mb=4.0,    # D2 carries a 4 Mb block, so it survives
        candidate_bar=0.996,
        candidate_share=0.03,
        share_is_gate=True,
        zoom_max_pct=20.0,
    )
    sweep = pd.read_csv(written["sweep"], sep="\t")
    row = sweep.loc[sweep["cap_pct"] == 3.0].iloc[0]
    # D1 (1 %) and D2 (2.5 %) pass; K1 sits exactly at 3 % so it passes too;
    # K2 (40 %) does not. The impossible total would have rejected all of them.
    assert int(row["n_merge"]) == 2
    assert int(row["n_keep"]) == 1
    assert row["held_desc"] == "share <= 3% & longest <= 4 Mb & pooled >= 0.996"
    # Only the displaced total is recorded as not held.
    assert pd.isna(row["held_total_mb"])
    assert row["held_longest_mb"] == pytest.approx(4.0)


def test_share_gate_longest_ceiling_still_rejects(tmp_path):
    """A pair with one long block must fail even at a passing share."""
    pairs = _judged_pairs().copy()
    pairs.loc[pairs["pair"] == "D2", "longest_bad_mb"] = 60.0
    written = judged_bad_share_report(
        pairs,
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        caps=(0.03,),
        candidate_longest_mb=30.0,
        candidate_bar=0.996,
        candidate_share=0.03,
        share_is_gate=True,
    )
    sweep = pd.read_csv(written["sweep"], sep="\t")
    row = sweep.loc[sweep["cap_pct"] == 3.0].iloc[0]
    # D2's share (2.5 %) passes, but its 60 Mb block does not.
    assert int(row["n_merge"]) == 1


def test_share_gate_requires_a_candidate_share(tmp_path):
    with pytest.raises(ValueError, match="needs candidate_share"):
        judged_bad_share_report(
            _judged_pairs(),
            label="only",
            out_dir=tmp_path,
            prefix="demo",
            ploidies=("AABBDD",),
            share_is_gate=True,
        )


def test_share_gate_draws_its_own_two_axis_panel(tmp_path):
    written = judged_bad_share_report(
        _judged_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        caps=(0.03,),
        candidate_bar=0.996,
        candidate_share=0.03,
        share_is_gate=True,
    )
    gate = written["AABBDD_share_vs_pooled"]
    assert gate.exists() and gate.stat().st_size > 0
    # Without the share policy the panel would have no two-criterion meaning.
    plain = judged_bad_share_report(
        _judged_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo_plain",
        ploidies=("AABBDD",),
        caps=(0.03,),
        candidate_bar=0.996,
        candidate_share=0.03,
        candidate_longest_mb=8.0,
        share_is_gate=False,
    )
    assert "AABBDD_share_vs_pooled" not in plain


def test_three_gate_uses_the_share_for_the_gate_colouring(tmp_path, monkeypatch):
    """The final_gate panel must colour by the adopted rule, not by the axes."""
    from genetics.genomics.sample import combine_gate_design as module

    captured: dict[str, object] = {}
    real = module.plot_scatter_two_categories

    def spy(data, x_col, y_col, **kwargs):
        if kwargs.get("category_col") == "gate_state":
            captured["pass"] = data["gate_pass"].to_list()
        return real(data, x_col, y_col, **kwargs)

    monkeypatch.setattr(module, "plot_scatter_two_categories", spy)
    pairs = _three_gate_pairs().copy()
    # The fixture holds every pair once per rule, so the share is mapped by pair.
    share_by_pair = {"P1": 0.01, "P2": 0.01, "P3": 0.09, "P4": 0.01, "P5": 0.09}
    pairs["bad_frac_judged"] = pairs["pair"].map(share_by_pair)
    three_gate_decision_report(
        pairs,
        label="only",
        rule="mismatch<=2",
        ploidy="AABBDD",
        out_dir=tmp_path,
        prefix="demo",
        views=((22, -58),),
        total_caps=(300,),
        longest_caps=(5,),
        bars=(0.996,),
        candidate_total_mb=400.0,
        candidate_longest_mb=400.0,  # inert, so only the share can decide
        candidate_bar=0.996,
        candidate_share=0.03,
    )
    # The share admits P1, P2 and P4 (all 1 %) but not P3 or P5 (9 %); the
    # 0.996 bar then drops P4 (0.9958), so exactly P1 and P2 survive. The
    # deliberately inert 400 Mb length caps prove the share is what decided.
    assert captured["pass"] == [True, True, False, False, False]

def _breadth_bins(rows: list[tuple[int, int, bool]], *, pair: str = "p1") -> pd.DataFrame:
    """Bins on one chromosome from (bin_start_Mb, n_match, tested) triples."""
    out = []
    for index, (start_mb, n_match, tested) in enumerate(rows):
        n_comp = 100 if tested else 5
        out.append(
            {
                "pair": pair,
                "subgenome": "A",
                "chrom": "1A",
                "bin_start": start_mb * 1_000_000,
                "n_comp": n_comp,
                "n_match": n_match if tested else n_comp,
                "hom_ibs": (n_match / n_comp) if tested else 1.0,
                "is_tested": tested,
                "window_set": "dup",
            }
        )
    return pd.DataFrame(out)


def test_breadth_counts_regions_not_lengths():
    # Ten 1 Mb windows: 0-1 identical, 2-3 bad, 4-5 identical, 6-7 bad, 8-9 identical.
    rows = [
        (0, 100, True),
        (1, 100, True),
        (2, 90, True),   # 10 mismatches -> bad
        (3, 90, True),
        (4, 100, True),
        (5, 100, True),
        (6, 90, True),
        (7, 90, True),
        (8, 100, True),
        (9, 100, True),
    ]
    table = bad_breadth_table(_breadth_bins(rows), region_mbs=(5.0,))
    row = table.iloc[0]
    # Two 5 Mb regions, both touched by bad windows.
    assert int(row["n_regions"]) == 2
    assert int(row["n_regions_touched"]) == 2
    assert row["breadth_pct"] == pytest.approx(100.0)
    assert int(row["n_bad_windows"]) == 4
    # Four bad windows over two regions.
    assert row["bad_windows_per_touched_region"] == pytest.approx(2.0)


def test_breadth_is_lower_when_the_same_bad_windows_are_clustered():
    """Same bad count, one region against two - the whole point of the metric."""
    clustered = [
        (0, 100, True), (1, 100, True),
        (2, 90, True), (3, 90, True),
        (4, 100, True),
        (5, 100, True), (6, 100, True), (7, 100, True), (8, 100, True), (9, 100, True),
    ]
    spread = [
        (0, 90, True),
        (1, 100, True), (2, 100, True), (3, 100, True), (4, 100, True),
        (5, 90, True),
        (6, 100, True), (7, 100, True), (8, 100, True), (9, 100, True),
    ]
    tight = bad_breadth_table(_breadth_bins(clustered), region_mbs=(5.0,)).iloc[0]
    wide = bad_breadth_table(_breadth_bins(spread), region_mbs=(5.0,)).iloc[0]
    assert int(tight["n_bad_windows"]) == int(wide["n_bad_windows"]) == 2
    assert tight["breadth_pct"] == pytest.approx(50.0)
    assert wide["breadth_pct"] == pytest.approx(100.0)


def test_breadth_ignores_untested_regions():
    """A region with no scorable window must not count against the pair."""
    rows = [
        (0, 90, True),     # bad
        (5, 0, False),     # no usable sites
        (6, 0, False),
        (10, 100, True),   # good
    ]
    row = bad_breadth_table(_breadth_bins(rows), region_mbs=(5.0,)).iloc[0]
    # Regions: [0-5) and [5-10) and [10-15); only the first and last are tested.
    assert int(row["n_regions"]) == 2
    assert int(row["n_regions_touched"]) == 1
    assert row["breadth_pct"] == pytest.approx(50.0)


def test_breadth_separates_subgenomes_and_chromosomes():
    """The same coordinates on two genomes are different regions, not one."""
    rows = _breadth_bins([(0, 90, True), (1, 100, True)])
    other = rows.copy()
    other["subgenome"] = "D"
    # A bad window on A at 0-1 Mb and a bad window on D at 0-1 Mb are two regions
    # touched out of four, not one out of two.
    combined = pd.concat([rows, other], ignore_index=True)
    row = bad_breadth_table(combined, region_mbs=(5.0,)).iloc[0]
    assert int(row["n_regions"]) == 2
    assert int(row["n_regions_touched"]) == 2
    assert row["breadth_pct"] == pytest.approx(100.0)


def test_breadth_grows_with_region_size_until_saturated():
    """Coarser regions make a fixed set of bad windows look more widespread.

    Each bad window touches exactly one region, and the number of regions falls
    as their width grows, so the touched share rises roughly linearly with the
    region size until it saturates at 100 %. That is why breadth is only
    comparable between pairs at one region size, and why the stage tabulates
    several instead of picking one.
    """
    # 20 identical windows with one bad window every ten.
    rows = [(start, 90 if start % 10 == 0 else 100, True) for start in range(20)]
    table = bad_breadth_table(_breadth_bins(rows), region_mbs=(5.0, 10.0, 20.0))
    by_size = table.set_index("region_mb")["breadth_pct"]
    assert by_size.loc[5.0] == pytest.approx(50.0)   # 1 of 4 regions
    assert by_size.loc[10.0] == pytest.approx(100.0)  # 1 of 1... both are touched
    assert by_size.loc[20.0] == pytest.approx(100.0)


def test_breadth_report_writes_tables_and_figures(tmp_path):
    rows = [
        (start, 100 if start % 10 < 5 else 90, True) for start in range(60)
    ]
    bins = pd.concat(
        [
            _breadth_bins(rows, pair="p1").assign(window_set="dup"),
            _breadth_bins(rows, pair="p2").assign(window_set="fail"),
        ],
        ignore_index=True,
    )
    pairs = pd.DataFrame(
        [
            {"pair": "p1", "ploidy": "AABBDD", "rule": "mismatch<=2",
             "genome_pooled": 0.998, "total_bad_mb": 100.0,
             "longest_bad_mb": 3.0, "bad_frac_judged": 0.02, "window_set": "dup"},
            {"pair": "p2", "ploidy": "AABBDD", "rule": "mismatch<=2",
             "genome_pooled": 0.997, "total_bad_mb": 300.0,
             "longest_bad_mb": 6.0, "bad_frac_judged": 0.05, "window_set": "fail"},
        ]
    )
    written = bad_breadth_report(
        bins,
        pairs,
        label="only",
        rule="mismatch<=2",
        ploidies=("AABBDD",),
        out_dir=tmp_path,
        prefix="demo",
        region_mbs=(5.0, 10.0),
        plot_region_mbs=(10.0,),
        candidate_bar=0.996,
        candidate_longest_mb=8.0,
    )
    assert written["per_pair"].exists() and written["per_pair"].stat().st_size > 0
    assert written["sweep"].exists()
    for key in (
        "AABBDD_10Mb_stacked",
        "AABBDD_10Mb.residual_stacked",
        "AABBDD_10Mb_residual_vs_share",
    ):
        assert written[key].exists() and written[key].stat().st_size > 0

    table = pd.read_csv(written["per_pair"], sep="\t")
    assert sorted(table["region_mb"].unique()) == [5.0, 10.0]
    assert len(table) == 4  # 2 pairs x 2 region sizes

    sweep = pd.read_csv(written["sweep"], sep="\t")
    # Only the 10 Mb size is plotted, so only it is swept.
    assert set(sweep["region_mb"].unique()) == {10.0}
    assert set(sweep["frame"].unique()) == {"all", "residual"}


def test_breadth_report_skips_a_ploidy_with_one_population(tmp_path):
    rows = [(start, 100, True) for start in range(10)]
    bins = _breadth_bins(rows, pair="p1").assign(window_set="dup")
    pairs = pd.DataFrame(
        [{"pair": "p1", "ploidy": "AA", "rule": "mismatch<=2",
          "genome_pooled": 0.998, "total_bad_mb": 100.0,
          "longest_bad_mb": 1.0, "bad_frac_judged": 0.01, "window_set": "dup"}]
    )
    written = bad_breadth_report(
        bins,
        pairs,
        label="only",
        rule="mismatch<=2",
        ploidies=("AA",),
        out_dir=tmp_path,
        prefix="demo",
        region_mbs=(5.0,),
    )
    assert written["per_pair"].exists()
    assert "AA_5Mb_stacked" not in written

# --------------------------------------------------------------------------- #
# scanning a cohort with no published scan
# --------------------------------------------------------------------------- #
def _cohort_pairs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"sample1": "W1", "sample2": "W2", "coverage1": "5.0", "coverage2": "4.0"},
            {"sample1": "W3", "sample2": "W4", "coverage1": "2.0", "coverage2": "1.5"},
            # One endpoint below the floor: a thin sample is a measurement problem,
            # not an identity question, so the pair is out of scope.
            {"sample1": "W5", "sample2": "W6", "coverage1": "3.0", "coverage2": "0.4"},
            {"sample1": "W7", "sample2": "W8", "coverage1": "0.2", "coverage2": "0.3"},
        ]
    )


def test_prepare_cohort_scan_inputs_filters_on_both_endpoints(tmp_path):
    written = prepare_cohort_scan_inputs(
        _cohort_pairs(), tmp_path, min_coverage=1.0, subgenomes=("A", "B")
    )
    table = pd.read_csv(written["pairs"], sep="\t")
    assert sorted(table["sample1"]) == ["W1", "W3"]
    # The keep lists cover every retained sample, once, per subgenome.
    for subgenome in ("A", "B"):
        lines = written[f"keep_{subgenome}"].read_text().splitlines()
        assert sorted(line.split("\t")[1] for line in lines) == ["W1", "W2", "W3", "W4"]


def test_keep_files_use_fid_zero(tmp_path):
    """The vmap4 bfiles carry FID 0; a duplicated IID matches nothing in plink."""
    written = prepare_cohort_scan_inputs(_cohort_pairs(), tmp_path)
    lines = written["keep_A"].read_text().splitlines()
    assert all(line.startswith("0\t") for line in lines)


def test_prepare_cohort_scan_inputs_rejects_a_table_without_coverage(tmp_path):
    with pytest.raises(KeyError, match="coverage1"):
        prepare_cohort_scan_inputs(
            pd.DataFrame([{"sample1": "A", "sample2": "B"}]), tmp_path
        )


def test_prepare_cohort_scan_inputs_rejects_an_empty_selection(tmp_path):
    with pytest.raises(ValueError, match="both endpoints"):
        prepare_cohort_scan_inputs(_cohort_pairs(), tmp_path, min_coverage=99.0)


def _synthetic_windows(pair: str, *, bad_windows: int, n_windows: int = 100):
    """Windowed IBS for one pair: the first N windows fail, the rest are identical."""
    rows = []
    for index in range(n_windows):
        bad = index < bad_windows
        n_comp = 100
        n_match = 90 if bad else 100
        rows.append(
            {
                "pair_key": pair,
                "subgenome": "A",
                "chrom": "1A",
                "start": index * 1_000_000,
                "end": (index + 1) * 1_000_000,
                "n_comp": n_comp,
                "n_match": n_match,
                "hom_ibs": n_match / n_comp,
                "is_tested": True,
                "set": "watkins",
                "germplasm_name": "",
            }
        )
    totals = pd.DataFrame(
        [
            {
                "pair_key": pair,
                "subgenome": "A",
                "n_comp_total": 100 * n_windows,
                "n_match_total": 100 * n_windows - 10 * bad_windows,
            }
        ]
    )
    return pd.DataFrame(rows), totals


def _fake_scan(bad_by_pair):
    """A stand-in for ``windowed_hom_ibs`` driven by a {pair: (A_bad, D_bad)} map."""

    def fake(prefix, pairs, subgenome, **kwargs):
        windows, totals = [], []
        for first, second in zip(pairs["sample1"], pairs["sample2"]):
            key = f"{first}__{second}"
            a_bad, d_bad = bad_by_pair[key]
            frame, total = _synthetic_windows(
                key, bad_windows=a_bad if subgenome == "A" else d_bad
            )
            frame["subgenome"] = subgenome
            total["subgenome"] = subgenome
            windows.append(frame)
            totals.append(total)
        return pd.concat(windows, ignore_index=True), pd.concat(
            totals, ignore_index=True
        )

    return fake


def test_cohort_scan_report_scores_and_passes(tmp_path, monkeypatch):
    """A clean pair clears all three ceilings, and the numbers are the pooled ones."""
    from genetics.genomics.sample import combine_gate_design as module

    monkeypatch.setattr(
        module, "windowed_hom_ibs", _fake_scan({"W1__W2": (5, 0)})
    )
    pairs = pd.DataFrame(
        [{"sample1": "W1", "sample2": "W2", "coverage1": "5", "coverage2": "5"}]
    )
    written = coverage_filtered_scan_report(
        pairs,
        bed_prefixes={"A": "a", "D": "d"},
        label="watkins",
        out_dir=tmp_path,
        prefix="demo",
        subgenomes=("A", "D"),
        candidate_bar=0.996,
        candidate_longest_mb=8.0,
        candidate_share=0.03,
    )
    row = pd.read_csv(written["per_pair"], sep="\t").iloc[0]
    # 5 bad windows out of 200 tested across the two subgenomes.
    assert row["bad_pct_judged"] == pytest.approx(2.5)
    # The bad windows are consecutive, so the block is 5 Mb - under the 8 Mb cap.
    assert row["longest_bad_mb"] == pytest.approx(5.0)
    # Site-pooled: 50 mismatches out of 20 000 comparable sites.
    assert row["genome_ibs"] == pytest.approx(19950 / 20000)
    assert bool(row["pass_bar"]) is True
    assert bool(row["pass_longest"]) is True
    assert bool(row["pass_share"]) is True
    assert row["failed_on"] == "passes"
    assert bool(row["gate_pass"]) is True


def test_cohort_scan_report_names_every_failing_ceiling(tmp_path, monkeypatch):
    """A pair with one long, dense bad region must fail all three."""
    from genetics.genomics.sample import combine_gate_design as module

    monkeypatch.setattr(
        module, "windowed_hom_ibs", _fake_scan({"W1__W2": (60, 0)})
    )
    pairs = pd.DataFrame(
        [{"sample1": "W1", "sample2": "W2", "coverage1": "5", "coverage2": "5"}]
    )
    written = coverage_filtered_scan_report(
        pairs,
        bed_prefixes={"A": "a", "D": "d"},
        label="watkins",
        out_dir=tmp_path,
        prefix="demo",
        subgenomes=("A", "D"),
        candidate_bar=0.996,
        candidate_longest_mb=8.0,
        candidate_share=0.03,
    )
    row = pd.read_csv(written["per_pair"], sep="\t").iloc[0]
    assert row["bad_pct_judged"] == pytest.approx(30.0)
    assert row["longest_bad_mb"] == pytest.approx(60.0)
    assert row["failed_on"] == "bar+longest+share"
    assert bool(row["gate_pass"]) is False


def test_cohort_scan_report_publishes_distributions(tmp_path, monkeypatch):
    from genetics.genomics.sample import combine_gate_design as module

    monkeypatch.setattr(
        module,
        "windowed_hom_ibs",
        _fake_scan({"A1__A2": (0, 0), "A3__A4": (10, 0), "A5__A6": (60, 0)}),
    )
    pairs = pd.DataFrame(
        [
            {"sample1": "A1", "sample2": "A2", "coverage1": "2", "coverage2": "2"},
            {"sample1": "A3", "sample2": "A4", "coverage1": "2", "coverage2": "2"},
            {"sample1": "A5", "sample2": "A6", "coverage1": "2", "coverage2": "2"},
        ]
    )
    written = coverage_filtered_scan_report(
        pairs,
        bed_prefixes={"A": "a"},
        label="watkins",
        out_dir=tmp_path,
        prefix="demo",
        subgenomes=("A",),
    )
    for key in ("bad_pct", "longest_mb", "genome_ibs", "share_vs_genome_ibs"):
        assert written[key].exists() and written[key].stat().st_size > 0
    sweep = pd.read_csv(written["sweep"], sep="\t")
    row = sweep.iloc[0]
    assert row["n_pairs"] == 3
    assert row["n_with_scan"] == 3


def test_cohort_scan_report_needs_coverage_columns(tmp_path):
    with pytest.raises(KeyError, match="coverage2"):
        coverage_filtered_scan_report(
            pd.DataFrame([{"sample1": "A", "sample2": "B", "coverage1": 1.0}]),
            bed_prefixes={"A": "a"},
            label="watkins",
            out_dir=tmp_path,
            prefix="demo",
        )


def test_quantile_guides_read_from_the_bad_side():
    """A share is drawn at its high quantiles, an identity at its low ones."""
    values = pd.Series(np.arange(1, 101, dtype=float))
    high = _quantile_guides(values, worse_is_high=True, unit="%")
    assert [g["label"] for g in high] == ["q75 75.25%", "q90 90.10%", "q99 99.01%"]
    low = _quantile_guides(values, worse_is_high=False)
    # The same three labels describe the 25th, 10th and 1st percentiles when small
    # values are the bad end, so the three panels read in one direction.
    assert [g["value"] for g in low] == pytest.approx([25.75, 10.90, 1.99])


def test_quantile_guides_use_every_value_not_only_the_drawn_window():
    """Placement has to describe the cohort, not the part that fits on the axis."""
    # 200 mid-range values and one huge outlier: q99 still lands in the dense part,
    # which is the point - a ceiling placed there must sit inside the frame even
    # though the axis has to stop far below the outlier.
    values = pd.Series([1.0] * 200 + [1_000.0])
    guides = _quantile_guides(values, worse_is_high=True)
    assert guides[-1]["value"] == pytest.approx(1.0)


def test_quantile_guides_tolerate_an_all_empty_column():
    assert _quantile_guides(pd.Series([float("nan")]), worse_is_high=True) == []


def test_distribution_report_filters_on_a_higher_depth_floor(tmp_path, monkeypatch):
    """A floor above the scanned one subsets the table and re-derives the centiles."""
    from genetics.genomics.sample import combine_gate_design as module

    seen: dict[str, int] = {}

    def fake_hist(edge, counts_by_group, title, filename, **kwargs):
        seen["n"] = int(np.asarray(counts_by_group["pairs"]).sum())
        Path(filename).write_text("x")

    def fake_scatter(data, *args, **kwargs):
        Path(kwargs["filename"]).write_text("x")

    monkeypatch.setattr(module, "plot_stacked_hist_counts", fake_hist)
    monkeypatch.setattr(module, "plot_scatter_two_categories", fake_scatter)

    rows = []
    for index, (cov, bad) in enumerate([(3.0, 1.0), (3.0, 2.0), (0.5, 9.0), (1.2, 8.0)]):
        rows.append(
            {
                "sample1": f"S{index}a",
                "sample2": f"S{index}b",
                "coverage1": cov,
                "coverage2": cov,
                "bad_pct_judged": bad,
                "longest_bad_mb": bad,
                "genome_ibs": 0.999,
                "gate_pass": True,
            }
        )
    table = pd.DataFrame(rows)

    written = module.cohort_gate_distribution_report(
        table, label="w", out_dir=tmp_path, prefix="p", min_coverage=2.0, suffix=".ge2x"
    )
    # Both endpoints at >= 2x leaves two pairs, and the suffix keeps the file names
    # distinct from the >= 1x view.
    assert seen["n"] == 2
    assert written["bad_pct"].name == "p.ge2x.distribution.bad_pct.png"
    quantiles = pd.read_csv(written["quantiles"], sep="\t").set_index("metric")
    assert int(quantiles.loc["bad_pct", "n_pairs"]) == 2
    assert float(quantiles.loc["bad_pct", "q75"]) == pytest.approx(1.75)


def test_distribution_report_rejects_a_floor_the_table_cannot_meet(tmp_path):
    table = pd.DataFrame(
        [{"coverage1": 1.0, "coverage2": 1.0, "bad_pct_judged": 1.0,
          "longest_bad_mb": 1.0, "genome_ibs": 0.999, "gate_pass": True}]
    )
    with pytest.raises(ValueError, match="both endpoints"):
        from genetics.genomics.sample.combine_gate_design import (
            cohort_gate_distribution_report,
        )

        cohort_gate_distribution_report(
            table, label="w", out_dir=tmp_path, prefix="p", min_coverage=5.0
        )


def test_distribution_report_needs_coverage_for_a_floor(tmp_path):
    from genetics.genomics.sample.combine_gate_design import (
        cohort_gate_distribution_report,
    )

    with pytest.raises(KeyError, match="coverage1"):
        cohort_gate_distribution_report(
            pd.DataFrame([{"bad_pct_judged": 1.0, "longest_bad_mb": 1.0,
                           "genome_ibs": 0.999, "gate_pass": True}]),
            label="w",
            out_dir=tmp_path,
            prefix="p",
            min_coverage=2.0,
        )


def test_relaxation_histograms_split_the_two_populations(tmp_path, monkeypatch):
    """Each series must be its own class, not the whole cohort drawn twice.

    The binned counts used to ignore the population argument, so both stacked
    series were identical: every bar was double height and only the upper colour
    was visible, which silently removed the merge-versus-keep contrast the panel
    exists for.
    """
    from genetics.genomics.sample import combine_gate_design as module

    captured: list[tuple[dict, object]] = []

    def fake_plot(edges, counts, title, filename, **kwargs):
        captured.append(({k: np.asarray(v) for k, v in counts.items()}, np.asarray(edges)))

    monkeypatch.setattr(module, "plot_stacked_hist_counts", fake_plot)
    module.threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
        longest_caps=(5,),
        bar_caps=(0.996,),
    )
    assert captured
    # `_relax_pairs` holds 2 duplicates and 1 keep-apart pair. The wide frames
    # pool every pair into the frame, so each series has to sum to its own class.
    wide = [
        counts
        for counts, edges in captured
        if np.isclose(edges[0], 0.900)
    ]
    assert wide
    for counts in wide:
        assert int(counts["released_merge"].sum()) == 2
        assert int(counts["released_keep"].sum()) == 1


def test_relaxation_residual_panels_use_the_residual_frame(tmp_path, monkeypatch):
    """The deciding-subset panels bin the residual, not the whole cohort."""
    from genetics.genomics.sample import combine_gate_design as module

    captured: list[dict] = []

    def fake_plot(edges, counts, title, filename, **kwargs):
        captured.append(
            {"title": title, "counts": {k: np.asarray(v) for k, v in counts.items()}}
        )

    monkeypatch.setattr(module, "plot_stacked_hist_counts", fake_plot)
    module.threshold_relaxation_report(
        _relax_pairs(),
        label="only",
        out_dir=tmp_path,
        prefix="demo",
        ploidies=("AABBDD",),
        candidate_total_mb=400.0,
        candidate_longest_mb=5.0,
        candidate_bar=0.996,
        longest_caps=(5,),
        bar_caps=(0.996,),
    )
    deciding = [row for row in captured if "decides these" in row["title"]]
    assert deciding
    for row in deciding:
        total = int(row["counts"]["released_merge"].sum() + row["counts"]["released_keep"].sum())
        # Never more than the three input pairs, i.e. the frame really is a subset.
        assert 0 < total <= 3
