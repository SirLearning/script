"""TE context: interval merging, flank overlap, and TE versus non-TE enrichment."""

import numpy as np
import pandas as pd

from genetics.genomics.variant.te_context_enrichment import (
    distance_to_intervals,
    drop_rate_by_distance,
    enrich_te_vs_non_te,
    flank_te_overlap_stats,
    merge_copy_intervals,
    overlap_length,
    positions_in_intervals,
    te_genome_coverage,
)


def test_merge_copy_intervals_joins_overlaps():
    copies = {"chr1A": np.array([[10, 20, 1], [15, 30, 1], [40, 50, -1]])}
    merged = merge_copy_intervals(copies)
    assert merged["chr1A"][0].tolist() == [10, 40]
    assert merged["chr1A"][1].tolist() == [30, 50]


def test_overlap_length_counts_only_the_intersection():
    starts = np.array([100, 300])
    ends = np.array([200, 400])
    got = overlap_length(
        np.array([150, 250, 380, 500]),
        np.array([250, 260, 420, 600]),
        starts,
        ends,
    )
    assert got.tolist() == [51, 0, 21, 0]


def test_distance_is_zero_inside_and_counts_gap_outside():
    starts = np.array([100, 300])
    ends = np.array([200, 400])
    got = distance_to_intervals(np.array([50, 100, 250, 290, 300, 450]), starts, ends)
    assert got.tolist() == [50, 0, 50, 10, 0, 50]


def test_positions_in_intervals_marks_closed_bounds():
    merged = {"chr1A": (np.array([100]), np.array([200]))}
    got = positions_in_intervals(
        np.array(["chr1A"] * 4), np.array([99, 100, 200, 201]), merged
    )
    assert got.tolist() == [False, True, True, False]


def test_flank_overlap_fraction_for_a_copy_sitting_in_a_te_block():
    copies = {"chr1A": np.array([[5000, 6000, 1]])}
    merged = {"chr1A": (np.array([4000]), np.array([7000]))}
    summary, per_copy = flank_te_overlap_stats(copies, merged, flank_bp=1000)
    assert per_copy.loc[0, "upstream_te_frac"] == 1.0
    assert per_copy.loc[0, "downstream_te_frac"] == 1.0
    assert summary.loc[2, "frac_ge_0.9"] == 1.0


def test_genome_coverage_sums_clipped_intervals():
    merged = {"chr1A": (np.array([10]), np.array([30])), "chr1B": (np.array([90]), np.array([120]))}
    coverage = te_genome_coverage(merged, {"chr1A": 100, "chr1B": 100})
    assert coverage.loc[0, "te_bp"] == 21
    assert coverage.loc[1, "te_bp"] == 11


def _sites(mac, het, n_called, subgenome="A"):
    return pd.DataFrame(
        {
            "MAC": mac,
            "HET_REF_ALT_CTS": het,
            "Total_Samples": n_called,
            "subgenome": subgenome,
        }
    )


def test_enrichment_reports_in_and_out_rates():
    sites = _sites([10, 10, 10, 10], [0, 0, 10, 10], [100, 100, 100, 100])
    in_te = np.array([True, True, False, False])
    table = enrich_te_vs_non_te(sites, in_te, (0.9,), alpha=1e-6)
    row = table[table["group"] == "All"].iloc[0]
    assert row["n_tested_in_te"] == 2
    assert row["n_tested_out_te"] == 2
    assert row["rate_in_te"] == 0.0
    assert row["rate_out_te"] == 1.0
    assert row["fold_in_over_out"] == 0.0


def test_distance_bins_partition_tested_sites_outside_te():
    sites = _sites([10] * 5, [0] * 5, [100] * 5)
    in_te = np.array([True, False, False, False, False])
    distance = np.array([0, 100, 400, 1500, 20000])
    table = drop_rate_by_distance(sites, in_te, distance, (0.9,), alpha=1e-6)
    counts = table.set_index("distance_bin")["n_tested"].to_dict()
    assert counts["in_te"] == 1
    assert counts["out_1_500"] == 2
    assert counts["out_501_2000"] == 1
    assert counts["out_2001_10000"] == 0
    assert counts["out_gt_10000"] == 1
