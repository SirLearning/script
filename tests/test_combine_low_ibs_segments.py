"""Merge-decision gates for the combine low-IBS scan."""

from __future__ import annotations

import pandas as pd
import pytest

from genetics.genomics.sample.combine_low_ibs_segments import (
    DECISION_COVERAGE,
    DECISION_KEEP,
    DECISION_MERGE,
    DECISION_REVIEW,
    bin_pair_windows,
    decide_merge,
    detect_segments,
)


def _summary(rows: list[dict]) -> pd.DataFrame:
    """Build a pair_summary-like frame with one row per (pair, subgenome)."""
    base = {
        "pair_key": "g|S1|S2",
        "sample1": "S1",
        "sample2": "S2",
        "germplasm_name": "g",
        "set": "not merged",
        "check_status": "no_pair_above_threshold",
        "longest_run_mb": 0.0,
        "frac_private_low": 0.0,
        "private_low_mb": 0.0,
        "total_segment_mb": 0.0,
        "n_segments": 0,
        "coverage_min": 5.0,
        "longest_run_chrom": "",
        "longest_run_start": float("nan"),
        "longest_run_end": float("nan"),
    }
    frames = []
    for row in rows:
        record = dict(base)
        record.update(row)
        frames.append(record)
    return pd.DataFrame(frames)


def _decide(rows: list[dict]) -> pd.Series:
    decisions = decide_merge(_summary(rows))
    return decisions.iloc[0]


def test_identical_pair_merges() -> None:
    row = _decide(
        [
            {"subgenome": "A", "genome_hom_ibs": 0.9997},
            {"subgenome": "B", "genome_hom_ibs": 0.9995},
            {"subgenome": "D", "genome_hom_ibs": 0.9996},
        ]
    )
    assert row["decision"] == DECISION_MERGE
    assert row["failed_gates"] == ""
    assert row["genome_min"] == pytest.approx(0.9995)


def test_global_low_ibs_rejects() -> None:
    row = _decide(
        [
            {"subgenome": "A", "genome_hom_ibs": 0.9810},
            {"subgenome": "B", "genome_hom_ibs": 0.9720},
        ]
    )
    assert row["decision"] == DECISION_KEEP
    assert "genome_ibs" in row["failed_gates"]


def test_long_private_run_rejects_even_when_global_is_high() -> None:
    row = _decide(
        [
            {
                "subgenome": "A",
                "genome_hom_ibs": 0.9996,
                "longest_run_mb": 12.0,
                "longest_run_chrom": "5A",
                "longest_run_start": 1.0e8,
                "longest_run_end": 1.12e8,
                "n_segments": 1,
                "total_segment_mb": 12.0,
            }
        ]
    )
    assert row["decision"] == DECISION_KEEP
    assert "private_run 12.0 Mb" in row["failed_gates"]
    assert "chr5A" in row["failed_gates"]


def test_mosaic_share_rejects() -> None:
    row = _decide(
        [
            {
                "subgenome": "B",
                "genome_hom_ibs": 0.9997,
                "frac_private_low": 0.25,
                "private_low_mb": 60.0,
            }
        ]
    )
    assert row["decision"] == DECISION_KEEP
    assert "chrom_private_frac" in row["failed_gates"]


def test_gray_zone_without_segment_goes_to_review() -> None:
    row = _decide(
        [
            {"subgenome": "A", "genome_hom_ibs": 0.9980},
            {"subgenome": "B", "genome_hom_ibs": 0.9975},
        ]
    )
    assert row["decision"] == DECISION_REVIEW
    assert "merge bar" in row["failed_gates"]


def test_low_coverage_is_insufficient_not_rejected() -> None:
    row = _decide(
        [
            {
                "subgenome": "A",
                "genome_hom_ibs": 0.9380,
                "coverage_min": 0.42,
            }
        ]
    )
    assert row["decision"] == DECISION_COVERAGE
    assert "coverage_min 0.42x" in row["failed_gates"]


def test_unknown_coverage_does_not_block_merge() -> None:
    row = _decide(
        [{"subgenome": "A", "genome_hom_ibs": 0.9998, "coverage_min": float("nan")}]
    )
    assert row["decision"] == DECISION_MERGE
    assert row["note"] == "coverage_unknown"


def test_worst_subgenome_sets_the_genome_gate() -> None:
    row = _decide(
        [
            {"subgenome": "A", "genome_hom_ibs": 0.9998},
            {"subgenome": "B", "genome_hom_ibs": 0.9997},
            {"subgenome": "D", "genome_hom_ibs": 0.9920},
        ]
    )
    assert row["genome_min"] == pytest.approx(0.9920)
    assert row["decision"] == DECISION_KEEP


def _windows(rows: list[dict]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build a window frame plus the matching totals frame for detect_segments."""
    base = {
        "set": "not merged",
        "pair_key": "g|S1|S2",
        "germplasm_name": "g",
        "sample1": "S1",
        "sample2": "S2",
        "subgenome": "A",
        "chrom": "1A",
        "plink_chrom": "1",
        "n_sites": 400,
        "bg_frac_low": 0.01,
        "bg_median_ibs": 0.99,
        "bg_n_pairs": 100,
        "coverage_min": 5.0,
        "pair_hom_ibs": 0.9995,
        "check_status": "merges_true",
        "is_tested": True,
    }
    frames = []
    for row in rows:
        record = dict(base)
        record.update(row)
        record.setdefault("end", record["start"] + 1_000_000)
        frames.append(record)
    windows = pd.DataFrame(frames)
    totals = pd.DataFrame(
        [
            {
                "pair_key": windows["pair_key"].iloc[0],
                "subgenome": windows["subgenome"].iloc[0],
                "n_comp_total": 500_000,
                "n_match_total": 499_900,
                "genome_hom_ibs": 0.9998,
            }
        ]
    )
    return windows, totals


def test_low_window_needs_two_mismatches() -> None:
    """One bad site at 50 usable sites is 0.98, so it must not count as low."""
    windows, totals = _windows(
        [
            {"start": 0, "n_comp": 50, "n_match": 49, "hom_ibs": 0.98},
            {"start": 1_000_000, "n_comp": 50, "n_match": 48, "hom_ibs": 0.96},
        ]
    )
    summary, segments, flagged = detect_segments(
        windows, totals, min_run_mb=1.0, min_segment_sites=10
    )
    row = summary.iloc[0]
    assert row["n_low"] == 1  # only the two-mismatch window
    assert row["n_windows"] == 2
    assert flagged.loc[flagged["start"] == 0, "is_low"].iloc[0] == False  # noqa: E712
    assert flagged.loc[flagged["start"] == 1_000_000, "is_low"].iloc[0]
    assert len(segments) == 1


def test_untested_window_is_kept_but_not_counted() -> None:
    """A window below the coverage floor stays in the frame and skips the call."""
    windows, totals = _windows(
        [
            {"start": 0, "n_comp": 200, "n_match": 200, "hom_ibs": 1.0},
            {
                "start": 1_000_000,
                "n_comp": 8,
                "n_match": 2,
                "hom_ibs": 0.25,
                "is_tested": False,
            },
            {"start": 2_000_000, "n_comp": 200, "n_match": 200, "hom_ibs": 1.0},
        ]
    )
    summary, _, flagged = detect_segments(windows, totals, min_run_mb=1.0)
    row = summary.iloc[0]
    assert len(flagged) == 3
    assert row["n_windows"] == 2
    assert row["n_windows_in_subgenome"] == 3
    assert row["min_window_ibs"] == pytest.approx(1.0)
    assert row["n_low"] == 0


def test_bin_pair_windows_flags_thin_bins() -> None:
    """The plot layer keeps a thin bin but marks it untested."""
    windows, _ = _windows(
        [
            {"start": 0, "n_comp": 200, "n_match": 200, "hom_ibs": 1.0, "end": 1_000_000},
            {"start": 1_000_000, "n_comp": 12, "n_match": 12, "hom_ibs": 1.0, "end": 2_000_000},
        ]
    )
    table = bin_pair_windows(windows, "g|S1|S2", "A", bin_mb=1.0, min_comp=50)
    assert len(table) == 2
    assert list(table["is_tested"]) == [True, False]
