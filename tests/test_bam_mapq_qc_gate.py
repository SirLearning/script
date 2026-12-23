"""Unit tests for the sample-level MAPQ/depth QC gates."""

import pandas as pd

from genetics.germplasm.sample.bam_mapq_qc_gate import (
    QC_COLUMNS,
    compute_sample_qc,
    short_arm_start_map,
)

MQ_COLUMNS = [
    "mq_0_10",
    "mq_10_20",
    "mq_20_30",
    "mq_30_40",
    "mq_40_50",
    "mq_50_60",
]


def _bin(chrom, start, depth, reads, low_fraction):
    """Build one synthetic 1 Mb bin row with a given low-MAPQ mass."""
    low = int(round(reads * low_fraction))
    rest = reads - low
    return {
        "logical_chr": chrom,
        "bin_idx": start // 1_000_000,
        "bin_start": start,
        "bin_end": start + 1_000_000,
        "mq_0_10": low,
        "mq_10_20": 0,
        "mq_20_30": 0,
        "mq_30_40": rest,
        "mq_40_50": 0,
        "mq_50_60": 0,
        "total_reads": reads,
        "bin_mean_depth": depth,
    }


def _frame(chrom, short_start, long_depth, short_depth, low_fraction):
    rows = [
        _bin(chrom, 0, long_depth, 100, low_fraction),
        _bin(chrom, 1_000_000, long_depth, 100, low_fraction),
        _bin(chrom, short_start, short_depth, 100, low_fraction),
        _bin(chrom, short_start + 1_000_000, short_depth, 100, low_fraction),
    ]
    return pd.DataFrame(rows)


def test_short_arm_start_map_uses_second_segment():
    starts = short_arm_start_map("D")
    assert starts["chr1D"] == 452_179_604
    assert starts["chr7D"] == 453_812_268
    assert "chr1A" not in starts


def test_normal_sample_passes():
    df = _frame("chr1D", 452_179_604, long_depth=14.0, short_depth=13.5, low_fraction=0.25)
    qc = compute_sample_qc(df)
    assert qc["short_arm_depth_ratio"] > 0.5
    assert qc["low_mq_bin_frac"] == 0.0
    assert qc["qc_flag"] is False
    assert qc["qc_reason"] == ""


def test_short_arm_loss_flags():
    df = _frame("chr1D", 452_179_604, long_depth=14.0, short_depth=0.2, low_fraction=0.25)
    qc = compute_sample_qc(df)
    assert qc["short_arm_depth_ratio"] < 0.5
    assert qc["qc_flag"] is True
    assert "short_arm_depth_ratio" in qc["qc_reason"]


def test_low_mapq_bins_flag():
    df = _frame("chr1D", 452_179_604, long_depth=14.0, short_depth=14.0, low_fraction=0.95)
    qc = compute_sample_qc(df)
    assert qc["low_mq_bin_frac"] == 1.0
    assert qc["qc_flag"] is True
    assert "low_mq_bin_frac" in qc["qc_reason"]


def test_empty_subgenome_is_not_flagged():
    df = _frame("chr1A", 471_304_005, long_depth=14.0, short_depth=14.0, low_fraction=0.25)
    qc = compute_sample_qc(df, subgenome="D")
    assert qc["qc_flag"] is False
    assert qc["qc_reason"] == "no_bins"


def test_qc_columns_contract():
    assert QC_COLUMNS[0] == "sample"
    assert QC_COLUMNS[-1] == "qc_reason"
