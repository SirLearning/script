"""Sample-level MAPQ/depth QC gates for aneuploidy_check BAMs.

``mosdepth_aneuploidy`` flags aneuploidy from whole-chromosome relative depth.
That check is deliberately blind to reference/alignment failures that

* remove only a chromosome arm (diluted by the long arm in the chromosome mean), and
* affect every chromosome equally (cancelled by the per-sample median baseline).

The 1 Mb MAPQ/depth bins from :mod:`bam_mapq_depth_bin` already contain the
signal.  These gates turn it into a per-sample pass/fail row:

* ``short_arm_depth_ratio`` -- short-arm mean depth / long-arm mean depth,
  median over the expected chromosomes;
* ``low_mq_bin_frac`` -- fraction of supported bins with an elevated low-MAPQ
  mass (``mq_0_10 + mq_10_20``);
* ``fixed_window_mapq30`` -- MAPQ>=30 fraction in one fixed D-genome window,
  a cheap reference-mismatch probe that does not depend on binning.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.germplasm.sample.bam_mapq_depth_bin import MQ_BIN_LABELS
from infra.utils.io import load_df_from_tsv, save_df_to_tsv
from infra.wheat import ref_v1

LOW_MQ_LABELS = ("mq_0_10", "mq_10_20")
DEFAULT_WINDOW = "5:100000000-100050000"
QC_COLUMNS = (
    "sample",
    "short_arm_depth_ratio",
    "short_arm_zero_frac",
    "low_mq_bin_frac",
    "genome_mq_low_frac",
    "fixed_window_mapq30",
    "fixed_window_reads",
    "qc_flag",
    "qc_reason",
)


def short_arm_start_map(subgenome: str = "D") -> dict[str, int]:
    """Return ``logical_chr -> first short-arm coordinate`` from the ref table.

    The vmap4 reference splits each wheat chromosome into a long-arm segment
    starting at 0 and a short-arm segment starting at the long-arm length.
    """
    intervals: dict[str, list[tuple[int, int]]] = {}
    for meta in ref_v1._refSegmentIntervalMap.values():
        name = str(meta["ref_name"])
        if not name.endswith(subgenome):
            continue
        intervals.setdefault(name, []).append(
            (int(meta["ref_start"]), int(meta["ref_end"]))
        )
    starts: dict[str, int] = {}
    for name, spans in intervals.items():
        spans.sort()
        if len(spans) >= 2:
            starts[name] = spans[1][0]
    return starts


def _mq_low_frac(df: pd.DataFrame) -> pd.Series:
    low = df[list(LOW_MQ_LABELS)].sum(axis=1)
    total = df[list(MQ_BIN_LABELS)].sum(axis=1)
    return low / total.replace(0, np.nan)


def compute_sample_qc(
    df: pd.DataFrame,
    subgenome: str = "D",
    *,
    min_reads_per_bin: int = 10,
    low_mq_frac_threshold: float = 0.80,
    short_arm_ratio_min: float = 0.50,
    low_mq_bin_frac_max: float = 0.20,
    short_arm_zero_frac_max: float = 0.50,
) -> dict[str, object]:
    """Compute per-sample MAPQ/depth QC metrics from a MAPQ-depth bin table.

    Parameters
    ----------
    df
        Table produced by :func:`bam_mapq_depth_bin.scan_bam_mapq_depth_bins`.
    subgenome
        Expected subgenome suffix to evaluate (``D`` for the 04D cohort).
    min_reads_per_bin
        Bins below this read count are ignored by the low-MAPQ gate so that
        near-empty bins do not dominate; the short-arm gate uses depth instead.
    low_mq_frac_threshold
        A bin is "low-MAPQ" when ``(mq_0_10 + mq_10_20) / reads`` reaches this.
    short_arm_ratio_min
        Flag when the median short-arm/long-arm depth ratio falls below this.
    low_mq_bin_frac_max
        Flag when more than this fraction of supported bins are low-MAPQ.
    short_arm_zero_frac_max
        Flag when more than this fraction of short-arm bins have zero reads.
    """
    sub = df[df["logical_chr"].astype(str).str.endswith(subgenome)].copy()
    if sub.empty:
        return {
            "short_arm_depth_ratio": np.nan,
            "short_arm_zero_frac": np.nan,
            "low_mq_bin_frac": np.nan,
            "genome_mq_low_frac": np.nan,
            "qc_flag": False,
            "qc_reason": "no_bins",
        }

    sub["mq_low_frac"] = _mq_low_frac(sub)
    starts = short_arm_start_map(subgenome)

    ratios: list[float] = []
    short_zero = 0
    short_total = 0
    for chrom, short_start in starts.items():
        chr_df = sub[sub["logical_chr"] == chrom]
        if chr_df.empty:
            continue
        long_df = chr_df[chr_df["bin_start"] < short_start]
        short_df = chr_df[chr_df["bin_start"] >= short_start]
        if long_df.empty or short_df.empty:
            continue
        long_depth = float(long_df["bin_mean_depth"].mean())
        short_depth = float(short_df["bin_mean_depth"].mean())
        ratios.append(short_depth / long_depth if long_depth > 0 else 0.0)
        short_zero += int((short_df["total_reads"] == 0).sum())
        short_total += len(short_df)

    short_arm_ratio = float(np.median(ratios)) if ratios else np.nan
    short_arm_zero_frac = short_zero / short_total if short_total else np.nan

    supported = sub[sub["total_reads"] >= min_reads_per_bin]
    low_mq_bin_frac = (
        float((supported["mq_low_frac"] >= low_mq_frac_threshold).mean())
        if not supported.empty
        else np.nan
    )

    mq_total = float(sub[list(MQ_BIN_LABELS)].to_numpy().sum())
    mq_low = float(sub[list(LOW_MQ_LABELS)].to_numpy().sum())
    genome_mq_low_frac = mq_low / mq_total if mq_total > 0 else np.nan

    reasons: list[str] = []
    if np.isfinite(short_arm_ratio) and short_arm_ratio < short_arm_ratio_min:
        reasons.append(f"short_arm_depth_ratio<{short_arm_ratio_min}")
    if np.isfinite(short_arm_zero_frac) and short_arm_zero_frac > short_arm_zero_frac_max:
        reasons.append(f"short_arm_zero_frac>{short_arm_zero_frac_max}")
    if np.isfinite(low_mq_bin_frac) and low_mq_bin_frac > low_mq_bin_frac_max:
        reasons.append(f"low_mq_bin_frac>{low_mq_bin_frac_max}")

    return {
        "short_arm_depth_ratio": short_arm_ratio,
        "short_arm_zero_frac": short_arm_zero_frac,
        "low_mq_bin_frac": low_mq_bin_frac,
        "genome_mq_low_frac": genome_mq_low_frac,
        "qc_flag": bool(reasons),
        "qc_reason": ";".join(reasons),
    }


def fixed_window_mapq30(
    bam_path: str | Path,
    region: str = DEFAULT_WINDOW,
    *,
    samtools: str = "samtools",
    threads: int = 2,
    min_mapq: int = 30,
) -> tuple[float, int]:
    """Return ``(MAPQ>=min_mapq fraction, read count)`` for one BAM region."""
    cmd = [
        samtools,
        "view",
        "-@",
        str(int(threads)),
        "-F",
        "0x904",  # unmapped, secondary, supplementary
        str(bam_path),
        region,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    total = 0
    high = 0
    for line in proc.stdout.splitlines():
        fields = line.split("\t", 5)
        if len(fields) < 5:
            continue
        total += 1
        if int(fields[4]) >= min_mapq:
            high += 1
    return (high / total if total else np.nan), total


def run_sample_qc(
    sample: str,
    mapq_tsv: str | Path,
    output_tsv: str | Path | None = None,
    *,
    bam_path: str | Path | None = None,
    region: str = DEFAULT_WINDOW,
    samtools: str = "samtools",
    threads: int = 2,
    fixed_window_mapq30_min: float = 0.20,
    fixed_window_min_reads: int = 50,
    **kwargs,
) -> pd.DataFrame:
    """Build one QC row for a sample and optionally write it to ``output_tsv``."""
    df = load_df_from_tsv(mapq_tsv)
    row = compute_sample_qc(df, **kwargs)

    if bam_path is not None:
        frac, n = fixed_window_mapq30(
            bam_path, region=region, samtools=samtools, threads=threads
        )
    else:
        frac, n = np.nan, 0
    row["fixed_window_mapq30"] = frac
    row["fixed_window_reads"] = n
    if (
        np.isfinite(frac)
        and n >= fixed_window_min_reads
        and frac < fixed_window_mapq30_min
    ):
        reasons = [r for r in str(row.get("qc_reason", "")).split(";") if r]
        reasons.append(f"fixed_window_mapq30<{fixed_window_mapq30_min}")
        row["qc_reason"] = ";".join(reasons)
        row["qc_flag"] = True

    row["sample"] = sample
    out = pd.DataFrame([row])[list(QC_COLUMNS)]
    if output_tsv is not None:
        save_df_to_tsv(out, output_tsv)
    return out


def collect_sample_qc_tsvs(
    qc_tsvs: list[str | Path],
    output_tsv: str | Path,
) -> pd.DataFrame:
    """Concatenate per-sample ``*.mapq_qc.tsv`` rows into one cohort table."""
    frames = [load_df_from_tsv(path) for path in sorted(map(Path, qc_tsvs))]
    if not frames:
        raise ValueError("No per-sample MAPQ QC tables were provided.")
    out = pd.concat(frames, ignore_index=True)[list(QC_COLUMNS)]
    out = out.sort_values("sample").reset_index(drop=True)
    save_df_to_tsv(out, output_tsv)
    return out


def load_bam_map(path: str | Path) -> dict[str, str]:
    """Read a taxaBamMap (``sample<TAB>coverage<TAB>bam``) into a dict."""
    bam_map: dict[str, str] = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] in {"Taxa", "sample"}:
                continue
            bam_map[fields[0].strip()] = fields[2].strip()
    return bam_map
