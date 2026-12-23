import numpy as np
import pandas as pd
from infra.utils.io import load_df_from_tsv, save_df_to_tsv, save_thresholds
from infra.utils.graph import (
    plot_distribution_with_stats,
    plot_ecdf_lines,
    plot_grouped_density_lines,
    categorical_hue_config,
)

#: Cutoffs reported in the missing-rate threshold table and drawn on the zoom panel.
MISS_RATE_THRESHOLDS = (0.01, 0.05, 0.1, 0.2, 0.5, 0.6, 0.8)


def _load_vmiss_rates(input_file):
    """Read a PLINK2 ``.vmiss`` table and return its ``F_MISS`` column only.

    ``load_df_from_plink_variant`` also maps every site onto the reference, which
    is wasted work for a missing-rate distribution and dominates the runtime on
    million-site panels. Only the header ``#`` is stripped here.
    """
    df = load_df_from_tsv(input_file)
    if df is None or df.empty:
        return None
    df.columns = [c.replace("#", "") if isinstance(c, str) else c for c in df.columns]
    if "F_MISS" not in df.columns:
        print(f"[Error] 'F_MISS' not found in {input_file}: {list(df.columns)}")
        return None
    return df


def ana_variant_missing(
    input_file="/data1/dazheng_tusr1/vmap4.VCF.v1/check_missing.vmiss",
    output_prefix="variant_missingness",
    thresholds=MISS_RATE_THRESHOLDS,
):
    """
    Distribution of per-site missing rate from a PLINK2 ``.vmiss`` table.

    Writes ``{output_prefix}.info.tsv`` (the raw table), ``{output_prefix}.th.tsv``
    (n, mean/median/p95/p99 and the site counts above each cutoff), and four
    panels: the linear histogram over 0-1, the same bins on log y (the bulk sits
    near zero, so the linear axis hides it), a 0-0.2 zoom with the cutoffs, and
    the empirical CDF for reading "what share of sites exceeds X" directly.
    """
    df = _load_vmiss_rates(input_file)
    if df is None:
        return

    save_df_to_tsv(df, f"{output_prefix}.info.tsv")

    rates = pd.to_numeric(df["F_MISS"], errors="coerce").dropna().to_numpy(dtype=np.float64)
    if rates.size == 0:
        print(f"[Warning] No finite F_MISS values in {input_file}; skipping plots.")
        return

    stats = {
        "n_variants": int(rates.size),
        "mean_F_MISS": float(rates.mean()),
        "median_F_MISS": float(np.median(rates)),
        "p95_F_MISS": float(np.percentile(rates, 95)),
        "p99_F_MISS": float(np.percentile(rates, 99)),
        "max_F_MISS": float(rates.max()),
        "frac_complete": float((rates == 0).mean()),
    }
    for thr in thresholds:
        token = f"{thr:g}"
        n_above = int((rates > thr).sum())
        stats[f"n_F_MISS_gt_{token}"] = n_above
        stats[f"frac_F_MISS_gt_{token}"] = n_above / rates.size
    save_thresholds(stats, f"{output_prefix}.th.tsv")
    print(stats)

    zoom_upper = 0.2
    zoom_thresholds = [
        {"value": float(thr), "label": f"{thr:g}", "color": "red", "linestyle": "--"}
        for thr in thresholds
        if float(thr) <= zoom_upper
    ]
    common = dict(
        data=df,
        col="F_MISS",
        x_label="Missing Rate (F_MISS)",
        y_label="Count of Variants",
        mean_val=stats["mean_F_MISS"],
        median_val=stats["median_F_MISS"],
    )

    plot_distribution_with_stats(
        title="Distribution of Variant Missing Rate",
        filename=f"{output_prefix}.dist.png",
        bins=50,
        thresholds=[
            {"value": 0.1, "label": "Threshold = 0.1", "color": "red", "linestyle": "--"}
        ],
        **common,
    )
    plot_distribution_with_stats(
        title="Distribution of Variant Missing Rate (log y)",
        filename=f"{output_prefix}.dist.logy.png",
        bins=50,
        log_scale=True,
        thresholds=[
            {"value": 0.1, "label": "Threshold = 0.1", "color": "red", "linestyle": "--"}
        ],
        **common,
    )
    plot_distribution_with_stats(
        title=f"Distribution of Variant Missing Rate (0-{zoom_upper:g})",
        filename=f"{output_prefix}.dist.zoom{zoom_upper:g}.png",
        bins=100,
        xlim=(0.0, zoom_upper),
        thresholds=zoom_thresholds,
        **common,
    )

    ecdf_df = pd.DataFrame({"F_MISS": rates, "Group": "All sites"})
    plot_ecdf_lines(
        data=ecdf_df,
        x_col="F_MISS",
        hue_col="Group",
        hue_order=["All sites"],
        palette_map={"All sites": "royalblue"},
        title=(
            f"Empirical CDF of Variant Missing Rate "
            f"({stats['n_variants']:,} sites)"
        ),
        filename=f"{output_prefix}.ecdf.png",
        xlabel="Missing Rate (F_MISS)",
        xlim=(0.0, 1.0),
        annotate_medians=True,
    )


def compare_variant_missing(
    pairs,
    output_prefix,
    thresholds=MISS_RATE_THRESHOLDS,
    labels=None,
):
    """
    Compare the per-site missing-rate distribution of two or more ``.vmiss`` tables.

    ``pairs`` is a sequence of ``(label, vmiss_path)``. Each dataset is reduced to
    its ``F_MISS`` column, then written as one long threshold table
    (``{output_prefix}.info.tsv``: per dataset and cutoff the site count, the
    fraction, and the difference against the first dataset) plus an overlaid
    empirical CDF (``{output_prefix}.ecdf.png``) and an overlaid normalised
    histogram (``{output_prefix}.dist.png``). ``labels`` optionally maps the
    dataset keys to display names in the legend.
    """
    frames = []
    stats_rows = []
    for label, path in pairs:
        df = _load_vmiss_rates(path)
        if df is None or df.empty:
            print(f"[Warning] No F_MISS rows for {label} ({path}); skipping.")
            continue
        rates = pd.to_numeric(df["F_MISS"], errors="coerce").dropna()
        if rates.empty:
            print(f"[Warning] No finite F_MISS rows for {label}; skipping.")
            continue
        frames.append(pd.DataFrame({"F_MISS": rates.to_numpy(dtype=np.float64), "Dataset": label}))
        row = {
            "Dataset": label,
            "n_variants": int(rates.size),
            "mean_F_MISS": float(rates.mean()),
            "median_F_MISS": float(rates.median()),
            "p95_F_MISS": float(rates.quantile(0.95)),
            "p99_F_MISS": float(rates.quantile(0.99)),
        }
        for thr in thresholds:
            n_above = int((rates > float(thr)).sum())
            row[f"n_gt_{float(thr):g}"] = n_above
            row[f"frac_gt_{float(thr):g}"] = n_above / rates.size
        stats_rows.append(row)

    if not frames:
        print(f"[Warning] No datasets to compare for {output_prefix}; skipping.")
        return None

    merged = pd.concat(frames, ignore_index=True)
    stats = pd.DataFrame(stats_rows)
    save_df_to_tsv(stats, f"{output_prefix}.th.tsv", float_format="%.6g")

    base = stats.iloc[0]["Dataset"]
    rows = []
    for thr in thresholds:
        token = f"{float(thr):g}"
        base_frac = float(stats.loc[0, f"frac_gt_{token}"])
        for _, row in stats.iterrows():
            rows.append(
                {
                    "Dataset": row["Dataset"],
                    "threshold": float(thr),
                    "n_gt": int(row[f"n_gt_{token}"]),
                    "frac_gt": float(row[f"frac_gt_{token}"]),
                    "delta_frac_vs_first": float(row[f"frac_gt_{token}"]) - base_frac,
                    "baseline_dataset": base,
                }
            )
    save_df_to_tsv(pd.DataFrame(rows), f"{output_prefix}.info.tsv", float_format="%.6g")
    print(stats.to_string(index=False))

    order = [key for key, _ in pairs if key in set(merged["Dataset"])]
    _, palette_map = categorical_hue_config(merged["Dataset"], order=order)
    display = dict(labels or {})
    plot_ecdf_lines(
        data=merged,
        x_col="F_MISS",
        hue_col="Dataset",
        hue_order=order,
        palette_map=palette_map,
        title="Empirical CDF of per-site missing rate",
        filename=f"{output_prefix}.ecdf.png",
        xlabel="Missing Rate (F_MISS)",
        hue_labels=display,
        xlim=(0.0, 1.0),
        annotate_medians=True,
    )
    plot_grouped_density_lines(
        data=merged,
        x_col="F_MISS",
        hue_col="Dataset",
        hue_order=order,
        palette_map=palette_map,
        title="Per-site missing rate (normalised histogram, log y)",
        filename=f"{output_prefix}.dist.png",
        xlabel="Missing Rate (F_MISS)",
        ylabel="Density",
        hue_labels=display,
        n_bins=100,
        density=True,
        log_scale=True,
        xlim=(0.0, 1.0),
    )
    return stats


def plot_site_missingness_vcftools(
    input_file,
    output_prefix="site_missingness"
):
    """
    Plots histogram of Site Missingness from .lmiss file.
    Input: .lmiss file (from vcftools --missing-site)
    """
    print(f"[Info] Processing Site Missingness: {input_file}")
    
    # 1. Load Data
    df = load_df_from_tsv(input_file)
    if df is None: return
    
    if 'F_MISS' not in df.columns:
        print(f"[Error] 'F_MISS' column not found in {input_file}")
        return

    # 2. Save Intermediate Data
    save_file = f"{output_prefix}.info.tsv"
    save_df_to_tsv(df, save_file)

    # 3. Plot
    plot_distribution_with_stats(
        data=df,
        col='F_MISS',
        title='Site Missingness',
        filename=f"{output_prefix}.dist.png",
        x_label='Fraction of Missing Data',
        y_label='Count',
        bins=100, # Approximate equivalent to binwidth=0.01 for 0-1 range
        color='forestgreen'
    )



