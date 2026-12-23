"""Per-sub-genome scatter of variant minor allele frequency against missing rate."""

from __future__ import annotations

import numpy as np
import pandas as pd

from genetics.genomics.variant.maf import _site_maf_from_afreq_series
from genetics.genomics.variant.variant_utils import load_df_from_plink_variant
from infra.utils.graph import plot_scatter_with_thresholds
from infra.utils.io import save_df_to_tsv, save_thresholds


def _maf_frame_from_afreq(df: pd.DataFrame) -> pd.DataFrame:
    """Return an ``ID``/``MAF`` frame from a PLINK2 ``.afreq`` table."""
    freq_col = next((c for c in ("ALT_FREQS", "AF", "MAF") if c in df.columns), None)
    if freq_col is None:
        raise ValueError("afreq table has no ALT_FREQS / AF / MAF column")
    if "ID" not in df.columns:
        raise ValueError("afreq table has no ID column")
    af = np.clip(_site_maf_from_afreq_series(df[freq_col]), 0.0, 1.0)
    maf = np.minimum(af, 1.0 - af)
    return pd.DataFrame({"ID": df["ID"].astype(str), "MAF": maf})


def _maf_bin_mean_table(
    df: pd.DataFrame,
    edges: np.ndarray,
    *,
    log_center: bool = False,
) -> pd.DataFrame:
    """
    Mean per-site F_MISS inside each MAF bin.

    Returns one row per non-empty bin with the bin bounds, its centre (geometric
    for log-spaced edges), the site count, and the mean/median/spread of F_MISS.
    Per-bin means are what a dense scatter cannot show: with millions of sites the
    point cloud reflects where sites are concentrated, not the trend.
    """
    work = df.dropna(subset=["MAF", "F_MISS"]).copy()
    work = work[work["MAF"] > 0]
    if work.empty:
        return pd.DataFrame(
            columns=[
                "MAF_low",
                "MAF_high",
                "MAF_center",
                "n_sites",
                "mean_F_MISS",
                "median_F_MISS",
                "sd_F_MISS",
                "se_F_MISS",
            ]
        )

    edges = np.asarray(edges, dtype=np.float64)
    maf = work["MAF"].to_numpy(dtype=np.float64)
    f_miss = work["F_MISS"].to_numpy(dtype=np.float64)
    n_bins = edges.size - 1
    valid = (maf >= edges[0]) & (maf <= edges[-1])
    # Bin index by explicit edges so the reported bounds stay inside [edges[0], edges[-1]].
    idx = np.clip(np.searchsorted(edges, maf, side="right") - 1, 0, n_bins - 1)

    rows: list[dict] = []
    for bin_idx in range(n_bins):
        sel = valid & (idx == bin_idx)
        n_sites = int(np.count_nonzero(sel))
        if n_sites == 0:
            continue
        values = f_miss[sel]
        sd = float(values.std(ddof=1)) if n_sites > 1 else float("nan")
        lo = float(edges[bin_idx])
        hi = float(edges[bin_idx + 1])
        centre = float(np.sqrt(lo * hi)) if log_center else 0.5 * (lo + hi)
        rows.append(
            {
                "MAF_low": lo,
                "MAF_high": hi,
                "MAF_center": centre,
                "n_sites": n_sites,
                "mean_F_MISS": float(values.mean()),
                "median_F_MISS": float(np.median(values)),
                "sd_F_MISS": sd,
                "se_F_MISS": sd / np.sqrt(n_sites) if n_sites > 1 else float("nan"),
            }
        )
    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values("MAF_center").reset_index(drop=True)


def _plot_maf_bin_scatter(
    table: pd.DataFrame,
    filename: str,
    title: str,
    *,
    xlim: tuple[float, float],
    log_x: bool = False,
    thresholds_h: list[dict] | None = None,
) -> None:
    """Scatter of MAF-bin centres against the per-bin mean F_MISS, linked in x order."""
    if table is None or table.empty:
        print(f"[Warning] No MAF bins to plot for {filename}; skipping.")
        return
    overlay = [
        {
            "x": table["MAF_center"].to_numpy(dtype=np.float64),
            "y": table["median_F_MISS"].to_numpy(dtype=np.float64),
            "label": "Bin median F_MISS",
            "color": "#4c72b0",
            "linestyle": "-",
            "linewidth": 1.6,
            "zorder": 4,
        }
    ]
    plot_scatter_with_thresholds(
        data=table,
        x_col="MAF_center",
        y_col="mean_F_MISS",
        size_col="n_sites",
        connect=True,
        title=title,
        filename=filename,
        xlabel="Minor allele frequency (MAF, bin centre)",
        ylabel="Variant missing rate (F_MISS)",
        xlim=xlim,
        ylim=(0.0, 1.0),
        color="crimson",
        alpha=0.9,
        s=60,
        figure_size=(10, 7),
        thresholds_h=thresholds_h,
        line_overlays=overlay,
        log_x=log_x,
    )


def plot_variant_maf_miss_scatter(
    afreq_path: str,
    vmiss_path: str,
    output_prefix: str,
    *,
    label: str = "",
    maf_max: float = 0.5,
    zoom_maf_max: float = 0.05,
    max_points: int = 50_000,
    random_seed: int = 1,
    n_log_bins: int = 60,
    n_zoom_bins: int = 50,
) -> None:
    """
    Draw per-sub-genome variant MAF (x) against missing rate F_MISS (y).

    The two PLINK2 tables are joined on ``ID``. All joined rows are written to
    ``{output_prefix}.info.tsv``; each raw scatter uses a reproducible subsample
    when the site count exceeds ``max_points`` so the cloud stays readable.
    ``label`` is prefixed to the plot titles (for example the sub-genome name).

    Because millions of sites pile up at low MAF, a raw cloud makes MAF look
    strongly coupled to missingness through density alone. Two binned views are
    therefore added: per-MAF-bin mean F_MISS on log-spaced bins over the full MAF
    range (``.maf_bin.log.png``) and on ``n_zoom_bins`` linear bins over
    ``0-zoom_maf_max`` (``.maf_bin.linear.png``). Their tables are
    ``.maf_bin.{log,linear}0.05.info.tsv``.
    """
    afreq = load_df_from_plink_variant(afreq_path)
    vmiss = load_df_from_plink_variant(vmiss_path)
    if afreq is None or vmiss is None or afreq.empty or vmiss.empty:
        print(f"[Warning] Empty afreq or vmiss for {output_prefix}; skipping MAF/miss scatter.")
        return
    if "ID" not in vmiss.columns or "F_MISS" not in vmiss.columns:
        print(f"[Warning] vmiss lacks ID / F_MISS for {output_prefix}; skipping.")
        return

    maf_df = _maf_frame_from_afreq(afreq)
    miss_df = vmiss[["ID", "F_MISS"]].copy()
    miss_df["ID"] = miss_df["ID"].astype(str)

    merged = maf_df.merge(miss_df, on="ID", how="inner")
    merged = (
        merged.replace([np.inf, -np.inf], np.nan)
        .dropna(subset=["MAF", "F_MISS"])
        .reset_index(drop=True)
    )
    print(f"[Info] {output_prefix}: {len(merged)} variants with MAF and F_MISS")
    if merged.empty:
        print(f"[Warning] No joined MAF/F_MISS rows for {output_prefix}; skipping.")
        return

    save_df_to_tsv(merged, f"{output_prefix}.info.tsv", float_format="%.8g")

    pearson_r = (
        float(merged["MAF"].corr(merged["F_MISS"])) if len(merged) > 1 else float("nan")
    )
    save_thresholds(
        {
            "n_variants": int(len(merged)),
            "mean_MAF": float(merged["MAF"].mean()),
            "median_MAF": float(merged["MAF"].median()),
            "mean_F_MISS": float(merged["F_MISS"].mean()),
            "median_F_MISS": float(merged["F_MISS"].median()),
            "pearson_r_MAF_F_MISS": pearson_r,
        },
        f"{output_prefix}.th.tsv",
    )

    plot_df = merged
    if len(plot_df) > max_points:
        plot_df = plot_df.sample(n=max_points, random_state=random_seed).reset_index(drop=True)

    title_prefix = f"{label} " if label else ""
    thresholds_h = [
        {"value": 0.1, "color": "red", "linestyle": "--", "label": "F_MISS 0.1"}
    ]
    panels = (
        ("", float(maf_max)),
        (".maf0.05", float(zoom_maf_max)),
    )
    for suffix, upper in panels:
        panel_df = plot_df if suffix == "" else plot_df.loc[plot_df["MAF"] <= upper]
        if panel_df.empty:
            print(f"[Warning] No variants with MAF <= {upper:g} for {output_prefix}; skipping {suffix or 'full'} panel.")
            continue
        plot_scatter_with_thresholds(
            data=panel_df,
            x_col="MAF",
            y_col="F_MISS",
            title=(
                f"{title_prefix}variant MAF vs missing rate "
                f"({panel_df['MAF'].min():.4g}-{upper:g}, n={len(panel_df):,})"
            ),
            filename=f"{output_prefix}.scatter{suffix}.png",
            xlabel="Minor allele frequency (MAF)",
            ylabel="Variant missing rate (F_MISS)",
            xlim=(0.0, upper),
            ylim=(0.0, 1.0),
            color="royalblue",
            alpha=0.35,
            s=10,
            figure_size=(10, 8),
            thresholds_h=thresholds_h,
        )

    # Per-bin means: immune to the density artefact of the raw scatter.
    zoom_upper = float(zoom_maf_max)
    zoom_edges = np.linspace(0.0, zoom_upper, n_zoom_bins + 1)
    zoom_table = _maf_bin_mean_table(merged, zoom_edges, log_center=False)
    save_df_to_tsv(
        zoom_table,
        f"{output_prefix}.maf_bin.linear{zoom_upper:g}.info.tsv",
        float_format="%.8g",
    )
    _plot_maf_bin_scatter(
        zoom_table,
        f"{output_prefix}.maf_bin.linear.png",
        (
            f"{title_prefix}mean missing rate per MAF bin "
            f"(0-{zoom_upper:g}, {n_zoom_bins} bins, n={len(merged):,} sites)"
        ),
        xlim=(0.0, zoom_upper),
        thresholds_h=thresholds_h,
    )

    positive_maf = merged.loc[merged["MAF"] > 0, "MAF"]
    if not positive_maf.empty:
        log_lo = max(float(positive_maf.min()), 1e-6)
        log_edges = np.geomspace(log_lo, float(maf_max), n_log_bins + 1)
        log_table = _maf_bin_mean_table(merged, log_edges, log_center=True)
        save_df_to_tsv(
            log_table,
            f"{output_prefix}.maf_bin.log.info.tsv",
            float_format="%.8g",
        )
        _plot_maf_bin_scatter(
            log_table,
            f"{output_prefix}.maf_bin.log.png",
            (
                f"{title_prefix}mean missing rate per MAF bin "
                f"({log_lo:.3g}-{float(maf_max):g}, {n_log_bins} log bins, "
                f"n={len(merged):,} sites; marker area ~ bin site count)"
            ),
            xlim=(log_lo, float(maf_max)),
            log_x=True,
            thresholds_h=thresholds_h,
        )
