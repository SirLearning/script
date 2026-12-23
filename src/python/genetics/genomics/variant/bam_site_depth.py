"""Per-site sequencing depth distribution from randomly sampled BAM windows.

``mosdepth`` ``global.dist.txt`` is a per-chromosome *cumulative* curve indexed by
integer depth, so the depth axis cannot resolve anything below 1x and a low-coverage
BAM collapses into a spike at depth 0. Sampling windows with ``samtools depth``
gives the same integer per-site depth at chosen sites, plus a per-window mean depth,
which is fractional and therefore resolves the 0-1x range of shallow BAMs.

The sampled regions are read only; nothing in the BAM or the mosdepth trees is
modified. Paths come from the caller (a Nextflow process), never from this module.
"""

from __future__ import annotations

import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

from genetics.genomics.variant.mosdepth_bam_depth_plot import SEGMENT_CHR_IDS, segment_label
from infra.utils.graph import (
    LEGEND_FONT_SIZE,
    TICK_FONT_SIZE,
    TITLE_FONT_SIZE,
    X_LABEL_FONT_SIZE,
    Y_LABEL_FONT_SIZE,
    plot_weighted_distribution,
)
from infra.utils.io import load_df_generic, save_df_to_tsv

DEFAULT_SAMTOOLS = "samtools"
SITE_DEPTH_QUANTILE = 0.999
WINDOW_MEAN_QUANTILE = 0.995
RELATIVE_DEPTH_BIN = 0.05
RELATIVE_DEPTH_MAX = 4.0


def read_chrom_lengths(bam: str | Path, samtools: str = DEFAULT_SAMTOOLS) -> dict[int, int]:
    """Return ``{chr_id: length}`` from ``samtools idxstats`` for the segment contigs."""
    result = subprocess.run(
        [samtools, "idxstats", str(bam)],
        capture_output=True,
        text=True,
        check=True,
    )
    lengths: dict[int, int] = {}
    for line in result.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 2 or not parts[0].isdigit():
            continue
        chr_id = int(parts[0])
        if chr_id in SEGMENT_CHR_IDS:
            lengths[chr_id] = int(parts[1])
    if not lengths:
        raise ValueError(f"No segment contigs found in idxstats of {bam}")
    return lengths


def pick_random_windows(
    lengths: dict[int, int],
    *,
    windows_per_chr: int = 100,
    window_bp: int = 4000,
    seed: int = 1,
) -> pd.DataFrame:
    """Choose non-overlapping random windows per chromosome (1-based, inclusive)."""
    rng = np.random.default_rng(seed)
    rows: list[dict[str, object]] = []
    for chr_id in SEGMENT_CHR_IDS:
        length = lengths.get(chr_id)
        if not length or length <= window_bp:
            continue
        max_start = length - window_bp
        starts = np.unique(np.sort(rng.integers(1, max_start + 1, size=windows_per_chr)))
        for start in starts:
            start = int(start)
            rows.append(
                {
                    "chr_id": chr_id,
                    "segment": segment_label(chr_id),
                    "start": start,
                    "end": start + window_bp - 1,
                }
            )
    return pd.DataFrame(rows)


def _sample_window(
    job: tuple[str, int, int, int, int, int, str],
) -> tuple[int, int, int, dict[int, int], float]:
    """Run ``samtools depth -a`` on one window.

    ``-a`` is per window here, not per BED interval: with ``-b`` samtools walks every
    base of each affected contig (minutes per chromosome on a wheat BAM), whereas a
    single ``-r`` window query is index-seeked and takes well under a second.

    Returns ``(chrom, start, end, depth_counts, mean_depth)``.
    """
    bam, chrom, start, end, mapq, min_baseq, exclude_overlapping_mates, samtools = job
    command = [
        samtools,
        "depth",
        "-a",
        "-r",
        f"{chrom}:{start}-{end}",
        "-q",
        str(min_baseq),
        "-Q",
        str(mapq),
    ]
    if exclude_overlapping_mates:
        # Without -s each mate of an overlapping pair adds depth at the same base, so
        # a fragment covered by both mates reads as depth 2 and the histogram splits
        # into alternating even/odd bars.
        command.append("-s")
    command.append(bam)
    result = subprocess.run(command, capture_output=True, text=True, check=True)

    counts: dict[int, int] = {}
    total = 0
    n_sites = 0
    for line in result.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        depth = int(parts[2])
        counts[depth] = counts.get(depth, 0) + 1
        total += depth
        n_sites += 1

    span = end - start + 1
    if n_sites < span:
        # Defensive: -a should already report every position in the window.
        counts[0] = counts.get(0, 0) + (span - n_sites)
    mean_depth = total / span if span else float("nan")
    return chrom, start, end, counts, mean_depth


def sample_site_depth(
    bam: str | Path,
    windows: pd.DataFrame,
    *,
    mapq: int = 0,
    min_baseq: int = 0,
    threads: int = 16,
    exclude_overlapping_mates: bool = True,
    samtools: str = DEFAULT_SAMTOOLS,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sample per-site depth in ``windows``.

    ``-q`` is the base-quality filter and ``-Q`` the mapping-quality filter, following
    ``samtools depth``. The defaults (0 / 0) mirror the mosdepth defaults behind the
    published ``00data/04depth`` summaries, so both analyses count the same bases.

    ``exclude_overlapping_mates`` (``samtools depth -s``) keeps a fragment's two mates
    from both adding depth at the same base. Leave it on for a depth estimate; turn it
    off only to reproduce tools that count every alignment (mosdepth does).

    Returns
    -------
    histogram
        ``depth, n_sites, fraction, cum_fraction`` over the sampled sites.
    window_stats
        One row per window with its mean depth.
    """
    jobs = [
        (
            str(bam),
            int(row.chr_id),
            int(row.start),
            int(row.end),
            mapq,
            min_baseq,
            exclude_overlapping_mates,
            samtools,
        )
        for row in windows.itertuples(index=False)
    ]

    total_counts: dict[int, int] = {}
    window_rows: list[dict[str, object]] = []
    lookup = {
        (int(row.chr_id), int(row.start)): row.segment for row in windows.itertuples(index=False)
    }
    with ProcessPoolExecutor(max_workers=max(1, threads)) as pool:
        for chrom, start, end, counts, mean_depth in pool.map(_sample_window, jobs):
            for depth, n in counts.items():
                total_counts[depth] = total_counts.get(depth, 0) + n
            window_rows.append(
                {
                    "chr_id": chrom,
                    "segment": lookup.get((chrom, start)),
                    "start": start,
                    "end": end,
                    "n_sites": end - start + 1,
                    "mean_depth": mean_depth,
                }
            )

    depths = sorted(total_counts)
    n_total = sum(total_counts.values())
    hist = pd.DataFrame({"depth": depths, "n_sites": [total_counts[d] for d in depths]})
    hist["fraction"] = hist["n_sites"] / n_total if n_total else 0.0
    hist["cum_fraction"] = hist["fraction"][::-1].cumsum()[::-1]
    window_stats = pd.DataFrame(window_rows).sort_values(["chr_id", "start"])
    return hist, window_stats.reset_index(drop=True)


def _weighted_median(hist: pd.DataFrame) -> float:
    """Median depth from a pre-binned ``depth``/``n_sites`` table."""
    if hist.empty:
        return float("nan")
    cum = hist["n_sites"].cumsum() / hist["n_sites"].sum()
    return float(hist.loc[(cum >= 0.5).idxmax(), "depth"])


def plot_site_depth_histogram(
    hist: pd.DataFrame,
    output_png: str | Path,
    *,
    sample: str,
) -> Path:
    """Integer per-site depth counts on a log y-axis (zero depth dominates shallow BAMs)."""
    if hist.empty:
        raise ValueError("empty site-depth histogram")
    cum = hist["cum_fraction"].to_numpy()
    keep = cum >= (1.0 - SITE_DEPTH_QUANTILE)
    hi = int(hist.loc[keep, "depth"].max()) if keep.any() else int(hist["depth"].max())
    hi = max(hi, 5)

    plot_df = hist[hist["depth"] <= hi].copy()
    tail = int(hist.loc[hist["depth"] > hi, "n_sites"].sum())
    title = f"Per-site depth distribution (sampled windows) — {sample}"
    if tail:
        plot_df = pd.concat(
            [
                plot_df,
                pd.DataFrame([{"depth": hi + 1, "n_sites": tail}]),
            ],
            ignore_index=True,
        )
        title += f"\nRightmost bar: depth > {hi}x ({tail} sites)"

    plot_weighted_distribution(
        plot_df,
        "depth",
        "n_sites",
        title=title,
        filename=str(output_png),
        x_label="Depth (reads per site)",
        y_label="Sampled sites",
        log_scale=True,
        xlim=(-0.6, hi + 1.6),
        color="#1f77b4",
        bar_width=0.9,
        figure_size=(10, 6),
    )
    return Path(output_png)


def plot_window_mean_density(
    window_stats: pd.DataFrame,
    output_png: str | Path,
    *,
    sample: str,
) -> Path:
    """Window-mean depth distribution on a log depth axis.

    The mean depth of a window is fractional, so this resolves the 0-1x range that
    mosdepth's integer-depth curve cannot. Shallow BAMs put most windows at exactly
    zero, so the positive part is binned on a log depth axis and the zero count is
    reported in the title instead of being dropped silently.
    """
    values = pd.to_numeric(window_stats["mean_depth"], errors="coerce").dropna()
    if values.empty:
        raise ValueError("no window mean depths to plot")
    n_zero = int((values <= 0).sum())
    positive = values[values > 0]
    title = f"Window mean depth distribution — {sample} ({len(values)} windows)"
    if positive.empty:
        raise ValueError("every sampled window has zero mean depth")
    lo = max(float(positive.min()), 1e-3)
    hi = float(np.quantile(positive, WINDOW_MEAN_QUANTILE))
    if hi <= lo:
        hi = lo * 10
    edges = np.logspace(np.log10(lo), np.log10(hi), 45)
    counts, _ = np.histogram(positive.to_numpy(), bins=edges)
    centers = np.sqrt(edges[:-1] * edges[1:])
    plot_df = pd.DataFrame({"mean_depth": centers, "n_windows": counts})
    if n_zero:
        title += f"\nExcluded from the axis: {n_zero} windows with mean depth 0"
    plot_weighted_distribution(
        plot_df,
        "mean_depth",
        "n_windows",
        title=title,
        filename=str(output_png),
        x_label="Mean depth per window (log scale)",
        y_label="Windows",
        log_x=True,
        xlim=(lo, hi),
        color="#ff7f0e",
        bar_width=edges[1:] - edges[:-1],
        figure_size=(10, 6),
    )
    return Path(output_png)


def run_bam_site_depth_distribution(
    bam: str | Path,
    out_dir: str | Path,
    stem: str,
    *,
    sample: str | None = None,
    windows_per_chr: int = 100,
    window_bp: int = 4000,
    seed: int = 1,
    mapq: int = 0,
    min_baseq: int = 0,
    threads: int = 16,
    exclude_overlapping_mates: bool = True,
    samtools: str = DEFAULT_SAMTOOLS,
) -> dict[str, Path]:
    """Sample one BAM, then write the histograms, window table and both figures."""
    bam = Path(bam)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if sample is None:
        sample = bam.name.split(".")[0]

    lengths = read_chrom_lengths(bam, samtools=samtools)
    windows = pick_random_windows(
        lengths,
        windows_per_chr=windows_per_chr,
        window_bp=window_bp,
        seed=seed,
    )
    if windows.empty:
        raise ValueError(f"No sampling windows could be placed on {bam}")

    hist, window_stats = sample_site_depth(
        bam,
        windows,
        mapq=mapq,
        min_baseq=min_baseq,
        threads=threads,
        exclude_overlapping_mates=exclude_overlapping_mates,
        samtools=samtools,
    )

    n_sites = int(hist["n_sites"].sum())
    mean_depth = float((hist["depth"] * hist["n_sites"]).sum() / n_sites) if n_sites else 0.0
    covered = hist[hist["depth"] > 0]
    covered_sites = int(covered["n_sites"].sum())
    mean_over_covered = (
        float((covered["depth"] * covered["n_sites"]).sum() / covered_sites)
        if covered_sites
        else 0.0
    )
    summary = pd.DataFrame(
        [
            {
                "sample": sample,
                "bam": str(bam),
                "windows_per_chr": windows_per_chr,
                "window_bp": window_bp,
                "n_windows": len(window_stats),
                "sampled_bp": n_sites,
                "mapq": mapq,
                "min_baseq": min_baseq,
                "exclude_overlapping_mates": exclude_overlapping_mates,
                "seed": seed,
                "site_mean_depth": round(mean_depth, 6),
                "site_mean_depth_covered": round(mean_over_covered, 6),
                "covered_bp": covered_sites,
                "site_median_depth": _weighted_median(hist),
                "frac_depth_0": round(float(hist.loc[hist["depth"] == 0, "fraction"].sum()), 6),
                "frac_depth_1": round(float(hist.loc[hist["depth"] == 1, "fraction"].sum()), 6),
                "frac_depth_ge3": round(float(hist.loc[hist["depth"] >= 3, "fraction"].sum()), 6),
                "window_mean_depth_median": round(float(window_stats["mean_depth"].median()), 6),
                "window_mean_depth_mean": round(float(window_stats["mean_depth"].mean()), 6),
            }
        ]
    )

    paths = {
        "site_hist": out_dir / f"{stem}.site_depth.hist.tsv",
        "window_stats": out_dir / f"{stem}.window_mean_depth.info.tsv",
        "summary": out_dir / f"{stem}.site_depth.summary.tsv",
    }
    save_df_to_tsv(hist, str(paths["site_hist"]))
    save_df_to_tsv(window_stats, str(paths["window_stats"]))
    save_df_to_tsv(summary, str(paths["summary"]))

    paths["site_png"] = plot_site_depth_histogram(
        hist,
        out_dir / f"{stem}.site_depth.dist.png",
        sample=sample,
    )
    paths["window_png"] = plot_window_mean_density(
        window_stats,
        out_dir / f"{stem}.window_mean_depth.dist.png",
        sample=sample,
    )
    for key, path in paths.items():
        print(f"[{key}] {path}")
    return paths


def read_site_depth_hist(path: str | Path) -> pd.DataFrame:
    """Load a ``<sample>.site_depth.hist.tsv`` written by this module."""
    frame = load_df_generic(str(path))
    for column in ("depth", "n_sites", "fraction", "cum_fraction"):
        if column not in frame.columns:
            raise ValueError(f"{path} is missing the '{column}' column")
    return frame.sort_values("depth").reset_index(drop=True)


def _hist_moments(hist: pd.DataFrame) -> tuple[float, float, float]:
    """Return ``(mean, frac_depth_0, frac_depth_ge3)`` from an integer-depth histogram."""
    n_sites = float(hist["n_sites"].sum())
    if n_sites <= 0:
        return float("nan"), float("nan"), float("nan")
    mean = float((hist["depth"] * hist["n_sites"]).sum() / n_sites)
    frac0 = float(hist.loc[hist["depth"] == 0, "n_sites"].sum() / n_sites)
    frac3 = float(hist.loc[hist["depth"] >= 3, "n_sites"].sum() / n_sites)
    return mean, frac0, frac3


def summarize_depth_shapes(
    hists: dict[str, pd.DataFrame],
    *,
    reference_mean: dict[str, float] | None = None,
) -> pd.DataFrame:
    """Per-sample depth-shape descriptors, including the Poisson zero expectation.

    A library whose reads are spread evenly over the genome puts the fraction of
    zero-depth bases at ``exp(-mean)``. Comparing the observed zero fraction against
    that value separates "the sample is shallow" from "the reads pile onto a few
    loci", which a mean-depth table cannot do on its own.
    """
    rows: list[dict[str, object]] = []
    for sample, hist in hists.items():
        mean, frac0, frac3 = _hist_moments(hist)
        poisson_p0 = float(np.exp(-mean)) if np.isfinite(mean) else float("nan")
        covered = hist[hist["depth"] > 0]
        covered_bp = float(covered["n_sites"].sum())
        covered_mean = (
            float((covered["depth"] * covered["n_sites"]).sum() / covered_bp)
            if covered_bp > 0
            else float("nan")
        )
        rows.append(
            {
                "sample": sample,
                "site_mean_depth": round(mean, 6),
                "frac_depth_0": round(frac0, 6),
                "frac_depth_1": round(float(hist.loc[hist["depth"] == 1, "n_sites"].sum() / hist["n_sites"].sum()), 6),
                "frac_depth_ge3": round(frac3, 6),
                "poisson_frac_depth_0": round(poisson_p0, 6),
                "zero_inflation": round(frac0 / poisson_p0, 4) if poisson_p0 > 0 else float("nan"),
                "covered_mean_depth": round(covered_mean, 4),
                "covered_bp": int(covered_bp),
                "sampled_bp": int(hist["n_sites"].sum()),
                "max_depth": int(hist["depth"].max()),
                "taxabam_mean_depth": (reference_mean or {}).get(sample, float("nan")),
            }
        )
    return pd.DataFrame(rows).sort_values("site_mean_depth").reset_index(drop=True)


def _poisson_cumulative(mean: float, max_depth: int) -> np.ndarray:
    """Cumulative Poisson probabilities for depths 0..max_depth."""
    if not np.isfinite(mean) or mean <= 0:
        return np.ones(max_depth + 1)
    term = float(np.exp(-mean))
    total = term
    values = [total]
    for k in range(1, max_depth + 1):
        term *= mean / k
        total = min(total + term, 1.0)
        values.append(total)
    return np.asarray(values)


def _observed_cumulative(hist: pd.DataFrame) -> np.ndarray:
    """Fraction of sampled bases with depth at or below each integer depth."""
    counts = hist["n_sites"].to_numpy(dtype=float)
    total = counts.sum()
    if total <= 0:
        return np.zeros(len(counts))
    return counts.cumsum() / total


def plot_depth_shape_comparison(
    hists: dict[str, pd.DataFrame],
    output_dir: str | Path,
    stem: str,
    *,
    reference_mean: dict[str, float] | None = None,
    highlight: str | None = None,
    relative_max: float = RELATIVE_DEPTH_MAX,
) -> dict[str, Path]:
    """Overlay per-site depth distributions, absolutely and against a Poisson reference.

    Four questions, two figures:

    - absolute density panel — how deep is each sample;
    - relative cumulative panel — does this sample have the *shape* of a well-behaved
      library at that depth. Depth is divided by the sample's own mean, and each sample
      is drawn against its own ``Poisson(mean)`` expectation (dotted). An evenly spread
      library hugs its reference; a pile-up library lifts the observed curve far above it
      in the low-depth range.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if not hists:
        raise ValueError("no histograms to compare")

    means = {sample: _hist_moments(hist)[0] for sample, hist in hists.items()}
    summary = summarize_depth_shapes(hists, reference_mean=reference_mean)
    colors = _comparison_colors(list(hists), highlight=highlight)
    deepest_mean = max((m for m in means.values() if np.isfinite(m)), default=1.0)
    x_cap = max(5.0, 3.0 * deepest_mean)

    depth_frames = []
    for sample, hist in hists.items():
        depth_frames.append(
            pd.DataFrame({"depth": hist["depth"], "fraction": hist["fraction"], "sample": sample})
        )
    depth_long = pd.concat(depth_frames, ignore_index=True)
    depth_wide = depth_long.pivot(index="depth", columns="sample", values="fraction").reset_index()
    depth_wide = depth_wide[depth_wide["depth"] <= x_cap].sort_values("depth").reset_index(drop=True)

    label_map = {
        sample: f"{sample} ({means[sample]:.2f}x)" for sample in hists if np.isfinite(means[sample])
    }
    ordered_samples = [
        sample
        for sample in sorted(hists, key=lambda s: means.get(s, np.inf))
        if sample in depth_wide.columns
    ]
    absolute_png = output_dir / f"{stem}.absolute.png"
    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(10, 6))
    for sample in ordered_samples:
        ax.plot(
            depth_wide["depth"],
            depth_wide[sample],
            color=colors[sample],
            linewidth=2.6 if sample == highlight else 1.6,
            zorder=5 if sample == highlight else 2,
            solid_capstyle="round",
            label=label_map.get(sample, sample),
        )
    ax.set_yscale("log")
    ax.set_xlim(0, x_cap)
    ax.set_title("Per-site depth distribution across coverage tiers", fontsize=TITLE_FONT_SIZE)
    ax.set_xlabel("Depth (reads per site)", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel("Fraction of sampled bases", fontsize=Y_LABEL_FONT_SIZE)
    ax.tick_params(axis="both", which="major", labelsize=TICK_FONT_SIZE)
    # Repo convention: legend below the axes, no frame.
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.0, -0.15),
        fontsize=LEGEND_FONT_SIZE,
        frameon=False,
    )
    fig.savefig(absolute_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved plot to {absolute_png}")

    relative_rows: list[dict[str, object]] = []
    for sample, hist in hists.items():
        mean = means.get(sample)
        if not mean or not np.isfinite(mean) or mean <= 0:
            continue
        max_depth = int(np.floor(relative_max * mean))
        if max_depth < 1:
            continue
        observed = _observed_cumulative(hist)
        depths = hist["depth"].to_numpy()
        rel_x = depths / mean
        keep = rel_x <= relative_max
        for x, y in zip(rel_x[keep], observed[keep]):
            relative_rows.append(
                {"sample": sample, "series": "observed", "relative_depth": float(x), "cdf": float(y)}
            )
        expected = _poisson_cumulative(mean, max_depth)
        for depth in range(max_depth + 1):
            relative_rows.append(
                {
                    "sample": sample,
                    "series": "poisson",
                    "relative_depth": depth / mean,
                    "cdf": float(expected[depth]),
                }
            )
    relative_long = pd.DataFrame(relative_rows)
    if relative_long.empty:
        raise ValueError("no sample has a positive mean depth to normalise against")

    observed_wide = (
        relative_long[relative_long["series"] == "observed"]
        .pivot_table(index="relative_depth", columns="sample", values="cdf", aggfunc="mean")
        .sort_index()
    )
    poisson_wide = (
        relative_long[relative_long["series"] == "poisson"]
        .pivot_table(index="relative_depth", columns="sample", values="cdf", aggfunc="mean")
        .sort_index()
    )
    combined = pd.concat([observed_wide, poisson_wide], axis=1).reset_index()
    combined.columns = ["relative_depth"] + [
        f"{col}__{'observed' if i < len(observed_wide.columns) else 'poisson'}"
        for i, col in enumerate(list(observed_wide.columns) + list(poisson_wide.columns))
    ]

    relative_png = output_dir / f"{stem}.relative_cdf.png"
    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(10, 6))
    for sample in ordered_samples:
        observed_col = f"{sample}__observed"
        poisson_col = f"{sample}__poisson"
        if observed_col in combined.columns:
            ax.plot(
                combined["relative_depth"],
                combined[observed_col],
                color=colors[sample],
                linewidth=2.6 if sample == highlight else 1.6,
                zorder=5 if sample == highlight else 2,
                label=label_map.get(sample, sample),
            )
        if poisson_col in combined.columns:
            ax.plot(
                combined["relative_depth"],
                combined[poisson_col],
                color=colors[sample],
                linestyle=":",
                linewidth=1.1,
                alpha=0.85,
                zorder=1,
            )
    ax.set_xlim(0, relative_max)
    ax.set_ylim(0, 1.02)
    ax.set_title(
        "Depth cumulative distribution (solid) vs its Poisson expectation (dotted)",
        fontsize=TITLE_FONT_SIZE,
    )
    ax.set_xlabel("Depth / sample mean depth", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel("Fraction of sampled bases at or below", fontsize=Y_LABEL_FONT_SIZE)
    ax.tick_params(axis="both", which="major", labelsize=TICK_FONT_SIZE)
    # Repo convention: legend below the axes, no frame. Only the observed curves are
    # keyed; the dotted Poisson reference shares each sample's colour and is named in
    # the title.
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.0, -0.15),
        fontsize=LEGEND_FONT_SIZE,
        frameon=False,
        ncol=3,
    )
    fig.savefig(relative_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved plot to {relative_png}")

    table_path = output_dir / f"{stem}.summary.tsv"
    save_df_to_tsv(summary, str(table_path))
    relative_table = output_dir / f"{stem}.relative_cdf.tsv"
    save_df_to_tsv(relative_long, str(relative_table))

    print(summary.to_string(index=False))
    return {
        "absolute_png": absolute_png,
        "relative_png": relative_png,
        "summary": table_path,
        "relative_table": relative_table,
    }


def plot_cohort_depth_shape_scatter(
    cohort: pd.DataFrame,
    output_png: str | Path,
    *,
    highlight: str | None = "P0255",
    x_col: str = "genome_mean",
    y_col: str = "covered_fraction",
    x_max_quantile: float = 0.995,
    x_lim: tuple[float, float] | None = None,
    title_suffix: str = "",
) -> Path:
    """Scatter every cohort sample by mean depth vs the fraction of the genome covered.

    Reads spread evenly over the genome follow ``covered = 1 - exp(-mean)``: at the same
    headline depth, a well-behaved library covers far more of the genome than a pile-up
    library. Plotting the two together puts a pile-up sample far below its depth peers.
    """
    if cohort.empty:
        raise ValueError("empty cohort table")
    frame = cohort.copy()
    frame["genome_mean"] = pd.to_numeric(frame["genome_mean"], errors="coerce")
    frame["covered_fraction"] = pd.to_numeric(frame["covered_fraction"], errors="coerce")
    frame = frame.dropna(subset=["genome_mean", "covered_fraction"])
    if frame.empty:
        raise ValueError("cohort table has no numeric mean/covered values")

    x_hi = float(np.quantile(frame["genome_mean"], x_max_quantile))
    x_hi = max(x_hi, 1.0)
    if x_lim is not None:
        x_lo, x_hi = float(x_lim[0]), float(x_lim[1])
        frame = frame[frame["genome_mean"] <= x_hi]
        if frame.empty:
            raise ValueError("no samples inside x_lim")
    else:
        x_lo = 0.0
    grid = np.linspace(max(1e-3, x_lo), x_hi, 400)
    poisson_covered = 1.0 - np.exp(-grid)

    cohorts = sorted(frame["cohort"].unique())
    palette = dict(zip(cohorts, plt.get_cmap("tab10").colors[: len(cohorts)]))

    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(10, 7))
    for name in cohorts:
        sub = frame[frame["cohort"] == name]
        ax.scatter(
            sub["genome_mean"],
            sub["covered_fraction"],
            s=12,
            alpha=0.45,
            linewidths=0,
            color=palette[name],
            label=f"{name} (n={len(sub)})",
            zorder=2,
        )
    ax.plot(
        grid,
        poisson_covered,
        color="#444444",
        linestyle="--",
        linewidth=1.4,
        label="Poisson expectation",
        zorder=3,
    )
    if highlight:
        mark = frame[frame["sample"] == highlight]
        if not mark.empty:
            row = mark.iloc[0]
            ax.scatter(
                [row["genome_mean"]],
                [row["covered_fraction"]],
                s=190,
                marker="*",
                color="crimson",
                edgecolors="white",
                linewidths=0.8,
                zorder=6,
            )
            ax.annotate(
                f"{highlight}\n{row['genome_mean']:.2f}x, {row['covered_fraction'] * 100:.1f}% covered",
                xy=(row["genome_mean"], row["covered_fraction"]),
                xytext=(-30, 40),
                textcoords="offset points",
                fontsize=TICK_FONT_SIZE,
                color="crimson",
                arrowprops={"arrowstyle": "->", "color": "crimson", "linewidth": 1.0},
            )
    ax.set_xlim(max(0.0, x_lo), x_hi)
    ax.set_ylim(0, 1.02)
    ax.set_title(
        "Mean depth vs fraction of the genome covered (chr1-42, mosdepth)"
        + (f"\n{title_suffix}" if title_suffix else ""),
        fontsize=TITLE_FONT_SIZE,
    )
    ax.set_xlabel("Genome mean depth", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel("Fraction of bases with depth > 0", fontsize=Y_LABEL_FONT_SIZE)
    ax.tick_params(axis="both", which="major", labelsize=TICK_FONT_SIZE)
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.0, -0.15),
        fontsize=LEGEND_FONT_SIZE,
        frameon=False,
        ncol=4,
        markerscale=3,
    )
    fig.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved cohort scatter to {output_png}")
    return Path(output_png)


def _comparison_colors(samples: list[str], *, highlight: str | None = None) -> dict[str, str]:
    """Sequential colours ordered by mean depth, so the tier order is readable."""
    cmap = plt.get_cmap("viridis")
    ordered = list(samples)
    colors: dict[str, str] = {}
    n = max(1, len(ordered) - (1 if highlight in ordered else 0))
    idx = 0
    for sample in ordered:
        if highlight is not None and sample == highlight:
            colors[sample] = "#000000"
            continue
        colors[sample] = cmap(0.08 + 0.82 * idx / max(1, n - 1)) if n > 1 else cmap(0.5)
        idx += 1
    return colors
