"""BAM QC distributions for the D cohort, stacked by ``dd_lineage``.

The single-cohort counterpart of :mod:`genetics.genomics.sample.bam_qc_dist`:
instead of splitting D against WAP, every histogram bin is divided into one
stacked segment per lineage. That keeps the overall D shape readable while
showing which lineage supplies each part of it, which is how the batch-vs-
lineage confound in the D QC flags becomes visible.

Input is the merged per-sample table (``cohort``, ``sample``, ``dd_lineage``
plus the metric columns). Output is one PNG per metric.

Two label levels are available: ``fine`` uses ``dd_lineage`` as given, while
``coarse`` collapses it into L1 (L1/L1E/L1EX/L1EY/L1W), L1/L2, L2
(L2/L2E/L2W) and L3, plus a ``new_download`` class that isolates the
D_0565-D_0601 batch.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from genetics.genomics.sample.bam_qc_dist import METRIC_SPECS, metric_values
from genetics.genomics.sample.lineage_groups import (
    COARSE_COLORS,
    COARSE_MAP,
    COARSE_ORDER,
    NEW_DOWNLOAD_TOKENS,
)
from infra.utils import graph as infra_graph
from infra.utils import io as infra_io

LOG = logging.getLogger(__name__)

# L1-family first, then the L2 family, so the stack reads bottom-up as the
# taxonomy tree does.
LINEAGE_ORDER = (
    "L1",
    "L1E",
    "L1EX",
    "L1EY",
    "L1W",
    "L1/L2",
    "L2",
    "L2E",
    "L2W",
    "L3",
)

# Seaborn "colorblind" ramp plus two extras; the two big groups (L1 dark blue,
# L2 vermillion) carry the strongest contrast.
LINEAGE_COLORS = {
    "L1": "#0173b2",
    "L1E": "#de8f05",
    "L1EX": "#029e73",
    "L1EY": "#cc78bc",
    "L1W": "#ca9161",
    "L1/L2": "#56b4e9",
    "L2": "#d55e00",
    "L2E": "#6a3d9a",
    "L2W": "#ece133",
    "L3": "#949494",
}

# Coarse classes, the new_download batch token set and their palette live in
# lineage_groups so every sample QC module shares one definition.

LEVELS = {
    "fine": (LINEAGE_ORDER, LINEAGE_COLORS, "dd_lineage"),
    "coarse": (COARSE_ORDER, COARSE_COLORS, "lineage_group"),
}


def load_lineage_metrics(path: str | Path, cohort: str = "D") -> pd.DataFrame:
    """Read the merged metric table and keep one cohort's rows."""
    frame = infra_io.load_df_from_tsv(str(path))
    required = {"cohort", "sample", "dd_lineage", *(spec[0] for spec in METRIC_SPECS)}
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    frame["cohort"] = frame["cohort"].astype(str)
    frame["dd_lineage"] = frame["dd_lineage"].fillna("NA").astype(str)
    frame["lineage_group"] = frame["dd_lineage"].map(COARSE_MAP).fillna(frame["dd_lineage"])
    sample_key = frame["sample_key"] if "sample_key" in frame.columns else (
        frame["sample"].astype(str).str.replace(r"_deduped$", "", regex=True)
    )
    frame.loc[sample_key.isin(NEW_DOWNLOAD_TOKENS), "lineage_group"] = "new_download"
    frame = frame[frame["cohort"] == cohort].copy()
    if frame.empty:
        raise ValueError(f"{path}: no {cohort} rows")
    LOG.info(
        "loaded %d %s samples across %d lineages",
        len(frame),
        cohort,
        frame["dd_lineage"].nunique(),
    )
    return frame


def plot_stacked_metric(
    frame: pd.DataFrame,
    column: str,
    stem: str,
    title: str,
    xlabel: str,
    xlim,
    transform: str | None,
    plot_dir: str | Path,
    prefix: str,
    level: str = "fine",
    bins: int = 80,
) -> Path:
    """Draw one lineage-stacked histogram for one metric.

    ``level`` selects the fine ``dd_lineage`` labels or the coarse
    ``lineage_group`` collapse (L1 family / L1/L2 / L2 family / L3).
    """
    order, colors, hue_col = LEVELS[level]
    data = frame[["sample", hue_col]].copy()
    data["value"] = metric_values(frame, column, transform)
    data = data[data["value"].notna()]

    present = [lin for lin in order if lin in set(data[hue_col])]
    present += sorted(set(data[hue_col]).difference(present))
    if not present:
        raise ValueError(f"{column}: no {hue_col} values")

    hue_labels = {
        lin: f"{lin} (n={int((data[hue_col] == lin).sum())})" for lin in present
    }
    palette = {lin: colors.get(lin, "#7f7f7f") for lin in present}

    filename = Path(plot_dir) / f"{prefix}.{stem}.stacked.png"
    infra_graph.plot_stacked_histogram(
        data,
        x_col="value",
        hue_col=hue_col,
        hue_order=present,
        palette_map=palette,
        hue_labels=hue_labels,
        title=title,
        filename=str(filename),
        xlabel=xlabel,
        ylabel="Samples per bin",
        median_val=float(data["value"].median()),
        xlim=xlim,
        bins=bins,
        legend_title=hue_col,
        figure_size=(11, 6.5),
    )
    LOG.info("wrote %s", filename)
    return filename


def plot_lineage_missing_vs_mapped(
    frame: pd.DataFrame,
    plot_dir: str | Path,
    prefix: str,
    level: str = "fine",
    ylim=(0.95, 1.0015),
) -> Path:
    """Scatter of missing rate (x) against mapped reads fraction (y), by lineage.

    Same two failure modes as the cohort-level scatter, but every point keeps
    its lineage colour, so a batch that spans two lineages stays visible. The y
    range is cropped to the D band (0.956-1.000); nothing falls outside it for
    this cohort.
    """
    order, colors, hue_col = LEVELS[level]
    data = frame[["sample", hue_col, "mapped_rate", "missing_rate"]].copy()
    data["mapped_rate"] = pd.to_numeric(data["mapped_rate"], errors="coerce")
    data["missing_rate"] = pd.to_numeric(data["missing_rate"], errors="coerce")
    data = data.dropna(subset=["mapped_rate", "missing_rate"])
    if data.empty:
        raise ValueError("missing_rate/mapped_rate: no finite values")

    present = [lin for lin in order if lin in set(data[hue_col])]
    present += sorted(set(data[hue_col]).difference(present))
    labels = {
        lin: f"{lin} (n={int((data[hue_col] == lin).sum())})" for lin in present
    }
    palette = {lin: colors.get(lin, "#7f7f7f") for lin in present}

    filename = Path(plot_dir) / f"{prefix}.missing_vs_mapped.scatter.png"
    infra_graph.plot_scatter_two_categories(
        data,
        x_col="missing_rate",
        y_col="mapped_rate",
        category_col=hue_col,
        category_labels=labels,
        category_colors=palette,
        title="Mapped reads fraction vs genotype missing rate",
        filename=str(filename),
        xlabel="Missing rate (common-inter)",
        ylabel="Mapped reads fraction",
        alpha=0.7,
        s=30,
        figure_size=(10, 7.5),
        ylim=ylim,
        legend_below=True,
    )
    LOG.info("wrote %s", filename)
    return filename


def run_bam_qc_lineage_stack(
    metrics_path: str | Path,
    plot_dir: str | Path,
    prefix: str = "bam_qc_lineage",
    cohort: str = "D",
    level: str = "fine",
) -> dict[str, Path]:
    """Write one lineage-stacked figure per metric."""
    if level not in LEVELS:
        raise ValueError(f"level must be one of {sorted(LEVELS)}, got {level!r}")
    plots = Path(plot_dir)
    plots.mkdir(parents=True, exist_ok=True)

    frame = load_lineage_metrics(metrics_path, cohort=cohort)
    written: dict[str, Path] = {}
    for spec in METRIC_SPECS:
        written[spec[1]] = plot_stacked_metric(
            frame, *spec, plots, prefix, level=level
        )
    written["missing_vs_mapped"] = plot_lineage_missing_vs_mapped(
        frame, plots, prefix, level=level
    )
    return written
