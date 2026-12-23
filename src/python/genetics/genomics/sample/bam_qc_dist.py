"""BAM QC metric distributions for the D and WAP cohorts.

Each metric is rendered as its own figure (one figure per question) through
:mod:`infra.utils.graph`; no multi-panel grids. Input is the merged per-sample
table produced by the D/WAP BAM QC scan, with one row per sample and columns
``cohort``, ``mapped_rate``, ``mapq30``, ``mismatch_mq30``, ``mean_NM``, ``het``
and ``obs_ct``. BAM metrics come from whole-genome window samples; ``het`` and
``obs_ct`` come from the ``test_common_inter`` pgens.

The optional multi-region table carries one row per flagged WAP sample and one
column per 200 kb window; it becomes a separate heatmap.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.sample.lineage_groups import (
    NEW_DOWNLOAD_COLOR,
    NEW_DOWNLOAD_TOKENS,
)
from infra.utils import graph as infra_graph
from infra.utils import io as infra_io

LOG = logging.getLogger(__name__)

COHORT_ORDER = ("D", "WAP")
COHORT_COLORS = {
    "D": infra_graph.TWO_CATEGORY_BLUE,
    "WAP": infra_graph.TWO_CATEGORY_RED,
}

# (column, output stem, title, x label, xlim, transform)
BAM_METRICS = {"mapped_rate", "mapq30", "mismatch_mq30", "mean_NM"}

# Reference lines that make known extremes visible even when the bulk of the
# distribution sits in a single bin.
EXTRA_THRESHOLDS = {
    "mapped_rate": [
        {"value": 0.4131, "label": "P0255 (0.41)", "color": "black", "linestyle": ":"},
    ],
}

METRIC_SPECS = (
    ("mapped_rate", "mapped_fraction", "Mapped fraction", "Mapped fraction",
     (0.40, 1.005), None),
    ("mapq30", "mapq30", "MAPQ>=30 fraction", "MAPQ>=30 fraction",
     (0.0, 1.0), None),
    ("mismatch_mq30", "mismatch_rate", "Mismatch rate (MAPQ>=30)",
     "Mismatch rate", None, None),
    ("mean_NM", "mean_nm", "Mean NM per read", "Mean NM per read", None, None),
    ("het", "het", "Heterozygosity (common-inter)", "Heterozygosity (common-inter)",
     None, None),
    ("obs_ct", "called_sites", "Called sites (common-inter)", "log10 called sites",
     None, "log10"),
    ("missing_rate", "missing_rate", "Missing rate (common-inter)",
     "Missing rate", None, None),
)


def load_metrics(path: str | Path) -> pd.DataFrame:
    """Read the merged per-sample metric table and keep D/WAP rows."""
    frame = infra_io.load_df_from_tsv(str(path))
    required = {"cohort", "sample", *(spec[0] for spec in METRIC_SPECS)}
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    frame["cohort"] = frame["cohort"].astype(str)
    frame["sample"] = frame["sample"].astype(str)
    if "sample_key" not in frame.columns:
        frame["sample_key"] = frame["sample"].str.replace(r"_deduped$", "", regex=True)
    frame = frame[frame["cohort"].isin(COHORT_ORDER)].copy()
    if frame.empty:
        raise ValueError(f"{path}: no D/WAP rows")
    LOG.info("loaded %d samples (%s)", len(frame), frame["cohort"].value_counts().to_dict())
    return frame


def metric_values(frame: pd.DataFrame, column: str, transform: str | None):
    """Numeric metric column, optionally log10-transformed (zeros dropped)."""
    values = pd.to_numeric(frame[column], errors="coerce")
    if transform == "log10":
        return np.log10(values.where(values > 0))
    return values


def plot_metric(
    frame: pd.DataFrame,
    column: str,
    stem: str,
    title: str,
    xlabel: str,
    xlim,
    transform: str | None,
    plot_dir: str | Path,
    prefix: str,
    scope_label: str = "",
) -> Path:
    """Draw one grouped histogram (D vs WAP) for one metric."""
    data = frame[["sample", "cohort"]].copy()
    data["value"] = metric_values(frame, column, transform)
    data = data[data["value"].notna()]
    if data.empty:
        raise ValueError(f"{column}: no finite values")

    thresholds = [
        {
            "value": float(data.loc[data["cohort"] == cohort, "value"].median()),
            "label": f"{cohort} median",
            "color": COHORT_COLORS[cohort],
            "linestyle": "--",
        }
        for cohort in COHORT_ORDER
        if (data["cohort"] == cohort).any()
    ]
    thresholds.extend(EXTRA_THRESHOLDS.get(column, []))
    hue_labels = {
        cohort: f"{cohort} (n={int((data['cohort'] == cohort).sum())})"
        for cohort in COHORT_ORDER
    }
    filename = Path(plot_dir) / f"{prefix}.{stem}.distribution.png"
    infra_graph.plot_grouped_histogram(
        data,
        x_col="value",
        hue_col="cohort",
        hue_order=COHORT_ORDER,
        palette_map=COHORT_COLORS,
        hue_labels=hue_labels,
        title=f"{title}{scope_label if column in BAM_METRICS else ''}",
        filename=str(filename),
        xlabel=xlabel,
        ylabel="Density",
        xlim=xlim,
        bins=60,
        density=True,
        thresholds_v=thresholds,
    )
    LOG.info("wrote %s", filename)
    return filename


def plot_missing_vs_mapped(
    frame: pd.DataFrame, plot_dir: str | Path, prefix: str = "bam_qc"
) -> Path:
    """Scatter of genotype missing rate (x) against mapped read fraction (y).

    The two axes come from different data (genotypes vs reads), so the figure
    separates the two failure modes: reads that never align (low y) from reads
    that align but fail the MAPQ gate at calling time (high x, normal y). The
    D_0565-D_0601 alignment batch is drawn separately in black.
    """
    data = frame[["sample", "sample_key", "cohort", "mapped_rate", "missing_rate"]].copy()
    data["mapped_rate"] = pd.to_numeric(data["mapped_rate"], errors="coerce")
    data["missing_rate"] = pd.to_numeric(data["missing_rate"], errors="coerce")
    data = data.dropna(subset=["mapped_rate", "missing_rate"])
    if data.empty:
        raise ValueError("missing_rate/mapped_rate: no finite values")

    data["group"] = data["cohort"]
    data.loc[data["sample_key"].isin(NEW_DOWNLOAD_TOKENS), "group"] = "new_download"

    counts = data["group"].value_counts()
    labels = {group: f"{group} (n={int(counts[group])})" for group in counts.index}
    colors = {
        **COHORT_COLORS,
        "new_download": NEW_DOWNLOAD_COLOR,
    }
    filename = Path(plot_dir) / f"{prefix}.missing_vs_mapped.scatter.png"
    infra_graph.plot_scatter_two_categories(
        data,
        x_col="missing_rate",
        y_col="mapped_rate",
        category_col="group",
        category_labels=labels,
        category_colors=colors,
        title="Mapped reads fraction vs genotype missing rate",
        filename=str(filename),
        xlabel="Missing rate (common-inter)",
        ylabel="Mapped reads fraction",
        alpha=0.65,
        s=28,
        figure_size=(10, 8),
        legend_below=True,
    )
    LOG.info("wrote %s", filename)
    return filename


def _region_label(region: str) -> str:
    """Short axis label for a ``contig:start-end`` window, e.g. ``1:50M``."""
    contig, _, span = region.partition(":")
    start = span.split("-")[0]
    return f"{contig}:{int(start) // 1_000_000}M"


def plot_multiregion(
    multiregion_path: str | Path, plot_dir: str | Path, prefix: str
) -> Path:
    """Heatmap of per-window mismatch for the flagged WAP samples."""
    frame = infra_io.load_df_from_tsv(str(multiregion_path))
    sample_col = frame.columns[0]
    regions = list(frame.columns[1:])
    matrix = frame[regions].to_numpy(dtype=np.float64)
    filename = Path(plot_dir) / f"{prefix}.wap_multiregion_mismatch.heatmap.png"
    infra_graph.plot_heatmap_custom(
        matrix,
        [_region_label(region) for region in regions],
        frame[sample_col].astype(str).tolist(),
        title="WAP low-quality samples: subgenome mismatch profile",
        filename=str(filename),
        xlabel="200 kb window",
        ylabel="sample",
        cmap=infra_graph.SEQUENTIAL_WHITE_RED,
        cbar_label="Mismatch rate (MAPQ>=30)",
        x_tick_step=1,
        x_rotation=45,
        vmin=0.0,
        vmax=0.09,
    )
    LOG.info("wrote %s", filename)
    return filename


def run_bam_qc_dist(
    metrics_path: str | Path,
    multiregion_path: str | Path | None,
    plot_dir: str | Path,
    prefix: str = "bam_qc",
    scope_label: str = "",
) -> dict[str, Path]:
    """Write one figure per metric (and one multi-region heatmap if supplied).

    Outputs go to ``plot_dir`` (the process work dir; ``publishDir`` moves them
    into ``stats/<mod>/plots``). Returns the written paths.
    """
    plots = Path(plot_dir)
    plots.mkdir(parents=True, exist_ok=True)

    frame = load_metrics(metrics_path)
    written: dict[str, Path] = {}
    for spec in METRIC_SPECS:
        written[spec[1]] = plot_metric(frame, *spec, plots, prefix, scope_label)
    written["missing_vs_mapped"] = plot_missing_vs_mapped(frame, plots, prefix)
    if multiregion_path:
        written["multiregion"] = plot_multiregion(multiregion_path, plots, prefix)
    return written
