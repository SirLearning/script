"""Excess-heterozygosity enrichment on ParaMask calls, swept over F and P.

For each sub-genome this tabulates, on a two-parameter grid, how many ParaMask
multicopy and single-copy sites the wheat excess-heterozygosity filter would
remove:

    H | MAC, F ~ Binomial(MAC, 1 - F)      keep when P(H >= H_obs) >= alpha

``F`` is the inbreeding coefficient and ``alpha`` the tail threshold, so one
grid answers both "how many multicopy sites can the filter reach" and "what
does it cost in single-copy sites" at every operating point.

Inputs are a PLINK2 ``--geno-counts`` table per sub-genome (the test_v2 panel)
and the ParaMask ``finalClass.bed`` files of the 500-sample run. The BED marks
reference intervals, so it transfers to the larger panel; the counts themselves
stay on the panel being filtered.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from genetics.genomics.variant.mac import _compute_mac_table
from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial
from genetics.genomics.variant.variant_utils import load_df_from_plink_gcount
from infra.utils.graph import (
    SEQUENTIAL_WHITE_RED,
    plot_heatmap_custom,
    plot_multi_line_series,
)
from infra.utils.io import save_df_to_tsv

logger = logging.getLogger(__name__)

DEFAULT_F_GRID: tuple[float, ...] = tuple(round(0.05 * i, 2) for i in range(1, 21))
DEFAULT_NEG_LOG10_P_GRID: tuple[float, ...] = tuple(
    round(1.0 + 0.5 * i, 2) for i in range(0, 21)
)
HEATMAP_GAMMA = 0.4


def load_multicopy_masks(bed_paths: Iterable[str | Path]) -> dict[str, list[tuple[int, int]]]:
    """Multicopy intervals per contig (column 4 == 1) from ParaMask BEDs."""
    masks: dict[str, list[tuple[int, int]]] = {}
    for path in bed_paths:
        path = Path(path)
        contig = path.name.split("_")[0].replace("chr", "").lstrip("0") or "0"
        intervals: list[tuple[int, int]] = []
        with path.open() as handle:
            next(handle)
            for line in handle:
                fields = line.split("\t")
                if len(fields) < 4 or fields[3] != "1":
                    continue
                intervals.append((int(fields[1]), int(fields[2])))
        if intervals:
            intervals.sort()
            merged = list(masks.get(contig, ()))
            masks[contig] = merged + intervals
    for contig in masks:
        masks[contig].sort()
    return masks


def mark_multicopy(
    chrom: np.ndarray, pos: np.ndarray, masks: dict[str, list[tuple[int, int]]]
) -> np.ndarray:
    """True where a site falls inside any multicopy interval of its contig."""
    out = np.zeros(len(pos), dtype=bool)
    for contig, intervals in masks.items():
        sel = chrom == contig
        if not sel.any():
            continue
        starts = np.array([start for start, _end in intervals])
        ends = np.array([end for _start, end in intervals])
        idx = np.searchsorted(starts, pos[sel], side="right") - 1
        inside = idx >= 0
        hit = np.zeros(idx.shape, dtype=bool)
        hit[inside] = pos[sel][inside] <= ends[idx[inside]]
        out[sel] = hit
    return out


def _site_positions(sites: pd.DataFrame) -> np.ndarray:
    """PLINK2 geno-counts carries no POS column; the ID is ``<chrom>-<pos>``."""
    return sites["ID"].astype(str).str.rsplit("-", n=1).str[-1].astype(int).to_numpy()


def _drop_counts(
    p_excess: np.ndarray, thresholds: np.ndarray
) -> np.ndarray:
    """Count, per threshold, the sites whose tail probability falls below it."""
    if p_excess.size == 0:
        return np.zeros(len(thresholds), dtype=int)
    return (p_excess[:, None] < thresholds[None, :]).sum(axis=0)


def _heatmap_panel(
    table: pd.DataFrame,
    value_col: str,
    *,
    title: str,
    filename: str,
    cbar_label: str,
    vmax: float,
    f_grid: Sequence[float],
    neg_log10_p_grid: Sequence[float],
) -> None:
    grid = (
        table.pivot_table(
            index="neg_log10_p", columns="f_panel", values=value_col, aggfunc="first"
        )
        .reindex(index=list(neg_log10_p_grid), columns=list(f_grid))
        .to_numpy(dtype=float)
    )
    # Low -log10(P) (permissive threshold) at the bottom, so the plot reads as
    # "stricter upwards", which is the direction the filter is pushed.
    matrix = np.flipud(grid)
    plot_heatmap_custom(
        data_matrix=matrix,
        x_labels=[f"{f:.2f}" for f in f_grid],
        y_labels=[f"{p:.1f}" for p in reversed(list(neg_log10_p_grid))],
        title=title,
        filename=filename,
        xlabel="Inbreeding coefficient F",
        ylabel="-log10(P_excess threshold)",
        cbar_label=cbar_label,
        x_tick_step=2,
        y_tick_step=2,
        cmap=SEQUENTIAL_WHITE_RED,
        gamma=HEATMAP_GAMMA,
        vmax=vmax,
    )


def run_paramask_fp_enrichment(
    gcount_paths: Sequence[str | Path],
    bed_paths: Sequence[str | Path],
    output_prefix: str,
    *,
    f_grid: Sequence[float] = DEFAULT_F_GRID,
    neg_log10_p_grid: Sequence[float] = DEFAULT_NEG_LOG10_P_GRID,
    representative_p: float = 1e-6,
    representative_f: float = 0.6,
) -> dict[str, pd.DataFrame]:
    """Sweep F and P per sub-genome and write the tables and figures.

    ``gcount_paths`` are named ``<sub_genome>.gcount.gcount``; only sub-genomes
    present in both the counts and the masks are analysed.
    """
    masks = load_multicopy_masks(bed_paths)
    logger.info("multicopy masks for %d contigs", len(masks))

    tables: dict[str, pd.DataFrame] = {}
    summary_rows = []
    for path in sorted(Path(p) for p in gcount_paths):
        sub_genome = path.name.split(".")[0]
        sites = _compute_mac_table(load_df_from_plink_gcount(str(path)))
        chrom = sites["CHROM"].astype(str).to_numpy()
        pos = _site_positions(sites)
        covered = np.isin(chrom, list(masks))
        multicopy = mark_multicopy(chrom, pos, masks) & covered
        keep = covered & (pd.to_numeric(sites["MAC"], errors="coerce") > 0).to_numpy()
        sites = sites[keep].reset_index(drop=True)
        multicopy = multicopy[keep]
        if len(sites) == 0:
            logger.warning("%s: no sites covered by a ParaMask contig; skipped", sub_genome)
            continue

        h = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").to_numpy(dtype=float)
        mac = pd.to_numeric(sites["MAC"], errors="coerce").to_numpy(dtype=float)
        called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)

        thresholds = 10.0 ** (-np.asarray(neg_log10_p_grid, dtype=float))
        mc_mask, sc_mask = multicopy, ~multicopy
        n_mc, n_sc = int(mc_mask.sum()), int(sc_mask.sum())
        table_rows = []
        for f_value in f_grid:
            p = np.asarray(
                p_excess_het_binomial(h, mac, float(f_value), n_diploid=called),
                dtype=float,
            )
            mc_drop = _drop_counts(p[mc_mask], thresholds)
            sc_drop = _drop_counts(p[sc_mask], thresholds)
            for j, neg_p in enumerate(neg_log10_p_grid):
                table_rows.append(
                    {
                        "sub_genome": sub_genome,
                        "f_panel": float(f_value),
                        "neg_log10_p": float(neg_p),
                        "p_threshold": float(thresholds[j]),
                        "n_multicopy": n_mc,
                        "n_multicopy_dropped": int(mc_drop[j]),
                        "frac_multicopy_dropped": (mc_drop[j] / n_mc) if n_mc else np.nan,
                        "n_singlecopy": n_sc,
                        "n_singlecopy_dropped": int(sc_drop[j]),
                        "frac_singlecopy_dropped": (sc_drop[j] / n_sc) if n_sc else np.nan,
                    }
                )
        table = pd.DataFrame(table_rows)
        table["frac_multicopy_dropped_pct"] = 100.0 * table["frac_multicopy_dropped"]
        table["frac_singlecopy_dropped_pct"] = 100.0 * table["frac_singlecopy_dropped"]
        with np.errstate(invalid="ignore", divide="ignore"):
            table["ratio"] = (
                table["frac_multicopy_dropped_pct"]
                / table["frac_singlecopy_dropped_pct"]
            )
        tables[sub_genome] = table
        save_df_to_tsv(table, f"{output_prefix}.fp_sweep.{sub_genome}.tsv")
        logger.info(
            "%s: %d sites (%d multicopy), grid %d F x %d P",
            sub_genome,
            len(sites),
            int(multicopy.sum()),
            len(f_grid),
            len(neg_log10_p_grid),
        )

        _heatmap_panel(
            table,
            "frac_multicopy_dropped_pct",
            title=(
                f"ParaMask multicopy sites removed by the excess-het filter, {sub_genome}\n"
                f"{int(multicopy.sum()):,} of {len(sites):,} test_v2 sites"
            ),
            filename=f"{output_prefix}.fp_drop_multicopy.{sub_genome}.png",
            cbar_label="Multicopy sites removed (%)",
            vmax=100.0,
            f_grid=f_grid,
            neg_log10_p_grid=neg_log10_p_grid,
        )
        _heatmap_panel(
            table,
            "frac_singlecopy_dropped_pct",
            title=(
                f"Single-copy sites removed by the excess-het filter, {sub_genome}\n"
                f"{int((~multicopy).sum()):,} of {len(sites):,} test_v2 sites"
            ),
            filename=f"{output_prefix}.fp_drop_singlecopy.{sub_genome}.png",
            cbar_label="Single-copy sites removed (%)",
            vmax=100.0,
            f_grid=f_grid,
            neg_log10_p_grid=neg_log10_p_grid,
        )

        # One curve per sub-genome at the representative threshold, for the
        # combined figure and for the summary table.
        neg_p = float(-np.log10(representative_p))
        representative = table[
            np.isclose(table["f_panel"], representative_f)
            & np.isclose(table["neg_log10_p"], neg_p)
        ].iloc[0]
        summary_rows.append(
            {
                "sub_genome": sub_genome,
                "sites": len(sites),
                "multicopy_sites": int(multicopy.sum()),
                "multicopy_pct": round(100.0 * multicopy.mean(), 3),
                "f_at_slice": f"{representative_f:.3g}",
                "p_at_slice": f"{representative_p:.3g}",
                "multicopy_dropped_pct": round(
                    float(representative["frac_multicopy_dropped_pct"]), 2
                ),
                "singlecopy_dropped_pct": round(
                    float(representative["frac_singlecopy_dropped_pct"]), 2
                ),
                "ratio": round(float(representative["ratio"]), 2),
            }
        )
        table.assign(negative_log10_p_slice=neg_p).to_csv(
            f"{output_prefix}.fp_sweep.{sub_genome}.p1e6.slice.tsv",
            sep="\t",
            index=False,
            float_format="%.4f",
        )

    if not tables:
        raise RuntimeError("paramask_fp_enrichment: no sub-genome had usable input")

    summary = pd.DataFrame(summary_rows)
    save_df_to_tsv(summary, f"{output_prefix}.fp_summary.tsv")

    # Combined comparison across sub-genomes at the representative P.
    neg_p = float(-np.log10(representative_p))
    curves = []
    for sub_genome, table in tables.items():
        sl = table[np.isclose(table["neg_log10_p"], neg_p)].copy()
        sl["series"] = sub_genome
        curves.append(sl)
    combined = pd.concat(curves, ignore_index=True)
    wide = combined.pivot_table(
        index="f_panel",
        columns="series",
        values=["frac_multicopy_dropped_pct", "frac_singlecopy_dropped_pct"],
        aggfunc="first",
    ).sort_index()
    multi = wide["frac_multicopy_dropped_pct"].reset_index()
    multi_specs = [
        {
            "y_col": col,
            "label": f"{col} multicopy",
            "linewidth": 2.0,
            "marker": "o",
            "markersize": 4,
        }
        for col in multi.columns
        if col != "f_panel"
    ]
    plot_multi_line_series(
        multi,
        x_col="f_panel",
        y_specs=multi_specs,
        title=(
            "Multicopy sites removed vs F, by sub-genome\n"
            f"test_v2 panel, P < {representative_p:g}"
        ),
        filename=f"{output_prefix}.fp_drop_multicopy.by_subgenome.png",
        x_label="Inbreeding coefficient F",
        y_label="Multicopy sites removed (%)",
        ylim=(-2, 102),
    )
    single = wide["frac_singlecopy_dropped_pct"].reset_index()
    single_specs = [
        {
            "y_col": col,
            "label": f"{col} single-copy",
            "linewidth": 2.0,
            "linestyle": "--",
            "marker": "o",
            "markersize": 4,
        }
        for col in single.columns
        if col != "f_panel"
    ]
    plot_multi_line_series(
        single,
        x_col="f_panel",
        y_specs=single_specs,
        title=(
            "Single-copy sites removed vs F, by sub-genome\n"
            f"test_v2 panel, P < {representative_p:g}"
        ),
        filename=f"{output_prefix}.fp_drop_singlecopy.by_subgenome.png",
        x_label="Inbreeding coefficient F",
        y_label="Single-copy sites removed (%)",
        ylim=(-2, 102),
    )
    logger.info("wrote fp enrichment under %s", output_prefix)
    return tables
