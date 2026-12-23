"""Drop curves and MAF-het panels for ParaMask calls, per sub-genome.

Four views per sub-genome, all on the test_v2 panel:

``drop_vs_f``   F swept 0-1 at a fixed tail threshold, multicopy vs single-copy
``drop_vs_p``   tail threshold swept at a fixed F, multicopy vs single-copy
``maf_het``     MAF vs heterozygosity heatmap over every tested site
``maf_het_no_multicopy``  the same heatmap with multicopy sites removed

The BED files only mark reference intervals, so they transfer from the
500-sample ParaMask run to this larger panel. The counts stay on the panel being
filtered.

The drop curves use the MAF floor because below it the heterozygosity test has
no resolution (MAC of a few, heterozygosity 0 or 1); the heatmaps keep every
site so the low-MAF mass stays visible.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd

from genetics.genomics.variant.mac import _compute_mac_table
from genetics.genomics.variant.mac_het_excess import (
    MAF_HET_BINS,
    MAF_HET_MAXES,
    _het_freq_cutoff_heatmap_coords,
    _plot_maf_het_freq_heatmap,
    p_excess_het_binomial,
)
from genetics.genomics.variant.paramask_fp_enrichment import (
    load_multicopy_masks,
    mark_multicopy,
)
from genetics.genomics.variant.variant_utils import load_df_from_plink_gcount
from infra.utils.graph import (
    TWO_CATEGORY_BLUE,
    TWO_CATEGORY_RED,
    plot_multi_line_series,
)
from infra.utils.io import save_df_to_tsv

logger = logging.getLogger(__name__)

SUB_GENOMES = ("A", "B", "D", "Others")
DEFAULT_F_GRID: tuple[float, ...] = tuple(round(0.01 * i, 2) for i in range(0, 101))
DEFAULT_P_GRID: tuple[float, ...] = (
    1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.05,
)
OPERATING_F = 0.6
OPERATING_P = 1e-6
MAF_FLOOR = 0.05
#: Colour of the two chosen operating-point reference lines, distinct from the
#: data series colours so the legend stays readable.
THRESHOLD_COLOR = "#8172b3"


def _positions(sites: pd.DataFrame) -> np.ndarray:
    """PLINK2 geno-counts has no POS column; the ID is ``<chrom>-<pos>``."""
    return sites["ID"].astype(str).str.rsplit("-", n=1).str[-1].astype(int).to_numpy()


def _load_sub_genome(
    gcount_path: str | Path,
    masks: dict[str, list[tuple[int, int]]],
) -> tuple[pd.DataFrame, np.ndarray] | None:
    """Tested sites on ParaMask-covered contigs, plus their multicopy flag."""
    sites = _compute_mac_table(load_df_from_plink_gcount(str(gcount_path)))
    chrom = sites["CHROM"].astype(str).to_numpy()
    covered = np.isin(chrom, list(masks))
    multicopy = mark_multicopy(chrom, _positions(sites), masks)
    keep = covered & (pd.to_numeric(sites["MAC"], errors="coerce") > 0).to_numpy()
    if not keep.any():
        return None
    sites = sites[keep].reset_index(drop=True)
    return sites, multicopy[keep]


def _drop_table(
    sites: pd.DataFrame,
    multicopy: np.ndarray,
    *,
    sub_genome: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The two drop sweeps for one sub-genome."""
    h = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").to_numpy(dtype=float)
    mac = pd.to_numeric(sites["MAC"], errors="coerce").to_numpy(dtype=float)
    called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    maf = pd.to_numeric(sites["MAF"], errors="coerce").to_numpy(dtype=float)

    eligible = maf >= MAF_FLOOR
    mc = multicopy & eligible
    sc = ~multicopy & eligible
    n_mc, n_sc = int(mc.sum()), int(sc.sum())

    # F sweep at the operating threshold.
    f_rows = []
    for f_value in DEFAULT_F_GRID:
        p = np.asarray(p_excess_het_binomial(h, mac, float(f_value), n_diploid=called), dtype=float)
        dropped = p < OPERATING_P
        dm, ds = int(dropped[mc].sum()), int(dropped[sc].sum())
        f_rows.append(
            {
                "sub_genome": sub_genome,
                "p_threshold": OPERATING_P,
                "f_panel": float(f_value),
                "n_multicopy": n_mc,
                "n_multicopy_dropped": dm,
                "frac_multicopy_dropped_pct": 100.0 * dm / n_mc if n_mc else np.nan,
                "n_singlecopy": n_sc,
                "n_singlecopy_dropped": ds,
                "frac_singlecopy_dropped_pct": 100.0 * ds / n_sc if n_sc else np.nan,
            }
        )
    by_f = pd.DataFrame(f_rows)

    # Threshold sweep at the operating F.
    p_op = np.asarray(
        p_excess_het_binomial(h, mac, OPERATING_F, n_diploid=called), dtype=float
    )
    p_rows = []
    for alpha in DEFAULT_P_GRID:
        dropped = p_op < float(alpha)
        dm, ds = int(dropped[mc].sum()), int(dropped[sc].sum())
        p_rows.append(
            {
                "sub_genome": sub_genome,
                "f_panel": OPERATING_F,
                "p_threshold": float(alpha),
                "neg_log10_p": float(-np.log10(alpha)),
                "n_multicopy": n_mc,
                "n_multicopy_dropped": dm,
                "frac_multicopy_dropped_pct": 100.0 * dm / n_mc if n_mc else np.nan,
                "n_singlecopy": n_sc,
                "n_singlecopy_dropped": ds,
                "frac_singlecopy_dropped_pct": 100.0 * ds / n_sc if n_sc else np.nan,
            }
        )
    by_p = pd.DataFrame(p_rows)
    for table in (by_f, by_p):
        with np.errstate(invalid="ignore", divide="ignore"):
            table["ratio"] = (
                table["frac_multicopy_dropped_pct"]
                / table["frac_singlecopy_dropped_pct"]
            )
    return by_f, by_p


def _plot_drop(
    table: pd.DataFrame,
    *,
    x_col: str,
    x_label: str,
    title: str,
    filename: str,
    vlines: list[dict] | None = None,
) -> None:
    mc_n = int(table["n_multicopy"].iloc[0])
    sc_n = int(table["n_singlecopy"].iloc[0])
    plot_multi_line_series(
        table,
        x_col=x_col,
        y_specs=[
            {
                "y_col": "frac_multicopy_dropped_pct",
                "label": f"ParaMask multicopy (n={mc_n:,})",
                "color": TWO_CATEGORY_RED,
                "linewidth": 2.0,
                "marker": "o",
                "markersize": 4,
            },
            {
                "y_col": "frac_singlecopy_dropped_pct",
                "label": f"single-copy (n={sc_n:,})",
                "color": TWO_CATEGORY_BLUE,
                "linewidth": 2.0,
                "linestyle": "--",
                "marker": "o",
                "markersize": 4,
            },
        ],
        title=title,
        filename=filename,
        x_label=x_label,
        y_label="Sites dropped (%)",
        ylim=(-2, 102),
        vlines=vlines,
    )


def _plot_maf_het(
    sites: pd.DataFrame,
    prefix: str,
    *,
    f_panel: float,
    alpha: float,
    title_note: str,
) -> None:
    called = pd.to_numeric(sites["Total_Samples"], errors="coerce")
    alleles = pd.to_numeric(sites["Total_Alleles"], errors="coerce")
    n_called = float(called.median())
    n_alleles = float(alleles.median())
    for maf_max in MAF_HET_MAXES:
        maf_max = float(maf_max)
        y_max = min(1.0, 2.0 * maf_max)
        curve_x, curve_y = _het_freq_cutoff_heatmap_coords(
            maf_max, y_max, MAF_HET_BINS, f_panel, alpha, n_called, n_alleles
        )
        _plot_maf_het_freq_heatmap(
            sites,
            prefix,
            maf_max,
            n_bins=MAF_HET_BINS,
            title=(
                f"{title_note}\n"
                f"n={len(sites):,} sites, excess-het line at F={f_panel:g}, P<{alpha:g}"
            ),
            overlays=[
                {
                    "x": curve_x,
                    "y": curve_y,
                    "color": THRESHOLD_COLOR,
                    "linestyle": "-",
                    "linewidth": 2.0,
                    "label": f"chosen F={f_panel:g}, P<{alpha:g}",
                }
            ],
        )


def run_paramask_drop_curves(
    gcount_paths: Sequence[str | Path],
    bed_paths: Sequence[str | Path],
    output_prefix: str,
    *,
    sub_genomes: Sequence[str] = SUB_GENOMES,
) -> dict[str, pd.DataFrame]:
    """Write the four figure families per sub-genome; return the drop tables."""
    masks = load_multicopy_masks(bed_paths)
    logger.info("multicopy masks for %d contigs", len(masks))

    by_name = {Path(p).name.split(".")[0]: Path(p) for p in gcount_paths}
    summary = []
    tables: dict[str, pd.DataFrame] = {}
    for sub_genome in sub_genomes:
        path = by_name.get(sub_genome)
        if path is None:
            logger.warning("%s: no gcount input; skipped", sub_genome)
            continue
        loaded = _load_sub_genome(path, masks)
        if loaded is None:
            logger.warning("%s: no sites on a ParaMask contig; skipped", sub_genome)
            continue
        sites, multicopy = loaded
        stem = f"{output_prefix}.{sub_genome}"
        logger.info(
            "%s: %d sites on ParaMask contigs, %d multicopy (%.2f%%)",
            sub_genome,
            len(sites),
            int(multicopy.sum()),
            100.0 * multicopy.mean(),
        )

        by_f, by_p = _drop_table(sites, multicopy, sub_genome=sub_genome)
        tables[f"{sub_genome}.f"] = by_f
        tables[f"{sub_genome}.p"] = by_p
        save_df_to_tsv(by_f, f"{stem}.drop_vs_f.tsv")
        save_df_to_tsv(by_p, f"{stem}.drop_vs_p.tsv")

        _plot_drop(
            by_f,
            x_col="f_panel",
            x_label="Inbreeding coefficient F",
            title=(
                f"{sub_genome}: excess-het filter vs ParaMask multicopy sites\n"
                f"test_v2, MAF>={MAF_FLOOR:g}, P<{OPERATING_P:g} fixed"
            ),
            filename=f"{stem}.drop_vs_f.png",
            vlines=[
                {
                    "x": OPERATING_F,
                    "label": f"chosen F={OPERATING_F:g}",
                    "color": THRESHOLD_COLOR,
                    "linestyle": "--",
                    "linewidth": 1.8,
                }
            ],
        )
        _plot_drop(
            by_p,
            x_col="neg_log10_p",
            x_label="-log10(P_excess threshold)",
            title=(
                f"{sub_genome}: excess-het filter vs ParaMask multicopy sites\n"
                f"test_v2, MAF>={MAF_FLOOR:g}, F={OPERATING_F:g} fixed"
            ),
            filename=f"{stem}.drop_vs_p.png",
            vlines=[
                {
                    "x": float(-np.log10(OPERATING_P)),
                    "label": f"chosen P={OPERATING_P:g}",
                    "color": THRESHOLD_COLOR,
                    "linestyle": "--",
                    "linewidth": 1.8,
                }
            ],
        )

        called = pd.to_numeric(sites["Total_Samples"], errors="coerce")
        sites_fe = sites.copy()
        sites_fe["Het_Freq"] = np.where(
            called > 0,
            pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce") / called,
            np.nan,
        )
        _plot_maf_het(
            sites_fe,
            f"{stem}.maf_het.all",
            f_panel=OPERATING_F,
            alpha=OPERATING_P,
            title_note=f"{sub_genome}: all test_v2 sites on ParaMask contigs",
        )
        _plot_maf_het(
            sites_fe[~multicopy].reset_index(drop=True),
            f"{stem}.maf_het.no_multicopy",
            f_panel=OPERATING_F,
            alpha=OPERATING_P,
            title_note=(
                f"{sub_genome}: test_v2 sites with ParaMask multicopy removed"
            ),
        )

        op_f = by_f[np.isclose(by_f["f_panel"], OPERATING_F)].iloc[0]
        op_p = by_p[np.isclose(by_p["neg_log10_p"], -np.log10(OPERATING_P))].iloc[0]
        summary.append(
            {
                "sub_genome": sub_genome,
                "sites": len(sites),
                "multicopy_sites": int(multicopy.sum()),
                "multicopy_pct": round(100.0 * multicopy.mean(), 3),
                "n_multicopy_maf005": int(op_f["n_multicopy"]),
                "n_singlecopy_maf005": int(op_f["n_singlecopy"]),
                "multicopy_dropped_pct_at_F0.6_P1e-6": round(
                    float(op_f["frac_multicopy_dropped_pct"]), 2
                ),
                "singlecopy_dropped_pct_at_F0.6_P1e-6": round(
                    float(op_f["frac_singlecopy_dropped_pct"]), 2
                ),
                "ratio_at_F0.6_P1e-6": round(float(op_f["ratio"]), 2),
                "multicopy_dropped_pct_at_P_sweep_1e-6": round(
                    float(op_p["frac_multicopy_dropped_pct"]), 2
                ),
            }
        )

    if not tables:
        raise RuntimeError("paramask_drop_curves: no sub-genome had usable input")
    result = pd.DataFrame(summary)
    save_df_to_tsv(result, f"{output_prefix}.drop_summary.tsv")
    logger.info("wrote drop curves under %s", output_prefix)
    return tables
