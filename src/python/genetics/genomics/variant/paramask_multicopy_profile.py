"""Distribution of ParaMask multicopy sites along transposable elements.

Same geometry as the excess-het element metaplots: 2 kb upstream, the element
body scaled to the flank width, 2 kb downstream, oriented to the element
strand. The y value is not a drop rate but the composition of the sites in each
bin: the fraction that ParaMask calls multicopy, and the fraction it calls
single-copy. The two lines therefore sum to 1 in every bin, and a multicopy
line above the single-copy line means multicopy sites concentrate there.

Three element sets are drawn from the same panel: every TE, the intact subset,
and LTR retrotransposons split into 5' LTR, internal region and 3' LTR. A site
inside several overlapping copies is counted once per copy.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.ltr_element_profile import (
    DEFAULT_FLANK_BP,
    annotate_ltr_copies,
    load_ltr_copies,
)
from genetics.genomics.variant.paramask_te_enrichment import (
    load_paramask_multicopy,
    multicopy_linear_index,
)
from genetics.genomics.variant.te_context_enrichment import positions_in_intervals
from genetics.genomics.variant.te_drop_profile import (
    _bin_table,
    _parse_subgenomes,
    load_profile_sites,
    load_te_copy_sets,
    profile_bins_for_te,
)
from infra.utils.errors import fail
from infra.utils.graph import plot_multi_line_series
from infra.utils.io import save_df_to_tsv

logger = logging.getLogger(__name__)

DEFAULT_FLANK_BIN_BP = 100
DEFAULT_BODY_BINS = 20
DEFAULT_LTR_WIDTH = 1000
DEFAULT_INTERNAL_WIDTH = 4000
MULTICOPY_COLOR = "#8172b3"
SINGLECOPY_COLOR = "#4c72b0"


def _counts_for_bins(
    pos: np.ndarray,
    flag: np.ndarray,
    copies: np.ndarray,
    geometry: dict,
    n_bins: int,
    bins_for_copy,
) -> tuple[np.ndarray, np.ndarray]:
    """Assignments per bin, and how many of them are flagged."""
    order = np.argsort(pos, kind="mergesort")
    pos = pos[order]
    flag = flag[order]
    n_all = np.zeros(n_bins, dtype=np.int64)
    n_flag = np.zeros(n_bins, dtype=np.int64)
    for copy in copies:
        start = int(copy[0])
        end = int(copy[1])
        left = int(np.searchsorted(pos, start - geometry["flank_bp"], side="left"))
        right = int(np.searchsorted(pos, end + geometry["flank_bp"], side="right"))
        if left == right:
            continue
        window_pos = pos[left:right]
        bins = bins_for_copy(window_pos, copy, geometry)
        valid = bins >= 0
        if not np.any(valid):
            continue
        kept = bins[valid]
        np.add.at(n_all, kept, 1)
        np.add.at(n_flag, kept, flag[left:right][valid])
    return n_all, n_flag


def _te_bins(geometry: dict):
    def _bins(window_pos, copy, geo):
        return profile_bins_for_te(
            window_pos,
            int(copy[0]),
            int(copy[1]),
            int(copy[2]),
            flank_bp=geo["flank_bp"],
            flank_bin_bp=geo["flank_bin_bp"],
            body_bins=geo["body_bins"],
        )

    return _bins


def count_multicopy_profile(
    sites: pd.DataFrame,
    copies_by_chrom: dict[str, np.ndarray],
    multicopy: np.ndarray,
    *,
    flank_bp: int = DEFAULT_FLANK_BP,
    flank_bin_bp: int = DEFAULT_FLANK_BIN_BP,
    body_bins: int = DEFAULT_BODY_BINS,
) -> pd.DataFrame:
    """Multicopy and single-copy share of the assignments in each TE bin."""
    geometry = {
        "flank_bp": int(flank_bp),
        "flank_bin_bp": int(flank_bin_bp),
        "body_bins": int(body_bins),
    }
    layout = _bin_table(int(flank_bp), int(flank_bin_bp), int(body_bins))
    n_bins = len(layout)
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    n_all = np.zeros(n_bins, dtype=np.int64)
    n_mc = np.zeros(n_bins, dtype=np.int64)
    for name, copies in copies_by_chrom.items():
        mask = chrom == name
        if not np.any(mask):
            continue
        part_all, part_mc = _counts_for_bins(
            pos[mask],
            multicopy[mask],
            copies,
            geometry,
            n_bins,
            _te_bins(geometry),
        )
        n_all += part_all
        n_mc += part_mc
        logger.info("Profiled %s (%s copies)", name, len(copies))
    out = layout.copy()
    out["n_assignments"] = n_all
    out["n_multicopy"] = n_mc
    out["n_singlecopy"] = n_all - n_mc
    out["frac_multicopy"] = np.divide(
        n_mc, n_all, out=np.full(n_bins, np.nan), where=n_all > 0
    )
    out["frac_singlecopy"] = np.divide(
        n_all - n_mc, n_all, out=np.full(n_bins, np.nan), where=n_all > 0
    )
    return out


def _ltr_layout(
    flank_bp: int,
    ltr_width: int,
    internal_width: int,
    bin_width: int,
) -> pd.DataFrame:
    total = 2 * flank_bp + 2 * ltr_width + internal_width
    if total % bin_width != 0:
        fail(f"LTR profile width {total} is not divisible by bin_width {bin_width}")
    n_bins = total // bin_width
    plot_x = -flank_bp + (np.arange(n_bins) + 0.5) * bin_width
    regions = np.full(n_bins, "upstream", dtype=object)
    regions[plot_x >= 0] = "ltr5"
    regions[plot_x >= ltr_width] = "internal"
    regions[plot_x >= ltr_width + internal_width] = "ltr3"
    regions[plot_x >= 2 * ltr_width + internal_width] = "downstream"
    return pd.DataFrame({"bin": np.arange(n_bins), "plot_x": plot_x, "region": regions})


def _ltr_bins(geometry: dict):
    from genetics.genomics.variant.ltr_element_profile import _region_bins

    def _bins(window_pos, copy, geo):
        start = int(copy[0])
        end = int(copy[1])
        strand = int(copy[2])
        ltr_len = int(copy[3])
        rel = end - window_pos if strand < 0 else window_pos - start
        return _region_bins(
            rel,
            end - start + 1,
            ltr_len,
            flank_bp=geo["flank_bp"],
            ltr_width=geo["ltr_width"],
            internal_width=geo["internal_width"],
            bin_width=geo["bin_width"],
            n_bins=geo["n_bins"],
        )

    return _bins


def count_multicopy_ltr_profile(
    sites: pd.DataFrame,
    ltr_copies: dict[str, np.ndarray],
    multicopy: np.ndarray,
    *,
    flank_bp: int = DEFAULT_FLANK_BP,
    ltr_width: int = DEFAULT_LTR_WIDTH,
    internal_width: int = DEFAULT_INTERNAL_WIDTH,
    bin_width: int = DEFAULT_FLANK_BIN_BP,
) -> pd.DataFrame:
    """Multicopy and single-copy share of the assignments in each LTR block."""
    layout = _ltr_layout(int(flank_bp), int(ltr_width), int(internal_width), int(bin_width))
    geometry = {
        "flank_bp": int(flank_bp),
        "ltr_width": int(ltr_width),
        "internal_width": int(internal_width),
        "bin_width": int(bin_width),
        "n_bins": len(layout),
    }
    n_bins = len(layout)
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    n_all = np.zeros(n_bins, dtype=np.int64)
    n_mc = np.zeros(n_bins, dtype=np.int64)
    for name, copies in ltr_copies.items():
        mask = chrom == name
        if not np.any(mask):
            continue
        part_all, part_mc = _counts_for_bins(
            pos[mask],
            multicopy[mask],
            copies,
            geometry,
            n_bins,
            _ltr_bins(geometry),
        )
        n_all += part_all
        n_mc += part_mc
        logger.info("Profiled LTR %s (%s copies)", name, len(copies))
    out = layout.copy()
    out["n_assignments"] = n_all
    out["n_multicopy"] = n_mc
    out["n_singlecopy"] = n_all - n_mc
    out["frac_multicopy"] = np.divide(
        n_mc, n_all, out=np.full(n_bins, np.nan), where=n_all > 0
    )
    out["frac_singlecopy"] = np.divide(
        n_all - n_mc, n_all, out=np.full(n_bins, np.nan), where=n_all > 0
    )
    return out


def _plot_composition(
    profile: pd.DataFrame,
    filename: str | Path,
    *,
    title: str,
    x_label: str,
    spans: list[dict],
    vlines: list[dict],
    xticks: list[float],
    xticklabels: list[str],
) -> None:
    frame = profile[["plot_x", "frac_multicopy", "frac_singlecopy"]].copy()
    plot_multi_line_series(
        frame,
        "plot_x",
        [
            {
                "y_col": "frac_multicopy",
                "label": "multicopy",
                "color": MULTICOPY_COLOR,
                "linewidth": 1.9,
            },
            {
                "y_col": "frac_singlecopy",
                "label": "single-copy",
                "color": SINGLECOPY_COLOR,
                "linewidth": 1.9,
            },
        ],
        title=title,
        filename=str(filename),
        x_label=x_label,
        y_label="Share of sites in the bin",
        figure_size=(11, 6),
        spans=spans,
        vlines=vlines,
        xticks=xticks,
        xticklabels=xticklabels,
        ylim=(0, 1.02),
    )


def plot_te_multicopy_profile(
    profile: pd.DataFrame,
    filename: str | Path,
    *,
    flank_bp: int,
    element_name: str = "TE",
) -> None:
    """Two lines along TE copies, body shaded, flanks in bp."""
    body_span = float(flank_bp)
    flank_kb = flank_bp / 1000.0
    _plot_composition(
        profile,
        filename,
        title=f"ParaMask multicopy sites along {element_name} copies",
        x_label=f"Position relative to {element_name} (body scaled to the flank width)",
        spans=[{"xmin": 0, "xmax": body_span, "color": "#bdbdbd", "alpha": 0.28}],
        vlines=[
            {"x": 0, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {"x": body_span, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
        ],
        xticks=[-body_span, 0, body_span, 2 * body_span],
        xticklabels=[f"-{flank_kb:g} kb", "5'", "3'", f"+{flank_kb:g} kb"],
    )


def plot_ltr_multicopy_share(
    profile: pd.DataFrame,
    filename: str | Path,
    *,
    flank_bp: int,
    ltr_width: int,
    internal_width: int,
) -> None:
    """One line: multicopy share of all assignments in each LTR profile bin.

    The two-line composition plot in ``plot_ltr_multicopy_profile`` shows
    multicopy and single-copy shares, which are complementary and so both move
    together. This variant keeps only the multicopy share, which is the quantity
    that says whether multicopy sites concentrate in a block.
    """
    right = 2 * ltr_width + internal_width
    frame = profile[["plot_x", "frac_multicopy"]].copy()
    plot_multi_line_series(
        frame,
        "plot_x",
        [
            {
                "y_col": "frac_multicopy",
                "label": "multicopy share",
                "color": MULTICOPY_COLOR,
                "linewidth": 1.9,
            }
        ],
        title="ParaMask multicopy share along LTR retrotransposons",
        filename=str(filename),
        x_label="LTR retrotransposon (LTRs and internal region scaled; flanks in bp)",
        y_label="Share of sites in the bin that are multicopy",
        figure_size=(11, 6),
        spans=[
            {"xmin": 0, "xmax": ltr_width, "color": "#8c8c8c", "alpha": 0.30},
            {
                "xmin": ltr_width,
                "xmax": ltr_width + internal_width,
                "color": "#d9d9d9",
                "alpha": 0.35,
            },
            {
                "xmin": ltr_width + internal_width,
                "xmax": right,
                "color": "#8c8c8c",
                "alpha": 0.30,
            },
        ],
        vlines=[
            {"x": 0, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {"x": ltr_width, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {
                "x": ltr_width + internal_width,
                "color": "#4d4d4d",
                "linestyle": "--",
                "linewidth": 0.8,
            },
            {"x": right, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
        ],
        xticks=[
            -flank_bp / 2,
            ltr_width / 2,
            ltr_width + internal_width / 2,
            right - ltr_width / 2,
            right + flank_bp / 2,
        ],
        xticklabels=["-2 kb", "5' LTR", "internal", "3' LTR", "+2 kb"],
        ylim=(0, 1.02),
    )


def draw_ltr_multicopy_share_from_table(
    table_path: str | Path,
    output_prefix: str | Path,
    *,
    flank_bp: int = DEFAULT_FLANK_BP,
    ltr_width: int = DEFAULT_LTR_WIDTH,
    internal_width: int = DEFAULT_INTERNAL_WIDTH,
) -> pd.DataFrame:
    """Redraw the single-line LTR multicopy-share figure from a finished table.

    The LTR copies come from a genome-wide lag scan, so re-deriving them just to
    redraw one line is wasteful. The published profile table already carries
    ``frac_multicopy`` per bin; this reads it and writes the figure beside it.
    """
    path = Path(table_path)
    if not path.is_file():
        fail(f"LTR profile table not found: {path}", exc=FileNotFoundError)
    profile = pd.read_csv(path, sep="\t")
    missing = [column for column in ("plot_x", "frac_multicopy") if column not in profile.columns]
    if missing:
        fail(f"{path} lacks columns {missing}")
    plot_ltr_multicopy_share(
        profile,
        f"{output_prefix}.ltr.multicopy_share.png",
        flank_bp=int(flank_bp),
        ltr_width=int(ltr_width),
        internal_width=int(internal_width),
    )
    return profile


def plot_ltr_multicopy_profile(
    profile: pd.DataFrame,
    filename: str | Path,
    *,
    flank_bp: int,
    ltr_width: int,
    internal_width: int,
) -> None:
    """Two lines across 5' LTR, internal region and 3' LTR, with 2 kb flanks."""
    right = 2 * ltr_width + internal_width
    _plot_composition(
        profile,
        filename,
        title="ParaMask multicopy sites along LTR retrotransposons",
        x_label="LTR retrotransposon (LTRs and internal region scaled; flanks in bp)",
        spans=[
            {"xmin": 0, "xmax": ltr_width, "color": "#8c8c8c", "alpha": 0.30},
            {
                "xmin": ltr_width,
                "xmax": ltr_width + internal_width,
                "color": "#d9d9d9",
                "alpha": 0.35,
            },
            {
                "xmin": ltr_width + internal_width,
                "xmax": right,
                "color": "#8c8c8c",
                "alpha": 0.30,
            },
        ],
        vlines=[
            {"x": 0, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {"x": ltr_width, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {
                "x": ltr_width + internal_width,
                "color": "#4d4d4d",
                "linestyle": "--",
                "linewidth": 0.8,
            },
            {"x": right, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
        ],
        xticks=[
            -flank_bp / 2,
            ltr_width / 2,
            ltr_width + internal_width / 2,
            right - ltr_width / 2,
            right + flank_bp / 2,
        ],
        xticklabels=["-2 kb", "5' LTR", "internal", "3' LTR", "+2 kb"],
    )


def run_paramask_multicopy_profiles(
    bed_paths: Sequence[str | Path],
    te_gff: str | Path,
    gcount_dir: str | Path,
    fasta_path: str | Path,
    fasta_fai: str | Path,
    output_prefix: str | Path,
    *,
    subgenomes: Sequence[str] | str = ("A", "B", "D", "Others"),
    flank_bp: int = DEFAULT_FLANK_BP,
    flank_bin_bp: int = DEFAULT_FLANK_BIN_BP,
    body_bins: int = DEFAULT_BODY_BINS,
    ltr_width: int = DEFAULT_LTR_WIDTH,
    internal_width: int = DEFAULT_INTERNAL_WIDTH,
    workers: int = 8,
) -> None:
    """Write the three composition profiles and their figures."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    prefix = str(output_prefix)

    multicopy_frame = load_paramask_multicopy(bed_paths)
    mc_index = multicopy_linear_index(multicopy_frame)
    sites = load_profile_sites(gcount_dir, _parse_subgenomes(subgenomes))
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    multicopy = positions_in_intervals(chrom, pos, mc_index)
    logger.info(
        "test_v2 sites %s; multicopy %s (%.2f%%)",
        len(sites),
        int(multicopy.sum()),
        100.0 * multicopy.sum() / len(sites),
    )

    all_copies, intact_copies = load_te_copy_sets(te_gff)
    for stem, copies, name in (
        ("all_te", all_copies, "TE"),
        ("intact_te", intact_copies, "intact TE"),
    ):
        profile = count_multicopy_profile(
            sites,
            copies,
            multicopy,
            flank_bp=int(flank_bp),
            flank_bin_bp=int(flank_bin_bp),
            body_bins=int(body_bins),
        )
        save_df_to_tsv(profile, f"{prefix}.{stem}.tsv", float_format="%.6g")
        plot_te_multicopy_profile(
            profile,
            f"{prefix}.{stem}.png",
            flank_bp=int(flank_bp),
            element_name=name,
        )

    copies_tsv = f"{prefix}.ltr_copies.tsv"
    annotate_ltr_copies(te_gff, fasta_path, copies_tsv, fai_path=fasta_fai, workers=int(workers))
    ltr_copies = load_ltr_copies(copies_tsv)
    ltr_profile = count_multicopy_ltr_profile(
        sites,
        ltr_copies,
        multicopy,
        flank_bp=int(flank_bp),
        ltr_width=int(ltr_width),
        internal_width=int(internal_width),
        bin_width=int(flank_bin_bp),
    )
    save_df_to_tsv(ltr_profile, f"{prefix}.ltr.tsv", float_format="%.6g")
    plot_ltr_multicopy_profile(
        ltr_profile,
        f"{prefix}.ltr.png",
        flank_bp=int(flank_bp),
        ltr_width=int(ltr_width),
        internal_width=int(internal_width),
    )
