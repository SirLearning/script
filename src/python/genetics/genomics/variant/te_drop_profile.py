"""Dropped-site fraction along transposable elements.

The profile follows the usual element metaplot. Each copy is an anchor.
Upstream and downstream 2 kb stay in base pairs and are oriented to the element
strand, so the left side of the plot is 5' of the copy. The element body is
scaled to the same plot width as one flank. A test_v2 site that falls in a
window is counted once for that copy; a site inside several overlapping copies
is counted once per copy.

A site is dropped when MAC > 0 and the selfing-model upper tail at that F is
below ``alpha``. The y value in a bin is the number of dropped assignments
divided by all assignments in the bin. One figure varies F at a fixed P, or
varies P at a fixed F.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.mac import _compute_mac_table
from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial
from genetics.genomics.variant.variant_utils import load_df_from_plink_gcount
from infra.utils.errors import fail
from infra.utils.graph import plot_multi_line_series
from infra.utils.io import save_df_to_tsv
from infra.wheat.ref_v1 import get_ref_v1_chr_name, plink_segment_to_ref_position

logger = logging.getLogger(__name__)

DEFAULT_F_VALUES: tuple[float, ...] = (0.2, 0.4, 0.6, 0.8, 0.9)
DEFAULT_ALPHA = 1e-6
# Same P grid as the F=0.95 carrier-het lines, strict first so the legend
# runs from fewer drops (blue) to more drops (red).
PROFILE_F_FIXED = 0.95
PROFILE_P_THRESHOLDS: tuple[float, ...] = (1e-12, 1e-10, 1e-8, 1e-6, 1e-3, 0.1)
TE_TYPES = frozenset({"repeat_region", "nested_repeat", "repeat_fragment"})
INTACT_TYPES = frozenset({"repeat_region", "nested_repeat"})
F_LINE_COLORS = {
    0.2: "#2166ac",
    0.4: "#67a9cf",
    0.6: "#762a83",
    0.8: "#ef8a62",
    0.9: "#b2182b",
}
P_LINE_COLORS = {
    1e-12: "#053061",
    1e-10: "#2166ac",
    1e-8: "#67a9cf",
    1e-6: "#762a83",
    1e-3: "#ef8a62",
    0.1: "#b2182b",
}


def _parse_f_values(f_values: Sequence[float] | str) -> tuple[float, ...]:
    if isinstance(f_values, str):
        parsed = tuple(float(part) for part in f_values.split(",") if part.strip())
    else:
        parsed = tuple(float(value) for value in f_values)
    if not parsed:
        fail("At least one inbreeding coefficient F is required")
    return parsed


def profile_bins_for_te(
    pos: np.ndarray,
    start: int,
    end: int,
    strand: int,
    *,
    flank_bp: int,
    flank_bin_bp: int,
    body_bins: int,
) -> np.ndarray:
    """Bin positions around one element. ``-1`` is outside the window.

    After a minus-strand reflection, bin 0 is the upstream base farthest from
    the 5' end and the last bin is the downstream base farthest from the 3' end.
    """
    pos = np.asarray(pos, dtype=np.int64)
    if int(strand) < 0:
        pos = int(start) + int(end) - pos
    start_i = int(start)
    end_i = int(end)
    length = end_i - start_i + 1
    if length <= 0:
        fail(f"TE end must be >= start, got {start_i}-{end_i}")
    if flank_bp <= 0 or flank_bin_bp <= 0 or body_bins <= 0:
        fail("flank_bp, flank_bin_bp and body_bins must be positive")
    if flank_bp % flank_bin_bp != 0:
        fail(f"flank_bp {flank_bp} is not divisible by flank_bin_bp {flank_bin_bp}")
    n_flank = flank_bp // flank_bin_bp
    bins = np.full(pos.shape, -1, dtype=np.int32)

    body = (pos >= start_i) & (pos <= end_i)
    if np.any(body):
        frac = (pos[body] - start_i) / float(length)
        body_bin = np.minimum((frac * body_bins).astype(np.int32), body_bins - 1)
        bins[body] = n_flank + body_bin

    upstream = (pos < start_i) & (pos >= start_i - flank_bp)
    if np.any(upstream):
        offset = pos[upstream] - (start_i - flank_bp)
        bins[upstream] = np.minimum(offset // flank_bin_bp, n_flank - 1).astype(np.int32)

    downstream = (pos > end_i) & (pos <= end_i + flank_bp)
    if np.any(downstream):
        offset = pos[downstream] - end_i - 1
        bins[downstream] = (
            n_flank + body_bins + np.minimum(offset // flank_bin_bp, n_flank - 1)
        ).astype(np.int32)
    return bins


def _bin_table(flank_bp: int, flank_bin_bp: int, body_bins: int) -> pd.DataFrame:
    n_flank = flank_bp // flank_bin_bp
    body_span = float(flank_bp)
    rows = []
    for index in range(n_flank):
        rows.append(
            {
                "bin": index,
                "region": "upstream",
                "plot_x": -flank_bp + (index + 0.5) * flank_bin_bp,
            }
        )
    for index in range(body_bins):
        rows.append(
            {
                "bin": n_flank + index,
                "region": "body",
                "plot_x": (index + 0.5) / body_bins * body_span,
            }
        )
    for index in range(n_flank):
        rows.append(
            {
                "bin": n_flank + body_bins + index,
                "region": "downstream",
                "plot_x": body_span + (index + 0.5) * flank_bin_bp,
            }
        )
    return pd.DataFrame(rows)


def _copies_to_arrays(
    grouped: dict[str, list[tuple[int, int, int]]],
) -> dict[str, np.ndarray]:
    return {
        chrom: np.asarray(rows, dtype=np.int64)
        for chrom, rows in grouped.items()
        if rows
    }


def load_te_copy_sets(
    gff_path: str | Path,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Load all TE copies and the intact subset.

    All copies are ``repeat_region``, ``nested_repeat``, and ``repeat_fragment``.
    Intact copies are ``status=complete`` on the first two types, excluding
    solo-LTR rows. Each array is start, end, strand (+1 / -1) per chromosome.
    """
    path = Path(gff_path)
    if not path.is_file():
        fail(f"TE GFF not found: {path}", exc=FileNotFoundError)
    all_rows: dict[str, list[tuple[int, int, int]]] = {}
    intact_rows: dict[str, list[tuple[int, int, int]]] = {}
    n_all = 0
    n_complete = 0
    n_solo = 0
    with path.open() as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in TE_TYPES:
                continue
            strand = -1 if parts[6] == "-" else 1
            row = (int(parts[3]), int(parts[4]), strand)
            all_rows.setdefault(parts[0], []).append(row)
            n_all += 1
            if parts[2] not in INTACT_TYPES:
                continue
            attributes = parts[8]
            if "status=complete" not in attributes:
                continue
            n_complete += 1
            if "soloLTR=" in attributes:
                n_solo += 1
                continue
            intact_rows.setdefault(parts[0], []).append(row)
    all_copies = _copies_to_arrays(all_rows)
    intact_copies = _copies_to_arrays(intact_rows)
    n_intact = sum(len(rows) for rows in intact_copies.values())
    logger.info(
        "TE copies: %s total; intact kept %s (%s complete rows, %s solo-LTR excluded)",
        n_all,
        n_intact,
        n_complete,
        n_solo,
    )
    if n_all == 0:
        fail(f"No TE copies in {path}")
    if n_intact == 0:
        fail(f"No intact TE copies in {path}")
    return all_copies, intact_copies


def load_intact_te_copies(gff_path: str | Path) -> dict[str, np.ndarray]:
    """Load ``status=complete`` copies as start, end, strand (+1 / -1) per chromosome."""
    _all_copies, intact_copies = load_te_copy_sets(gff_path)
    return intact_copies


def load_profile_sites(
    gcount_dir: str | Path,
    subgenomes: Sequence[str],
) -> pd.DataFrame:
    """test_v2 geno-counts with linear RefSeq v1.0 coordinates and MAC / H / N."""
    frames = []
    root = Path(gcount_dir)
    for subgenome in subgenomes:
        path = root / f"{subgenome}.info.gcount"
        if not path.is_file():
            fail(f"Geno-counts not found: {path}", exc=FileNotFoundError)
        sites = _compute_mac_table(load_df_from_plink_gcount(str(path)))
        sites["subgenome"] = subgenome
        frames.append(sites)
    sites = pd.concat(frames, ignore_index=True)
    chrom_id = pd.to_numeric(sites["CHROM"], errors="coerce")
    local = pd.to_numeric(sites["ID"].astype(str).str.split("-", n=1).str[1], errors="coerce")
    if chrom_id.isna().any() or local.isna().any():
        fail("test_v2 geno-counts have variant IDs that are not {chrom}-{pos}")
    chrom_id_arr = chrom_id.to_numpy(dtype=int)
    local_arr = local.to_numpy(dtype=np.int64)
    names = np.empty(len(sites), dtype=object)
    linear = np.empty(len(sites), dtype=np.int64)
    for cid in np.unique(chrom_id_arr):
        mask = chrom_id_arr == cid
        names[mask] = get_ref_v1_chr_name(int(cid))
        _, ref_start = plink_segment_to_ref_position(int(cid), 0)
        linear[mask] = local_arr[mask] + int(ref_start)
    sites["ref_chrom"] = names
    sites["ref_pos"] = linear
    return sites


def filter_sites_by_maf(sites: pd.DataFrame, min_maf: float) -> pd.DataFrame:
    """Keep sites with MAF above ``min_maf``, computed within the site's subgenome.

    MAF is ``MAC / (2 * Total_Samples)``; each gcount table covers one
    subgenome, so the denominator is that subgenome's called-sample count.
    ``min_maf <= 0`` keeps every site.
    """
    if min_maf is None or float(min_maf) <= 0:
        return sites
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n_called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    maf = np.divide(mac, 2.0 * n_called, out=np.zeros_like(mac), where=n_called > 0)
    kept = sites.loc[maf > float(min_maf)].reset_index(drop=True)
    if kept.empty:
        fail(f"No sites with MAF > {float(min_maf):g}")
    logger.info(
        "MAF > %g: %s of %s sites kept (%.1f%%)",
        float(min_maf),
        len(kept),
        len(sites),
        100.0 * len(kept) / max(len(sites), 1),
    )
    return kept


def _accumulate_chromosome(
    pos: np.ndarray,
    dropped: np.ndarray,
    copies: np.ndarray,
    *,
    flank_bp: int,
    flank_bin_bp: int,
    body_bins: int,
    n_bins: int,
) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(pos, kind="mergesort")
    pos = pos[order]
    dropped = dropped[:, order]
    n_sites = np.zeros(n_bins, dtype=np.int64)
    n_drop = np.zeros((dropped.shape[0], n_bins), dtype=np.int64)
    for start, end, strand in copies:
        left = int(np.searchsorted(pos, int(start) - flank_bp, side="left"))
        right = int(np.searchsorted(pos, int(end) + flank_bp, side="right"))
        if left == right:
            continue
        bins = profile_bins_for_te(
            pos[left:right],
            int(start),
            int(end),
            int(strand),
            flank_bp=flank_bp,
            flank_bin_bp=flank_bin_bp,
            body_bins=body_bins,
        )
        valid = bins >= 0
        if not np.any(valid):
            continue
        kept = bins[valid]
        np.add.at(n_sites, kept, 1)
        window_drop = dropped[:, left:right][:, valid]
        for index in range(window_drop.shape[0]):
            np.add.at(n_drop[index], kept, window_drop[index])
    return n_sites, n_drop


def _series_specs(
    f_values: Sequence[float] | str,
    alpha: float,
    alphas: Sequence[float] | str | None,
) -> tuple[tuple[float, float], ...]:
    """Pairs of (F, P threshold). Several F at one P, or one F at several P."""
    f_parsed = _parse_f_values(f_values)
    if alphas is None:
        return tuple((f_panel, float(alpha)) for f_panel in f_parsed)
    a_parsed = _parse_f_values(alphas)
    if len(f_parsed) > 1 and len(a_parsed) > 1:
        fail("Choose several F at one P threshold, or one F at several P thresholds")
    if len(f_parsed) == 1:
        return tuple((f_parsed[0], a_value) for a_value in a_parsed)
    return tuple((f_panel, a_parsed[0]) for f_panel in f_parsed)


def _drop_masks(
    sites: pd.DataFrame,
    specs: Sequence[tuple[float, float]],
) -> np.ndarray:
    """Boolean drop mask per (F, P) pair. The tail probability is cached per F."""
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    het = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n_called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    tested = mac > 0
    cached: list[tuple[float, np.ndarray]] = []
    masks = []
    for f_panel, alpha in specs:
        p_values = None
        for seen_f, seen_p in cached:
            if np.isclose(seen_f, f_panel):
                p_values = seen_p
                break
        if p_values is None:
            p_values = np.asarray(
                p_excess_het_binomial(het, mac, f_panel, n_diploid=n_called),
                dtype=float,
            )
            cached.append((float(f_panel), p_values))
        masks.append(tested & (p_values < float(alpha)))
    return np.vstack(masks)


def _subset_specs(
    profile: pd.DataFrame,
    specs: Sequence[tuple[float, float]],
) -> pd.DataFrame:
    f_col = profile["F"].to_numpy(dtype=float)
    a_col = profile["alpha"].to_numpy(dtype=float)
    mask = np.zeros(len(profile), dtype=bool)
    for f_panel, alpha in specs:
        mask |= np.isclose(f_col, f_panel) & np.isclose(a_col, alpha)
    return profile.loc[mask].reset_index(drop=True)


def count_drop_profile(
    sites: pd.DataFrame,
    copies_by_chrom: dict[str, np.ndarray],
    f_values: Sequence[float] | str,
    *,
    alpha: float = DEFAULT_ALPHA,
    alphas: Sequence[float] | str | None = None,
    series: Sequence[tuple[float, float]] | None = None,
    flank_bp: int = 2000,
    flank_bin_bp: int = 100,
    body_bins: int = 20,
) -> pd.DataFrame:
    """Assignment counts and dropped fraction for each profile bin and series.

    ``series``, when set, is an explicit list of (F, P threshold) pairs and
    overrides ``f_values`` / ``alphas``. Otherwise pass several F at one P, or
    one F at several P thresholds.
    """
    if series is None:
        specs = _series_specs(f_values, alpha, alphas)
    else:
        specs = tuple((float(f_panel), float(a_value)) for f_panel, a_value in series)
    if not specs:
        fail("At least one (F, P threshold) pair is required")
    layout = _bin_table(flank_bp, flank_bin_bp, body_bins)
    n_bins = len(layout)
    dropped = _drop_masks(sites, specs)
    n_sites = np.zeros(n_bins, dtype=np.int64)
    n_drop = np.zeros((len(specs), n_bins), dtype=np.int64)
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    for name, copies in copies_by_chrom.items():
        mask = chrom == name
        if not np.any(mask):
            continue
        chrom_sites, chrom_drop = _accumulate_chromosome(
            pos[mask],
            dropped[:, mask],
            copies,
            flank_bp=flank_bp,
            flank_bin_bp=flank_bin_bp,
            body_bins=body_bins,
            n_bins=n_bins,
        )
        n_sites += chrom_sites
        n_drop += chrom_drop
        logger.info("Profiled %s (%s copies)", name, len(copies))

    rows = []
    for spec_index, (f_panel, a_value) in enumerate(specs):
        part = layout.copy()
        part["F"] = f_panel
        part["alpha"] = float(a_value)
        part["n_assignments"] = n_sites
        part["n_drop"] = n_drop[spec_index]
        part["frac_drop"] = np.divide(
            n_drop[spec_index],
            n_sites,
            out=np.full(n_bins, np.nan),
            where=n_sites > 0,
        )
        rows.append(part)
    return pd.concat(rows, ignore_index=True)


def _line_color(value: float, palette: dict[float, str]) -> str:
    for key, color in palette.items():
        if np.isclose(key, value):
            return color
    return "#333333"


def _alpha_label(alpha: float) -> str:
    if float(alpha) >= 0.01:
        return f"{float(alpha):g}"
    return f"{float(alpha):.0e}".replace("e-0", "e-")


def plot_drop_profile(
    profile: pd.DataFrame,
    filename: str | Path,
    *,
    flank_bp: int,
    alpha: float | None = None,
    element_name: str = "intact TE",
    title_suffix: str = "",
) -> None:
    """One line per F, or per P threshold when F is fixed.

    The shaded interval is the scaled element body. ``alpha`` is accepted so
    existing callers keep working; the threshold drawn in the title comes from
    the table.
    """
    del alpha
    f_order = list(dict.fromkeys(profile["F"].tolist()))
    a_order = list(dict.fromkeys(profile["alpha"].tolist()))
    by_p = len(a_order) > 1 and len(f_order) == 1
    series_col = "alpha" if by_p else "F"
    order = a_order if by_p else f_order
    wide = (
        profile.pivot(index="plot_x", columns=series_col, values="frac_drop")
        .sort_index()
        .reindex(columns=order)
        .reset_index()
    )
    y_specs = []
    for value in order:
        token = _alpha_label(value) if by_p else f"{float(value):g}"
        column = f"frac_{token}"
        wide = wide.rename(columns={value: column})
        if by_p:
            label = f"P < {token}"
            color = _line_color(float(value), P_LINE_COLORS)
        else:
            label = f"F = {token}"
            color = _line_color(float(value), F_LINE_COLORS)
        y_specs.append(
            {
                "y_col": column,
                "label": label,
                "color": color,
                "linewidth": 1.8,
            }
        )
    noun = element_name if element_name.endswith("s") else f"{element_name}s"
    if by_p:
        title = f"Dropped sites along {noun} (F = {float(f_order[0]):g})"
    else:
        title = f"Dropped sites along {noun} (P < {_alpha_label(float(a_order[0]))})"
    if title_suffix:
        title = f"{title}{title_suffix}"
    body_span = float(flank_bp)
    flank_kb = flank_bp / 1000.0
    ymax = float(np.nanmax(profile["frac_drop"].to_numpy(dtype=float)))
    plot_multi_line_series(
        wide,
        "plot_x",
        y_specs,
        title=title,
        filename=str(filename),
        x_label=f"Position relative to {element_name} (body scaled to the flank width)",
        y_label="Dropped-site fraction",
        figure_size=(11, 6),
        xlim=(-body_span, 2 * body_span),
        ylim=(0, ymax * 1.08 if np.isfinite(ymax) and ymax > 0 else 1),
        spans=[{"xmin": 0, "xmax": body_span, "color": "#bdbdbd", "alpha": 0.28}],
        vlines=[
            {"x": 0, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {"x": body_span, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
        ],
        xticks=[-body_span, 0, body_span, 2 * body_span],
        xticklabels=[f"-{flank_kb:g} kb", "5'", "3'", f"+{flank_kb:g} kb"],
    )


def _write_profile(
    profile: pd.DataFrame,
    prefix: str,
    *,
    flank_bp: int,
    element_name: str,
    title_suffix: str = "",
) -> None:
    save_df_to_tsv(profile, f"{prefix}.tsv", float_format="%.6g")
    plot_drop_profile(
        profile,
        f"{prefix}.png",
        flank_bp=int(flank_bp),
        element_name=element_name,
        title_suffix=title_suffix,
    )


def _parse_subgenomes(subgenomes: Sequence[str] | str) -> tuple[str, ...]:
    if isinstance(subgenomes, str):
        return tuple(part for part in subgenomes.split(",") if part.strip())
    return tuple(subgenomes)


def run_intact_te_drop_profile(
    gcount_dir: str | Path,
    te_gff: str | Path,
    output_prefix: str | Path,
    *,
    subgenomes: Sequence[str] | str = ("A", "B", "D", "Others"),
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    alpha: float = DEFAULT_ALPHA,
    flank_bp: int = 2000,
    flank_bin_bp: int = 100,
    body_bins: int = 20,
    min_maf: float = 0.0,
    title_suffix: str = "",
) -> pd.DataFrame:
    """Write the intact-TE bin table and the multi-F profile plot."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    copies = load_intact_te_copies(te_gff)
    sites = filter_sites_by_maf(
        load_profile_sites(gcount_dir, _parse_subgenomes(subgenomes)),
        float(min_maf),
    )
    profile = count_drop_profile(
        sites,
        copies,
        f_values,
        alpha=alpha,
        flank_bp=int(flank_bp),
        flank_bin_bp=int(flank_bin_bp),
        body_bins=int(body_bins),
    )
    prefix = str(output_prefix)
    _write_profile(
        profile,
        prefix,
        flank_bp=int(flank_bp),
        element_name="intact TE",
        title_suffix=title_suffix,
    )
    return profile


def run_te_meta_drop_panels(
    gcount_dir: str | Path,
    te_gff: str | Path,
    output_dir: str | Path,
    *,
    subgenomes: Sequence[str] | str = ("A", "B", "D", "Others"),
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    alpha: float = DEFAULT_ALPHA,
    f_fixed: float = PROFILE_F_FIXED,
    alphas: Sequence[float] | str = PROFILE_P_THRESHOLDS,
    flank_bp: int = 2000,
    flank_bin_bp: int = 100,
    body_bins: int = 20,
    min_maf: float = 0.0,
    all_f_stem: str = "test_v2.all_te.meta_drop.p1e-6",
    intact_p_stem: str = "test_v2.intact_te.meta_drop.f0.95",
    all_p_stem: str = "test_v2.all_te.meta_drop.f0.95",
) -> None:
    """Write the all-TE multi-F profile and the F=0.95 multi-P profiles.

    The all-TE figure uses every CLARI-TE row. The two F=0.95 figures use the
    intact subset and every row, with one line per P threshold. ``min_maf``
    keeps only sites whose within-subgenome MAF is above it.
    """
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    out = Path(output_dir)
    all_copies, intact_copies = load_te_copy_sets(te_gff)
    sites = filter_sites_by_maf(
        load_profile_sites(gcount_dir, _parse_subgenomes(subgenomes)),
        float(min_maf),
    )
    f_specs = _series_specs(f_values, alpha, None)
    p_specs = _series_specs((float(f_fixed),), alpha, alphas)
    title_suffix = f", MAF > {float(min_maf):g}" if float(min_maf) > 0 else ""
    geometry = {
        "flank_bp": int(flank_bp),
        "flank_bin_bp": int(flank_bin_bp),
        "body_bins": int(body_bins),
    }
    all_profile = count_drop_profile(
        sites,
        all_copies,
        f_values,
        series=(*f_specs, *p_specs),
        **geometry,
    )
    intact_profile = count_drop_profile(
        sites,
        intact_copies,
        (float(f_fixed),),
        alphas=alphas,
        **geometry,
    )
    _write_profile(
        _subset_specs(all_profile, f_specs),
        str(out / all_f_stem),
        flank_bp=int(flank_bp),
        element_name="TE",
        title_suffix=title_suffix,
    )
    _write_profile(
        intact_profile,
        str(out / intact_p_stem),
        flank_bp=int(flank_bp),
        element_name="intact TE",
        title_suffix=title_suffix,
    )
    _write_profile(
        _subset_specs(all_profile, p_specs),
        str(out / all_p_stem),
        flank_bp=int(flank_bp),
        element_name="TE",
        title_suffix=title_suffix,
    )
