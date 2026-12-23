"""Wheat selfing-model excess-heterozygosity filter (probability sweep, no pfile rewrite).

Given per-site MAC and heterozygous sample count H from PLINK2 ``--geno-counts``,
approximate

    H | MAC, F  ~  Binomial(MAC, 1-F)

and compute the upper-tail probability ``P(H >= H_obs | MAC, F)``.  Sites are
never rewritten into a new pfile; callers sweep retain/drop counts across
hypothesis-testing thresholds.

When diploid N is supplied, the success probability uses the rare-variant
correction ``(1 - MAC/(2N))(1-F)``.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy.stats import binom

from genetics.genomics.variant.mac import (
    _compute_mac_table,
    _plot_mac_h_heatmap,
    _plot_mac_hetfrac_heatmap,
    _save_mac_plot_placeholder,
)
from genetics.genomics.variant.variant_utils import load_df_from_plink_gcount
from infra.utils.errors import fail
from genetics.genomics.variant.popdep import load_df_from_tsv_popdep_info
from infra.utils.graph import (
    SEQUENTIAL_WHITE_RED,
    SUBGENOME_COLORS,
    TWO_CATEGORY_BLUE,
    TWO_CATEGORY_RED,
    plot_bar_chart,
    plot_heatmap_custom,
    plot_joint_regression,
    plot_multi_line_series,
)
from infra.utils.io import load_df_from_space_sep, save_df_to_tsv, save_thresholds

logger = logging.getLogger(__name__)

DEFAULT_P_THRESHOLDS: tuple[float, ...] = (
    5e-2,
    1e-2,
    1e-3,
    1e-4,
    1e-5,
    1e-6,
    1e-7,
    1e-8,
    1e-9,
    1e-10,
    1e-12,
)
DEFAULT_F_GRID: tuple[float, ...] = (0.90, 0.95, 0.98, 0.99)
ALL_HET_MAC_MAX = 10
MAC_MAX_ALLOWED_TABLE = 100
RETAIN_ALPHA = 1e-6
HEATMAP_MAC_MAXES = (100, 200, 500, 1000)
HEATMAP_MAC_FILTER_OVERLAYS = (100, 200, 500)
HEATMAP_MAC_MIN_KEEP = 5
HEATMAP_FRACTION_GAMMA = 0.35


def excess_het_cutoff_heatmap_coords(
    mac_max: int,
    f_panel: float,
    alpha: float = RETAIN_ALPHA,
    n_diploid: float | None = None,
) -> tuple[list[float], list[float]]:
    """Heatmap (x, y) polyline for the largest retained H at each MAC.

    ``sns.heatmap`` cell *i* spans ``[i, i+1]``; H is flipped so H=0 is the
    bottom row. The line sits on the top edge of the last retained H cell
    (sites with larger H are dropped).
    """
    xs: list[float] = []
    ys: list[float] = []
    for mac in range(1, int(mac_max) + 1):
        h_cut = max_allowed_het(mac, f_panel, alpha, n_diploid=n_diploid)
        y_edge = float(mac_max) - float(h_cut)
        xs.extend([float(mac), float(mac) + 1.0])
        ys.extend([y_edge, y_edge])
    return xs, ys


def carrier_het_cutoff_heatmap_coords(
    mac_max: int,
    f_panel: float,
    alpha: float = RETAIN_ALPHA,
    n_diploid: float | None = None,
    het_bin_width: float = 0.05,
) -> tuple[list[float], list[float]]:
    """Heatmap polyline of the excess-het cutoff on the carrier-het probability axis.

    The retained H count converts to ``P = 2 H / (MAC + H)``, the probability
    that a sample carrying the minor allele is heterozygous. After ``flipud``,
    probability 1 is the top row, so ``y = (1 - P) / het_bin_width``.
    """
    width = float(het_bin_width)
    xs: list[float] = []
    ys: list[float] = []
    for mac in range(1, int(mac_max) + 1):
        h_cut = max_allowed_het(mac, f_panel, alpha, n_diploid=n_diploid)
        denom = float(mac) + float(h_cut)
        prob = 0.0 if denom <= 0 else (2.0 * float(h_cut)) / denom
        prob = min(1.0, max(0.0, prob))
        y_edge = (1.0 - prob) / width
        xs.extend([float(mac), float(mac) + 1.0])
        ys.extend([y_edge, y_edge])
    return xs, ys


_FLOAT_TSV = "%.8g"


def _as_float_array(values) -> np.ndarray:
    return np.asarray(values, dtype=float)


def _clip_f(f: float) -> float:
    f = float(f)
    if not np.isfinite(f):
        fail(f"Inbreeding coefficient F must be finite, got {f}")
    return float(min(max(f, 0.0), 1.0 - 1e-12))


def _het_success_probability(mac: np.ndarray, f: float, n_diploid: np.ndarray | None) -> np.ndarray:
    p = np.full(np.shape(mac), 1.0 - _clip_f(f), dtype=float)
    if n_diploid is None:
        return np.clip(p, 0.0, 1.0)
    two_n = 2.0 * np.asarray(n_diploid, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        freq_term = 1.0 - mac / two_n
    freq_term = np.where((two_n > 0) & np.isfinite(freq_term), freq_term, 1.0)
    return np.clip(p * np.clip(freq_term, 0.0, 1.0), 0.0, 1.0)


def p_excess_het_binomial(
    h_obs,
    mac,
    f: float,
    n_diploid=None,
) -> np.ndarray | float:
    """Upper-tail ``P(H >= h_obs | MAC=m, F)`` under ``H ~ Binomial(m, 1-F)``.

    ``n_diploid`` (optional) applies ``p = (1 - MAC/(2N))(1-F)``.  MAC=0 or
    ``h_obs <= 0`` returns 1 (the site is not an excess-het candidate).
    """
    h = _as_float_array(h_obs)
    m = _as_float_array(mac)
    scalar = np.ndim(h_obs) == 0 and np.ndim(mac) == 0 and (n_diploid is None or np.ndim(n_diploid) == 0)
    n_arr = None if n_diploid is None else _as_float_array(n_diploid)
    p = _het_success_probability(m, f, n_arr)
    n_int = np.clip(np.rint(m), 0, None).astype(int)
    k = h - 1.0
    with np.errstate(invalid="ignore"):
        tail = binom.sf(k, n=n_int, p=p)
    tail = np.where((m <= 0) | (h <= 0), 1.0, tail)
    tail = np.clip(np.nan_to_num(tail, nan=1.0), 0.0, 1.0)
    if scalar:
        return float(np.asarray(tail).reshape(-1)[0])
    return tail


def max_allowed_het(mac: int, f: float, alpha: float, n_diploid: float | None = None) -> int:
    """Largest heterozygous count H still retained at ``P_excess >= alpha``."""
    mac_i = int(mac)
    if mac_i <= 0:
        return 0
    h = np.arange(0, mac_i + 1, dtype=int)
    n = None if n_diploid is None else np.full(h.shape, n_diploid)
    p = p_excess_het_binomial(h, np.full(h.shape, mac_i), f, n_diploid=n)
    ok = np.asarray(p) >= float(alpha)
    if not np.any(ok):
        return 0
    return int(h[ok][-1])


def median_inbreeding_from_het_table(df: pd.DataFrame) -> float:
    """Panel inbreeding coefficient as median of sample-level PLINK2 ``--het`` F."""
    if df is None or df.empty:
        fail("PLINK2 --het table is empty; cannot estimate F_panel")
    work = df.copy()
    work.columns = [str(c).replace("#", "") for c in work.columns]
    if "F" not in work.columns:
        fail(f"PLINK2 --het table missing F column; got {list(work.columns)}")
    f_vals = pd.to_numeric(work["F"], errors="coerce").dropna()
    if f_vals.empty:
        fail("PLINK2 --het F column has no finite values")
    return float(np.nanmedian(f_vals.to_numpy()))


def load_median_inbreeding_from_het(het_path: str) -> float:
    df = load_df_from_space_sep(het_path)
    return median_inbreeding_from_het_table(df)


def _mac_stratum(mac: int) -> str:
    if mac <= 5:
        return str(int(mac))
    if mac <= 10:
        return "6-10"
    if mac <= 20:
        return "11-20"
    if mac <= 50:
        return "21-50"
    if mac <= 100:
        return "51-100"
    return ">100"


def retain_sites_by_p_excess(sites: pd.DataFrame, alpha: float = RETAIN_ALPHA) -> pd.DataFrame:
    """Keep MAC>0 sites with ``p_excess >= alpha`` (fail to reject the selfing model)."""
    mac = pd.to_numeric(sites["MAC"], errors="coerce")
    p = pd.to_numeric(sites["p_excess"], errors="coerce")
    return sites[(mac > 0) & (p >= float(alpha))].copy()


def drop_sites_by_p_excess(sites: pd.DataFrame, alpha: float = RETAIN_ALPHA) -> pd.DataFrame:
    """Keep MAC>0 sites with ``p_excess < alpha`` (reject the selfing model)."""
    mac = pd.to_numeric(sites["MAC"], errors="coerce")
    p = pd.to_numeric(sites["p_excess"], errors="coerce")
    return sites[(mac > 0) & (p < float(alpha))].copy()


def _heatmap_x_tick_step(mac_max: int) -> int:
    if mac_max <= 100:
        return 10
    if mac_max <= 200:
        return 20
    if mac_max <= 500:
        return 50
    return 100


def _plot_mac_het_excess_heatmaps(
    sites: pd.DataFrame,
    retained: pd.DataFrame,
    dropped: pd.DataFrame,
    output_prefix: str,
    alpha: float,
    f_data: float,
    mac_max: int,
) -> None:
    tick = _heatmap_x_tick_step(mac_max)
    span = f"0-{mac_max}"
    stem_span = f"0_{mac_max}"
    _plot_mac_hetfrac_heatmap(
        sites, output_prefix, mac_max=mac_max, x_tick_step=tick, stem=f"heatmap_mac_hetfrac.{stem_span}"
    )
    _plot_mac_h_heatmap(
        sites, output_prefix, mac_max=mac_max, x_tick_step=tick, stem=f"heatmap_mac_h.{stem_span}"
    )
    _plot_mac_hetfrac_heatmap(
        retained,
        output_prefix,
        mac_max=mac_max,
        x_tick_step=tick,
        title=(
            f"Observed heterozygosity per MAC ({span})\n"
            f"retained at P_excess>={alpha:g} (F={f_data:.4g})"
        ),
        stem=f"heatmap_mac_hetfrac.retained.{stem_span}",
    )
    _plot_mac_h_heatmap(
        retained,
        output_prefix,
        mac_max=mac_max,
        x_tick_step=tick,
        title=(
            f"Heterozygous count (H) per MAC ({span})\n"
            f"retained at P_excess>={alpha:g} (F={f_data:.4g})"
        ),
        stem=f"heatmap_mac_h.retained.{stem_span}",
    )
    _plot_mac_hetfrac_heatmap(
        dropped,
        output_prefix,
        mac_max=mac_max,
        x_tick_step=tick,
        title=(
            f"Observed heterozygosity per MAC ({span})\n"
            f"dropped at P_excess<{alpha:g} (F={f_data:.4g})"
        ),
        stem=f"heatmap_mac_hetfrac.dropped.{stem_span}",
    )
    _plot_mac_h_heatmap(
        dropped,
        output_prefix,
        mac_max=mac_max,
        x_tick_step=tick,
        title=(
            f"Heterozygous count (H) per MAC ({span})\n"
            f"dropped at P_excess<{alpha:g} (F={f_data:.4g})"
        ),
        stem=f"heatmap_mac_h.dropped.{stem_span}",
    )
    if mac_max in HEATMAP_MAC_FILTER_OVERLAYS:
        n_diploid = None
        if "Total_Samples" in sites.columns:
            n_med = pd.to_numeric(sites["Total_Samples"], errors="coerce").median()
            if pd.notna(n_med) and float(n_med) > 0:
                n_diploid = float(n_med)
        curve_x, curve_y = excess_het_cutoff_heatmap_coords(
            mac_max, f_data, alpha=alpha, n_diploid=n_diploid
        )
        _plot_mac_h_heatmap(
            sites,
            output_prefix,
            mac_max=mac_max,
            x_tick_step=tick,
            title=(
                f"Heterozygous count (H) per MAC ({span})\n"
                f"excess-het cutoff and MAC<{HEATMAP_MAC_MIN_KEEP} "
                f"(P_excess<{alpha:g}, F={f_data:.4g})"
            ),
            stem=f"heatmap_mac_h.filter.{stem_span}",
            cmap=SEQUENTIAL_WHITE_RED,
            gamma=HEATMAP_FRACTION_GAMMA,
            vmax=1.0,
            overlays=[
                {
                    "x": curve_x,
                    "y": curve_y,
                    "color": "#111111",
                    "linestyle": "-",
                    "linewidth": 2.0,
                    "label": f"Excess-het cutoff (P < {alpha:g})",
                }
            ],
            vlines=[
                {
                    "x": float(HEATMAP_MAC_MIN_KEEP),
                    "color": TWO_CATEGORY_RED,
                    "linestyle": "--",
                    "linewidth": 1.8,
                    "label": f"MAC < {HEATMAP_MAC_MIN_KEEP}",
                }
            ],
        )


def ana_mac_hetfrac_heatmap_retained(
    input_file: str,
    output_prefix: str = "variant_mac",
    het_path: str | None = None,
    f_panel: float | None = None,
    alpha: float = RETAIN_ALPHA,
) -> None:
    """MAC vs H and MAC vs H/MAC heatmaps at ``p_excess >= alpha``.

    Uses median sample F from PLINK2 ``--het`` when ``het_path`` is set.
    Writes unfiltered / retained / dropped MAC-vs-het-fraction and MAC-vs-H
    heatmaps at MAC windows 0-100, 0-200, 0-500, and 0-1000
    (``heatmap_mac_hetfrac*.0_{100,200,500,1000}.png``, ``heatmap_mac_h*.0_{100,200,500,1000}.png``)
    plus MAC-vs-H overlays (``heatmap_mac_h.filter.0_{100,200,500}.png``) with a
    stretched white-to-red scale, the excess-het H cutoff, and a MAC=5 line.
    Also writes ``{output_prefix}.het_retain.th.tsv``. Does not emit a filtered pfile.
    """
    df_raw = load_df_from_plink_gcount(input_file)
    if het_path:
        f_data = load_median_inbreeding_from_het(het_path)
        f_source = "het_median"
    elif f_panel is not None:
        f_data = float(f_panel)
        f_source = "supplied"
    else:
        fail("Provide het_path (PLINK2 --het) or f_panel for the retained MAC heatmap")

    sites = site_excess_het_table(df_raw, f_data)
    retained = retain_sites_by_p_excess(sites, alpha=alpha)
    n_tested = int((pd.to_numeric(sites["MAC"], errors="coerce") > 0).sum())
    n_retain = int(len(retained))
    stats = {
        "F_panel": f_data,
        "F_source": f_source,
        "p_threshold": float(alpha),
        "N_tested_MAC_gt_0": n_tested,
        "N_retain": n_retain,
        "Frac_retain": (n_retain / n_tested) if n_tested else 0.0,
    }
    save_thresholds(stats, f"{output_prefix}.het_retain.th.tsv")
    print(stats)
    dropped = drop_sites_by_p_excess(sites, alpha=alpha)
    for mac_max in HEATMAP_MAC_MAXES:
        _plot_mac_het_excess_heatmaps(
            sites, retained, dropped, output_prefix, alpha, f_data, mac_max
        )


_CARRIER_LINE_COLORS = (
    "#111111",
    "#4c78a8",
    "#54a24b",
    "#f58518",
    "#e45756",
    "#b279a2",
)


def _carrier_alpha_label(alpha: float) -> str:
    value = float(alpha)
    if abs(value - 0.1) < 1e-12:
        return "0.1"
    return f"{value:.0e}"


def _f_value_label(value: float) -> str:
    return f"{float(value):g}"


def _resolve_excess_het_lines(
    het_path: str | None,
    f_panel: float | None,
    alpha: float,
    alphas: Sequence[float] | None,
    f_panels: Sequence[float] | None,
) -> dict | None:
    """One drawn line per P threshold, or one line per supplied F at a single P.

    ``f_panels`` takes precedence and keeps ``alpha`` only. A single ``f_panel``
    or the median PLINK2 ``--het`` F is paired with every value in ``alphas``.
    """
    if f_panels:
        values = tuple(float(item) for item in f_panels)
        line_alpha = float(alpha)
        p_label = _carrier_alpha_label(line_alpha)
        return {
            "f_source": "supplied",
            "f_stat": ",".join(_f_value_label(item) for item in values),
            "p_stat": p_label,
            "title_note": f"P < {p_label}",
            "specs": tuple(
                (item, line_alpha, f"F = {_f_value_label(item)}") for item in values
            ),
        }
    if f_panel is not None:
        f_data = float(f_panel)
        f_source = "supplied"
    elif het_path:
        f_data = load_median_inbreeding_from_het(het_path)
        f_source = "het_median"
    else:
        return None
    line_alphas = tuple(float(item) for item in alphas) if alphas else (float(alpha),)
    return {
        "f_source": f_source,
        "f_stat": f_data,
        "p_stat": ",".join(_carrier_alpha_label(item) for item in line_alphas),
        "title_note": f"F={f_data:.4g}",
        "specs": tuple(
            (f_data, item, f"P < {_carrier_alpha_label(item)}") for item in line_alphas
        ),
    }


def ana_mac_carrier_het_heatmap(
    input_file: str,
    output_prefix: str = "variant_mac",
    het_path: str | None = None,
    f_panel: float | None = None,
    alpha: float = RETAIN_ALPHA,
    mac_maxes: Sequence[int] = HEATMAP_MAC_MAXES,
    het_bin_width: float = 0.05,
    alphas: Sequence[float] | None = None,
    f_panels: Sequence[float] | None = None,
) -> None:
    """MAC vs P(het | sample carries the minor allele), with excess-het lines.

    Each line is the carrier probability of ``max_allowed_het``. ``f_panels``
    draws one line per F at the single ``alpha``. Otherwise F is ``f_panel`` or
    the median PLINK2 ``--het`` F, and ``alphas`` draws one line per P.
    Sites are not dropped. Writes
    ``{output_prefix}.heatmap_mac_carrier_het.0_{max}.png`` and
    ``{output_prefix}.carrier_het.th.tsv``.
    """
    df_raw = load_df_from_plink_gcount(input_file)
    lines = _resolve_excess_het_lines(het_path, f_panel, alpha, alphas, f_panels)
    if lines is None:
        fail("Provide het_path (PLINK2 --het) or f_panel for the carrier-het heatmap")

    sites = _compute_mac_table(df_raw)
    n_med = pd.to_numeric(sites["Total_Samples"], errors="coerce").median()
    n_diploid = float(n_med) if pd.notna(n_med) and float(n_med) > 0 else None
    stats = {
        "F_panel": lines["f_stat"],
        "F_source": lines["f_source"],
        "p_threshold": lines["p_stat"],
        "n_diploid": n_diploid if n_diploid is not None else float("nan"),
        "N_sites": int(len(sites)),
        "het_bin_width": float(het_bin_width),
    }
    save_thresholds(stats, f"{output_prefix}.carrier_het.th.tsv")
    print(stats)
    for mac_max in mac_maxes:
        mac_max = int(mac_max)
        overlays = []
        for index, (f_value, line_alpha, label) in enumerate(lines["specs"]):
            curve_x, curve_y = carrier_het_cutoff_heatmap_coords(
                mac_max,
                f_value,
                alpha=line_alpha,
                n_diploid=n_diploid,
                het_bin_width=het_bin_width,
            )
            overlays.append(
                {
                    "x": curve_x,
                    "y": curve_y,
                    "color": _CARRIER_LINE_COLORS[index % len(_CARRIER_LINE_COLORS)],
                    "linestyle": "-",
                    "linewidth": 1.6,
                    "label": label,
                }
            )
        _plot_mac_hetfrac_heatmap(
            sites,
            output_prefix,
            mac_max=mac_max,
            het_bin_width=het_bin_width,
            x_tick_step=_heatmap_x_tick_step(mac_max),
            y_col="Carrier_Het_Prob",
            ylabel="P(heterozygous | carries minor allele)",
            title=(
                f"P(het | carries minor allele) per MAC (0-{mac_max})\n"
                f"het filter lines at {lines['title_note']}"
            ),
            stem=f"heatmap_mac_carrier_het.0_{mac_max}",
            cmap=SEQUENTIAL_WHITE_RED,
            gamma=HEATMAP_FRACTION_GAMMA,
            vmax=1.0,
            overlays=overlays,
        )


def ana_mac_h_count_heatmap(
    input_file: str,
    output_prefix: str = "variant_mac",
    het_path: str | None = None,
    f_panel: float | None = None,
    alpha: float = RETAIN_ALPHA,
    mac_maxes: Sequence[int] = HEATMAP_MAC_MAXES,
    alphas: Sequence[float] | None = None,
    f_panels: Sequence[float] | None = None,
) -> None:
    """MAC vs heterozygous sample count, with the same excess-het lines.

    The y-axis is the heterozygous sample count H (``HET_REF_ALT_CTS``), one
    row per count from 0 to the MAC window. ``f_panels`` draws one line per F
    at the single ``alpha``. Otherwise F follows ``f_panel`` or the median
    PLINK2 ``--het`` F, and ``alphas`` draws one line per P. Sites are not
    dropped. Writes ``{output_prefix}.heatmap_mac_h.0_{max}.png`` and
    ``{output_prefix}.mac_h.th.tsv``.
    """
    df_raw = load_df_from_plink_gcount(input_file)
    lines = _resolve_excess_het_lines(het_path, f_panel, alpha, alphas, f_panels)
    if lines is None:
        fail("Provide het_path (PLINK2 --het) or f_panel for the MAC vs H heatmap")

    sites = _compute_mac_table(df_raw)
    n_med = pd.to_numeric(sites["Total_Samples"], errors="coerce").median()
    n_diploid = float(n_med) if pd.notna(n_med) and float(n_med) > 0 else None
    stats = {
        "F_panel": lines["f_stat"],
        "F_source": lines["f_source"],
        "p_threshold": lines["p_stat"],
        "n_diploid": n_diploid if n_diploid is not None else float("nan"),
        "N_sites": int(len(sites)),
    }
    save_thresholds(stats, f"{output_prefix}.mac_h.th.tsv")
    print(stats)
    for mac_max in mac_maxes:
        mac_max = int(mac_max)
        overlays = []
        for index, (f_value, line_alpha, label) in enumerate(lines["specs"]):
            curve_x, curve_y = excess_het_cutoff_heatmap_coords(
                mac_max,
                f_value,
                alpha=line_alpha,
                n_diploid=n_diploid,
            )
            overlays.append(
                {
                    "x": curve_x,
                    "y": curve_y,
                    "color": _CARRIER_LINE_COLORS[index % len(_CARRIER_LINE_COLORS)],
                    "linestyle": "-",
                    "linewidth": 1.6,
                    "label": label,
                }
            )
        _plot_mac_h_heatmap(
            sites,
            output_prefix,
            mac_max=mac_max,
            x_tick_step=_heatmap_x_tick_step(mac_max),
            title=(
                f"Heterozygous sample count per MAC (0-{mac_max})\n"
                f"het filter lines at {lines['title_note']}"
            ),
            stem=f"heatmap_mac_h.0_{mac_max}",
            cmap=SEQUENTIAL_WHITE_RED,
            gamma=HEATMAP_FRACTION_GAMMA,
            vmax=1.0,
            overlays=overlays,
        )


MAF_HET_MAXES: tuple[float, ...] = (0.01, 0.1, 0.5)
MAF_HET_BINS = 100


def _max_allowed_het_bisect(
    mac: int, f: float, alpha: float, n_diploid: float | None
) -> int:
    """Same cutoff as ``max_allowed_het``, by binary search on the monotone tail."""
    mac_i = int(mac)
    if mac_i <= 0:
        return 0
    lo = 0
    hi = mac_i
    while lo < hi:
        mid = (lo + hi + 1) // 2
        p_mid = p_excess_het_binomial(mid, mac_i, f, n_diploid=n_diploid)
        if float(p_mid) >= float(alpha):
            lo = mid
        else:
            hi = mid - 1
    return lo


def _maf_bin_label(value: float, upper: float) -> str:
    if upper <= 0.01:
        return f"{value:.4f}"
    if upper <= 0.1:
        return f"{value:.3f}"
    return f"{value:.2f}"


def _het_freq_cutoff_heatmap_coords(
    maf_max: float,
    y_max: float,
    n_bins: int,
    f_panel: float,
    alpha: float,
    n_called: float,
    allele_number: float,
) -> tuple[list[float], list[float]]:
    """Excess-het boundary using MAF = MAC / AN.

    ``allele_number`` is the median allele count AN. The binomial frequency is
    ``(1 - MAF)(1 - F)`` with ``MAF = MAC / AN``, which is ``MAC / (2N)`` only
    when AN equals ``2N``. The y coordinate is still H / called samples, the
    same scale as the heatmap.
    """
    dx = float(maf_max) / float(n_bins)
    dy = float(y_max) / float(n_bins)
    an = float(allele_number)
    # Pass AN/2 so the tail uses (1 - MAC/AN) rather than (1 - MAC/(2N)).
    n_binom = an / 2.0
    mac_hi = int(np.floor(an * float(maf_max)))
    xs: list[float] = []
    ys: list[float] = []
    for mac in range(1, mac_hi + 1):
        h_cut = _max_allowed_het_bisect(mac, f_panel, alpha, n_binom)
        ho = h_cut / float(n_called)
        y_edge = (float(y_max) - ho) / dy
        xs.extend([mac / an / dx, (mac + 1) / an / dx])
        ys.extend([y_edge, y_edge])
    return xs, ys


def _plot_maf_het_freq_heatmap(
    sites: pd.DataFrame,
    output_prefix: str,
    maf_max: float,
    *,
    n_bins: int = MAF_HET_BINS,
    title: str | None = None,
    overlays: list | None = None,
) -> None:
    """Heatmap of MAF (0..maf_max) vs heterozygosity frequency H/N.

    Each cell is the fraction of sites in that MAF bin. The y range stops at
    ``min(1, 2 * maf_max)`` because a diploid site cannot put more than one
    heterozygous sample on each minor-allele copy (``H <= MAC``).
    """
    tag = f"{float(maf_max):g}"
    out_file = f"{output_prefix}.heatmap_maf_het.0_{tag}.png"
    y_max = min(1.0, 2.0 * float(maf_max))
    need = ["MAF", "Het_Freq"]
    missing = [col for col in need if col not in sites.columns]
    if missing:
        fail(f"MAF vs heterozygosity heatmap needs {need}; missing {missing}")
    window = sites[(sites["MAF"] > 0) & (sites["MAF"] <= float(maf_max))].dropna(subset=["Het_Freq"])
    if len(window) < 10:
        _save_mac_plot_placeholder(
            out_file, f"No variants with MAF in (0, {tag}] for heterozygosity heatmap"
        )
        return

    x_edges = np.linspace(0.0, float(maf_max), int(n_bins) + 1)
    y_edges = np.linspace(0.0, y_max, int(n_bins) + 1)
    maf = pd.to_numeric(window["MAF"], errors="coerce").to_numpy(dtype=float)
    het = np.clip(pd.to_numeric(window["Het_Freq"], errors="coerce").to_numpy(dtype=float), 0.0, y_max)
    counts, _, _ = np.histogram2d(maf, het, bins=[x_edges, y_edges])
    denom = counts.sum(axis=1, keepdims=True)
    frac = np.divide(counts, denom, out=np.zeros_like(counts, dtype=float), where=denom > 0)
    matrix = np.flipud(frac.T)
    x_labels = [_maf_bin_label(x_edges[i], float(maf_max)) for i in range(int(n_bins))]
    y_labels = [_maf_bin_label(y_edges[i + 1], y_max) for i in range(int(n_bins) - 1, -1, -1)]
    tick = max(1, int(n_bins) // 10)
    plot_heatmap_custom(
        data_matrix=matrix,
        x_labels=x_labels,
        y_labels=y_labels,
        title=title or f"Heterozygosity frequency per MAF (0-{tag})",
        filename=out_file,
        xlabel="Minor allele frequency (MAF)",
        ylabel="Heterozygosity frequency (H / called samples)",
        cbar_label="Fraction of sites",
        x_tick_step=tick,
        y_tick_step=tick,
        cmap=SEQUENTIAL_WHITE_RED,
        gamma=HEATMAP_FRACTION_GAMMA,
        vmax=1.0,
        overlays=overlays,
    )


def plot_maf_het_heatmap_marked(
    sites: pd.DataFrame,
    output_file: str,
    *,
    maf_max: float,
    marked: Sequence[bool] | None = None,
    n_bins: int = MAF_HET_BINS,
    title: str | None = None,
    marked_label: str = "flagged sites",
    marked_color: str = TWO_CATEGORY_BLUE,
) -> None:
    """MAF vs heterozygosity heatmap with flagged sites drawn on top.

    ``sites`` needs ``MAF`` and ``Het_Freq``, computed on one sample panel so the
    cells and the points share a scale. The cells are the fraction of all sites
    in a MAF bin (white-red, same palette and gamma as the release heatmaps);
    ``marked`` selects rows drawn as points in a second colour, which reads as
    "these sites sit here in the same panel".

    Points use heatmap coordinates: a cell index ``i`` spans ``[i, i+1]`` in
    x, while y counts down from ``y_max`` because the matrix is flipped.
    """
    need = ["MAF", "Het_Freq"]
    missing = [col for col in need if col not in sites.columns]
    if missing:
        fail(f"MAF vs heterozygosity heatmap needs {need}; missing {missing}")

    y_max = min(1.0, 2.0 * float(maf_max))
    window = (sites["MAF"] > 0) & (sites["MAF"] <= float(maf_max))
    window &= sites["Het_Freq"].notna()
    subset = sites[window]
    if len(subset) < 10:
        _save_mac_plot_placeholder(
            output_file,
            f"No variants with MAF in (0, {float(maf_max):g}] for heterozygosity heatmap",
        )
        return

    x_edges = np.linspace(0.0, float(maf_max), int(n_bins) + 1)
    y_edges = np.linspace(0.0, y_max, int(n_bins) + 1)
    maf = pd.to_numeric(subset["MAF"], errors="coerce").to_numpy(dtype=float)
    het = np.clip(
        pd.to_numeric(subset["Het_Freq"], errors="coerce").to_numpy(dtype=float),
        0.0,
        y_max,
    )
    counts, _, _ = np.histogram2d(maf, het, bins=[x_edges, y_edges])
    denom = counts.sum(axis=1, keepdims=True)
    frac = np.divide(counts, denom, out=np.zeros_like(counts, dtype=float), where=denom > 0)
    matrix = np.flipud(frac.T)
    x_labels = [_maf_bin_label(x_edges[i], float(maf_max)) for i in range(int(n_bins))]
    y_labels = [_maf_bin_label(y_edges[i + 1], y_max) for i in range(int(n_bins) - 1, -1, -1)]
    tick = max(1, int(n_bins) // 10)

    overlays: list[dict] = []
    n_marked = 0
    if marked is not None:
        flag = np.asarray(marked, dtype=bool)
        if flag.shape[0] != len(sites):
            fail(
                "plot_maf_het_heatmap_marked: marked must align with sites "
                f"({flag.shape[0] if flag.ndim else 0} vs {len(sites)})"
            )
        flag = flag[window.to_numpy()]
        dx = float(maf_max) / float(n_bins)
        dy = y_max / float(n_bins)
        n_marked = int(flag.sum())
        if n_marked:
            overlays.append(
                {
                    "x": maf[flag] / dx,
                    "y": (y_max - het[flag]) / dy,
                    "color": marked_color,
                    "linestyle": "none",
                    "marker": ".",
                    "markersize": 6,
                    "alpha": 0.85,
                    "zorder": 20,
                    "label": f"{marked_label} (n={n_marked:,})",
                }
            )

    note = f"\nmarked: {marked_label} (n={n_marked:,})" if n_marked else ""
    plot_heatmap_custom(
        data_matrix=matrix,
        x_labels=x_labels,
        y_labels=y_labels,
        title=title or f"Heterozygosity frequency per MAF (0-{float(maf_max):g}){note}",
        filename=output_file,
        xlabel="Minor allele frequency (MAF)",
        ylabel="Heterozygosity frequency (H / called samples)",
        cbar_label="Fraction of sites",
        x_tick_step=tick,
        y_tick_step=tick,
        cmap=SEQUENTIAL_WHITE_RED,
        gamma=HEATMAP_FRACTION_GAMMA,
        vmax=1.0,
        overlays=overlays,
    )


def ana_maf_het_freq_heatmap(
    input_file: str,
    output_prefix: str = "variant_mac",
    het_path: str | None = None,
    f_panel: float | None = None,
    alpha: float = RETAIN_ALPHA,
    maf_maxes: Sequence[float] = MAF_HET_MAXES,
    n_bins: int = MAF_HET_BINS,
    alphas: Sequence[float] | None = None,
    f_panels: Sequence[float] | None = None,
) -> None:
    """MAF vs heterozygosity frequency, with the same excess-het lines.

    Heterozygosity frequency is the heterozygous sample count divided by the
    called sample count. One heatmap is written for each MAF window. Each line
    uses ``MAF = MAC / AN`` with AN the median allele count, so the binomial
    frequency is ``(1 - MAF)(1 - F)``. ``f_panels`` draws one line per F at
    the single ``alpha``. Sites are not dropped. Writes
    ``{output_prefix}.heatmap_maf_het.0_{max}.png`` and
    ``{output_prefix}.maf_het.th.tsv``.
    """
    df_raw = load_df_from_plink_gcount(input_file)
    lines = _resolve_excess_het_lines(het_path, f_panel, alpha, alphas, f_panels)
    if lines is None:
        fail("Provide het_path (PLINK2 --het) or f_panel for the MAF vs heterozygosity heatmap")

    sites = _compute_mac_table(df_raw)
    called = pd.to_numeric(sites["Total_Samples"], errors="coerce")
    het_count = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce")
    sites["Het_Freq"] = np.where(called > 0, het_count / called, np.nan)
    alleles = pd.to_numeric(sites["Total_Alleles"], errors="coerce")
    n_med = called.median()
    an_med = alleles.median()
    n_called = float(n_med) if pd.notna(n_med) and float(n_med) > 0 else None
    allele_number = float(an_med) if pd.notna(an_med) and float(an_med) > 0 else None
    stats = {
        "F_panel": lines["f_stat"],
        "F_source": lines["f_source"],
        "p_threshold": lines["p_stat"],
        "n_called": n_called if n_called is not None else float("nan"),
        "allele_number": allele_number if allele_number is not None else float("nan"),
        "line_maf": "MAC/AN",
        "N_sites": int(len(sites)),
        "maf_windows": ",".join(f"{float(item):g}" for item in maf_maxes),
    }
    save_thresholds(stats, f"{output_prefix}.maf_het.th.tsv")
    print(stats)
    for maf_max in maf_maxes:
        maf_max = float(maf_max)
        y_max = min(1.0, 2.0 * maf_max)
        overlays = []
        if n_called is not None and allele_number is not None:
            for index, (f_value, line_alpha, label) in enumerate(lines["specs"]):
                curve_x, curve_y = _het_freq_cutoff_heatmap_coords(
                    maf_max,
                    y_max,
                    int(n_bins),
                    f_value,
                    line_alpha,
                    n_called,
                    allele_number,
                )
                overlays.append(
                    {
                        "x": curve_x,
                        "y": curve_y,
                        "color": _CARRIER_LINE_COLORS[index % len(_CARRIER_LINE_COLORS)],
                        "linestyle": "-",
                        "linewidth": 1.6,
                        "label": label,
                    }
                )
        _plot_maf_het_freq_heatmap(
            sites,
            output_prefix,
            maf_max,
            n_bins=int(n_bins),
            title=(
                f"Heterozygosity frequency per MAF (0-{maf_max:g})\n"
                f"het filter lines at {lines['title_note']}, MAF = MAC/AN"
            ),
            overlays=overlays,
        )


HET_FILTER_PASS = 0
HET_FILTER_FAIL = 1
HET_FILTER_LABELS = {
    HET_FILTER_PASS: "pass het filter",
    HET_FILTER_FAIL: "fail het filter",
}
HET_FILTER_COLORS = {
    HET_FILTER_PASS: "#4c78a8",
    HET_FILTER_FAIL: "#c44e52",
}
HET_FILTER_HUE_ORDER = (
    HET_FILTER_LABELS[HET_FILTER_PASS],
    HET_FILTER_LABELS[HET_FILTER_FAIL],
)
HET_FILTER_COLORS_BY_LABEL = {
    HET_FILTER_LABELS[HET_FILTER_PASS]: HET_FILTER_COLORS[HET_FILTER_PASS],
    HET_FILTER_LABELS[HET_FILTER_FAIL]: HET_FILTER_COLORS[HET_FILTER_FAIL],
}
POPDEP_HET_BINS_X = 250
POPDEP_HET_BINS_Y = 150
_POPDEP_HET_SCATTERS = (
    ("Depth_Mean", "Depth_SD", "Mean Depth", "Depth SD"),
    ("RelativeDepth_Mean", "RelativeDepth_SD", "Relative Mean Depth", "Relative Depth SD"),
    ("Depth_Mean", "Depth_CV", "Mean Depth", "Depth CV"),
    ("RelativeDepth_Mean", "RelativeDepth_CV", "Relative Mean Depth", "Relative Depth CV"),
)


def _sites_with_het_filter_category(sites: pd.DataFrame, alpha: float) -> pd.DataFrame:
    """MAC>0 sites with integer het-filter flag (0=pass drawn first, 1=fail on top)."""
    mac = pd.to_numeric(sites["MAC"], errors="coerce")
    tested = sites[mac > 0].copy()
    p = pd.to_numeric(tested["p_excess"], errors="coerce")
    tested["het_filter"] = np.where(p >= float(alpha), HET_FILTER_PASS, HET_FILTER_FAIL).astype(int)
    return tested


def _join_popdep_het_filter(
    sites: pd.DataFrame,
    popdep: pd.DataFrame,
    alpha: float,
) -> pd.DataFrame:
    tested = _sites_with_het_filter_category(sites, alpha)
    if "ID" not in tested.columns or "ID" not in popdep.columns:
        fail("gcount and popdep tables must both have an ID column")
    depth_cols = [
        "ID",
        "Depth_Mean",
        "Depth_SD",
        "Depth_CV",
        "RelativeDepth_Mean",
        "RelativeDepth_SD",
        "RelativeDepth_CV",
    ]
    missing = [c for c in depth_cols if c not in popdep.columns]
    if missing:
        fail(f"popdep table missing columns: {missing}")
    merged = tested.merge(popdep[depth_cols], on="ID", how="inner")
    for col in depth_cols[1:]:
        merged[col] = pd.to_numeric(merged[col], errors="coerce")
    n_depth = int(merged["Depth_Mean"].notna().sum())
    if n_depth == 0:
        fail(
            "popdep Depth_Mean has 0 numeric values; re-annotate variants from a "
            "tabix popdep grid before plotting het-filter scatters"
        )
    return merged


def ana_popdep_scatter_by_het_filter(
    gcount_file: str,
    popdep_file: str,
    output_prefix: str = "variant.popdep.het_filter",
    het_path: str | None = None,
    f_panel: float | None = None,
    alpha: float = RETAIN_ALPHA,
) -> None:
    """Popdep mean-vs-SD and mean-vs-CV scatters coloured by the wheat excess-het
    retain/drop call.

    Writes linear and log-log JointGrid pairs (scatter plus 100% fill x/y
    marginals: within-bin pass/fail counts). Fail is drawn last; pass and fail
    share the same point alpha. Marginal bins are 250 (x) by 150 (y).
    ``{output_prefix}.scatter_Depth_SD_vs_Depth_Mean.png`` /
    ``{output_prefix}.scatter_Depth_CV_vs_Depth_Mean.png`` (and ``*.log.png``)
    plus the relative-depth equivalents. Pass sites (steelblue) are drawn first;
    fail sites (crimson) on top. Does not emit a filtered pfile.
    """
    df_raw = load_df_from_plink_gcount(gcount_file)
    if het_path:
        f_data = load_median_inbreeding_from_het(het_path)
    elif f_panel is not None:
        f_data = float(f_panel)
    else:
        fail("Provide het_path (PLINK2 --het) or f_panel for popdep het-filter scatters")

    sites = site_excess_het_table(df_raw, f_data)
    popdep = load_df_from_tsv_popdep_info(popdep_file)
    if popdep is None:
        fail(f"Failed to load popdep info: {popdep_file}")
    merged = _join_popdep_het_filter(sites, popdep, alpha)
    n_pass = int((merged["het_filter"] == HET_FILTER_PASS).sum())
    n_fail = int((merged["het_filter"] == HET_FILTER_FAIL).sum())
    print(
        {
            "F_panel": f_data,
            "p_threshold": float(alpha),
            "N_joined": int(len(merged)),
            "N_pass": n_pass,
            "N_fail": n_fail,
        }
    )

    wrote = 0
    for x_col, y_col, x_label, y_label in _POPDEP_HET_SCATTERS:
        plot_df = merged.dropna(subset=[x_col, y_col])
        if plot_df.empty:
            logger.warning("Skipping %s vs %s scatter; no numeric rows", y_col, x_col)
            continue
        for log_axes in (False, True):
            frame = plot_df
            if log_axes:
                frame = plot_df[(plot_df[x_col] > 0) & (plot_df[y_col] > 0)]
                if frame.empty:
                    logger.warning(
                        "Skipping log-log %s vs %s scatter; no positive rows", y_col, x_col
                    )
                    continue
            scale = ", log-log" if log_axes else ""
            stem = f"{output_prefix}.scatter_{y_col}_vs_{x_col}"
            filename = f"{stem}.log.png" if log_axes else f"{stem}.png"
            plot_frame = frame.copy()
            plot_frame["het_filter_label"] = plot_frame["het_filter"].map(HET_FILTER_LABELS)
            plot_joint_regression(
                plot_frame,
                x_col=x_col,
                y_col=y_col,
                group_col="het_filter_label",
                x_label=x_label,
                y_label=y_label,
                filename=filename,
                title=(
                    f"{y_label} vs {x_label} by het filter{scale} "
                    f"(P_excess>={alpha:g}, F={f_data:.4g})"
                ),
                figure_size=(10, 8),
                palette=HET_FILTER_COLORS_BY_LABEL,
                hue_order=HET_FILTER_HUE_ORDER,
                log_x=log_axes,
                log_y=log_axes,
                draw_regression=False,
                alpha=0.25,
                s=4,
                rasterized=True,
                legend_title=None,
                bins_x=POPDEP_HET_BINS_X,
                bins_y=POPDEP_HET_BINS_Y,
                min_points=1,
                marginal_multiple="fill",
                stack_last_on_top=True,
            )
            wrote += 1
    if wrote == 0:
        fail("No popdep het-filter scatters written; depth columns were empty")


def site_excess_het_table(gcount_df: pd.DataFrame, f_panel: float) -> pd.DataFrame:
    """Per-site MAC, H, expected H, excess-het tail probability, and all-het flag."""
    return _annotate_excess_het(_compute_mac_table(gcount_df), f_panel)


def _annotate_excess_het(mac_df: pd.DataFrame, f_panel: float) -> pd.DataFrame:
    out = mac_df.copy()
    mac = pd.to_numeric(out["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    h = pd.to_numeric(out["HET_REF_ALT_CTS"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n = pd.to_numeric(out["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    f = _clip_f(f_panel)
    out["H"] = h
    out["F_panel"] = f
    out["E_H"] = mac * (1.0 - mac / np.clip(2.0 * n, 1.0, None)) * (1.0 - f)
    out["p_excess"] = p_excess_het_binomial(h, mac, f, n_diploid=n)
    out["all_het_low_mac"] = (mac > 0) & (mac <= ALL_HET_MAC_MAX) & np.isclose(h, mac)
    return out


def sweep_excess_het_thresholds(
    sites: pd.DataFrame,
    f_panel: float,
    thresholds: Sequence[float] = DEFAULT_P_THRESHOLDS,
    f_source: str = "supplied",
) -> pd.DataFrame:
    """Retain/drop counts at each tail-probability threshold (tested sites: MAC>0)."""
    tested = sites[pd.to_numeric(sites["MAC"], errors="coerce") > 0].copy()
    n_tested = int(len(tested))
    n_all_het = int(tested["all_het_low_mac"].sum()) if "all_het_low_mac" in tested.columns else 0
    p = pd.to_numeric(tested["p_excess"], errors="coerce") if n_tested else pd.Series(dtype=float)
    rows = []
    for alpha in thresholds:
        alpha_f = float(alpha)
        n_retain = int((p >= alpha_f).sum()) if n_tested else 0
        n_drop = n_tested - n_retain
        rows.append(
            {
                "f_source": f_source,
                "f_panel": float(f_panel),
                "p_threshold": alpha_f,
                "n_tested": n_tested,
                "n_retain": n_retain,
                "n_drop": n_drop,
                "frac_retain": (n_retain / n_tested) if n_tested else np.nan,
                "n_all_het_mac_le_10": n_all_het,
            }
        )
    return pd.DataFrame(rows)


def sweep_excess_het_by_mac(
    sites: pd.DataFrame,
    f_panel: float,
    thresholds: Sequence[float] = DEFAULT_P_THRESHOLDS,
    f_source: str = "supplied",
) -> pd.DataFrame:
    """Retain counts stratified by MAC bin at each threshold."""
    tested = sites[pd.to_numeric(sites["MAC"], errors="coerce") > 0].copy()
    if tested.empty:
        return pd.DataFrame(
            columns=[
                "f_source",
                "f_panel",
                "p_threshold",
                "mac_bin",
                "n_tested",
                "n_retain",
                "n_drop",
                "frac_retain",
            ]
        )
    tested = tested.copy()
    tested["mac_bin"] = tested["MAC"].astype(int).map(_mac_stratum)
    rows = []
    for alpha in thresholds:
        alpha_f = float(alpha)
        keep = pd.to_numeric(tested["p_excess"], errors="coerce") >= alpha_f
        for mac_bin, grp in tested.groupby("mac_bin", sort=False):
            n_tested = int(len(grp))
            n_retain = int(keep.loc[grp.index].sum())
            rows.append(
                {
                    "f_source": f_source,
                    "f_panel": float(f_panel),
                    "p_threshold": alpha_f,
                    "mac_bin": mac_bin,
                    "n_tested": n_tested,
                    "n_retain": n_retain,
                    "n_drop": n_tested - n_retain,
                    "frac_retain": (n_retain / n_tested) if n_tested else np.nan,
                }
            )
    order = [str(i) for i in range(1, 6)] + ["6-10", "11-20", "21-50", "51-100", ">100"]
    out = pd.DataFrame(rows)
    out["mac_bin"] = pd.Categorical(out["mac_bin"], categories=order, ordered=True)
    return out.sort_values(["p_threshold", "mac_bin"]).reset_index(drop=True)


def max_allowed_het_table(
    f_panel: float,
    alpha: float = 1e-6,
    mac_max: int = MAC_MAX_ALLOWED_TABLE,
    n_diploid: float | None = None,
) -> pd.DataFrame:
    rows = []
    for mac in range(1, int(mac_max) + 1):
        allowed = max_allowed_het(mac, f_panel, alpha, n_diploid=n_diploid)
        e_h = mac * (1.0 - f_panel) if n_diploid is None else mac * (1.0 - mac / (2.0 * n_diploid)) * (1.0 - f_panel)
        rows.append(
            {
                "MAC": mac,
                "f_panel": float(f_panel),
                "p_threshold": float(alpha),
                "E_H": e_h,
                "max_allowed_H": allowed,
            }
        )
    return pd.DataFrame(rows)


def _parse_float_list(raw: str | Sequence[float] | None, default: Sequence[float]) -> tuple[float, ...]:
    if raw is None:
        return tuple(float(x) for x in default)
    if isinstance(raw, str):
        parts = [p.strip() for p in raw.split(",") if p.strip()]
        return tuple(float(p) for p in parts)
    return tuple(float(x) for x in raw)


def _all_het_flag_summary(sites: pd.DataFrame) -> pd.DataFrame:
    tested = sites[pd.to_numeric(sites["MAC"], errors="coerce") > 0]
    low = tested[(tested["MAC"] >= 1) & (tested["MAC"] <= ALL_HET_MAC_MAX)].copy()
    if low.empty:
        return pd.DataFrame({"MAC": [], "n_sites": [], "n_all_het": [], "frac_all_het": []})
    low["MAC"] = low["MAC"].astype(int)
    grouped = (
        low.groupby("MAC", sort=True)
        .agg(n_sites=("MAC", "size"), n_all_het=("all_het_low_mac", "sum"))
        .reset_index()
    )
    grouped["frac_all_het"] = grouped["n_all_het"] / grouped["n_sites"]
    return grouped


def _plot_retain_sweep(sweep: pd.DataFrame, output_prefix: str) -> None:
    work = sweep.copy()
    work["neg_log10_p"] = -np.log10(pd.to_numeric(work["p_threshold"], errors="coerce"))
    work["f_label"] = work.apply(
        lambda r: f"F={r['f_panel']:.4g} ({r['f_source']})",
        axis=1,
    )
    wide_frac = work.pivot_table(
        index="neg_log10_p",
        columns="f_label",
        values="frac_retain",
        aggfunc="first",
    ).sort_index().reset_index()
    y_specs = [
        {"y_col": col, "label": col, "linewidth": 1.5, "marker": "o"}
        for col in wide_frac.columns
        if col != "neg_log10_p"
    ]
    if y_specs:
        plot_multi_line_series(
            wide_frac,
            x_col="neg_log10_p",
            y_specs=y_specs,
            title="Sites retained vs excess-heterozygosity tail threshold",
            filename=f"{output_prefix}.sweep.frac_retain.png",
            x_label="-log10(P_excess threshold)",
            y_label="Fraction of MAC>0 sites retained",
        )
    wide_n = work.pivot_table(
        index="neg_log10_p",
        columns="f_label",
        values="n_retain",
        aggfunc="first",
    ).sort_index().reset_index()
    y_specs_n = [
        {"y_col": col, "label": col, "linewidth": 1.5, "marker": "o"}
        for col in wide_n.columns
        if col != "neg_log10_p"
    ]
    if y_specs_n:
        plot_multi_line_series(
            wide_n,
            x_col="neg_log10_p",
            y_specs=y_specs_n,
            title="Number of sites retained vs excess-heterozygosity tail threshold",
            filename=f"{output_prefix}.sweep.n_retain.png",
            x_label="-log10(P_excess threshold)",
            y_label="Sites retained (MAC>0)",
        )


def ana_mac_het_excess_sweep(
    input_file: str,
    output_prefix: str = "variant_mac_het",
    het_path: str | None = None,
    f_panel: float | None = None,
    f_grid: str | Sequence[float] | None = DEFAULT_F_GRID,
    thresholds: str | Sequence[float] | None = DEFAULT_P_THRESHOLDS,
) -> None:
    """Sweep wheat excess-het tail thresholds on a PLINK2 gcount table.

    Writes retain/drop tables and plots. Does not emit a filtered pfile.
    """
    logger.info("Excess-het probability sweep: %s", input_file)
    df_raw = load_df_from_plink_gcount(input_file)
    f_values = list(_parse_float_list(f_grid, DEFAULT_F_GRID))
    p_values = _parse_float_list(thresholds, DEFAULT_P_THRESHOLDS)

    f_data: float | None = None
    f_source_data = "het_median"
    if het_path:
        f_data = load_median_inbreeding_from_het(het_path)
        logger.info("F_panel median from %s: %s", het_path, f_data)
    elif f_panel is not None:
        f_data = float(f_panel)
        f_source_data = "supplied"
    if f_data is None:
        fail("Provide het_path (PLINK2 --het) or f_panel to run the excess-het sweep")

    preview = _compute_mac_table(df_raw)
    n_tested_preview = int((pd.to_numeric(preview["MAC"], errors="coerce") > 0).sum())
    p_list = list(p_values)
    if n_tested_preview:
        bonf = 0.05 / n_tested_preview
        if all(abs(bonf - t) > 0 for t in p_list):
            p_list.append(bonf)
    p_values = tuple(sorted(set(p_list)))

    models: list[tuple[str, float]] = [(f_source_data, f_data)]
    for f_g in f_values:
        if abs(f_g - f_data) > 1e-9:
            models.append(("grid", float(f_g)))

    sweep_frames = []
    mac_frames = []
    sites_data = None
    for source, f_val in models:
        sites = _annotate_excess_het(preview, f_val)
        if source == f_source_data:
            sites_data = sites
        sweep_frames.append(sweep_excess_het_thresholds(sites, f_val, p_values, f_source=source))
        mac_frames.append(sweep_excess_het_by_mac(sites, f_val, p_values, f_source=source))

    sweep = pd.concat(sweep_frames, ignore_index=True)
    by_mac = pd.concat(mac_frames, ignore_index=True)
    save_df_to_tsv(sweep, f"{output_prefix}.sweep.tsv", float_format=_FLOAT_TSV)
    save_df_to_tsv(by_mac, f"{output_prefix}.sweep_by_mac.tsv", float_format=_FLOAT_TSV)

    n_median = float(np.nanmedian(pd.to_numeric(sites_data["Total_Samples"], errors="coerce")))
    allowed = max_allowed_het_table(f_data, alpha=1e-6, n_diploid=n_median if np.isfinite(n_median) else None)
    save_df_to_tsv(allowed, f"{output_prefix}.max_allowed_het.1e-6.tsv", float_format=_FLOAT_TSV)

    flag_summary = _all_het_flag_summary(sites_data)
    save_df_to_tsv(flag_summary, f"{output_prefix}.all_het_flag.info.tsv", float_format=_FLOAT_TSV)

    n_tested = int((pd.to_numeric(sites_data["MAC"], errors="coerce") > 0).sum())
    n_all_het = int(sites_data["all_het_low_mac"].sum())
    stats = {
        "F_panel": f_data,
        "F_source": f_source_data,
        "N_median": n_median,
        "N_tested_MAC_gt_0": n_tested,
        "N_all_het_MAC_le_10": n_all_het,
        "Frac_all_het_MAC_le_10": (n_all_het / n_tested) if n_tested else 0.0,
        "Bonferroni_0.05": (0.05 / n_tested) if n_tested else np.nan,
    }
    save_thresholds(stats, f"{output_prefix}.th.tsv")
    print(stats)
    print(sweep.to_string(index=False))

    _plot_retain_sweep(sweep, output_prefix)
    if not flag_summary.empty:
        plot_bar_chart(
            names=[str(x) for x in flag_summary["MAC"].tolist()],
            values=flag_summary["n_all_het"].astype(float).tolist(),
            title="Sites with all minor alleles in heterozygotes (MAC 1-10; flagged, not deleted)",
            ylabel="Site count",
            filename=f"{output_prefix}.all_het_flag.png",
            ylim=None,
        )
    plot_bar_chart(
        names=allowed["MAC"].astype(str).tolist()[:: max(1, len(allowed) // 20)],
        values=allowed["max_allowed_H"].astype(float).tolist()[:: max(1, len(allowed) // 20)],
        title=f"Max allowed heterozygotes at P_excess>=1e-6 (F={f_data:.4g})",
        ylabel="Max H retained",
        filename=f"{output_prefix}.max_allowed_het.1e-6.png",
        ylim=None,
        rotate_xlabels=45,
    )
    logger.info("Wrote excess-het sweep under %s (no filtered pfile)", output_prefix)


def combine_mac_het_excess_sweeps(
    sweep_files: Sequence[str],
    output_prefix: str = "all.variant.mac_het",
) -> None:
    """Sum per-subgenome retain/drop sweeps into a panel-wide table and plot."""
    if not sweep_files:
        fail("No sweep TSV files to combine")
    frames = [pd.read_csv(path, sep="\t") for path in sweep_files]
    df = pd.concat(frames, ignore_index=True)
    grouped = (
        df.groupby(["f_source", "f_panel", "p_threshold"], as_index=False)
        .agg(
            n_tested=("n_tested", "sum"),
            n_retain=("n_retain", "sum"),
            n_drop=("n_drop", "sum"),
            n_all_het_mac_le_10=("n_all_het_mac_le_10", "sum"),
        )
        .sort_values(["f_source", "f_panel", "p_threshold"])
        .reset_index(drop=True)
    )
    grouped["frac_retain"] = grouped["n_retain"] / grouped["n_tested"]
    save_df_to_tsv(grouped, f"{output_prefix}.sweep.tsv", float_format=_FLOAT_TSV)
    _plot_retain_sweep(grouped, output_prefix)
    print(grouped.to_string(index=False))


# Drop-curve grid: F 0.00 to 0.99 in 0.01 steps, and -log10(P) 1.0 to 12.0 in
# 0.1 steps at F 0.95. Both are written as "start,stop,step".
DROP_CURVE_F_GRID = (0.0, 0.99, 0.01)
DROP_CURVE_P_NEGLOG10 = (1.0, 12.0, 0.1)
DROP_CURVE_FIXED_F = 0.95
DROP_CURVE_PANEL_LABEL = "All"
DROP_CURVE_COLORS = {
    "A": SUBGENOME_COLORS["A"],
    "B": SUBGENOME_COLORS["B"],
    "D": SUBGENOME_COLORS["D"],
    "Others": "0.55",
    DROP_CURVE_PANEL_LABEL: "#111111",
}


def _linspace_spec(
    raw: str | Sequence[float] | None,
    default: Sequence[float],
) -> tuple[float, ...]:
    """Expand a ``start,stop,step`` spec, or pass an explicit value list through."""
    values = _parse_float_list(raw, default)
    if len(values) == 3 and values[2] > 0:
        start, stop, step = values
        n_steps = int(round((stop - start) / step)) + 1
        return tuple(round(start + step * index, 6) for index in range(max(n_steps, 1)))
    return values


def _drop_mask(
    mac: np.ndarray,
    het: np.ndarray,
    n_called: np.ndarray,
    f_panel: float,
    alpha: float,
) -> np.ndarray:
    tail = p_excess_het_binomial(het, mac, float(f_panel), n_diploid=n_called)
    return (mac > 0) & (np.asarray(tail, dtype=float) < float(alpha))


def _curve_columns(
    labels: Sequence[str],
    counts: dict[str, tuple[int, int]],
) -> dict[str, float | int]:
    """Percent dropped and raw drop count per label, in input order."""
    out: dict[str, float | int] = {}
    for label in [*labels, DROP_CURVE_PANEL_LABEL]:
        n_drop, n_tested = counts[label]
        out[label] = (100.0 * n_drop / n_tested) if n_tested else np.nan
        out[f"{label}_n_drop"] = int(n_drop)
    return out


def _site_arrays(sites: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    het = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n_called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    return mac, het, n_called


def drop_fraction_curve_by_f(
    sites_by_label: dict[str, pd.DataFrame],
    f_values: Sequence[float],
    alpha: float = RETAIN_ALPHA,
) -> pd.DataFrame:
    """Percent of tested sites dropped at each F, per panel and pooled."""
    labels = list(sites_by_label)
    frames = {label: _site_arrays(frame) for label, frame in sites_by_label.items()}
    pooled = tuple(np.concatenate([frames[label][index] for label in labels]) for index in range(3))
    rows = []
    for f_panel in f_values:
        counts: dict[str, tuple[int, int]] = {}
        for label in labels:
            mac, het, n_called = frames[label]
            counts[label] = (
                int(_drop_mask(mac, het, n_called, f_panel, alpha).sum()),
                int((mac > 0).sum()),
            )
        pooled_drop = int(_drop_mask(pooled[0], pooled[1], pooled[2], f_panel, alpha).sum())
        counts[DROP_CURVE_PANEL_LABEL] = (pooled_drop, int((pooled[0] > 0).sum()))
        row = {"F": float(f_panel)}
        row.update(_curve_columns(labels, counts))
        rows.append(row)
    return pd.DataFrame(rows)


def drop_fraction_curve_by_p(
    sites_by_label: dict[str, pd.DataFrame],
    f_panel: float,
    thresholds: Sequence[float],
) -> pd.DataFrame:
    """Percent of tested sites dropped at each P threshold, with F fixed."""
    labels = list(sites_by_label)
    frames = {label: _site_arrays(frame) for label, frame in sites_by_label.items()}
    pooled = tuple(np.concatenate([frames[label][index] for label in labels]) for index in range(3))
    tails = {}
    for label in labels:
        mac, het, n_called = frames[label]
        tails[label] = (
            np.asarray(p_excess_het_binomial(het, mac, float(f_panel), n_diploid=n_called), dtype=float),
            mac > 0,
        )
    pooled_tail = np.asarray(
        p_excess_het_binomial(pooled[1], pooled[0], float(f_panel), n_diploid=pooled[2]),
        dtype=float,
    )
    pooled_tested = pooled[0] > 0
    rows = []
    for threshold in thresholds:
        counts: dict[str, tuple[int, int]] = {}
        for label in labels:
            tail, tested = tails[label]
            counts[label] = (int((tested & (tail < float(threshold))).sum()), int(tested.sum()))
        counts[DROP_CURVE_PANEL_LABEL] = (
            int((pooled_tested & (pooled_tail < float(threshold))).sum()),
            int(pooled_tested.sum()),
        )
        neglog10 = float(-np.log10(threshold))
        row = {"neglog10_p": neglog10, "p_threshold": float(threshold)}
        row.update(_curve_columns(labels, counts))
        rows.append(row)
    return pd.DataFrame(rows)


def _drop_curve_y_specs(labels: Sequence[str], frame: pd.DataFrame) -> list[dict]:
    specs = []
    for label in [*labels, DROP_CURVE_PANEL_LABEL]:
        if label not in frame.columns:
            continue
        specs.append(
            {
                "y_col": label,
                "label": label,
                "color": DROP_CURVE_COLORS.get(label, "#333333"),
                "linewidth": 2.2 if label == DROP_CURVE_PANEL_LABEL else 1.6,
            }
        )
    return specs


def ana_mac_het_drop_curves(
    gcount_paths: dict[str, str] | Sequence[tuple[str, str]],
    output_prefix: str = "test_v2",
    *,
    alpha: float = RETAIN_ALPHA,
    f_grid: str | Sequence[float] | None = DROP_CURVE_F_GRID,
    p_neglog10: str | Sequence[float] | None = DROP_CURVE_P_NEGLOG10,
    f_panel: float = DROP_CURVE_FIXED_F,
) -> None:
    """Write the drop-share curve versus F and versus P for one panel.

    ``gcount_paths`` maps a subgenome label (A, B, D, Others) to its PLINK2
    gcount table. Counts are per subgenome plus a pooled ``All`` column, so the
    percent is relative to that panel's tested sites (MAC > 0).
    """
    items = list(gcount_paths.items()) if isinstance(gcount_paths, dict) else list(gcount_paths)
    if not items:
        fail("Provide at least one labelled gcount table for the drop curves")
    sites_by_label: dict[str, pd.DataFrame] = {}
    for label, path in items:
        sites_by_label[label] = _compute_mac_table(load_df_from_plink_gcount(str(path)))
        logger.info("%s: %s tested sites", label, int((sites_by_label[label]["MAC"] > 0).sum()))

    labels = list(sites_by_label)
    f_values = _linspace_spec(f_grid, DROP_CURVE_F_GRID)
    neglog10_values = _linspace_spec(p_neglog10, DROP_CURVE_P_NEGLOG10)
    thresholds = [float(10.0 ** -value) for value in neglog10_values]

    by_f = drop_fraction_curve_by_f(sites_by_label, f_values, alpha=float(alpha))
    by_p = drop_fraction_curve_by_p(sites_by_label, float(f_panel), thresholds)

    save_df_to_tsv(by_f, f"{output_prefix}.f_drop_curve.tsv", float_format="%.6f")
    save_df_to_tsv(by_p, f"{output_prefix}.p_drop_curve.f{f_panel:g}.tsv", float_format="%.6e")

    plot_multi_line_series(
        by_f,
        "F",
        _drop_curve_y_specs(labels, by_f),
        title=f"Sites dropped versus inbreeding coefficient F (P_excess < {float(alpha):g})",
        filename=f"{output_prefix}.f_drop_curve.png",
        x_label="Inbreeding coefficient F",
        y_label="Sites dropped (%)",
        figure_size=(10, 6),
    )
    plot_multi_line_series(
        by_p,
        "neglog10_p",
        _drop_curve_y_specs(labels, by_p),
        title=f"Sites dropped versus excess-het P threshold (F = {float(f_panel):g})",
        filename=f"{output_prefix}.p_drop_curve.f{f_panel:g}.png",
        x_label="-log10(P_excess threshold)",
        y_label="Sites dropped (%)",
        figure_size=(10, 6),
    )
    logger.info("Wrote drop curves under %s", output_prefix)
