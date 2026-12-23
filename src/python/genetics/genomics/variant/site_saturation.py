"""Sample-size saturation of a variant site library.

Given per-site genotype counts of an existing site set, this module estimates
how many of those sites stay polymorphic when only ``N`` individuals are
available. That answers "how large a site library can N samples carry?" without
re-extracting a subsample per ``N``.
For ``N`` individuals drawn uniformly without replacement out of ``T`` samples,
a site with ``e`` heterozygous and ``a`` homozygous-alt carriers stays
monomorphic with probability

    P0 = C(T - e - a, N) / C(T, N),

and carries exactly one alt allele with probability

    P1 = e * C(T - e - a, N - 1) / C(T, N).

Missing genotypes are treated as non-carriers, which is what a genotype-count
based estimate can express. Therefore

    E[polymorphic, MAC >= 1] = sum(1 - P0)
    E[polymorphic, MAC >= 2] = sum(1 - P0 - P1).

Combinatorial terms are evaluated from a ``log(i!)`` lookup table because both
arguments are bounded by ``T``, so a multi-million-site set stays cheap.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln

from infra.utils.graph import (
    LEGEND_FONT_SIZE,
    TWO_CATEGORY_COLORS,
    plot_dual_axis_line_series,
    plot_multi_line_series,
)
from infra.utils.io import save_df_to_tsv

GCOUNT_COLUMNS = ("hom_ref", "het", "hom_alt", "missing")


def load_gcount(path: str | Path) -> pd.DataFrame:
    """Read one PLINK2 ``.gcount`` file into four integer count columns."""

    frame = pd.read_csv(path, sep="\t").rename(
        columns={
            "HOM_REF_CT": "hom_ref",
            "HET_REF_ALT1_CT": "het",
            "HOM_ALT1_CT": "hom_alt",
            "MISSING_CT": "missing",
        }
    )
    missing = [name for name in GCOUNT_COLUMNS if name not in frame.columns]
    if missing:
        raise ValueError(f"{path}: missing genotype-count columns {missing}")
    out = frame.loc[:, list(GCOUNT_COLUMNS)].copy()
    for name in GCOUNT_COLUMNS:
        out[name] = pd.to_numeric(out[name], errors="coerce").fillna(0).astype(np.int64)
    return out


def combine_gcounts(paths) -> pd.DataFrame:
    """Concatenate the four count columns of several ``.gcount`` files."""

    frames = [load_gcount(path) for path in paths]
    if not frames:
        raise ValueError("combine_gcounts: no genotype-count files given")
    return pd.concat(frames, ignore_index=True)


def _log_factorial_table(total_samples: int) -> np.ndarray:
    """``table[i] = log(i!)`` for ``i`` up to ``total_samples``."""

    values = np.arange(total_samples + 1, dtype=float)
    return gammaln(values + 1.0)


def rarefaction_polymorphic_counts(
    counts: pd.DataFrame,
    sample_sizes,
    *,
    total_samples: int | None = None,
) -> pd.DataFrame:
    """Expected polymorphic site counts for each requested sample size.

    ``counts`` holds the ``hom_ref`` / ``het`` / ``hom_alt`` / ``missing``
    genotype counts of every site in the full set. ``total_samples`` defaults
    to the per-site called-plus-missing total, which must be constant.

    Both expectations depend on the site only through ``n0`` (non-carriers) and,
    for the single-alt-allele term, through ``het``. Grouping the sites by
    ``n0`` first makes the whole curve ``O(sites + sample_sizes * total)``
    instead of ``O(sites * sample_sizes)``, which matters for a 10-million-site
    discovery set with 140 sample sizes.
    """

    hom_ref = counts["hom_ref"].to_numpy(dtype=np.int64)
    het = counts["het"].to_numpy(dtype=np.int64)
    hom_alt = counts["hom_alt"].to_numpy(dtype=np.int64)
    missing = counts["missing"].to_numpy(dtype=np.int64)

    per_site_total = hom_ref + het + hom_alt + missing
    observed_totals = np.unique(per_site_total)
    if observed_totals.size != 1:
        raise ValueError(
            "rarefaction: genotype counts do not add up to one sample total "
            f"(observed totals: {observed_totals[:5].tolist()}"
            f"{'...' if observed_totals.size > 5 else ''})"
        )
    if total_samples is None:
        total_samples = int(observed_totals[0])
    elif int(observed_totals[0]) != int(total_samples):
        raise ValueError(
            "rarefaction: genotype counts do not add up to "
            f"{total_samples} samples (observed total {int(observed_totals[0])})"
        )
    total_samples = int(total_samples)

    n_noncarrier = total_samples - (het + hom_alt)
    if np.any(n_noncarrier < 0):
        raise ValueError("rarefaction: more carriers than samples on some site")

    # sites_by_n0[n0] = number of sites with n0 non-carriers;
    # het_by_n0[n0]   = sum of heterozygous carriers over those sites.
    axis = np.arange(total_samples + 1, dtype=np.int64)
    sites_by_n0 = np.bincount(n_noncarrier, minlength=total_samples + 1).astype(float)
    het_by_n0 = np.bincount(n_noncarrier, weights=het, minlength=total_samples + 1)
    n_sites_total = float(sites_by_n0.sum())

    log_fact = _log_factorial_table(total_samples)
    log_total = float(log_fact[total_samples])

    def _log_choose_over_denom(k: int, n_samples: int) -> np.ndarray:
        """``log C(n0, k) - log C(T, N)`` per ``n0``; ``-inf`` when ``n0 < k``."""

        out = np.full(axis.shape, -np.inf, dtype=float)
        ok = axis >= k
        n0 = axis[ok]
        out[ok] = (
            log_fact[n0]
            - log_fact[n0 - k]
            - log_fact[k]
            - log_total
            + log_fact[n_samples]
            + log_fact[total_samples - n_samples]
        )
        return out

    rows = []
    for n_samples in sample_sizes:
        n_samples = int(n_samples)
        if n_samples < 1 or n_samples > total_samples:
            raise ValueError(f"rarefaction: N={n_samples} outside 1..{total_samples}")
        p0 = np.exp(_log_choose_over_denom(n_samples, n_samples))
        # P1 = het * C(n0, N - 1) / C(T, N).
        single_alt = np.exp(_log_choose_over_denom(n_samples - 1, n_samples))
        n_single = float(np.sum(sites_by_n0 * p0))
        n_multi = float(np.sum(het_by_n0 * single_alt))
        rows.append(
            {
                "n_samples": n_samples,
                "n_mac1": n_sites_total - n_single,
                "n_mac2": n_sites_total - n_single - n_multi,
            }
        )

    curve = pd.DataFrame(rows)
    curve["n_sites_total"] = int(n_sites_total)
    curve["frac_mac1"] = curve["n_mac1"] / n_sites_total
    curve["frac_mac2"] = curve["n_mac2"] / n_sites_total
    return curve


LIBRARY_SERIES = (
    ("mac1_m", "n_mac1", "MAC >= 1 (any alt allele)", "MAC >= 1", "steelblue", "o"),
    ("mac2_m", "n_mac2", "MAC >= 2 (>= 2 alt alleles)", "MAC >= 2", "darkorange", "s"),
)


def _library_marker_specs(plot_frame: pd.DataFrame, n_samples: int) -> dict:
    """Vertical reference line plus one percentage label per library series.

    ``plot_frame`` must already hold the plotted y columns (millions of sites)
    and ``n_sites_total``, so each label sits on its own curve at ``n_samples``.
    """

    row = plot_frame.loc[plot_frame["n_samples"] == n_samples]
    if row.empty:
        raise ValueError(
            f"annotate_sample_size={n_samples} is not one of the computed sample sizes"
        )
    row = row.iloc[0]
    n_sites = float(row["n_sites_total"])
    dy_offsets = (8.0, -8.0)
    annotations = [
        {
            "x": int(n_samples),
            "y": float(row[y_col]),
            "text": f"{short}: {float(row[count_col]) / n_sites * 100.0:.1f}%",
            "color": color,
            "dx": 8.0,
            "dy": dy_offsets[index % len(dy_offsets)],
            "fontsize": LEGEND_FONT_SIZE,
        }
        for index, (y_col, count_col, _label, short, color, _marker) in enumerate(LIBRARY_SERIES)
    ]
    return {
        "vlines": [
            {
                "x": int(n_samples),
                "label": f"{int(n_samples):,} samples",
                "color": "dimgrey",
                "linestyle": "--",
                "linewidth": 1.2,
            }
        ],
        "annotations": annotations,
    }


def _plot_library_curve(
    curve: pd.DataFrame,
    title: str,
    filename: str,
    x_label: str = "Samples",
    annotate_sample_size: int | None = None,
) -> None:
    plot_frame = curve.copy()
    plot_frame["mac1_m"] = plot_frame["n_mac1"] / 1e6
    plot_frame["mac2_m"] = plot_frame["n_mac2"] / 1e6
    markers = (
        _library_marker_specs(plot_frame, annotate_sample_size) if annotate_sample_size else {}
    )
    plot_multi_line_series(
        plot_frame,
        "n_samples",
        [
            {
                "y_col": y_col,
                "label": label,
                "color": color,
                "marker": marker,
            }
            for y_col, _count_col, label, _short, color, marker in LIBRARY_SERIES
        ],
        title=title,
        filename=filename,
        x_label=x_label,
        y_label="Polymorphic library sites (millions)",
        figure_size=(9, 6),
        vlines=markers.get("vlines"),
        annotations=markers.get("annotations"),
    )


def _plot_discovery_curve(
    curve: pd.DataFrame,
    title: str,
    filename: str,
    y_label: str,
    x_label: str = "Samples",
    annotate_sample_size: int | None = None,
) -> None:
    plot_frame = curve.copy()
    plot_frame["sites_m"] = plot_frame["n_sites_est"] / 1e6
    plot_frame["frac_pct"] = plot_frame["frac_of_full"] * 100.0
    vlines = None
    annotations = None
    if annotate_sample_size:
        row = plot_frame.loc[plot_frame["n_samples"] == annotate_sample_size]
        if row.empty:
            raise ValueError(
                f"annotate_sample_size={annotate_sample_size} is not one of the computed sample sizes"
            )
        row = row.iloc[0]
        vlines = [
            {
                "x": int(annotate_sample_size),
                "label": f"{int(annotate_sample_size):,} samples",
                "color": "dimgrey",
                "linestyle": "--",
                "linewidth": 1.2,
            }
        ]
        annotations = [
            {
                "x": int(annotate_sample_size),
                "y": float(row["frac_pct"]),
                "text": f"{float(row['frac_pct']):.1f}% of all sites",
                "color": "dimgrey",
                "axis": "right",
                "dx": 8.0,
                "dy": 12.0,
                "fontsize": LEGEND_FONT_SIZE,
            }
        ]
    plot_dual_axis_line_series(
        plot_frame,
        "n_samples",
        {
            "y_col": "sites_m",
            "label": "Estimated variable sites",
            "color": "seagreen",
            "marker": "o",
            "y_label": y_label,
        },
        {
            "y_col": "frac_pct",
            "label": "% of the full-sample total",
            "color": "dimgrey",
            "linestyle": "--",
            "y_label": "Share of the full-sample total (%)",
        },
        title=title,
        filename=filename,
        x_label=x_label,
        figure_size=(9, 6),
        vlines=vlines,
        annotations=annotations,
    )


def run_site_saturation(
    library_gcount_paths,
    discovery_gcount_paths,
    output_dir: str | Path,
    *,
    sample_sizes,
    total_samples: int,
    library_label: str,
    discovery_label: str,
    discovery_scale: float | None = None,
    library_title: str | None = None,
    discovery_title: str | None = None,
    x_label: str = "Samples",
    annotate_sample_size: int | None = None,
) -> dict:
    """Write TSV/PNG saturation curves for a fixed library and a discovery set.

    ``library_gcount_paths`` is the already restricted site library (its sites
    only need the "does it stay polymorphic" question). ``discovery_gcount_paths``
    is a thinned discovery set; when ``discovery_scale`` is given (the inverse of
    the thin rate) its counts are scaled back to the unthinned total.

    Files are named ``<label>.saturation.{tsv,png}`` so several site sets can be
    published side by side in one stats folder.
    """

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    library_stem = f"{library_label}.saturation"
    discovery_stem = f"{discovery_label}.saturation"

    library_counts = combine_gcounts(library_gcount_paths)
    library_curve = rarefaction_polymorphic_counts(
        library_counts, sample_sizes, total_samples=total_samples
    )
    library_tsv = out_dir / f"{library_stem}.tsv"
    save_df_to_tsv(library_curve, str(library_tsv), float_format="%.4f", na_rep="")
    _plot_library_curve(
        library_curve,
        library_title or f"{library_label}: library sites polymorphic in N samples",
        str(out_dir / f"{library_stem}.png"),
        x_label=x_label,
        annotate_sample_size=annotate_sample_size,
    )

    discovery_counts = combine_gcounts(discovery_gcount_paths)
    discovery_curve = rarefaction_polymorphic_counts(
        discovery_counts, sample_sizes, total_samples=total_samples
    )
    scale = float(discovery_scale) if discovery_scale else 1.0
    discovery_curve["n_sites_est"] = discovery_curve["n_mac2"] * scale
    discovery_curve["frac_of_full"] = (
        discovery_curve["n_mac2"] / discovery_curve["n_mac2"].iloc[-1]
    )
    discovery_tsv = out_dir / f"{discovery_stem}.tsv"
    save_df_to_tsv(discovery_curve, str(discovery_tsv), float_format="%.4f", na_rep="")
    _plot_discovery_curve(
        discovery_curve,
        discovery_title or f"{discovery_label}: variable sites discovered by N samples",
        str(out_dir / f"{discovery_stem}.png"),
        y_label="Estimated variable sites (millions)",
        x_label=x_label,
        annotate_sample_size=annotate_sample_size,
    )

    print(
        f"library {library_label}: {int(library_curve['n_sites_total'].iloc[0]):,} sites, "
        f"N={total_samples} -> {library_curve['n_mac1'].iloc[-1]:,.0f} MAC>=1, "
        f"{library_curve['n_mac2'].iloc[-1]:,.0f} MAC>=2"
    )
    print(
        f"discovery {discovery_label}: "
        f"{int(discovery_curve['n_sites_total'].iloc[0]):,} scored sites "
        f"(scale x{scale:g}), N={total_samples} -> "
        f"{discovery_curve['n_sites_est'].iloc[-1]:,.0f} estimated"
    )
    return {
        "library_tsv": str(library_tsv),
        "library_png": str(out_dir / f"{library_stem}.png"),
        "discovery_tsv": str(discovery_tsv),
        "discovery_png": str(out_dir / f"{discovery_stem}.png"),
    }


def merge_mac1_share_curves(curves) -> pd.DataFrame:
    """Align several library curves on ``n_samples`` and express MAC>=1 as a share.

    ``curves`` is a sequence of ``(label, curve)``. The share is
    ``100 * n_mac1 / n_sites_total``, which normalises sets of different size so
    two sampling schemes can be compared on one axis. Each label contributes
    ``n_sites_<label>`` and ``pct_mac1_<label>`` columns.
    """

    merged = None
    for label, curve in curves:
        frame = curve.loc[:, ["n_samples", "n_mac1", "n_sites_total"]].copy()
        frame = frame.rename(
            columns={
                "n_mac1": f"n_mac1_{label}",
                "n_sites_total": f"n_sites_{label}",
            }
        )
        frame[f"pct_mac1_{label}"] = (
            frame[f"n_mac1_{label}"] / frame[f"n_sites_{label}"] * 100.0
        )
        merged = frame if merged is None else merged.merge(frame, on="n_samples", how="outer")
    if merged is None:
        raise ValueError("merge_mac1_share_curves: no curves given")
    return merged.sort_values("n_samples").reset_index(drop=True)


def plot_mac1_share_comparison(
    merged: pd.DataFrame,
    labels,
    title: str,
    filename: str,
    x_label: str = "Samples",
    annotate_sample_size: int | None = None,
) -> None:
    """One figure with the MAC>=1 library share of each sampling scheme."""

    y_specs = []
    for index, label in enumerate(labels):
        color = TWO_CATEGORY_COLORS[index % len(TWO_CATEGORY_COLORS)]
        # Point-line plots with one marker per computed sample size (50-sample steps).
        # Colours follow the requested scheme: the first set is blue and semi-
        # transparent on top, the reference set is a solid red line underneath.
        if index == 0:
            y_specs.append(
                {
                    "y_col": f"pct_mac1_{label}",
                    "label": label,
                    "color": color,
                    "marker": "o",
                    "markersize": 4.0,
                    "linestyle": "-",
                    "linewidth": 1.6,
                    "alpha": 0.55,
                    "zorder": 3,
                }
            )
        else:
            y_specs.append(
                {
                    "y_col": f"pct_mac1_{label}",
                    "label": label,
                    "color": color,
                    "marker": "s",
                    "markersize": 3.2,
                    "linestyle": "-",
                    "linewidth": 1.4,
                    "alpha": 1.0,
                    "zorder": 2,
                }
            )
    vlines = None
    if annotate_sample_size:
        vlines = [
            {
                "x": int(annotate_sample_size),
                "label": f"{int(annotate_sample_size):,} samples",
                "color": "dimgrey",
                "linestyle": ":",
                "linewidth": 1.2,
            }
        ]
    plot_multi_line_series(
        merged,
        "n_samples",
        y_specs,
        title=title,
        filename=filename,
        x_label=x_label,
        y_label="Library sites polymorphic at MAC >= 1 (%)",
        figure_size=(9, 6),
        ylim=(0, 105),
        vlines=vlines,
    )


def run_library_comparison(
    libraries,
    output_dir: str | Path,
    *,
    sample_sizes,
    total_samples: int,
    stem: str,
    title: str | None = None,
    x_label: str = "Samples",
    annotate_sample_size: int | None = None,
) -> dict:
    """Compare the MAC>=1 library share of several site sets in one figure.

    ``libraries`` is a sequence of ``(label, gcount_paths)``; each set is scored
    with the same rarefaction, so the only difference between the curves is how
    the set was built. Writes ``<stem>.tsv`` (aligned shares) and ``<stem>.png``.
    """

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    curves = []
    for label, gcount_paths in libraries:
        counts = combine_gcounts(gcount_paths)
        curve = rarefaction_polymorphic_counts(
            counts, sample_sizes, total_samples=total_samples
        )
        curves.append((label, curve))
        print(
            f"library {label}: {int(curve['n_sites_total'].iloc[0]):,} sites, "
            f"N={total_samples} -> {curve['n_mac1'].iloc[-1]:,.0f} MAC>=1 "
            f"({curve['frac_mac1'].iloc[-1] * 100.0:.1f}%)"
        )

    labels = [label for label, _curve in curves]
    merged = merge_mac1_share_curves(curves)
    tsv = out_dir / f"{stem}.tsv"
    save_df_to_tsv(merged, str(tsv), float_format="%.4f", na_rep="")
    png = out_dir / f"{stem}.png"
    plot_mac1_share_comparison(
        merged,
        labels,
        title or f"Library MAC >= 1 share: {' vs '.join(labels)}",
        str(png),
        x_label=x_label,
        annotate_sample_size=annotate_sample_size,
    )
    return {"tsv": str(tsv), "png": str(png)}
