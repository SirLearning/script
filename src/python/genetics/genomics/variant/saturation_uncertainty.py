"""Uncertainty of the variant-discovery saturation curve.

The expected rarefaction in ``site_saturation`` answers "how many sites stay
polymorphic in N samples on average". This module adds the two things that
expectation cannot express:

1. **Analytic variance under independent sites.** With ``p_i(N)`` the probability
   that site ``i`` is still polymorphic in a random N-subset,

       Var[S_N] = sum_i p_i (1 - p_i)

   is exact when sites are independent. It is a *lower bound* for real data
   because linkage disequilibrium and shared ancestry make sites co-vary:
   ``Var[S_N] = sum_i p_i(1-p_i) + 2 sum_{i<j} Cov(I_i, I_j)``.

2. **Real material resampling.** A random draw of N individuals applies the same
   subset to every site, so the covariance term is captured automatically. Given
   per-site carrier lists, one permutation of the ``T`` samples yields every N at
   once: rank the samples in the draw order, then

       r1 = smallest carrier rank  -> site is polymorphic (MAC >= 1) for N >= r1
       r2 = rank where the 2nd alt allele arrives -> MAC >= 2 for N >= r2

   and ``S_N = #{i : r_i <= N}``. Counting ``r`` histograms is ``O(carriers)`` per
   permutation, i.e. thousands of times cheaper than subsetting genotypes per N.

Both estimators assume uniform sampling *without replacement* from the genotyped
panel. They describe what a random subset of the existing material would find;
they say nothing about variants absent from the panel entirely.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import gammaln

from infra.utils.graph import plot_line_with_band, plot_multi_line_series
from infra.utils.io import save_df_to_tsv

GCOUNT_COLUMNS = ("hom_ref", "het", "hom_alt", "missing")


def _log_choose(n, k: int, log_fact: np.ndarray) -> np.ndarray:
    """``log C(n, k)`` for an array of ``n``; ``-inf`` where ``n < k``."""

    n = np.asarray(n, dtype=np.int64)
    out = np.full(n.shape, -np.inf, dtype=float)
    ok = n >= k
    if np.any(ok):
        nn = n[ok]
        out[ok] = log_fact[nn] - log_fact[nn - k] - log_fact[k]
    return out


def analytic_polymorphism_curve(
    counts: pd.DataFrame,
    sample_sizes,
    *,
    total_samples: int,
) -> pd.DataFrame:
    """Expectation and independent-site SD/CV of the discovered site count.

    ``counts`` carries the four PLINK2 genotype-count columns. Returns one row per
    sample size with the expected site count, the independent-site standard
    deviation, and CV in percent. Sites are grouped by non-carrier count, and for
    the MAC>=2 term by the first two moments of the heterozygous count, so the
    cost is ``O(sites + N_sizes * T)``.
    """

    hom_ref = counts["hom_ref"].to_numpy(dtype=np.int64)
    het = counts["het"].to_numpy(dtype=np.int64)
    hom_alt = counts["hom_alt"].to_numpy(dtype=np.int64)
    missing = counts["missing"].to_numpy(dtype=np.int64)
    total = int(total_samples)
    if np.any(hom_ref + het + hom_alt + missing != total):
        raise ValueError("analytic_polymorphism_curve: per-site totals are not constant")

    n0 = total - (het + hom_alt)
    if np.any(n0 < 0):
        raise ValueError("analytic_polymorphism_curve: more carriers than samples")
    axis = np.arange(total + 1, dtype=np.int64)
    log_fact = gammaln(np.arange(total + 1, dtype=float) + 1.0)

    cnt0 = np.bincount(n0, minlength=total + 1).astype(float)
    het0 = np.bincount(n0, weights=het, minlength=total + 1)
    het2_0 = np.bincount(n0, weights=het.astype(float) ** 2, minlength=total + 1)
    n_sites = float(cnt0.sum())

    rows = []
    for n_samples in sample_sizes:
        n_samples = int(n_samples)
        if not 1 <= n_samples <= total:
            raise ValueError(f"analytic: N={n_samples} outside 1..{total}")
        # Common denominator log C(T, N) is a constant; subtract it once.
        log_den_tn = float(log_fact[total] - log_fact[total - n_samples] - log_fact[n_samples])
        p0 = np.exp(_log_choose(axis, n_samples, log_fact) - log_den_tn)
        # s(n0) = C(n0, N-1)/C(T, N), so P1 = het * s(n0).
        s_n0 = np.exp(_log_choose(axis, n_samples - 1, log_fact) - log_den_tn)

        p1_site = 1.0 - p0                      # per-site MAC>=1 probability
        a = 1.0 - p0                            # p2 = a + b * het
        b = -s_n0
        # sum_i p2_i and sum_i p2_i^2 from the grouped moments of het.
        sum_p2 = float(np.sum(cnt0 * a) + np.sum(het0 * b))
        sum_p2_sq = float(
            np.sum(cnt0 * a * a)
            + 2.0 * np.sum(a * b * het0)
            + np.sum(b * b * het2_0)
        )
        sum_p1 = float(np.sum(cnt0 * p1_site))
        sum_p1_sq = float(np.sum(cnt0 * p1_site * p1_site))

        var1 = sum_p1 - sum_p1_sq
        var2 = sum_p2 - sum_p2_sq
        rows.append(
            {
                "n_samples": n_samples,
                "expected_mac1": sum_p1,
                "expected_mac2": sum_p2,
                "sd_indep_mac1": float(np.sqrt(max(var1, 0.0))),
                "sd_indep_mac2": float(np.sqrt(max(var2, 0.0))),
                "cv_indep_mac1": float(np.sqrt(max(var1, 0.0)) / sum_p1 * 100.0)
                if sum_p1 > 0
                else np.nan,
            }
        )
    curve = pd.DataFrame(rows)
    curve["n_sites_total"] = int(n_sites)
    curve["frac_mac1"] = curve["expected_mac1"] / n_sites
    curve["frac_mac2"] = curve["expected_mac2"] / n_sites
    return curve


def carrier_csr_from_coo(
    site_index: np.ndarray,
    sample_index: np.ndarray,
    dosage: np.ndarray,
    *,
    site_count: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sort a (site, sample, dosage) triplet list into CSR segments by site.

    Returns ``(indptr, sample_idx, dosage)`` where ``indptr[i]:indptr[i+1]`` spans
    the carriers of site ``i``. Sites without carriers get an empty span.
    """

    order = np.argsort(site_index, kind="stable")
    site_sorted = site_index[order]
    counts = np.bincount(site_sorted, minlength=site_count)
    indptr = np.zeros(site_count + 1, dtype=np.int64)
    np.cumsum(counts, out=indptr[1:])
    return indptr, sample_index[order], dosage[order].astype(np.int8, copy=False)


def discovery_curve_from_rank(
    indptr: np.ndarray,
    carrier_sample: np.ndarray,
    carrier_dose: np.ndarray,
    sample_rank: np.ndarray,
    sample_sizes,
) -> pd.DataFrame:
    """Site counts discovered at each N for one material permutation.

    ``sample_rank[i]`` is the 1-based position of sample ``i`` in the draw order.
    A site is polymorphic at MAC>=1 from ``r1`` on, and at MAC>=2 once the second
    alt allele arrives; sites with a single alt allele never reach MAC>=2.
    """

    site_count = indptr.size - 1
    counts = np.diff(indptr)
    nonempty = counts > 0
    seg = indptr[:-1][nonempty]
    c_rank = sample_rank[carrier_sample]
    big = np.iinfo(np.int64).max

    r1 = np.full(site_count, big, dtype=np.int64)
    r2 = np.full(site_count, big, dtype=np.int64)
    if seg.size:
        r1_ne = np.minimum.reduceat(c_rank, seg)
        # Expand per-site r1 back onto the carrier entries (same order as seg spans).
        span_counts = counts[nonempty]
        r1_rep = np.repeat(r1_ne, span_counts)
        alleles_at_r1 = np.add.reduceat(carrier_dose * (c_rank == r1_rep), seg)
        later = np.where(c_rank > r1_rep, c_rank, big)
        second = np.minimum.reduceat(later, seg)
        r2_ne = np.where(alleles_at_r1 >= 2, r1_ne, second)
        r1[nonempty] = r1_ne
        r2[nonempty] = r2_ne

    r1.sort()
    r2.sort()
    # One vectorised searchsorted over all sample sizes: doing it per N turned a
    # few seconds of work into tens of seconds for a multi-million-site set.
    grid = np.asarray([int(n) for n in sample_sizes], dtype=np.int64)
    counts_mac1 = np.searchsorted(r1, grid, side="right")
    counts_mac2 = np.searchsorted(r2, grid, side="right")
    return pd.DataFrame(
        {
            "n_samples": grid,
            "n_mac1": counts_mac1.astype(np.int64),
            "n_mac2": counts_mac2.astype(np.int64),
        }
    )


def summarize_permutations(
    curves: pd.DataFrame,
    *,
    by: str = "perm",
) -> pd.DataFrame:
    """Mean, SD, CV and the 2.5/97.5 percentiles per sample size.

    ``curves`` is the long table with ``n_samples``, ``n_mac1``, ``n_mac2`` and a
    replicate column. The interval is a *prediction* interval for one random draw
    of material, not a confidence interval for the expectation.
    """

    grouped = curves.groupby("n_samples")
    frames = {}
    for col in ("n_mac1", "n_mac2"):
        stats = grouped[col].agg(["mean", "std", "median"])
        q = grouped[col].quantile([0.025, 0.975]).unstack()
        stats[f"q025_{col}"] = q[0.025]
        stats[f"q975_{col}"] = q[0.975]
        stats[f"cv_{col}"] = stats["std"] / stats["mean"] * 100.0
        frames[col] = stats
    out = pd.concat(frames, axis=1).reset_index()
    out.columns = [
        "n_samples",
        "mean_mac1", "sd_mac1", "median_mac1", "q025_mac1", "q975_mac1", "cv_mac1",
        "mean_mac2", "sd_mac2", "median_mac2", "q025_mac2", "q975_mac2", "cv_mac2",
    ]
    out["n_perm"] = curves[by].nunique()
    return out


def n_for_share_by_replicate(
    curves: pd.DataFrame,
    *,
    n_sites_total: int,
    target: float = 0.95,
) -> pd.DataFrame:
    """Smallest N reaching ``target`` of the library for every replicate.

    ``curves`` is the long table with ``perm``, ``n_samples`` and ``n_mac1``. The
    answer differs between replicates because a lucky material draw saturates
    sooner, so the spread of this value is itself a useful uncertainty statement.
    Replicates that never reach the target are reported as ``nan``.
    """

    rows = []
    threshold = float(target) * float(n_sites_total)
    for perm, frame in curves.groupby("perm"):
        frame = frame.sort_values("n_samples")
        hit = frame.loc[frame["n_mac1"] >= threshold, "n_samples"]
        rows.append(
            {
                "perm": perm,
                "target_share": float(target),
                "n_sites_needed": threshold,
                "n_required": float(hit.iloc[0]) if not hit.empty else float("nan"),
            }
        )
    return pd.DataFrame(rows)


def n_for_fraction(
    share: pd.DataFrame,
    column: str,
    target: float,
) -> float:
    """Interpolated sample size where ``column`` reaches ``target`` of its max.

    ``share`` needs ``n_samples`` and the fraction column. Returns ``nan`` when the
    curve never reaches the target.
    """

    x = share["n_samples"].to_numpy(dtype=float)
    y = share[column].to_numpy(dtype=float)
    if y.size == 0 or y[-1] < target:
        return float("nan")
    idx = int(np.argmax(y >= target))
    if idx == 0:
        return float(x[0])
    y0, y1 = y[idx - 1], y[idx]
    if y1 == y0:
        return float(x[idx])
    return float(x[idx - 1] + (target - y0) * (x[idx] - x[idx - 1]) / (y1 - y0))


def run_saturation_uncertainty(
    analytic: pd.DataFrame,
    per_permutation: pd.DataFrame,
    output_dir,
    *,
    stem: str,
    label: str,
    total_samples: int,
    title: str | None = None,
    annotate_sample_size: int | None = None,
) -> dict:
    """Write the summary TSV plus the discovery and CV figures with bands.

    ``per_permutation`` is the long table of real resampling replicates. The
    figures show the analytic expectation, the replicate mean, the 95 % prediction
    band, and (in the CV panel) the independent-site CV for comparison.
    """

    from pathlib import Path

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = summarize_permutations(per_permutation)
    summary["n_sites_total"] = int(analytic["n_sites_total"].iloc[0])
    summary["frac_mean_mac1"] = summary["mean_mac1"] / summary["n_sites_total"]
    ref = summary["mean_mac1"].iloc[-1]
    summary["share_mean_mac1"] = summary["mean_mac1"] / ref

    merged = analytic.merge(
        summary,
        on="n_samples",
        how="outer",
        suffixes=("", "_perm"),
    )
    tsv = out_dir / f"{stem}.tsv"
    save_df_to_tsv(merged, str(tsv), float_format="%.1f", na_rep="")

    n95 = n_for_share_by_replicate(
        per_permutation,
        n_sites_total=int(merged["n_sites_total"].iloc[0]),
        target=0.95,
    )
    n95_tsv = out_dir / f"{stem}.n95.tsv"
    save_df_to_tsv(n95, str(n95_tsv), float_format="%.1f", na_rep="")
    if n95["n_required"].notna().any():
        print(
            f"[{label}] N95 across replicates: median {n95['n_required'].median():.0f}, "
            f"2.5-97.5% {n95['n_required'].quantile(0.025):.0f}-"
            f"{n95['n_required'].quantile(0.975):.0f}"
        )

    # Prediction band on the share axis, which is comparable across cohorts.
    plot_frame = merged.copy()
    plot_frame["mean_share_pct"] = plot_frame["mean_mac1"] / ref * 100.0
    plot_frame["q025_share_pct"] = plot_frame["q025_mac1"] / ref * 100.0
    plot_frame["q975_share_pct"] = plot_frame["q975_mac1"] / ref * 100.0
    plot_frame["analytic_share_pct"] = plot_frame["expected_mac1"] / ref * 100.0
    band_png = out_dir / f"{stem}.band.png"
    plot_line_with_band(
        plot_frame,
        "n_samples",
        "mean_share_pct",
        "q025_share_pct",
        "q975_share_pct",
        title=title or f"{label}: MAC >= 1 discovery with 95% material-sampling band",
        filename=str(band_png),
        x_label="Samples",
        y_label="Library sites polymorphic at MAC >= 1 (%)",
        band_label=f"95% prediction band ({int(summary['n_perm'].iloc[0])} resamples)",
        extra_specs=[
            {
                "y_col": "analytic_share_pct",
                "label": "analytic expectation",
                "color": "black",
                "linestyle": ":",
                "linewidth": 1.4,
            }
        ],
        annotate_sample_size=annotate_sample_size,
        ylim=(0, 105),
    )

    cv_png = out_dir / f"{stem}.cv.png"
    plot_frame["cv_indep_pct"] = plot_frame["cv_indep_mac1"]
    plot_multi_line_series(
        plot_frame,
        "n_samples",
        [
            {
                "y_col": "cv_mac1",
                "label": "observed CV (real resampling, LD included)",
                "color": "seagreen",
                "marker": "o",
                "markersize": 3.6,
                "linewidth": 1.6,
            },
            {
                "y_col": "cv_indep_pct",
                "label": "independent-site CV (lower bound)",
                "color": "grey",
                "linestyle": "--",
                "linewidth": 1.4,
            },
        ],
        title=title or f"{label}: relative sampling uncertainty (CV)",
        filename=str(cv_png),
        x_label="Samples",
        y_label="CV of discovered sites (%)",
        figure_size=(9, 6),
    )

    print(
        f"[{label}] {int(merged['n_sites_total'].iloc[0]):,} sites, T={total_samples}, "
        f"{int(summary['n_perm'].iloc[0])} permutations"
    )
    # Ratio view: on the share axis the band is only a few percent of the axis
    # height, so the same interval is also drawn relative to the analytic
    # expectation. This is the panel that shows how far a single material draw can
    # sit from the expectation.
    ratio_png = out_dir / f"{stem}.ratio.png"
    ratio_frame = merged.copy()
    ratio_frame["ratio_mean"] = ratio_frame["mean_mac1"] / ratio_frame["expected_mac1"]
    ratio_frame["ratio_lo"] = ratio_frame["q025_mac1"] / ratio_frame["expected_mac1"]
    ratio_frame["ratio_hi"] = ratio_frame["q975_mac1"] / ratio_frame["expected_mac1"]
    span = float(
        max(abs(ratio_frame["ratio_hi"].max() - 1.0), abs(1.0 - ratio_frame["ratio_lo"].min()))
    )
    pad = max(0.01, span * 1.25)
    plot_line_with_band(
        ratio_frame,
        "n_samples",
        "ratio_mean",
        "ratio_lo",
        "ratio_hi",
        title=title or f"{label}: discovered sites relative to the analytic expectation",
        filename=str(ratio_png),
        x_label="Samples",
        y_label="Discovered sites / analytic expectation",
        band_label=f"95% prediction band ({int(summary['n_perm'].iloc[0])} resamples)",
        line_label="resampling mean / expectation",
        band_color="seagreen",
        line_color="seagreen",
        annotate_sample_size=annotate_sample_size,
        ylim=(1.0 - pad, 1.0 + pad),
    )
    return {
        "summary_tsv": str(tsv),
        "n95_tsv": str(n95_tsv),
        "band_png": str(band_png),
        "cv_png": str(cv_png),
        "ratio_png": str(ratio_png),
    }
