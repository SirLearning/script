"""Design the two combine merge gates from IBS distributions.

A combine merge call rests on two independent thresholds:

* ``low`` — the window hom-SNP IBS at or below which a 1 Mb window counts as
  "low IBS" while segments are built; it sets the noise floor of the segment
  gate, because a duplicate still has noisy windows that must not grow into a
  false segment.
* the genome bar — the whole-genome hom-SNP IBS a pair must clear, measured on
  the worst shared subgenome or on the mean of them.

Both are chosen from distributions rather than from the released merge labels:
the released pairs are kept as a reference overlay only. This module turns the
published per-pair window scan into

  * the window-level noise tables and figures (how often a known duplicate falls
    below a candidate ``low``, per informative-site stratum),
  * the genome-level tables and figures (random pairs as the null, released
    duplicates and released keep-apart pairs as reference overlays, Watkins as
    an independent positive set), including a bar sweep over the trade-off
    between duplicates lost and reference keep-apart pairs merged,
  * the segment-rate tables and figures (duplicate false-segment rate against
    the failed-pair detection rate over a grid of ``low`` / ``min_run``),
  * the chained-window tables and figures that replace ``low`` altogether: only
    windows whose homozygous mismatch count is under a small cap are trusted,
    identical windows are chained across one tolerated gap, and the leftover
    stretches are measured (total and longest bad length per pair),
  * the joint view of the three candidate ceilings (total bad length, longest
    bad block, genome bar) as a 3-D cloud plus its 2-D projections, with a
    verdict grid over every combination of caps,
  * a cross-test-set separation table (AUC and the bar of best balanced
    accuracy per ploidy class and metric).

Everything is read-only over published tables and per-pair plot bins; artefacts
are written to ``out_dir`` and never into the publish tree. Library-only module:
paths, thresholds and output directories come from the Nextflow caller, and it
has no command line entry point.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.sample.combine_low_ibs_segments import windowed_hom_ibs

from infra.utils.graph import (
    plot_categorical_bar_chart,
    plot_distribution_with_stats,
    plot_grouped_histogram,
    plot_multi_line_series,
    plot_scatter_3d,
    plot_scatter_two_categories,
    plot_stacked_hist_counts,
    plot_track_panels,
)

logger = logging.getLogger(__name__)

DEFAULT_WINDOW_QUANTILES: tuple[float, ...] = (
    0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.5,
)
DEFAULT_LOW_GRID: tuple[float, ...] = (
    0.99, 0.98, 0.97, 0.96, 0.95, 0.94, 0.93, 0.92, 0.90, 0.88,
)
DEFAULT_BAR_GRID: tuple[float, ...] = (
    0.990, 0.992, 0.994, 0.995, 0.996, 0.997, 0.998, 0.999, 0.9995,
)
DEFAULT_MIN_RUNS: tuple[float, ...] = (5.0, 10.0)
DEFAULT_LOW_MARKS: tuple[float, ...] = (0.98, 0.95, 0.93)
DEFAULT_STRATA: tuple[tuple[int, int], ...] = (
    (100, 149), (150, 249), (250, 10_000),
)
# Folder under ``{mod}/plots`` that holds each pair's per-window bins. The
# negative controls (pairs the release merged) live in their own folder so a
# review of the failed pairs is not mixed with the duplicates.
DEFAULT_PAIR_FOLDERS: dict[str, str] = {
    "dup": "pair_plots_negctrl",
    "fail": "pair_plots",
}
# Genome-wide reductions written by `genome_ibs_reductions`; the bar is read on
# one of these. See that function for why `pooled` is the default.
GENOME_METRICS: tuple[str, ...] = ("pooled", "mean", "worst")
GENOME_METRIC_LABELS: dict[str, str] = {
    "pooled": "genome IBS (all subgenomes, site-weighted)",
    "mean": "genome IBS (mean of subgenomes)",
    "worst": "genome IBS (worst subgenome)",
}

# Pass/fail of the gate as drawn, for the panels coloured by decision rather than
# by the v1 release. The failing cloud is deliberately muted and drawn first: it is
# context, and the admitted points have to stay readable where the two overlap.
GATE_STATE_LABELS: dict[str, str] = {
    "fails gate": "fails the gate",
    "passes gate": "passes the gate",
}
GATE_STATE_COLORS: dict[str, str] = {
    "fails gate": "#c8c8c8",
    "passes gate": "#1f77b4",
}

POPULATION_COLORS = {
    "random": "#2a78d6",
    "released_merge": "#eb6834",
    "released_keep": "#1baf7a",
    "watkins": "#8a5cf6",
}
POPULATION_LABELS = {
    "random": "random pairs",
    "released_merge": "combine pairs, released merge",
    "released_keep": "combine pairs, released keep apart",
    "watkins": "Watkins pairs",
}
TEST_SET_COLORS = {"inter": "#2a78d6", "only": "#eb6834"}
PLOIDY_ORDER: tuple[str, ...] = ("AA", "SS", "DD", "AABB", "AABBDD")
BIN_COLUMNS = (
    "chrom", "bin_start", "n_comp", "n_match", "hom_ibs", "is_tested",
)
BP_PER_MB = 1_000_000


# --------------------------------------------------------------------------- #
# window bins
# --------------------------------------------------------------------------- #
def load_window_bins(
    bin_root: str | Path,
    *,
    pair_folders: Mapping[str, str] = DEFAULT_PAIR_FOLDERS,
    cache_path: str | Path | None = None,
) -> pd.DataFrame:
    """Per-window bins of every scanned pair under ``bin_root``.

    ``bin_root`` is the ``plots`` directory of one test set. Each pair folder
    holds one ``bins.<subgenome>.tsv`` per shared subgenome. Rows carry the
    population tag (``dup`` for the released-merge controls, ``fail`` for the
    released keep-apart pairs), the pair name and the subgenome.
    """
    cache = Path(cache_path) if cache_path else None
    if cache and cache.exists():
        logger.info("Reading cached bins from %s", cache)
        return pd.read_pickle(cache)

    root = Path(bin_root)
    frames: list[pd.DataFrame] = []
    for tag, folder in pair_folders.items():
        paths = sorted((root / folder).glob("*/bins.*.tsv"))
        if not paths:
            raise FileNotFoundError(
                f"no per-pair bins under {root / folder}; run the window scan first"
            )
        logger.info("%s: %s windows for %s pairs", tag, len(paths), len(paths) // 3)
        for path in paths:
            frame = pd.read_csv(path, sep="\t")
            if frame.empty:
                continue
            frames.append(
                frame.loc[:, [c for c in BIN_COLUMNS if c in frame.columns]]
                .assign(
                    window_set=tag,
                    pair=path.parent.name,
                    subgenome=path.name.split(".")[1],
                )
            )
    if not frames:
        raise ValueError(f"no usable window bins under {root}")
    bins = pd.concat(frames, ignore_index=True)
    logger.info(
        "Loaded %s bins over %s pairs", f"{len(bins):,}", bins["pair"].nunique()
    )
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        bins.to_pickle(cache)
    return bins


def worst_subgenome(frame: pd.DataFrame) -> pd.Series:
    """Row-wise minimum over the ``hom_ibs_<sg>`` columns that are populated."""
    columns = [c for c in ("hom_ibs_A", "hom_ibs_B", "hom_ibs_D") if c in frame]
    if not columns:
        return pd.Series(np.nan, index=frame.index, dtype=float)
    values = frame.loc[:, columns].apply(pd.to_numeric, errors="coerce")
    return values.min(axis=1)


def mean_subgenome(frame: pd.DataFrame) -> pd.Series:
    """Row-wise mean over the ``hom_ibs_<sg>`` columns that are populated."""
    columns = [c for c in ("hom_ibs_A", "hom_ibs_B", "hom_ibs_D") if c in frame]
    if not columns:
        return pd.Series(np.nan, index=frame.index, dtype=float)
    values = frame.loc[:, columns].apply(pd.to_numeric, errors="coerce")
    return values.mean(axis=1)


def load_random_pairs(path: str | Path) -> pd.DataFrame:
    """Null population: random same-ploidy pairs, worst and mean subgenome IBS."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    out = pd.DataFrame(
        {
            "ploidy": frame["ploidy"],
            "worst_ibs": worst_subgenome(frame),
            "mean_ibs": mean_subgenome(frame),
        }
    )
    return out.dropna(subset=["worst_ibs"])


def subgenome_ibs(text: str, subgenomes: str, *, reduce: str = "min") -> float:
    """Reduce an ``A:0.9990;B:0.9994;D:0.9994`` string over shared subgenomes."""
    if not isinstance(text, str) or not text:
        return float("nan")
    wanted = set(subgenomes) & {"A", "B", "D"}
    values: list[float] = []
    for part in text.split(";"):
        if ":" not in part:
            continue
        key, raw = part.split(":", 1)
        if key.strip() not in wanted:
            continue
        try:
            values.append(float(raw))
        except ValueError:
            continue
    if not values:
        return float("nan")
    return float(min(values)) if reduce == "min" else float(np.mean(values))


def load_watkins_pairs(path: str | Path) -> pd.DataFrame:
    """Watkins duplicates, worst and mean subgenome IBS.

    Watkins pairs merge unconditionally, so they are not training labels; they
    are an independent positive set that any genome bar must still admit.
    """
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    frame = frame.loc[frame["pair_type"] == "within_watkins"]
    out = pd.DataFrame(
        {
            "pair": frame["sample1"] + "__" + frame["sample2"],
            "worst_ibs": [
                subgenome_ibs(text, sg, reduce="min")
                for text, sg in zip(frame["hom_by_sg"], frame["subgenomes"])
            ],
            "mean_ibs": [
                subgenome_ibs(text, sg, reduce="mean")
                for text, sg in zip(frame["hom_by_sg"], frame["subgenomes"])
            ],
        }
    )
    return out.dropna(subset=["worst_ibs"])


def genome_ibs_reductions(bins: pd.DataFrame) -> pd.DataFrame:
    """Whole-genome IBS per pair under three reductions.

    The three answer different questions and all are published, because the
    choice between them is a gate-policy decision rather than a computation:

    * ``genome_worst``  - min over shared subgenomes. Conservative: refuses to
      call a merge if any subgenome disagrees. Its weakness is that a minimum of
      three noisy numbers is supplied by whichever subgenome happens to be worst,
      so the value depends on the site set (on `test_common_only` B is the worst
      subgenome for 59 % of pairs, on `test_common_inter` it is A for 64 %), and
      on half the chromosomes a different subgenome is named worst for ~45 % of
      pairs.
    * ``genome_mean``   - unweighted mean over subgenomes.
    * ``genome_pooled`` - ``sum(n_match) / sum(n_comp)`` over every shared
      subgenome: the site-weighted genome-wide identity. This is the number that
      means "how much of the genome the two samples agree on", and it is the most
      consistent across site sets (r = 0.998 between the two test sets, against
      0.82 for the worst reduction).
    """
    grouped = (
        bins.groupby(["window_set", "pair", "subgenome"])
        .agg(matches=("n_match", "sum"), comp=("n_comp", "sum"))
    )
    grouped["genome"] = grouped["matches"] / grouped["comp"]
    wide = grouped["genome"].unstack("subgenome")
    totals = grouped.groupby(["window_set", "pair"]).agg(
        matches=("matches", "sum"), comp=("comp", "sum")
    )
    out = pd.DataFrame(
        {
            "genome_worst": wide.min(axis=1),
            "genome_mean": wide.mean(axis=1),
            "genome_pooled": totals["matches"] / totals["comp"],
            "worst_subgenome": wide.idxmin(axis=1),
        }
    )
    return out.reset_index()


def genome_ibs_by_pair(bins: pd.DataFrame, *, metric: str = "worst") -> pd.DataFrame:
    """Whole-genome IBS per scanned pair over its shared subgenomes."""
    grouped = bins.groupby(["window_set", "pair", "subgenome"]).agg(
        matches=("n_match", "sum"), comp=("n_comp", "sum")
    )
    grouped["genome"] = grouped["matches"] / grouped["comp"]
    reduce = "min" if metric == "worst" else "mean"
    out = (
        grouped.groupby(["window_set", "pair"])
        .genome.agg(reduce)
        .rename("genome_ibs")
        .reset_index()
    )
    return out.rename(columns={"genome_ibs": metric})


def ploidy_of_pairs(
    decisions_path: str | Path, samples_path: str | Path
) -> dict[str, str]:
    """Ploidy class of each released combine pair, ``cross`` when the ends differ."""
    decisions = pd.read_csv(
        decisions_path, sep="\t", dtype=str, keep_default_na=False
    )
    samples = pd.read_csv(
        samples_path, sep="\t", dtype=str, keep_default_na=False
    )
    ploidy_of = dict(zip(samples["Sample"], samples["ploidy"]))
    left = decisions["sample1"].map(ploidy_of)
    right = decisions["sample2"].map(ploidy_of)
    class_of = np.where(left == right, left, "cross")
    return {
        f"{first}__{second}": klass
        for first, second, klass in zip(decisions["sample1"], decisions["sample2"], class_of)
    }


# --------------------------------------------------------------------------- #
# window-level reference (choosing ``low``)
# --------------------------------------------------------------------------- #
def _stratum_label(low_edge: int, high_edge: int) -> str:
    return (
        f"n_comp_{low_edge}_{high_edge}"
        if high_edge < 10_000
        else f"n_comp_{low_edge}+"
    )


def window_reference_table(
    bins: pd.DataFrame,
    *,
    mod: str,
    quantiles: Sequence[float] = DEFAULT_WINDOW_QUANTILES,
    strata: Sequence[tuple[int, int]] = DEFAULT_STRATA,
) -> pd.DataFrame:
    """Quantiles of tested window IBS, overall and per informative-site stratum."""
    tested = bins.loc[bins["is_tested"].astype(bool)]
    rows: list[dict[str, object]] = []
    for tag in ("dup", "fail"):
        subset = tested.loc[tested["window_set"] == tag]
        values = subset["hom_ibs"].to_numpy(dtype=np.float64)
        values = values[np.isfinite(values)]
        for quantile in quantiles:
            rows.append(
                {
                    "mod": mod,
                    "population": tag,
                    "stratum": "all",
                    "n_windows": values.size,
                    "quantile": quantile,
                    "ibs": float(np.quantile(values, quantile)),
                }
            )
        for low_edge, high_edge in strata:
            mask = (subset["n_comp"] >= low_edge) & (subset["n_comp"] <= high_edge)
            picked = subset.loc[mask, "hom_ibs"].to_numpy(dtype=np.float64)
            picked = picked[np.isfinite(picked)]
            for quantile in (0.001, 0.005, 0.01):
                rows.append(
                    {
                        "mod": mod,
                        "population": tag,
                        "stratum": _stratum_label(low_edge, high_edge),
                        "n_windows": picked.size,
                        "quantile": quantile,
                        "ibs": (
                            float(np.quantile(picked, quantile))
                            if picked.size
                            else np.nan
                        ),
                    }
                )
    return pd.DataFrame(rows)


def low_noise_table(
    bins: pd.DataFrame,
    *,
    mod: str,
    lows: Sequence[float] = DEFAULT_LOW_GRID,
    strata: Sequence[tuple[int, int]] = DEFAULT_STRATA,
) -> pd.DataFrame:
    """Share of tested windows at or below each candidate ``low``.

    For the duplicate population this is the false-low rate ``low`` buys; the
    same number on the failed-pair population is the signal it retains.
    """
    tested = bins.loc[bins["is_tested"].astype(bool)]
    rows: list[dict[str, object]] = []
    for tag in ("dup", "fail"):
        subset = tested.loc[tested["window_set"] == tag]
        for low in lows:
            for low_edge, high_edge in ((0, 10_000), *strata):
                if low_edge == 0:
                    values = subset["hom_ibs"].to_numpy(dtype=np.float64)
                    label = "all"
                else:
                    mask = (subset["n_comp"] >= low_edge) & (
                        subset["n_comp"] <= high_edge
                    )
                    values = subset.loc[mask, "hom_ibs"].to_numpy(dtype=np.float64)
                    label = _stratum_label(low_edge, high_edge)
                values = values[np.isfinite(values)]
                rows.append(
                    {
                        "mod": mod,
                        "population": tag,
                        "stratum": label,
                        "low": low,
                        "n_windows": values.size,
                        "frac_below_low": (
                            float((values <= low).mean()) if values.size else np.nan
                        ),
                    }
                )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# segment rate (what ``low`` actually costs)
# --------------------------------------------------------------------------- #
def _grouped_bins(
    bins: pd.DataFrame,
) -> dict[tuple[str, str, str], tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Sorted (position, informative sites, IBS) arrays per pair and subgenome.

    Grouping once lets the ``low`` / ``min_run`` grid reuse the same arrays
    instead of re-walking the frame for every combination.
    """
    grouped: dict[tuple[str, str, str], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for key, sub in bins.groupby(["window_set", "pair", "subgenome"], sort=False):
        ordered = sub.sort_values("bin_start")
        grouped[key] = (
            ordered["bin_start"].to_numpy(dtype=np.int64),
            ordered["n_comp"].to_numpy(dtype=np.int64),
            ordered["hom_ibs"].to_numpy(dtype=np.float64),
        )
    return grouped


def _has_segment(
    arrays: tuple[np.ndarray, np.ndarray, np.ndarray],
    *,
    low: float,
    min_run_mb: float,
    min_comp: int,
    min_sites: int,
    skip: int,
    min_covered: float,
) -> bool:
    positions, comp, ibs = arrays
    flag = (comp >= min_comp) & (ibs <= low)
    if not flag.any():
        return False
    hit_pos = positions[flag]
    hit_comp = comp[flag]
    start = 0
    for index in range(1, len(hit_pos) + 1):
        if index < len(hit_pos) and hit_pos[index] - hit_pos[index - 1] <= (
            skip + 1
        ) * BP_PER_MB:
            continue
        span = (hit_pos[index - 1] - hit_pos[start]) / BP_PER_MB + 1
        sites = int(hit_comp[start:index].sum())
        if (
            span >= min_run_mb
            and sites >= min_sites
            and (index - start) / span >= min_covered
        ):
            return True
        start = index
    return False


def segment_rate_table(
    bins: pd.DataFrame,
    *,
    mod: str,
    lows: Sequence[float] = DEFAULT_LOW_GRID,
    min_runs: Sequence[float] = DEFAULT_MIN_RUNS,
    min_comp: int = 100,
    min_sites: int = 500,
    skip: int = 1,
    min_covered: float = 0.5,
) -> pd.DataFrame:
    """Pairs given at least one background-free low segment, per ``low`` / run.

    A pair counts once, however many of its subgenomes carry a segment, so the
    numerator can never exceed the number of pairs in the set.
    """
    grouped = _grouped_bins(bins)
    totals = {
        tag: bins.loc[bins["window_set"] == tag, "pair"].nunique()
        for tag in ("dup", "fail")
    }
    rows: list[dict[str, object]] = []
    for low in lows:
        for min_run in min_runs:
            hits: dict[str, set[str]] = {"dup": set(), "fail": set()}
            for (tag, pair, _subgenome), arrays in grouped.items():
                if pair in hits[tag]:
                    continue
                if _has_segment(
                    arrays,
                    low=low,
                    min_run_mb=min_run,
                    min_comp=min_comp,
                    min_sites=min_sites,
                    skip=skip,
                    min_covered=min_covered,
                ):
                    hits[tag].add(pair)
            n_dup = len(hits["dup"])
            n_fail = len(hits["fail"])
            rows.append(
                {
                    "mod": mod,
                    "low": low,
                    "min_run_mb": min_run,
                    "min_comp": min_comp,
                    "min_sites": min_sites,
                    "min_covered": min_covered,
                    "dup_pairs_with_segment": n_dup,
                    "dup_total": totals["dup"],
                    "dup_frac": n_dup / max(1, totals["dup"]),
                    "fail_pairs_with_segment": n_fail,
                    "fail_total": totals["fail"],
                    "fail_frac": n_fail / max(1, totals["fail"]),
                }
            )
    return pd.DataFrame(rows)


def _identical_runs(
    positions: np.ndarray,
    good: np.ndarray,
    ibs: np.ndarray,
    chrom: np.ndarray,
    *,
    bridge_min: float,
    max_gap_windows: int,
    window_mb: float,
) -> list[tuple[int, int]]:
    """Index ranges of identical-window runs joined across tolerated gaps.

    A window is *good* when the pair is identical there (hom-IBS exactly 1.0).
    Two good windows belong to the same run when they are at most
    ``max_gap_windows + 1`` windows apart on the same chromosome and every
    window between them still reaches ``bridge_min``. Windows with too few
    informative sites are allowed on either side of the call: a window that
    computes IBS 1.0 is kept regardless of its site count, and a window that
    computes anything lower is treated as "not identical" whatever its depth.
    """
    runs: list[tuple[int, int]] = []
    n = positions.size
    index = 0
    while index < n:
        if not good[index]:
            index += 1
            continue
        first = index
        last = index
        scan = index + 1
        while scan < n:
            if chrom[scan] != chrom[last]:
                break
            # Window slots between ``last`` and ``scan``; 0 means adjacent.
            slots = int(round((positions[scan] - positions[last]) / (window_mb * 1e6))) - 1
            if slots > max_gap_windows:
                break
            if good[scan]:
                last = scan
                scan += 1
                continue
            if ibs[scan] < bridge_min:
                break
            # This window may be the tolerated gap: the next one must be good
            # and must still be inside the gap budget.
            if scan + 1 >= n or chrom[scan + 1] != chrom[last]:
                break
            if not good[scan + 1]:
                break
            slots_after = (
                int(round((positions[scan + 1] - positions[last]) / (window_mb * 1e6))) - 1
            )
            if slots_after > max_gap_windows:
                break
            last = scan + 1
            scan += 2
        runs.append((first, last))
        index = last + 1
    return runs


def identical_run_summary(
    bins: pd.DataFrame,
    *,
    bridge_min: float,
    max_gap_windows: int = 1,
    close_bad_gap_windows: int = 0,
    window_mb: float = 1.0,
    identical_ibs: float = 1.0,
    good_min: float | None = None,
    good_max_mismatch: int | None = None,
) -> pd.DataFrame:
    """Per pair and subgenome: identical-window runs against the bad remainder.

    The rule this feeds drops the ``low`` threshold entirely. Hom-SNP IBS is
    quantised by 1 / n_comp, and a 1 Mb window holds a median of ~130 usable
    sites, so values between about 0.9923 and 1.0 cannot occur and no finer IBS
    cut-off is meaningful. Instead:

    * a window is *identical* when its hom-IBS is exactly 1.0 (trusted whatever
      the site count, because one mismatch already drops it below 1.0);
    * identical windows are chained, tolerating ``max_gap_windows`` intervening
      windows as long as each of those still reaches ``bridge_min``;
    * everything outside the chained runs — including windows with no data —
      is a *bad* stretch.

    ``close_bad_gap_windows`` closes the bad side symmetrically: a chained run
    holding at most that many *identical* windows and bounded by bad windows on
    both sides is absorbed, so two bad stretches separated by a lone identical
    window become one longer bad stretch. This makes bad stretches longer on the
    length axis while collapsing the count, because a duplicate's leftovers are
    dominated by one-window islands.

    Reported per pair and subgenome: run count and length, bad-stretch count and
    length (the longest mattering most), and the shares they cover.

    Two accountings are published side by side, because they answer different
    questions and only one of them is fair:

    * **span** (``span_mb``, ``total_bad_mb``, ``longest_bad_mb``,
      ``bad_frac``) - geometric lengths over the whole window span. A window with
      too few informative sites to score sits inside this span, so it is counted
      as bad when it falls in a gap and can be counted as continuous when its few
      sites happen to all match. Both are artefacts of depth, not of divergence.
    * **judged** (``judged_mb``, ``bad_judged_mb``, ``longest_bad_judged_mb``,
      ``bad_frac_judged``) - the same run structure, measured only over windows
      whose own site count cleared the threshold. ``bad_frac_judged`` is that
      bad length over the judged length, i.e. ``bad / (bad + continuous)`` among
      the windows that could actually be scored, and it is the share to gate on:
      a low-coverage genome cannot look bad merely by having unscored windows.
    """
    rows: list[dict[str, object]] = []
    ordered = bins.sort_values(["window_set", "pair", "subgenome", "chrom", "bin_start"])
    for (tag, pair, subgenome), sub in ordered.groupby(
        ["window_set", "pair", "subgenome"], sort=False
    ):
        positions = sub["bin_start"].to_numpy(dtype=np.int64)
        ibs = sub["hom_ibs"].to_numpy(dtype=np.float64)
        chrom = sub["chrom"].to_numpy(dtype=object)
        # Which windows count as continuous is the one real choice. Three forms,
        # in increasing order of soundness:
        #   identical  hom-IBS exactly 1.0 (i.e. zero mismatches);
        #   good_min   an absolute IBS floor, which is NOT resolution-free: at
        #              1000 informative sites 0.995 still allows 5 mismatches,
        #              about 12x the measured 4e-4 site error rate, so a plainly
        #              different window passes as continuous;
        #   good_max_mismatch  a mismatch count, which is scale-free and is what
        #              the site error rate is actually expressed in.
        if good_max_mismatch is not None:
            mismatch = (
                sub["n_comp"].to_numpy(dtype=np.int64)
                - sub["n_match"].to_numpy(dtype=np.int64)
            )
            good = (mismatch >= 0) & (mismatch <= int(good_max_mismatch))
        elif good_min is not None:
            good = ibs >= float(good_min)
        else:
            good = np.isclose(ibs, identical_ibs, atol=1e-12)
        runs = _identical_runs(
            positions,
            good,
            ibs,
            chrom,
            bridge_min=bridge_min,
            max_gap_windows=max_gap_windows,
            window_mb=window_mb,
        )
        window_bp = window_mb * 1e6

        if close_bad_gap_windows > 0 and runs:
            # A lone identical window between two bad stretches is not evidence
            # of continuity; absorb it so the two stretches count and measure as
            # one. Edge runs are kept: there is no second stretch to merge with.
            kept: list[tuple[int, int]] = []
            for first, last in runs:
                n_identical = int(good[first : last + 1].sum())
                internal = (
                    first > 0
                    and last + 1 < positions.size
                    and str(chrom[first - 1]) == str(chrom[first])
                    and str(chrom[last + 1]) == str(chrom[first])
                )
                if internal and n_identical <= close_bad_gap_windows:
                    continue
                kept.append((first, last))
            runs = kept

        # Good runs, in Mb (a run covers every window it spans, bridges included).
        run_mb = [
            (positions[last] - positions[first]) / 1e6 + window_mb
            for first, last in runs
        ]

        # The complement: uncovered stretches per chromosome, plus any window
        # span with no identical run at all.
        bad_spans: list[float] = []
        covered: dict[str, list[tuple[int, int]]] = {}
        for (first, last) in runs:
            covered.setdefault(str(chrom[first]), []).append((first, last))
        for name, sub_chrom in sub.groupby("chrom", sort=False):
            spans = covered.get(str(name), [])
            chrom_start = int(sub_chrom["bin_start"].min())
            chrom_end = int(sub_chrom["bin_start"].max()) + int(window_bp)
            if not spans:
                bad_spans.append((chrom_end - chrom_start) / 1e6)
                continue
            cursor = chrom_start
            for first, last in spans:
                run_start = int(positions[first])
                run_end = int(positions[last]) + int(window_bp)
                if run_start > cursor:
                    bad_spans.append((run_start - cursor) / 1e6)
                cursor = max(cursor, run_end)
            if chrom_end > cursor:
                bad_spans.append((chrom_end - cursor) / 1e6)

        # --- judged accounting ------------------------------------------------- #
        # The spans above are geometric, so a window that carries too few
        # informative sites to be scored still lands in them: inside a stretch it
        # is counted as bad, and at 0-2 mismatches out of very few sites it can
        # even be counted as continuous. Neither is evidence of anything. The
        # gate therefore also reads the bad share over the *judged* windows only,
        # i.e. over the windows whose own site count cleared the threshold. The
        # denominator is judged windows in Mb, the numerator the judged windows
        # that no chained run covers - so the ratio is exactly
        # ``bad / (bad + continuous)`` over what could actually be scored.
        in_run = np.zeros(len(sub), dtype=bool)
        for first, last in runs:
            in_run[first : last + 1] = True
        tested = sub["is_tested"].to_numpy(dtype=bool)
        bad_judged = tested & ~in_run
        n_tested = int(tested.sum())
        n_bad_judged = int(bad_judged.sum())

        # Longest run of consecutive bad judged windows. A hole of unscored
        # windows is tolerated up to the same width the chaining tolerance allows
        # (``max_gap_windows``), so this measures a block the way the run logic
        # does; a wider hole breaks it, and two bad windows 50 Mb apart never add
        # up to one block.
        longest_judged = 0
        streak = 0
        prev_chrom: str | None = None
        prev_pos: int | None = None
        for idx in np.flatnonzero(tested):
            this_chrom = str(chrom[idx])
            this_pos = int(positions[idx])
            if (
                this_chrom != prev_chrom
                or prev_pos is None
                or (this_pos - prev_pos) / window_bp > max_gap_windows + 1
            ):
                streak = 0
            prev_chrom = this_chrom
            prev_pos = this_pos
            if bad_judged[idx]:
                streak += 1
                longest_judged = max(longest_judged, streak)
            else:
                streak = 0

        # ``span_mb`` is every window the pair has (judged or not); the judged
        # columns below are the ones that mean "what we could score".
        span_mb = float(len(sub)) * window_mb
        judged_mb = float(n_tested) * window_mb
        rows.append(
            {
                "window_set": tag,
                "pair": pair,
                "subgenome": subgenome,
                "n_windows": int(len(sub)),
                "n_identical_windows": int(good.sum()),
                "span_mb": span_mb,
                "n_tested_windows": n_tested,
                "judged_mb": judged_mb,
                "n_bad_judged_windows": n_bad_judged,
                "bad_judged_mb": float(n_bad_judged) * window_mb,
                "longest_bad_judged_mb": float(longest_judged) * window_mb,
                "n_runs": len(runs),
                "total_run_mb": float(np.sum(run_mb)) if run_mb else 0.0,
                "longest_run_mb": float(np.max(run_mb)) if run_mb else 0.0,
                "n_bad_segments": len(bad_spans),
                "n_bad_ge_2mb": int(sum(1 for span in bad_spans if span >= 2.0)),
                "n_bad_ge_5mb": int(sum(1 for span in bad_spans if span >= 5.0)),
                "total_bad_mb": float(np.sum(bad_spans)) if bad_spans else 0.0,
                "longest_bad_mb": float(np.max(bad_spans)) if bad_spans else 0.0,
                "bad_frac": (
                    float(np.sum(bad_spans)) / span_mb if span_mb else np.nan
                ),
                "bad_frac_judged": (
                    float(n_bad_judged) / float(n_tested) if n_tested else np.nan
                ),
            }
        )
    return pd.DataFrame(rows)


def aggregate_identical_runs(per_subgenome: pd.DataFrame) -> pd.DataFrame:
    """Collapse the per-subgenome run summary to one row per pair."""
    if per_subgenome.empty:
        return per_subgenome
    return (
        per_subgenome.groupby(["window_set", "pair"], sort=False)
        .agg(
            n_subgenomes=("subgenome", "nunique"),
            n_windows=("n_windows", "sum"),
            n_identical_windows=("n_identical_windows", "sum"),
            span_mb=("span_mb", "sum"),
            n_tested_windows=("n_tested_windows", "sum"),
            judged_mb=("judged_mb", "sum"),
            n_bad_judged_windows=("n_bad_judged_windows", "sum"),
            bad_judged_mb=("bad_judged_mb", "sum"),
            longest_bad_judged_mb=("longest_bad_judged_mb", "max"),
            n_runs=("n_runs", "sum"),
            total_run_mb=("total_run_mb", "sum"),
            longest_run_mb=("longest_run_mb", "max"),
            n_bad_segments=("n_bad_segments", "sum"),
            n_bad_ge_2mb=("n_bad_ge_2mb", "sum"),
            n_bad_ge_5mb=("n_bad_ge_5mb", "sum"),
            total_bad_mb=("total_bad_mb", "sum"),
            longest_bad_mb=("longest_bad_mb", "max"),
        )
        .reset_index()
        .assign(
            identical_frac=lambda frame: (
                frame["total_run_mb"] / frame["span_mb"].replace(0, np.nan)
            ),
            bad_frac=lambda frame: (
                frame["total_bad_mb"] / frame["span_mb"].replace(0, np.nan)
            ),
            # The two ratios the gate actually reads. ``bad_frac_judged`` is the
            # bad share of the scored genome; ``identical_frac_judged`` is its
            # complement over the same denominator, published so the two cannot
            # be confused with their span-based twins.
            bad_frac_judged=lambda frame: (
                frame["bad_judged_mb"] / frame["judged_mb"].replace(0, np.nan)
            ),
            identical_frac_judged=lambda frame: (
                1.0 - frame["bad_frac_judged"]
            ),
        )
    )


def window_density_ratio_table(
    bins: pd.DataFrame,
    *,
    mod: str,
    low_edge: float = 0.99,
    high_edge: float = 1.0,
    band_width: float = 0.0005,
) -> pd.DataFrame:
    """Fine bands near 1.0 with each population's share and their ratio.

    ``ratio = fail_share / dup_share``, where each share is taken among that
    population's windows **strictly below 1.0**. Windows that are identical in
    both samples carry no information (and are the bulk of the mass), so
    including them would only re-measure how many exact matches each side has.

    Above 1.0 a window of that IBS is more common in pairs the release kept
    apart, i.e. it is evidence of difference; below 1.0 duplicates are more
    common, so a window in that band is ordinary duplicate noise. The highest
    band where the ratio crosses 1.0 going down from 1.0 is the crossover.

    ``dup_cum_below`` / ``fail_cum_below`` keep the full denominator (every
    tested window): what fraction of all windows would be flagged by a
    threshold set at that band's lower edge.
    """
    tested = bins.loc[bins["is_tested"].astype(bool)]
    dup = tested.loc[tested["window_set"] == "dup", "hom_ibs"].to_numpy(
        dtype=np.float64
    )
    fail = tested.loc[tested["window_set"] == "fail", "hom_ibs"].to_numpy(
        dtype=np.float64
    )
    dup = dup[np.isfinite(dup)]
    fail = fail[np.isfinite(fail)]
    if not dup.size or not fail.size:
        raise ValueError(f"{mod}: both window populations are required")

    dup_all, fail_all = dup.size, fail.size
    # Windows identical in both samples (IBS exactly 1.0) carry no information
    # and dominate the mass, so they are left out of the bins while the shares
    # keep the full denominator: a band's share then reads as "fraction of this
    # population's windows that land here", which is the likelihood ratio.
    dup = dup[dup < 1.0]
    fail = fail[fail < 1.0]
    if not dup.size or not fail.size:
        raise ValueError(f"{mod}: no window falls below 1.0 in one population")

    n_bands = max(1, int(round((high_edge - low_edge) / band_width)))
    edges = np.linspace(low_edge, high_edge, n_bands + 1)
    dup_hist, _ = np.histogram(dup, bins=edges)
    fail_hist, _ = np.histogram(fail, bins=edges)

    rows: list[dict[str, object]] = []
    for index in range(n_bands):
        lower, upper = float(edges[index]), float(edges[index + 1])
        dup_share = dup_hist[index] / dup_all
        fail_share = fail_hist[index] / fail_all
        rows.append(
            {
                "mod": mod,
                "band_low": lower,
                "band_high": upper,
                "band_mid": 0.5 * (lower + upper),
                "dup_n": int(dup_hist[index]),
                "fail_n": int(fail_hist[index]),
                "dup_share": dup_share,
                "fail_share": fail_share,
                "ratio": fail_share / dup_share if dup_share else np.nan,
                "dup_cum_below": float((dup < lower).mean()) * dup.size / dup_all,
                "fail_cum_below": float((fail < lower).mean()) * fail.size / fail_all,
                # (cumulative shares keep the full denominator, so they read as
                # the share of all windows a threshold at ``lower`` would flag)
            }
        )
    return pd.DataFrame(rows)


def density_crossover(table: pd.DataFrame) -> float:
    """Lowest edge of the duplicate-dominated band that reaches up to 1.0.

    Walking down from 1.0: bands with ``ratio < 1`` are where a duplicate is
    more common, so they are the noise floor. The crossover is the lower edge of
    that contiguous run, i.e. the IBS at which keep-apart pairs become the more
    frequent population. ``nan`` when duplicates never dominate at any band
    inside the scanned range, which means this criterion cannot set the
    threshold on that test set.
    """
    if table.empty:
        return float("nan")
    ordered = table.sort_values("band_low", ascending=False)
    crossover = float("nan")
    for row in ordered.itertuples():
        if not np.isfinite(row.ratio):
            # A band with no data (the quantised IBS values leave gaps) is not
            # evidence either way; keep walking down.
            continue
        if row.ratio < 1.0:
            crossover = float(row.band_low)
        else:
            break
    return crossover


# --------------------------------------------------------------------------- #
# genome bar (choosing the bar)
# --------------------------------------------------------------------------- #
def bar_sweep_table(
    genome: pd.DataFrame,
    *,
    mod: str,
    metric: str = "worst",
    bars: Sequence[float] = DEFAULT_BAR_GRID,
    random_values: np.ndarray | None = None,
    watkins_values: np.ndarray | None = None,
) -> pd.DataFrame:
    """Cost of each candidate bar: duplicates lost against keep-apart merged."""
    merge = genome.loc[
        genome["window_set"] == "dup", metric
    ].to_numpy(dtype=np.float64)
    keep = genome.loc[
        genome["window_set"] == "fail", metric
    ].to_numpy(dtype=np.float64)
    rows: list[dict[str, object]] = []
    for bar in bars:
        row: dict[str, object] = {
            "mod": mod,
            "metric": metric,
            "bar": bar,
            "dup_total": merge.size,
            "dup_lost": int(np.nansum(merge < bar)),
            "dup_lost_frac": float(np.nanmean(merge < bar)) if merge.size else np.nan,
            "keep_total": keep.size,
            "keep_merged": int(np.nansum(keep >= bar)),
            "keep_merged_frac": (
                float(np.nanmean(keep >= bar)) if keep.size else np.nan
            ),
        }
        if random_values is not None and random_values.size:
            row["random_total"] = random_values.size
            row["random_above_frac"] = float(np.nanmean(random_values >= bar))
        if watkins_values is not None and watkins_values.size:
            row["watkins_total"] = watkins_values.size
            row["watkins_below_frac"] = float(np.nanmean(watkins_values < bar))
        rows.append(row)
    return pd.DataFrame(rows)


def ploidy_bar_sweep_table(
    genome: pd.DataFrame,
    *,
    mod: str,
    metric: str = "worst",
    bars: Sequence[float] = DEFAULT_BAR_GRID,
    ploidies: Sequence[str] = PLOIDY_ORDER,
) -> pd.DataFrame:
    """Bar sweep per ploidy class: duplicates kept against keep-apart admitted.

    The pooled sweep hides the only decision that matters for a polyploid
    library, because the classes sit at different IBS levels. ``precision`` is
    duplicates kept over (duplicates kept + keep-apart admitted), i.e. how much
    of what the bar admits is actually a released duplicate.
    """
    if "ploidy" not in genome.columns:
        raise ValueError("genome table needs a ploidy column")
    rows: list[dict[str, object]] = []
    for ploidy in ploidies:
        sub = genome.loc[genome["ploidy"] == ploidy]
        dup = sub.loc[sub["window_set"] == "dup", metric].to_numpy(dtype=np.float64)
        keep = sub.loc[sub["window_set"] == "fail", metric].to_numpy(dtype=np.float64)
        if not dup.size:
            continue
        for bar in bars:
            kept = int(np.nansum(dup >= bar))
            admitted = int(np.nansum(keep >= bar))
            rows.append(
                {
                    "mod": mod,
                    "ploidy": ploidy,
                    "metric": metric,
                    "bar": bar,
                    "dup_kept": kept,
                    "dup_total": int(dup.size),
                    "dup_kept_frac": kept / dup.size,
                    "fail_admitted": admitted,
                    "fail_total": int(keep.size),
                    "precision": (
                        kept / (kept + admitted) if kept + admitted else np.nan
                    ),
                }
            )
    return pd.DataFrame(rows)


def summarise_distribution(
    values: pd.Series, *, mod: str, population: str, metric: str
) -> dict[str, object]:
    """Headline quantiles of one population on one metric."""
    array = values.to_numpy(dtype=np.float64)
    array = array[np.isfinite(array)]
    if not array.size:
        return {}
    return {
        "mod": mod,
        "population": population,
        "metric": metric,
        "n": array.size,
        "mean": float(array.mean()),
        "p0.5": float(np.quantile(array, 0.005)),
        "p50": float(np.quantile(array, 0.5)),
        "p90": float(np.quantile(array, 0.9)),
        "p99": float(np.quantile(array, 0.99)),
        "p99.9": float(np.quantile(array, 0.999)),
        "min": float(array.min()),
        "max": float(array.max()),
        "frac_ge_0p999": float((array >= 0.999).mean()),
    }


def _auc(positive: np.ndarray, negative: np.ndarray) -> float:
    """Probability a positive outranks a negative, ties counting as half."""
    positives = positive[np.isfinite(positive)]
    negatives = negative[np.isfinite(negative)]
    if not positives.size or not negatives.size:
        return float("nan")
    combined = np.concatenate([positives, negatives])
    ranks = pd.Series(combined).rank(method="average").to_numpy()
    rank_sum = ranks[: positives.size].sum()
    return float(
        (rank_sum - positives.size * (positives.size + 1) / 2.0)
        / (positives.size * negatives.size)
    )


def _best_bar(positive: np.ndarray, negative: np.ndarray) -> tuple[float, float]:
    """Bar maximising balanced accuracy, and that accuracy."""
    candidates = np.unique(
        np.round(np.concatenate([positive, negative]), 6)
    )
    best = (float("nan"), -1.0)
    for bar in candidates:
        sensitivity = float((positive >= bar).mean())
        specificity = float((negative < bar).mean())
        score = 0.5 * (sensitivity + specificity)
        if score > best[1]:
            best = (float(bar), score)
    return best


def separation_table(
    genome: pd.DataFrame,
    *,
    mod: str,
    pair_ploidy: Mapping[str, str],
) -> pd.DataFrame:
    """AUC and best bar per ploidy class and metric (duplicates against keep-apart).

    A caveat is recorded in the table: when the reference labels themselves were
    produced by one of these metrics on this test set, the AUC is circular and
    only describes how well the label is reproduced, not which scale is better.
    """
    frame = genome.assign(ploidy=genome["pair"].map(pair_ploidy))
    rows: list[dict[str, object]] = []
    for ploidy, sub in frame.groupby("ploidy"):
        if ploidy == "cross":
            continue
        merge = sub.loc[sub["window_set"] == "dup"]
        keep = sub.loc[sub["window_set"] == "fail"]
        if merge.empty:
            continue
        for metric in ("worst", "mean"):
            if metric not in sub:
                continue
            positive = merge[metric].to_numpy(dtype=np.float64)
            negative = keep[metric].to_numpy(dtype=np.float64)
            if positive.size == 0 or negative.size == 0:
                continue
            bar, accuracy = _best_bar(positive, negative)
            rows.append(
                {
                    "mod": mod,
                    "ploidy": ploidy,
                    "metric": metric,
                    "n_merge_ref": positive.size,
                    "n_keep_ref": negative.size,
                    "auc": _auc(positive, negative),
                    "overlap_keep_above_lowest_dup": int(
                        (negative >= np.nanmin(positive)).sum()
                    ),
                    "best_bar": bar,
                    "balanced_accuracy": accuracy,
                }
            )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# report writers (called from Nextflow)
# --------------------------------------------------------------------------- #
def _ensure_dir(path: str | Path) -> Path:
    target = Path(path)
    target.mkdir(parents=True, exist_ok=True)
    return target


def _population_note(part: pd.DataFrame) -> str:
    """Say so when a ploidy has only one reference population.

    Every distribution in these reports is drawn as released-merge against
    keep-apart, so the code used to require both and skipped the ploidy
    otherwise. AA can never satisfy that: it is excluded by policy and therefore
    has no `dup` row in any scan, so AA produced no panels at all - not because
    the data was missing but because the frame assumed a comparison it cannot
    have. The distributions are still worth drawing: they show where the excluded
    pairs sit relative to the caps. The note makes the absent half explicit rather
    than letting a single-colour histogram imply the other class was empty by
    chance.
    """
    n_merge = int((part["window_set"] == "dup").sum())
    n_keep = int((part["window_set"] == "fail").sum())
    if n_merge and n_keep:
        return ""
    if n_merge:
        return (
            f"; no released keep-apart pair - the {n_merge} released merges "
            "are the whole population"
        )
    if n_keep:
        return (
            f"; no released merge exists for this ploidy - the {n_keep} "
            "keep-apart pairs are the whole population"
        )
    return "; neither reference population is present"


def judged_bad_share_report(
    pairs: pd.DataFrame,
    *,
    label: str,
    out_dir: str | Path,
    prefix: str,
    rules: Sequence[str] = ("mismatch<=2",),
    ploidies: Sequence[str] = ("AABBDD", "AABB", "DD", "AA"),
    caps: Sequence[float] = (
        0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.15,
    ),
    candidate_total_mb: float = 400.0,
    candidate_longest_mb: float = 8.0,
    candidate_bar: float = 0.996,
    candidate_share: float | None = None,
    share_is_gate: bool = False,
    genome_metric: str = "pooled",
    display_max_pct: float = 20.0,
    bin_width_pct: float = 0.5,
    zoom_max_pct: float = 10.0,
    zoom_bin_pct: float = 0.1,
    zoom_linear_drop_outside: bool = False,
) -> dict[str, Path]:
    """Distribution of the bad share among windows that could actually be scored.

    ``total_bad_mb`` is a geometric length, so a region with too few informative
    sites is counted as bad even though nothing was measured there. That makes a
    low-coverage genome look worse than an identical one whose windows were all
    scorable. The fair quantity is ``bad_frac_judged`` - bad length over the
    length of the windows whose own site count cleared the threshold - and this
    report publishes its distribution, together with the same figures drawn from
    the span-based length so the two can be compared side by side.

    Per ploidy and rule it writes

      * ``...judged_bad_share.<ploidy>.stacked.png`` - the share (%) per pair,
        released merge against keep-apart, linear 0-``100`` with 1 % bins;
      * ``...stacked.zoom.png`` - the decision band (0-``display_max_pct``) on a
        log count axis, because the keep-apart population is more numerous and
        would otherwise flatten the merge bars this frame exists to resolve;
      * ``...stacked.zoom.linear_y.png`` - the same band tighter
        (0-``zoom_max_pct``) with the counts drawn as they are, so the absolute
        mass of each bar is readable. With ``zoom_linear_drop_outside`` the pairs
        above ``zoom_max_pct`` are left out of the histogram instead of pooled in
        the last bar: a share distribution has a long right tail (most pairs sit
        past 10 %), and pooling it makes one bar taller than the whole decision
        band, so the axis is fitted to the tail and the band is unreadable.

    The zoom frames use a finer bin width (``zoom_bin_pct``) than the full frame,
    because the share is quantised by the window count: a pair's share moves in
    steps of 1 / n_tested, which is about 0.011 % for 12 400 hexaploid windows.
    A 0.5 % bin is therefore roughly 45 times the quantum and merges adjacent
    values that are genuinely different; 0.1 % keeps about 10 values per bin,
    which is as fine as the data supports before every bar becomes one pair.
      * ``...judged_bad_share.<ploidy>.vs_total.png`` - the same pairs with the
        span-based total on x and the judged share on y, which is where a pair
        that the old metric ranked badly but that is actually clean becomes
        visible as vertical movement;
      * ``...judged_bad_share.<ploidy>.sweep.tsv`` - pass / released-merge /
        released-keep counts per candidate share cap, with the other two caps
        held at their candidates so the share is the only thing deciding.

    Shares are expressed in percent in both the figure and the table, because the
    decision band is a few percent wide and ``0.028`` is harder to read than
    ``2.8``.
    """
    out = _ensure_dir(out_dir)
    genome_col = f"genome_{genome_metric}"
    written: dict[str, Path] = {}
    sweep_rows: list[dict[str, object]] = []

    for ploidy in ploidies:
        for rule in rules:
            part = pairs.loc[
                (pairs["ploidy"] == ploidy) & (pairs["rule"] == rule)
            ].copy()
            if part.empty:
                continue
            # AA has no released merge, so requiring both populations would drop
            # it entirely and publish nothing for a ploidy that has measurements.
            # The panels are drawn from whatever is there and say so in the title.
            population_note = _population_note(part)
            if "bad_frac_judged" not in part:
                raise KeyError(
                    f"{label}/{ploidy}: the per-pair table has no bad_frac_judged "
                    "column; re-run the identical-run stage"
                )
            part["population"] = part["window_set"].map(
                {"dup": "released_merge", "fail": "released_keep"}
            )
            part["bad_pct_judged"] = 100.0 * part["bad_frac_judged"]
            part["bad_pct_span"] = 100.0 * part["bad_frac"]

            candidate_longest = float(candidate_longest_mb)
            pass_total = part["total_bad_mb"] <= float(candidate_total_mb)
            pass_bar = part[genome_col] >= float(candidate_bar)
            pass_longest = part["longest_bad_mb"] <= candidate_longest

            if share_is_gate and candidate_share is None:
                raise ValueError(
                    f"{label}/{ploidy}: share_is_gate needs candidate_share"
                )
            # When the share *is* the gate, it replaces the **total** cap only.
            # The share normalises the bad length by the scored genome, which is
            # what the total was a crude proxy for, so keeping both would count
            # the same evidence twice. The **longest block** is a different
            # quantity - one contiguous stretch, not a sum - and it is kept:
            # a pair can sit at a low bad share and still have a single 30-186 Mb
            # block, which is a structural anomaly (mis-assigned subgenome,
            # translocation) rather than the scattered noise the share measures.
            pass_share = (
                part["bad_frac_judged"] <= float(candidate_share)
                if share_is_gate
                else pd.Series(True, index=part.index)
            )
            held = (
                pass_longest & pass_bar
                if share_is_gate
                else (pass_total & pass_longest & pass_bar)
            )
            held_desc = (
                f"share <= {100.0 * float(candidate_share):.3g}% & longest <= "
                f"{candidate_longest:g} Mb & {genome_metric} >= {candidate_bar:g}"
                if share_is_gate
                else (
                    f"total <= {candidate_total_mb:g} Mb & longest <= "
                    f"{candidate_longest:g} Mb & {genome_metric} >= {candidate_bar:g}"
                )
            )

            # The per-pair distribution. The guide lines are percent, matching the
            # axis; the tables keep the fraction so they stay unit-free.
            guides = []
            if candidate_share is not None:
                guides.append(
                    {
                        "value": 100.0 * float(candidate_share),
                        "label": f"candidate: {100.0 * candidate_share:.1f}% bad",
                        "color": "#444444",
                        "linestyle": "-",
                    }
                )
            for alternative in _promising_share_caps(
                part, caps, held, part["bad_frac_judged"] <= 1.0
            ):
                guides.append(
                    {
                        "value": 100.0 * float(alternative),
                        "label": f"{100.0 * alternative:.1f}%",
                        "color": "#444444",
                        "linestyle": ":",
                    }
                )
            # Three frames of the same distribution. The full one shows how far
            # apart the two populations are. The zoom is the band the cap would be
            # chosen in, and it needs a log count axis because the keep-apart
            # population is 500 pairs against the merge population's 350 - on a
            # linear count axis its edge pile-up flattens the merge bars that the
            # frame exists to resolve. The linear-count zoom is the same band with
            # the counts as drawn, so the absolute mass of each bar is readable:
            # a log axis makes a 2-pair bar look comparable to a 90-pair one. That
            # last frame leaves the pairs above its ceiling out of the histogram:
            # pooled into the edge bar they would fit the y axis to the tail and
            # flatten the band to a few pixels.
            for suffix, (frame_max, frame_bin, log_counts, drop_frame) in {
                "": (100.0, 1.0, False, False),
                ".zoom": (display_max_pct, zoom_bin_pct, True, False),
                ".zoom.linear_y": (
                    zoom_max_pct, zoom_bin_pct, False, zoom_linear_drop_outside,
                ),
            }.items():
                stacked = bad_length_stacked_figure(
                    part,
                    metric="bad_pct_judged",
                    label=f"{label} / {ploidy}",
                    population_note=population_note,
                    rule=rule,
                    out=out,
                    prefix=f"{prefix}.judged_bad_share.{ploidy}",
                    bin_width=frame_bin,
                    max_value=frame_max,
                    x_log=False,
                    linear_bin_width=frame_bin,
                    linear_xlim=(0.0, frame_max),
                    drop_outside=drop_frame,
                    log_y=log_counts,
                    unit="%",
                    suffix=suffix,
                )
                written[f"{ploidy}_stacked{suffix}"] = stacked

            # Did normalising to judged windows reorder the pairs? Plot the two
            # shares against each other: a point on the diagonal means the metric
            # choice does not change that pair, and vertical distance is exactly
            # how much the unscored windows moved it.
            off_frame = int((part["bad_pct_span"] > display_max_pct).sum())
            compare = out / f"{prefix}.judged_bad_share.{ploidy}.vs_span_share.png"
            plot_scatter_two_categories(
                part,
                x_col="bad_pct_span",
                y_col="bad_pct_judged",
                category_col="population",
                category_labels={
                    "released_merge": POPULATION_LABELS["released_merge"],
                    "released_keep": POPULATION_LABELS["released_keep"],
                },
                category_colors={
                    "released_merge": POPULATION_COLORS["released_merge"],
                    "released_keep": POPULATION_COLORS["released_keep"],
                },
                title=(
                    f"{label} / {ploidy}: the same pairs as a share of the whole "
                    f"window span (x) and of the judged windows only (y) - {rule}, "
                    f"{len(part)} pairs{population_note}"
                    + (f"; {off_frame} beyond {display_max_pct:g}% off frame" if off_frame else "")
                ),
                filename=str(compare),
                xlabel="bad share of the whole window span (%)",
                ylabel="bad share of judged windows (%)",
                xlim=(0.0, display_max_pct),
                ylim=(0.0, display_max_pct),
                legend_below=True,
                reference_diagonal=True,
                diagonal_label="same pair, both measures",
                reference_lines=[
                    {
                        "axis": "y",
                        "value": 100.0 * float(candidate_share),
                        "label": f"candidate share {100.0 * candidate_share:.1f}%",
                        "color": "#444444",
                        "linestyle": ":",
                    }
                ]
                if candidate_share is not None
                else [],
                legend_ncol=2,
            )
            written[f"{ploidy}_vs_span_share"] = compare

            # The adopted gate's own panel when the share is the gate: both axes
            # are criteria, so the two cutoffs divide the plane into four regions
            # and the passing corner is visible rather than inferred. The points
            # are coloured by the outcome, not by the v1 release, so the figure
            # answers "what would this gate keep" directly.
            if share_is_gate:
                # The panel has two axes, so it draws the two continuous criteria
                # and colours by the whole three-part gate. The longest ceiling is
                # therefore not on an axis; the title states it and how many pairs
                # it removes beyond the other two, so the colouring cannot be
                # mistaken for a two-cap decision.
                gate_mask = pass_share & pass_longest & pass_bar
                part["gate_state"] = np.where(
                    gate_mask, "passes gate", "fails gate"
                )
                n_pass_dup = int(
                    (gate_mask & (part["window_set"] == "dup")).sum()
                )
                n_pass_keep = int(
                    (gate_mask & (part["window_set"] == "fail")).sum()
                )
                n_share_bar = int((pass_share & pass_bar).sum())
                n_longest_removed = int((pass_share & pass_bar & ~pass_longest).sum())
                # The bar axis is floored at 0.98 because the gate is read in
                # 0.99-1.0; state how much of the cloud that hides rather than
                # letting the frame imply the whole distribution is drawn.
                n_below = int((part[genome_col] < 0.98).sum())
                gate_fig = out / f"{prefix}.judged_bad_share.{ploidy}.share_vs_pooled.png"
                plot_scatter_two_categories(
                    part,
                    x_col="bad_pct_judged",
                    y_col=genome_col,
                    category_col="gate_state",
                    category_labels=GATE_STATE_LABELS,
                    category_colors=GATE_STATE_COLORS,
                    category_sizes={"passes gate": 46, "fails gate": 16},
                    category_alphas={"passes gate": 0.9, "fails gate": 0.35},
                    title=(
                        f"{label} / {ploidy}: the adopted gate - judged bad share "
                        f"<= {100.0 * candidate_share:.2f}%, longest <= "
                        f"{candidate_longest_mb:g} Mb, {genome_metric} >= "
                        f"{candidate_bar:g} ({rule}, {len(part)} pairs"
                        f"{population_note})\n"
                        f"keeps {n_pass_dup} released merges, admits {n_pass_keep} "
                        f"keep-apart pairs"
                        + (
                            f"; longest removes {n_longest_removed} of the "
                            f"{n_share_bar} that clear the other two"
                            if n_longest_removed
                            else "; longest removes none of the pairs that clear "
                            "the other two"
                        )
                        + (f"; {n_below} pairs below {genome_metric} 0.98 off frame" if n_below else "")
                    ),
                    filename=str(gate_fig),
                    xlabel="bad share of judged windows (%)",
                    ylabel=GENOME_METRIC_LABELS[genome_metric],
                    xlim=(0.0, zoom_max_pct),
                    ylim=(0.98, 1.0),
                    legend_below=True,
                    reference_lines=[
                        {
                            "axis": "x",
                            "value": 100.0 * float(candidate_share),
                            "label": f"share <= {100.0 * candidate_share:.2f}%",
                            "color": "#444444",
                            "linestyle": "-",
                        },
                        {
                            "axis": "y",
                            "value": float(candidate_bar),
                            "label": f"{genome_metric} >= {candidate_bar:g}",
                            "color": "#1f77b4",
                            "linestyle": "-",
                        },
                    ],
                    legend_ncol=2,
                )
                written[f"{ploidy}_share_vs_pooled"] = gate_fig

            # The sweep, with the other two caps held at their candidates.
            for cap in caps:
                hit = held & (part["bad_frac_judged"] <= float(cap))
                sweep_rows.append(
                    {
                        "mod": label,
                        "ploidy": ploidy,
                        "rule": rule,
                        "cap_share": float(cap),
                        "cap_pct": 100.0 * float(cap),
                        # The total is the only cap the share displaces, so it
                        # is the only one recorded as not held.
                        "held_total_mb": (
                            np.nan if share_is_gate else float(candidate_total_mb)
                        ),
                        "held_longest_mb": candidate_longest,
                        "held_bar": float(candidate_bar),
                        "held_genome_metric": genome_metric,
                        "held_desc": held_desc,
                        "n_pass": int(hit.sum()),
                        "n_merge": int(
                            (hit & (part["population"] == "released_merge")).sum()
                        ),
                        "n_keep": int(
                            (hit & (part["population"] == "released_keep")).sum()
                        ),
                        "n_total": int(len(part)),
                        "n_merge_total": int(
                            (part["population"] == "released_merge").sum()
                        ),
                        "n_keep_total": int(
                            (part["population"] == "released_keep").sum()
                        ),
                        "is_candidate": bool(
                            candidate_share is not None
                            and np.isclose(float(cap), float(candidate_share))
                        ),
                    }
                )
    # A ploidy with only one reference population (AA has no released merge at
    # all) has nothing to compare, so no figure is drawn. The stage still writes a
    # table with its header so a downstream reader sees an empty result rather
    # than a missing file.
    sweep_path = out / (
        f"{prefix}.judged_bad_share.{'-'.join(ploidies)}.sweep.tsv"
    )
    sweep_columns = [
        "mod", "ploidy", "rule", "cap_share", "cap_pct", "held_total_mb",
        "held_longest_mb", "held_bar", "held_genome_metric", "held_desc",
        "n_pass", "n_merge", "n_keep", "n_total", "n_merge_total", "n_keep_total",
        "is_candidate",
    ]
    if not sweep_rows:
        logger.info(
            "%s: %s has no ploidy with both reference populations; header-only table",
            label,
            ",".join(ploidies),
        )
    pd.DataFrame(sweep_rows, columns=sweep_columns).to_csv(
        sweep_path, sep="\t", index=False, float_format="%.6f"
    )
    written["sweep"] = sweep_path
    logger.info("%s: judged bad-share report written to %s", label, out)
    return written


def _promising_share_caps(
    part: pd.DataFrame,
    caps: Sequence[float],
    held: pd.Series,
    extra: pd.Series,
    *,
    top: int = 2,
) -> list[float]:
    """Caps whose verdict differs from the previous one, nearest first.

    A share sweep is mostly a plateau, and labelling three caps that all return
    the same counts says the same thing three times. Each distinct
    (merges, keep-apart) outcome is reduced to the first cap that reaches it.
    ``held`` is whatever the caller is holding fixed (the genome bar, plus the
    length caps when those are still part of the gate); ``extra`` is a mask the
    caller can pass to widen the selection, and an all-true series when there is
    nothing extra to hold.
    """
    chosen: list[float] = []
    seen: set[tuple[int, int]] = set()
    for cap in sorted(float(c) for c in caps):
        hit = held & extra & (part["bad_frac_judged"] <= cap)
        outcome = (
            int((hit & (part["window_set"] == "dup")).sum()),
            int((hit & (part["window_set"] == "fail")).sum()),
        )
        if outcome in seen:
            continue
        seen.add(outcome)
        if chosen:
            chosen.append(cap)
        if len(chosen) >= int(top):
            break
    return chosen


def _linear_frame_values(
    values: pd.Series,
    *,
    lower: float,
    upper: float,
    drop_outside: bool,
) -> pd.Series:
    """Fit values into an explicit linear frame, dropping or pooling the rest.

    ``drop_outside=False`` clips the out-of-band values onto the edge bins, so
    every pair still contributes a count. ``drop_outside=True`` keeps only the
    values inside ``[lower, upper]``: that is what a zoom frame needs when the
    tail outside the frame is larger than everything inside it, because a pooled
    edge bar would then set the y axis and flatten the band.
    """
    if drop_outside:
        return values.loc[values.between(lower, upper)]
    return values.clip(lower=lower, upper=np.nextafter(upper, lower))


def bad_length_stacked_figure(
    pairs: pd.DataFrame,
    *,
    metric: str,
    label: str,
    rule: str,
    out: Path,
    prefix: str,
    bin_width: float,
    max_value: float,
    log_y: bool = False,
    x_log: bool = True,
    linear_bin_width: float | None = None,
    linear_max_quantile: float | None = 0.995,
    linear_xlim: tuple[float, float] | None = None,
    drop_outside: bool = False,
    suffix: str = "",
    unit: str = "Mb",
    population_note: str = "",
) -> Path:
    """Stacked histogram of a bad-length metric, released merge against keep-apart.

    Every combine pair in the scan is included, so the figure shows the whole
    population rather than the two reference tails: the same axis answers "how
    much of this genome is not identical" for all 891 pairs, and the colour split
    shows where the released duplicates actually sit relative to everything the
    release kept apart.

    ``x_log`` picks the binning as well as the axis. Log binning (a width per
    decade from ``bin_width``) is right when the quantity spans orders of
    magnitude, because equal linear bins would collapse both populations into the
    first one or two bars. Linear binning (``linear_bin_width``, default one
    fortieth of the frame) is worth having alongside it: it shows the absolute
    mass of the near-zero mode, which the log axis compresses.

    On a linear axis the frame has to shrink too: a hand-set ceiling that has to
    cover the longest tail leaves the mass in one or two bars out of forty. With
    ``linear_max_quantile`` set, the linear frame ends at that quantile of the
    plotted values and everything above it is pooled into the final bin, which is
    stated in the axis label.

    ``linear_xlim`` overrides that with an explicit frame, e.g. the 1-1000 Mb band
    where both populations are still visible. Values outside the band are pooled
    into the edge bins rather than dropped, so the bar heights stay counts of
    pairs and the label reports how much was pooled at each end.

    ``drop_outside`` changes that edge behaviour: pairs outside ``linear_xlim`` are
    left out of the histogram instead of being piled onto the edge bars. Pooling
    is the right default for a full-range frame, where the edge bar is a residual
    tail, but it destroys a zoom: a handful of extreme pairs collapse into one
    very tall bar and the y axis is fitted to that bar, so the band the frame
    exists to resolve is drawn at a few pixels. Dropping them keeps the axis
    scaled to the band, and the axis label states how many pairs were omitted so
    the frame is never mistaken for the whole population.

    ``unit`` is only used in the axis labels, so a share (percent) can be drawn by
    the same code as a length (Mb); the binning modes are what the parameter set
    really selects.
    """
    part = pairs.loc[pairs["rule"] == rule].copy()
    if part.empty:
        raise ValueError(f"{label}/{rule}: no rows to plot")
    n_all = len(part)
    part["population"] = part["window_set"].map(
        {"dup": "released_merge", "fail": "released_keep"}
    )
    if x_log:
        # A floor of ``bin_width`` keeps the zero mode visible (a pair with no bad
        # stretch lands in the first bin) and each decade gets equal width.
        clipped = part[metric].clip(lower=bin_width, upper=max_value)
        decades = max(1, int(np.ceil(np.log10(max_value / bin_width))))
        edges = np.logspace(
            np.log10(bin_width), np.log10(max_value), decades * 4 + 1
        )
        x_note = (
            f"{unit}, log scale; values below {bin_width:g} pooled in the first bin"
        )
    else:
        frame = float(max_value)
        lower = 0.0
        pooled = ""
        if linear_xlim is not None:
            lower = float(linear_xlim[0])
            upper = float(linear_xlim[1])
            if not upper > lower:
                raise ValueError(
                    f"{label}/{rule}: linear_xlim must be increasing, got {linear_xlim}"
                )
            below = float((part[metric] < lower).mean())
            above_share = float((part[metric] > upper).mean())
            notes = [f"{lower:g}-{upper:g} {unit} band"]
            if drop_outside:
                # Leave the out-of-band pairs out entirely. Piling them on the
                # edge bars would fit the y axis to the tail this frame exists to
                # exclude, which flattens the band to a few pixels.
                in_band = part[metric].between(lower, upper)
                n_below = int((part[metric] < lower).sum())
                n_above = int((part[metric] > upper).sum())
                if not in_band.any():
                    raise ValueError(
                        f"{label}/{rule}: no {metric} values inside "
                        f"{lower:g}-{upper:g} {unit}"
                    )
                if n_below > 0:
                    notes.append(
                        f"{n_below} below {lower:g} {unit} outside the frame, "
                        "not drawn"
                    )
                if n_above > 0:
                    notes.append(
                        f"{n_above} above {upper:g} {unit} outside the frame, "
                        "not drawn"
                    )
                part = part.loc[in_band].copy()
                clipped = _linear_frame_values(
                    part[metric], lower=lower, upper=upper, drop_outside=True
                )
            else:
                if below > 0:
                    notes.append(
                        f"{below:.1%} below {lower:g} {unit} pooled in the first bin"
                    )
                if above_share > 0:
                    notes.append(
                        f"{above_share:.1%} above {upper:g} {unit} pooled in the last bin"
                    )
                clipped = _linear_frame_values(
                    part[metric], lower=lower, upper=upper, drop_outside=False
                )
            step = linear_bin_width if linear_bin_width else (upper - lower) / 40.0
            n_bins = max(4, int(round((upper - lower) / step)))
            edges = np.linspace(lower, upper, n_bins + 1)
            x_note = (
                f"{unit}, linear scale, {', '.join(notes)}"
                f"; bin width {(upper - lower) / n_bins:.3g} {unit}"
            )
        else:
            if linear_max_quantile is not None:
                finite = part[metric].to_numpy(dtype=np.float64)
                finite = finite[np.isfinite(finite)]
                if finite.size:
                    frame = float(np.quantile(finite, float(linear_max_quantile)))
                    frame = max(frame, bin_width * 10.0)
                    above = float((part[metric] > frame).mean())
                    if above > 0:
                        pooled = (
                            f"; {above:.1%} of pairs above {frame:.0f} {unit} "
                            "pooled in the last bin"
                        )
            clipped = part[metric].clip(lower=0.0, upper=np.nextafter(frame, 0.0))
            step = linear_bin_width if linear_bin_width else frame / 40.0
            n_bins = max(4, int(round(frame / step)))
            edges = np.linspace(0.0, frame, n_bins + 1)
            x_note = (
                f"{unit}, linear scale (bin width {frame / n_bins:.3g} {unit}{pooled})"
            )
    counts = {}
    for population in ("released_merge", "released_keep"):
        values = clipped.loc[part["population"] == population]
        if values.empty:
            continue
        hist, _ = np.histogram(values, bins=edges)
        counts[population] = hist
    if not counts:
        raise ValueError(f"{label}/{rule}: no values for {metric}")

    axis_note = "x log, y log" if (x_log and log_y) else (
        "x log, y linear" if x_log else ("x linear, y log" if log_y else "both linear")
    )
    if len(part) == n_all:
        pair_note = f"all {n_all} combine pairs"
    else:
        pair_note = f"{len(part)} of {n_all} combine pairs in frame"
    path = out / f"{prefix}.ibs1_runs.{metric}.stacked{suffix}.png"
    plot_stacked_hist_counts(
        edges,
        counts,
        title=(
            f"{label}: {metric.replace('_', ' ')} per pair, {pair_note} "
            f"(window rule {rule}; {axis_note}){population_note}"
        ),
        filename=str(path),
        x_label=f"{metric.replace('_', ' ')} ({x_note})",
        y_label="combine pairs",
        hue_order=["released_merge", "released_keep"],
        palette=POPULATION_COLORS,
        hue_labels=POPULATION_LABELS,
        log_scale=log_y,
        x_log=x_log,
        figure_size=(11, 6),
    )
    return path


def threshold_relaxation_report(
    pairs: pd.DataFrame,
    *,
    label: str,
    out_dir: str | Path,
    prefix: str,
    rules: Sequence[str] = ("mismatch<=2",),
    ploidies: Sequence[str] = ("AABBDD", "AABB", "DD", "AA"),
    candidate_total_mb: float = 400.0,
    candidate_longest_mb: float = 8.0,
    candidate_bar: float = 0.996,
    candidate_longest_by_ploidy: Mapping[str, float] | None = None,
    genome_metric: str = "pooled",
    longest_caps: Sequence[float] = (
        1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 75, 100,
    ),
    bar_caps: Sequence[float] = (
        0.9805, 0.9855, 0.9905, 0.9925, 0.9945, 0.9955,
        0.9960, 0.9965, 0.9970, 0.9975, 0.9980, 0.9990,
    ),
) -> dict[str, Path]:
    """Can the longest-block and genome-bar caps be relaxed?

    A cap can only be relaxed if the quantity separates the two reference
    populations *inside the band where the other two caps have already left the
    pair*. So each sweep holds the other two caps at their candidate values: the
    remaining variable is then the only thing deciding the outcome, and the table
    and histograms read directly as "if I move this line, what changes".

    Per ploidy and rule it publishes

      * ``...relaxation.<ploidy>.<rule>.sweep.tsv`` - pass / released-merge /
        released-keep counts for each candidate cap, for both metrics;
      * ``...relaxation.<ploidy>.<rule>.<metric>.png`` - the stacked histogram of
        the metric over all pairs of that ploidy, with the current cap and the
        relaxed alternatives drawn as guide lines.

    The histograms are deliberately zoomed: a threshold lives where the two
    populations overlap, and a full-range axis would put every pair into the first
    two bars. Pairs outside a zoom frame are pooled into the edge bars and the
    axis label says how many.
    """
    out = _ensure_dir(out_dir)
    genome_col = f"genome_{genome_metric}"
    written: dict[str, Path] = {}
    sweep_rows: list[dict[str, object]] = []

    for ploidy in ploidies:
        for rule in rules:
            part = pairs.loc[
                (pairs["ploidy"] == ploidy) & (pairs["rule"] == rule)
            ].copy()
            if part.empty:
                continue
            # Same reason as in the judged report: AA has no released merge, so
            # demanding both populations suppressed its panels entirely. Draw what
            # exists and name the absent class in the title.
            population_note = _population_note(part)
            part["population"] = part["window_set"].map(
                {"dup": "released_merge", "fail": "released_keep"}
            )
            n_merge = int((part["population"] == "released_merge").sum())
            n_keep = int((part["population"] == "released_keep").sum())
            # The longest ceiling is per ploidy: a hexaploid duplicate's only
            # non-identical region is often one 6-20 Mb assembly block, while a
            # tetraploid or diploid pair never reaches that size at all, so a
            # single global value would be either too tight or meaningless.
            cand_longest = float(
                (candidate_longest_by_ploidy or {}).get(
                    ploidy, candidate_longest_mb
                )
            )
            pass_total = part["total_bad_mb"] <= float(candidate_total_mb)
            pass_bar = part[genome_col] >= float(candidate_bar)
            pass_longest = part["longest_bad_mb"] <= cand_longest

            # Longest sweep: bar and total fixed, so this cap is the only variable.
            long_rows: list[dict[str, object]] = []
            for cap in longest_caps:
                hit = pass_total & pass_bar & (part["longest_bad_mb"] <= float(cap))
                sweep_rows.append(
                    {
                        "mod": label,
                        "ploidy": ploidy,
                        "rule": rule,
                        "metric": "longest_bad_mb",
                        "cap": float(cap),
                        "held_total_mb": float(candidate_total_mb),
                        "held_bar": float(candidate_bar),
                        "held_genome_metric": genome_metric,
                        "n_pass": int(hit.sum()),
                        "n_merge": int((hit & (part["population"] == "released_merge")).sum()),
                        "n_keep": int((hit & (part["population"] == "released_keep")).sum()),
                        "n_total": int(len(part)),
                        "n_merge_total": n_merge,
                        "n_keep_total": n_keep,
                        "is_candidate": bool(np.isclose(float(cap), cand_longest)),
                    }
                )
                long_rows.append(sweep_rows[-1])

            # Bar sweep: longest and total fixed.
            bar_rows: list[dict[str, object]] = []
            for cap in bar_caps:
                hit = pass_total & pass_longest & (part[genome_col] >= float(cap))
                sweep_rows.append(
                    {
                        "mod": label,
                        "ploidy": ploidy,
                        "rule": rule,
                        "metric": genome_col,
                        "cap": float(cap),
                        "held_total_mb": float(candidate_total_mb),
                        "held_longest_mb": cand_longest,
                        "held_genome_metric": genome_metric,
                        "n_pass": int(hit.sum()),
                        "n_merge": int((hit & (part["population"] == "released_merge")).sum()),
                        "n_keep": int((hit & (part["population"] == "released_keep")).sum()),
                        "n_total": int(len(part)),
                        "n_merge_total": n_merge,
                        "n_keep_total": n_keep,
                        "is_candidate": bool(np.isclose(float(cap), candidate_bar)),
                    }
                )
                bar_rows.append(sweep_rows[-1])

            # Keys carry the ploidy: the same figure kinds are produced for every
            # ploidy, and a bare `longest_zoom` would be overwritten three times.
            written.update(
                {
                    f"{ploidy}_{key}": path
                    for key, path in _relaxation_figures(
                        part,
                        label=label,
                        ploidy=ploidy,
                        population_note=population_note,
                        rule=rule,
                        out=out,
                        prefix=prefix,
                        genome_col=genome_col,
                        genome_metric=genome_metric,
                        candidate_total_mb=float(candidate_total_mb),
                        candidate_longest_mb=cand_longest,
                        candidate_bar=float(candidate_bar),
                        pass_total=pass_total,
                        pass_bar=pass_bar,
                        pass_longest=pass_longest,
                        longest_caps=longest_caps,
                        bar_caps=bar_caps,
                        longest_sweep=pd.DataFrame(long_rows),
                        bar_sweep=pd.DataFrame(bar_rows),
                    ).items()
                }
            )

    # The scope goes into the sweep name: the Nextflow stage runs one task per
    # ploidy/rule, and a fixed name would have 16 tasks overwrite one file.
    scope = "-".join(ploidies)
    sweep_path = out / f"{prefix}.relaxation.{scope}.sweep.tsv"
    # Explicit columns even when there are no rows: a ploidy with only one
    # reference population (AA has no released merges) still has to produce a
    # readable table, and a headerless empty file breaks every reader downstream.
    sweep_columns = [
        "mod", "ploidy", "rule", "metric", "cap", "held_total_mb", "held_bar",
        "held_longest_mb", "held_genome_metric", "n_pass", "n_merge", "n_keep",
        "n_total", "n_merge_total", "n_keep_total", "is_candidate",
    ]
    pd.DataFrame(sweep_rows, columns=sweep_columns).to_csv(
        sweep_path, sep="\t", index=False, float_format="%.6f"
    )
    written["relaxation_sweep"] = sweep_path
    logger.info("%s: relaxation report written to %s", label, out)
    return written


def _relaxation_figures(
    part: pd.DataFrame,
    *,
    label: str,
    ploidy: str,
    population_note: str = "",
    rule: str,
    out: Path,
    prefix: str,
    genome_col: str,
    genome_metric: str,
    candidate_total_mb: float,
    candidate_longest_mb: float,
    candidate_bar: float,
    pass_total,
    pass_bar,
    pass_longest,
    longest_caps: Sequence[float],
    bar_caps: Sequence[float],
    longest_sweep: pd.DataFrame,
    bar_sweep: pd.DataFrame,
) -> dict[str, Path]:
    """One zoomed stacked histogram per metric, with the caps drawn as lines.

    The guide lines are not a fixed list of round numbers: they are the three
    counted alternatives that actually pay off, taken from this task's own sweep
    (most duplicates gained, or fewest keep-apart pairs admitted). A guide line
    with the delta in its label turns the figure into the decision itself instead
    of leaving the reader to subtract two bars.
    """
    written: dict[str, Path] = {}

    def _counts(edges, values, population, *, pool: bool):
        """Bin one population into ``edges``.

        ``pool`` decides what happens to pairs outside the frame. Pooling them
        into the edge bins keeps the bars additive (every pair is still counted
        somewhere), which is right for a whole-distribution frame. It is wrong for
        a zoom: 385 of 843 hexaploid pairs sit below 0.99, and cramming them into
        the 0.99-1.0 figure's first bar produces a spike that reads as a mode
        where there is only an out-of-frame remainder. A zoom therefore drops
        them and states how many were dropped.
        """
        # `population` used to be accepted and ignored, so both series were the
        # histogram of *all* pairs: every bar was drawn twice, stacked, and only
        # the second colour was visible. Deriving the mask from `values.index`
        # rather than from ``part`` keeps this correct for the residual panels,
        # whose values come from a different (smaller) frame.
        labels = part["population"].reindex(values.dropna().index)
        values = values.dropna().loc[labels.eq(population).to_numpy()]
        if pool:
            values = values.clip(
                lower=float(edges[0]),
                upper=np.nextafter(float(edges[-1]), float(edges[0])),
            )
        else:
            values = values[
                (values >= float(edges[0])) & (values <= float(edges[-1]))
            ]
        return np.histogram(values, bins=edges)[0]

    def _frame_note(edges, values, note: str, *, pool: bool) -> str:
        """State what the frame did with the pairs it does not draw."""
        values = values.dropna()
        low = int((values < float(edges[0])).sum())
        high = int((values > float(edges[-1])).sum())
        if pool:
            extra = []
            if low:
                extra.append(f"{low} below the frame pooled in the first bin")
            if high:
                extra.append(f"{high} above the frame pooled in the last bin")
            return f"{note}; " + ", ".join(extra) if extra else note
        total = int(len(values))
        outside = low + high
        if not outside:
            return note
        return f"{note}; {outside} of {total} pairs outside the frame, not drawn"

    # --- longest bad block --------------------------------------------------- #
    # Two frames. The zoom one spans the band the cap is chosen in; the wide one
    # shows the whole tail so the zoom cannot hide a population living outside it.
    longest_frames = {
        # A zoom on the band the ceiling is chosen in, so out-of-frame pairs are
        # dropped rather than piled into the 15 Mb bar.
        "zoom": (np.arange(0.0, 16.0, 0.5), "0-15 Mb, 0.5 Mb bins", False),
        # Log-spaced on purpose: the tail spans three decades, and on a log axis
        # the first edge has to be positive, so pairs with no bad block at all
        # pool into the first bin - which the label states.
        "wide": (
            np.logspace(0.0, np.log10(700.0), 36),
            "1-700 Mb, log-spaced",
            True,
        ),
    }
    for name, (edges, note, pool) in longest_frames.items():
        counts = {
            population: _counts(
                edges, part["longest_bad_mb"], population, pool=pool
            )
            for population in ("released_merge", "released_keep")
        }
        base_merge = _cap_count(longest_sweep, candidate_longest_mb, "n_merge")
        base_keep = _cap_count(longest_sweep, candidate_longest_mb, "n_keep")
        guides = [
            {
                "value": float(candidate_longest_mb),
                "label": (
                    f"current: longest <= {candidate_longest_mb:g} Mb "
                    f"({base_merge} merge, {base_keep} keep)"
                ),
                "color": "#b15928",
                "linestyle": "-",
            }
        ]
        for alternative in _promising_caps(
            longest_sweep, candidate_longest_mb, looser_metric="longest"
        ):
            row = longest_sweep.loc[
                np.isclose(longest_sweep["cap"], float(alternative))
            ].iloc[0]
            guides.append(
                {
                    "value": float(alternative),
                    "label": (
                        f"relaxed: {alternative:g} Mb "
                        f"({int(row['n_merge']) - base_merge:+d} merge, "
                        f"{int(row['n_keep']) - base_keep:+d} keep)"
                    ),
                    "color": "#b15928",
                    "linestyle": ":",
                }
            )
        path = out / (
            f"{prefix}.relaxation.{ploidy}.longest_bad_mb.{name}.png"
        )
        plot_stacked_hist_counts(
            edges,
            counts,
            title=(
                f"{label} / {ploidy}: longest bad block per pair ({rule}, "
                f"{len(part)} pairs) - bar and total held at their candidate values"
                f"{population_note}"
            ),
            filename=str(path),
            x_label=(
                "longest bad block (Mb; "
                f"{_frame_note(edges, part['longest_bad_mb'], note, pool=pool)})"
            ),
            y_label="combine pairs",
            hue_order=["released_merge", "released_keep"],
            palette=POPULATION_COLORS,
            hue_labels=POPULATION_LABELS,
            x_log=(name == "wide"),
            # Log counts on the wide frame: the near-zero mode holds hundreds of
            # pairs and the tail bins hold one or two, and on a linear count axis
            # the tail - which is exactly where the cap is being chosen - is
            # invisible.
            log_scale=(name == "wide"),
            figure_size=(11, 6),
            reference_lines=guides,
        )
        written[f"longest_{name}"] = path

    # --- genome bar ---------------------------------------------------------- #
    metric_name = f"genome {genome_metric} hom-SNP IBS"
    # The keep-apart population has a tall spike just under 1.0 (samples from the
    # same germplasm but different accessions), so a log count axis is needed to
    # see the merge bars at all, while a linear one is needed to see where the mass
    # actually sits. Both are therefore published for every frame, with the linear
    # copy suffixed rather than replacing the log one.
    bar_frames = {
        "wide": (
            np.arange(0.900, 1.00001, 0.0025),
            "0.900-1.000, 0.0025 bins",
            True,
        ),
        # The decision band. Fine bins on purpose: the bar is being chosen inside
        # 0.99-1.000, and 0.0025-wide bins would put the whole choice in two bars.
        "zoom": (
            np.arange(0.990, 1.00001, 0.0005),
            "0.990-1.000, 0.0005 bins",
            False,
        ),
    }
    for name, (edges, note, pool) in bar_frames.items():
        counts = {
            population: _counts(edges, part[genome_col], population, pool=pool)
            for population in ("released_merge", "released_keep")
        }
        base_merge = _cap_count(bar_sweep, candidate_bar, "n_merge")
        base_keep = _cap_count(bar_sweep, candidate_bar, "n_keep")
        guides = [
            {
                "value": float(candidate_bar),
                "label": (
                    f"current: {genome_metric} >= {candidate_bar:g} "
                    f"({base_merge} merge, {base_keep} keep)"
                ),
                "color": "#1f77b4",
                "linestyle": "-",
            }
        ]
        for alternative in _promising_caps(
            bar_sweep, candidate_bar, looser_metric="bar"
        ):
            row = bar_sweep.loc[
                np.isclose(bar_sweep["cap"], float(alternative))
            ].iloc[0]
            guides.append(
                {
                    "value": float(alternative),
                    "label": (
                        f"relaxed: {alternative:g} "
                        f"({int(row['n_merge']) - base_merge:+d} merge, "
                        f"{int(row['n_keep']) - base_keep:+d} keep)"
                    ),
                    "color": "#1f77b4",
                    "linestyle": ":",
                }
            )
        for log_counts in (True, False):
            suffix = "" if log_counts else ".linear_y"
            path = out / (
                f"{prefix}.relaxation.{ploidy}.{genome_col}.{name}{suffix}.png"
            )
            plot_stacked_hist_counts(
                edges,
                counts,
                title=(
                    f"{label} / {ploidy}: {metric_name} per pair ({rule}, "
                    f"{len(part)} pairs) - total and longest held at their "
                    f"candidate values"
                    + ("" if log_counts else " (linear count axis)")
                    + population_note
                ),
                filename=str(path),
                x_label=(
                    f"{metric_name} ("
                    f"{_frame_note(edges, part[genome_col], note, pool=pool)})"
                ),
                y_label="combine pairs",
                hue_order=["released_merge", "released_keep"],
                palette=POPULATION_COLORS,
                hue_labels=POPULATION_LABELS,
                log_scale=log_counts,
                figure_size=(11, 6),
                reference_lines=guides,
            )
            written[f"bar_{name}{'' if log_counts else '_linear_y'}"] = path

    # --- the residual population each cap is actually deciding on ------------ #
    # A cap only matters for pairs that clear the other two. Plotting that subset
    # answers the relaxation question directly instead of by subtraction.
    # The residual can hold a single class even when the ploidy has both, and
    # that is itself the answer: if every released duplicate clears the other two
    # caps and no keep-apart pair does, the cap already separates the two and
    # there is nothing to relax. Requiring both classes suppressed exactly that
    # case, which is why DD had no longest panel.
    residual = part.loc[pass_total & pass_longest].copy()
    if not residual.empty:
        edges = np.arange(0.992, 1.00001, 0.0005)
        counts = {
            population: _counts(
                edges, residual[genome_col], population, pool=False
            )
            for population in ("released_merge", "released_keep")
        }
        path = out / (
            f"{prefix}.relaxation.{ploidy}.{genome_col}.bar_is_deciding.png"
        )
        plot_stacked_hist_counts(
            edges,
            counts,
            title=(
                f"{label} / {ploidy}: only the pairs that already pass total and "
                f"longest ({len(residual)} of {len(part)}) - the bar decides these"
                f"{_population_note(residual)}"
            ),
            filename=str(path),
            x_label=(
                f"{metric_name} ("
                f"{_frame_note(edges, residual[genome_col], '0.992-1.000, 0.0005 bins', pool=False)})"
            ),
            y_label="combine pairs",
            hue_order=["released_merge", "released_keep"],
            palette=POPULATION_COLORS,
            hue_labels=POPULATION_LABELS,
            log_scale=True,
            figure_size=(11, 6),
            reference_lines=[
                {
                    "value": float(candidate_bar),
                    "label": f"current: {genome_metric} >= {candidate_bar:g}",
                    "color": "#1f77b4",
                    "linestyle": "-",
                }
            ],
        )
        written["bar_is_deciding"] = path

    residual_longest = part.loc[pass_total & pass_bar].copy()
    if not residual_longest.empty:
        edges = np.arange(0.0, 31.0, 1.0)
        counts = {
            population: _counts(
                edges, residual_longest["longest_bad_mb"], population, pool=False
            )
            for population in ("released_merge", "released_keep")
        }
        path = out / (
            f"{prefix}.relaxation.{ploidy}.longest_bad_mb.is_deciding.png"
        )
        plot_stacked_hist_counts(
            edges,
            counts,
            title=(
                f"{label} / {ploidy}: only the pairs that already pass total and "
                f"the bar ({len(residual_longest)} of {len(part)}) - longest decides these"
                f"{_population_note(residual_longest)}"
            ),
            filename=str(path),
            x_label="longest bad block (Mb; 0-30, 1 Mb bins)",
            y_label="combine pairs",
            hue_order=["released_merge", "released_keep"],
            palette=POPULATION_COLORS,
            hue_labels=POPULATION_LABELS,
            figure_size=(11, 6),
            reference_lines=[
                {
                    "value": float(candidate_longest_mb),
                    "label": f"current: longest <= {candidate_longest_mb:g} Mb",
                    "color": "#b15928",
                    "linestyle": "-",
                }
            ],
        )
        written["longest_is_deciding"] = path

    return written


def _cap_count(sweep: pd.DataFrame, cap: float, column: str) -> int:
    """Count at one cap, or 0 when that cap is not in the sweep."""
    if sweep.empty:
        return 0
    hit = sweep.loc[np.isclose(sweep["cap"], float(cap))]
    return 0 if hit.empty else int(hit.iloc[0][column])


def _promising_caps(
    sweep: pd.DataFrame,
    candidate: float,
    *,
    looser_metric: str,
    top: int = 3,
) -> list[float]:
    """The looser caps that actually change the verdict, nearest first.

    A sweep is mostly plateaus: many cap values return the same pair counts. Three
    arbitrary round numbers would often land on one plateau and say the same thing
    three times, so each distinct (duplicates, keep-apart) outcome is reduced to
    the cap closest to the candidate, and only outcomes that differ from the
    candidate's are kept. ``longest`` is a ceiling and the bar is a floor, so the
    loose side is above the candidate for one and below it for the other.
    """
    if sweep.empty:
        return []
    if looser_metric == "longest":
        options = sweep.loc[sweep["cap"] > float(candidate)].copy()
        options = options.sort_values("cap", ascending=True)
    else:
        options = sweep.loc[sweep["cap"] < float(candidate)].copy()
        options = options.sort_values("cap", ascending=False)
    if options.empty:
        return []
    base = (_cap_count(sweep, candidate, "n_merge"), _cap_count(sweep, candidate, "n_keep"))
    chosen: list[float] = []
    seen: set[tuple[int, int]] = {base}
    for _, row in options.iterrows():
        outcome = (int(row["n_merge"]), int(row["n_keep"]))
        if outcome in seen:
            continue
        seen.add(outcome)
        chosen.append(float(row["cap"]))
        if len(chosen) >= int(top):
            break
    return sorted(chosen)


def bar_relaxation_drilldown(
    pairs: pd.DataFrame,
    *,
    label: str,
    ploidy: str,
    rule: str,
    pair_root: str | Path,
    pair_folders: Mapping[str, str],
    out_dir: str | Path,
    prefix: str,
    candidate_total_mb: float = 400.0,
    candidate_longest_mb: float = 8.0,
    candidate_bar: float = 0.996,
    relaxed_bar: float = 0.994,
    genome_metric: str = "pooled",
    subgenomes: Sequence[str] = ("A", "B", "D"),
) -> dict[str, Path]:
    """Name the pairs a lower genome bar admits, and plot their window IBS.

    A sweep tells you the count moves by two pairs; it does not tell you whether
    those pairs are real duplicates. That question is answered pair by pair, from
    the per-window hom-SNP IBS the identical-run stage already published, so this
    function lists the newly admitted pairs and draws each one's window IBS
    distribution per subgenome (plus the genome-wide pool).

    ``pair_folders`` maps ``window_set`` to the published folder that holds the
    per-pair bundles: released merges and keep-apart pairs are written to
    different folders (`pair_plots_negctrl` / `pair_plots` by default), and the
    per-pair table alone cannot tell which.

    The bars move only for pairs that already clear ``total`` and ``longest``,
    so the comparison is one-knob by construction: everything listed here would
    pass the other two caps at the current values.
    """
    out = _ensure_dir(out_dir)
    genome_col = f"genome_{genome_metric}"
    part = pairs.loc[
        (pairs["ploidy"] == ploidy) & (pairs["rule"] == rule)
    ].copy()
    if part.empty:
        raise ValueError(f"{label}/{ploidy}/{rule}: no rows")

    base = (
        (part["total_bad_mb"] <= float(candidate_total_mb))
        & (part["longest_bad_mb"] <= float(candidate_longest_mb))
    )
    admitted = base & (part[genome_col] >= float(relaxed_bar))
    before = base & (part[genome_col] >= float(candidate_bar))
    new = part.loc[admitted & ~before].copy()

    rows = []
    for row in part.loc[admitted].itertuples():
        rows.append(
            {
                "mod": label,
                "ploidy": ploidy,
                "rule": rule,
                "pair": row.pair,
                "window_set": row.window_set,
                "genome_metric": genome_metric,
                "genome_value": float(getattr(row, genome_col)),
                "passes_current_bar": bool(
                    float(getattr(row, genome_col)) >= float(candidate_bar)
                ),
                "total_bad_mb": float(row.total_bad_mb),
                "longest_bad_mb": float(row.longest_bad_mb),
                "candidate_bar": float(candidate_bar),
                "relaxed_bar": float(relaxed_bar),
                "candidate_total_mb": float(candidate_total_mb),
                "candidate_longest_mb": float(candidate_longest_mb),
            }
        )
    table = pd.DataFrame(rows).sort_values(
        ["window_set", "genome_value"], ascending=[True, True]
    )
    table_path = out / f"{prefix}.bar_relax.{relaxed_bar:g}.pairs.tsv"
    table.to_csv(table_path, sep="\t", index=False, float_format="%.6f")
    written: dict[str, Path] = {"pairs": table_path}

    stats_rows = []
    for row in new.itertuples():
        folder = pair_folders.get(str(row.window_set))
        if folder is None:
            logger.warning(
                "%s: no published pair folder for window_set %s; %s not plotted",
                label,
                row.window_set,
                row.pair,
            )
            continue
        bundle = Path(pair_root) / str(folder) / str(row.pair)
        if not bundle.is_dir():
            logger.warning("%s: pair bundle missing at %s", label, bundle)
            continue
        figures = _pair_ibs_distribution_figures(
            bundle,
            pair=str(row.pair),
            label=label,
            ploidy=ploidy,
            rule=rule,
            window_set=str(row.window_set),
            genome_value=float(getattr(row, genome_col)),
            relaxed_bar=float(relaxed_bar),
            out=out,
            prefix=prefix,
            subgenomes=subgenomes,
        )
        for key, (stats_row, path) in figures.items():
            written[f"{row.pair}_{key}"] = path
            # The full-range copy reports the same numbers as its zoom twin, so it
            # is a file, not a second row: one row per (pair, subgenome).
            if not key.endswith("_full"):
                stats_rows.append(stats_row)

    if stats_rows:
        stats_path = out / f"{prefix}.bar_relax.{relaxed_bar:g}.window_ibs.tsv"
        pd.DataFrame(stats_rows).to_csv(
            stats_path, sep="\t", index=False, float_format="%.6f"
        )
        written["window_ibs"] = stats_path
    logger.info(
        "%s/%s: %s pairs newly admitted at %s >= %g (from %g); %s written",
        label,
        ploidy,
        len(new),
        genome_metric,
        relaxed_bar,
        candidate_bar,
        len(written),
    )
    return written


def _pair_ibs_distribution_figures(
    bundle: Path,
    *,
    pair: str,
    label: str,
    ploidy: str,
    rule: str,
    window_set: str,
    genome_value: float,
    relaxed_bar: float,
    out: Path,
    prefix: str,
    subgenomes: Sequence[str],
) -> dict[str, tuple[dict[str, object], Path]]:
    """One window-IBS histogram per subgenome plus the genome-wide pool.

    Two frames per group. The zoom frame (0.95-1.0) is where the decision lives;
    the full frame (0-1) exists because a duplicate can carry one genuinely
    broken region, and on the zoom axis that shows up only as a couple of windows
    pinned at the left edge. The number of windows outside the zoom frame is
    stated in its axis label, so neither frame can be read as complete.
    """
    written: dict[str, tuple[dict[str, object], Path]] = {}
    frames: dict[str, pd.DataFrame] = {}
    for sg in subgenomes:
        path = bundle / f"bins.{sg}.tsv"
        if not path.exists():
            continue
        frame = pd.read_csv(path, sep="\t")
        tested = frame.loc[_tested_mask(frame)].copy()
        if tested.empty:
            continue
        frames[sg] = tested

    if not frames:
        logger.warning("%s: no bins.*.tsv with tested windows in %s", label, bundle)
        return written

    thresholds = [
        {
            "value": float(relaxed_bar),
            "label": f"pooled bar {relaxed_bar:g}",
            "color": "#7f7f7f",
            "linestyle": ":",
        }
    ]

    def _emit(group, tested, title):
        stats, zoom_path = _window_ibs_panel(
            tested,
            title=title,
            filename=out / f"{prefix}.pair_ibs.{pair}.{group}.png",
            thresholds=thresholds,
            xlim=(0.95, 1.0),
            frame="zoom",
        )
        stats.update(
            {
                "mod": label,
                "ploidy": ploidy,
                "rule": rule,
                "pair": pair,
                "window_set": window_set,
                "genome_value": genome_value,
                "subgenome": group,
            }
        )
        written[group] = (stats, zoom_path)
        # The full frame reuses the same numbers; only the axis changes.
        _full_path = out / f"{prefix}.pair_ibs.{pair}.{group}.full.png"
        _window_ibs_panel(
            tested,
            title=title,
            filename=_full_path,
            thresholds=thresholds,
            xlim=(0.0, 1.0),
            frame="full",
        )
        written[f"{group}_full"] = (dict(stats), _full_path)

    for sg, tested in frames.items():
        _emit(
            sg,
            tested,
            f"{label} / {ploidy} {pair} [{window_set}]: subgenome {sg} window "
            f"hom-SNP IBS ({rule})",
        )

    pooled = pd.concat(frames.values(), ignore_index=True)
    _emit(
        "genome",
        pooled,
        f"{label} / {ploidy} {pair} [{window_set}]: genome-pooled window IBS "
        f"({rule}; pooled {genome_value:.5f})",
    )
    return written


def _tested_mask(frame: pd.DataFrame) -> pd.Series:
    """``is_tested`` as a boolean, tolerating the tsv's string form."""
    column = frame.get("is_tested")
    if column is None:
        return pd.Series(True, index=frame.index)
    if column.dtype == bool:
        return column
    return column.astype(str).str.strip().str.lower().isin({"true", "1"})


def _window_ibs_panel(
    tested: pd.DataFrame,
    *,
    title: str,
    filename: Path,
    thresholds: Sequence[Mapping[str, object]],
    xlim: tuple[float, float],
    frame: str,
) -> tuple[dict[str, object], Path]:
    """Draw one window-IBS histogram and return the numbers behind it."""
    values = pd.to_numeric(tested["hom_ibs"], errors="coerce").dropna()
    n_match = pd.to_numeric(tested["n_match"], errors="coerce")
    n_comp = pd.to_numeric(tested["n_comp"], errors="coerce")
    pooled = float(n_match.sum() / n_comp.sum()) if n_comp.sum() else float("nan")
    n_identical = int((values >= 1.0 - 1e-9).sum())
    below = int((values < float(xlim[0])).sum())
    stats = {
        "n_windows": int(len(values)),
        "n_identical_windows": n_identical,
        "identical_frac": float(n_identical / len(values)) if len(values) else 0.0,
        "window_ibs_mean": float(values.mean()) if len(values) else float("nan"),
        "window_ibs_median": float(values.median()) if len(values) else float("nan"),
        "window_ibs_p01": float(values.quantile(0.01)) if len(values) else float("nan"),
        "window_ibs_p05": float(values.quantile(0.05)) if len(values) else float("nan"),
        "window_ibs_p25": float(values.quantile(0.25)) if len(values) else float("nan"),
        "n_windows_below_frame": below,
        "sites_pooled_ibs": pooled,
    }
    axis_note = (
        f"{xlim[0]:g}-{xlim[1]:g}"
        + (f"; {below} of {len(values):,} windows below {xlim[0]:g}, not drawn" if below else "")
    )
    plot_distribution_with_stats(
        data=tested,
        col="hom_ibs",
        title=(
            f"{title}\n"
            f"{stats['n_windows']:,} windows, {stats['identical_frac']:.1%} identical, "
            f"median {stats['window_ibs_median']:.4f}, pooled {pooled:.5f}"
        ),
        filename=str(filename),
        mean_val=stats["window_ibs_mean"],
        median_val=stats["window_ibs_median"],
        thresholds=list(thresholds),
        x_label=f"window hom-SNP IBS (1 Mb windows, tested only; {axis_note})",
        y_label="1 Mb windows",
        color="#4c72b0",
        bins=60,
        xlim=xlim,
        figure_size=(10, 6),
    )
    return stats, filename


def _windowed_label(
    name: str,
    window: float,
    n_pooled: int,
    *,
    side: str = "upper",
    unit: str = " (Mb, linear)",
) -> str:
    """Axis label for a windowed axis that states how many points were pooled.

    ``side`` is which end the window cuts (``upper`` pools the large values,
    ``lower`` the small ones), so the label cannot claim the wrong direction.
    """
    base = f"{name}{unit}"
    if not n_pooled:
        return base
    relation = ">" if side == "upper" else "<"
    # Compact on purpose: three of these labels can appear at once, and the full
    # sentence crowds out the ticks they are supposed to explain.
    return f"{base}; {n_pooled} pooled {relation} {window:g}"


def three_gate_decision_report(
    pairs: pd.DataFrame,
    *,
    label: str,
    rule: str,
    ploidy: str,
    out_dir: str | Path,
    prefix: str,
    total_caps: Sequence[float] = (200, 300, 400, 500, 600),
    longest_caps: Sequence[float] = (5, 10, 20, 50),
    bars: Sequence[float] = (0.985, 0.990, 0.995, 0.996, 0.997),
    views: Sequence[tuple[float, float]] = ((22, -58), (8, -90), (60, -90)),
    candidate_total_mb: float = 400.0,
    candidate_longest_mb: float = 5.0,
    candidate_bar: float = 0.996,
    candidate_share: float | None = None,
    total_display_max_mb: float = 1000.0,
    # A window of 0 or None draws the full data range; anything positive windows
    # the axis and pools the excess at its edge with the count in the label.
    longest_display_max_mb: float | None = 100.0,
    genome_display_min: float | None = 0.9,
    # Which genome-wide reduction the bar is read on: ``pooled`` (site-weighted
    # over all shared subgenomes, the default), ``mean`` or ``worst``.
    genome_metric: str = "pooled",
) -> dict[str, Path]:
    """The three gates together: joint 3-D view plus a grid of verdicts.

    A pair is kept when all three ceilings hold:

      * ``total_bad_mb``  - how much of the genome is not identical;
      * ``longest_bad_mb`` - the worst single block;
      * the genome bar - whole-genome hom-SNP IBS, read on site-weighted pooled
        identity by default (see ``genome_metric``; the worst-subgenome value is
        still published beside it), as a floor.

    Published artefacts:

      * one 3-D scatter (axes: total, longest, genome) coloured by the reference
        label, with the candidate ceilings drawn as translucent planes, from
        several camera angles so the separation can be judged rather than assumed.
        Both length axes are linear and the total is windowed to
        ``total_display_max_mb`` (0-1000 by default), because a log axis compresses
        the 0-400 Mb band - the only band where the decision is made - into a
        sliver. Pairs past the window are pooled at its edge and counted in the
        axis label rather than dropped;
      * the pairwise 2-D projections, because a 3-D cloud hides which pair of
        axes actually separates;
      * a verdict grid over the three caps, per reference population.
    """
    out = _ensure_dir(out_dir)
    if genome_metric not in GENOME_METRICS:
        raise ValueError(
            f"genome_metric must be one of {GENOME_METRICS}, got {genome_metric!r}"
        )
    genome_col = f"genome_{genome_metric}"
    part = pairs.loc[(pairs["rule"] == rule) & (pairs["ploidy"] == ploidy)].copy()
    if part.empty:
        raise ValueError(f"{label}/{ploidy}/{rule}: no pairs")
    if genome_col not in part:
        raise ValueError(
            f"{genome_col} missing from the per-pair table; re-run the "
            "identical-run stage so the reductions are published"
        )
    part["population"] = part["window_set"].map(
        {"dup": "released_merge", "fail": "released_keep"}
    )
    written: dict[str, Path] = {}

    # Linear axes on purpose: the decision band is 0-400 Mb on the total and
    # 0-10 Mb on the longest block, and a log axis squeezes both into a sliver
    # while giving two decades of width to the keep-apart tail that is not
    # ambiguous in the first place. The total is windowed instead; pairs past the
    # window are pooled at its edge so the count stays visible, and the label says
    # how many were pooled.
    part["total_disp"] = part["total_bad_mb"].clip(upper=float(total_display_max_mb))
    n_pooled = int((part["total_bad_mb"] > float(total_display_max_mb)).sum())
    total_label = _windowed_label(
        "total bad length", total_display_max_mb, n_pooled
    )
    # The longest block reaches ~650 Mb, which on a linear axis would flatten the
    # 5 Mb ceiling against the frame and make it unreadable. Window it too; a
    # caller that wants the full span passes ``None`` for the window.
    if not longest_display_max_mb:
        part["longest_disp"] = part["longest_bad_mb"]
        longest_label = "longest bad block (Mb, linear)"
        longest_window = None
    else:
        part["longest_disp"] = part["longest_bad_mb"].clip(
            upper=float(longest_display_max_mb)
        )
        n_long_pooled = int(
            (part["longest_bad_mb"] > float(longest_display_max_mb)).sum()
        )
        longest_label = _windowed_label(
            "longest bad block", longest_display_max_mb, n_long_pooled
        )
        longest_window = (0.0, float(longest_display_max_mb))
    # The genome axis is floored at 0.9: the bar is read in the 0.99-1.0 band
    # and everything below ~0.95 is unambiguously keep-apart, so a wider span
    # spends most of the axis on a region that never carries the decision. Same
    # convention as the length axes - pooled at the floor, count in the label.
    genome_axis_name = GENOME_METRIC_LABELS[genome_metric]
    if not genome_display_min:
        part["genome_disp"] = part[genome_col]
        genome_label = genome_axis_name
        genome_window = None
    else:
        genome_floor = float(genome_display_min)
        part["genome_disp"] = part[genome_col].clip(lower=genome_floor)
        n_genome_pooled = int((part[genome_col] < genome_floor).sum())
        genome_label = _windowed_label(
            genome_axis_name,
            genome_floor,
            n_genome_pooled,
            side="lower",
            unit="",
        )
        genome_window = (genome_floor, 1.0)
    # The one candidate gate, shared by the 3-D planes and the 2-D guide lines so
    # every panel cuts the cloud at the same place. Keyed by metric, not by axis:
    # the same cutoff sits on a different axis in each 2-D projection, and
    # binding the axis here is what once drew the longest ceiling across the
    # genome axis.
    candidate_specs = {
        "total_bad_mb": {
            "value": float(candidate_total_mb),
            "label": f"total <= {candidate_total_mb:g} Mb",
            "color": "#6a3d9a",
            "alpha": 0.20,
        },
        "longest_bad_mb": {
            "value": float(candidate_longest_mb),
            "label": f"longest <= {candidate_longest_mb:g} Mb",
            "color": "#b15928",
            "alpha": 0.20,
        },
        "genome": {
            "value": float(candidate_bar),
            "label": f"genome >= {candidate_bar:g} ({genome_metric})",
            "color": "#1f77b4",
            "alpha": 0.20,
        },
    }

    if candidate_share is not None:
        # Only the total ceiling is displaced by the share; the longest ceiling
        # is still part of the gate and must keep its normal styling so it is not
        # misread as decorative.
        candidate_specs["total_bad_mb"]["label"] += " (reference, not gated)"
        candidate_specs["total_bad_mb"]["alpha"] = 0.08

    def candidate(metric: str, axis: str) -> dict:
        return dict(candidate_specs[metric], axis=axis)

    # The decision the gate actually makes, so a panel can be coloured by the
    # outcome instead of by the v1 release. Computed from the same three
    # candidate values that are drawn on the panels, so the colouring can never
    # disagree with the lines a reader uses to check it.
    # When the ploidy is gated on the judged share, that is the decision this
    # panel colours - not the length caps the axes happen to show. The two length
    # axes are then diagnostic (they describe the same bad-stretch list), and the
    # title says so, because a reader must not look for the 3 % cut on an axis
    # that does not carry it.
    if candidate_share is not None:
        if "bad_frac_judged" not in part:
            raise ValueError(
                f"{label}/{ploidy}: candidate_share needs bad_frac_judged; re-run "
                "the identical-run stage"
            )
        # The share displaces the total ceiling and nothing else: the longest
        # block measures one contiguous stretch, so it stays in the gate.
        part["gate_pass"] = (
            (part["bad_frac_judged"] <= float(candidate_share))
            & (part["longest_bad_mb"] <= float(candidate_longest_mb))
            & (part[genome_col] >= float(candidate_bar))
        )
    else:
        part["gate_pass"] = (
            (part["total_bad_mb"] <= float(candidate_total_mb))
            & (part["longest_bad_mb"] <= float(candidate_longest_mb))
            & (part[genome_col] >= float(candidate_bar))
        )
    gate_note = (
        f"adopted gate: judged share <= {100.0 * float(candidate_share):.2f}% AND "
        f"longest <= {candidate_longest_mb:g} Mb AND {genome_metric} >= "
        f"{candidate_bar:g}; the total axis is diagnostic"
        if candidate_share is not None
        else (
            f"adopted gate: total <= {candidate_total_mb:g} Mb AND longest <= "
            f"{candidate_longest_mb:g} Mb AND {genome_metric} >= {candidate_bar:g}"
        )
    )
    part["gate_state"] = np.where(part["gate_pass"], "passes gate", "fails gate")
    short_labels = {"released_merge": "released merge",
                    "released_keep": "released keep apart"}
    for index, (elev, azim) in enumerate(views):
        path = out / f"{prefix}.three_gate.{ploidy}.view{index + 1}.png"
        plot_scatter_3d(
            part,
            "total_disp",
            "longest_disp",
            "genome_disp",
            "population",
            ["released_merge", "released_keep"],
            POPULATION_COLORS,
            title=(
                f"{label} / {ploidy}: total bad length vs longest bad block vs "
                f"genome IBS ({rule}, {len(part)} pairs)"
            ),
            filename=str(path),
            hue_labels=short_labels,
            x_label=total_label,
            y_label=longest_label,
            z_label=genome_label,
            xlim=(0.0, float(total_display_max_mb)),
            ylim=longest_window,
            zlim=genome_window,
            marker_size=9,
            alpha=0.5,
            elev=elev,
            azim=azim,
            figure_size=(13, 10),
            thresholds=[
                candidate("total_bad_mb", "x"),
                candidate("longest_bad_mb", "y"),
                candidate("genome", "z"),
            ],
        )
        written[f"view{index + 1}"] = path

    # Pairwise projections: cheaper to read, and they show which axes carry the
    # separation (a 3-D cloud can look separated along the camera direction only).
    # Same linear axes and the same window as the 3-D view, so a point sits at the
    # same relative position in all four panels.
    length_axis = {
        "total_disp": (total_label, (0.0, float(total_display_max_mb)), "total_bad_mb"),
        "longest_disp": (longest_label, longest_window, "longest_bad_mb"),
        "genome_disp": (genome_label, genome_window, "genome"),
    }
    for x_col, y_col, note in (
        ("total_disp", "longest_disp", "total vs longest"),
        ("total_disp", "genome_disp", "total vs genome"),
        ("longest_disp", "genome_disp", "longest vs genome"),
    ):
        # Keep the published file names stable: the display column is an axis
        # detail, not a different metric.
        slug = {
            "total_disp": "total_bad_mb",
            "longest_disp": "longest_bad_mb",
            # Stable slug: the panel is "the genome axis"; which reduction
            # it carries is stated in the title and the axis label, so a
            # metric change does not orphan the previous figures.
            "genome_disp": "genome_worst",
        }
        x_slug, y_slug = slug.get(x_col, x_col), slug.get(y_col, y_col)
        title = (
            f"{label} / {ploidy}: {note} ({rule})"
            + (
                f" - genome bar read on {genome_metric}"
                if y_col == "genome_disp"
                else ""
            )
        )
        guide = [
            candidate(length_axis[x_col][2], "x"),
            candidate(length_axis[y_col][2], "y"),
        ]
        path = out / f"{prefix}.three_gate.{ploidy}.{x_slug}_vs_{y_slug}.png"
        plot_scatter_two_categories(
            part,
            x_col,
            y_col,
            category_col="population",
            category_labels=POPULATION_LABELS,
            category_colors=POPULATION_COLORS,
            title=title,
            filename=str(path),
            xlabel=length_axis[x_col][0],
            ylabel=length_axis[y_col][0],
            xlim=length_axis[x_col][1],
            ylim=length_axis[y_col][1],
            alpha=0.75,
            s=26,
            legend_below=True,
            # Two guide lines on top of the two populations, so a single column
            # would run into the x label.
            legend_ncol=2,
            # Each cutoff takes the axis it is actually plotted on in this panel.
            # Carrying the 3-D axis assignment over is what drew the longest
            # ceiling across the genome axis of the longest-vs-genome panel.
            reference_lines=guide,
        )
        written[f"{x_slug}_vs_{y_slug}"] = path

        # Same cloud, coloured by the decision the gate actually makes instead of
        # by the v1 release. The reference labels answer "did v1 merge this?", but
        # the operating question is "does this pair pass?", and a reader cannot
        # answer that from the panel without mentally AND-ing three ceilings. The
        # failing cloud is drawn first and muted so the admitted points stay
        # legible where the two overlap.
        gate_path = out / f"{prefix}.three_gate.{ploidy}.{x_slug}_vs_{y_slug}.final_gate.png"
        plot_scatter_two_categories(
            part,
            x_col,
            y_col,
            category_col="gate_state",
            category_labels=GATE_STATE_LABELS,
            category_colors=GATE_STATE_COLORS,
            title=(
                f"{label} / {ploidy}: {note} ({rule}) - coloured by the gate"
                f" ({int(part['gate_pass'].sum())}/{len(part)} pairs pass)\n"
                f"{gate_note}"
            ),
            filename=str(gate_path),
            xlabel=length_axis[x_col][0],
            ylabel=length_axis[y_col][0],
            xlim=length_axis[x_col][1],
            ylim=length_axis[y_col][1],
            alpha=0.75,
            s=26,
            legend_below=True,
            legend_ncol=2,
            reference_lines=guide,
        )
        written[f"{x_slug}_vs_{y_slug}_final_gate"] = gate_path

    # Verdict grid: how many of each reference population clear all three caps.
    rows = []
    for total_cap in total_caps:
        for longest_cap in longest_caps:
            for bar in bars:
                keep = (
                    (part["total_bad_mb"] <= float(total_cap))
                    & (part["longest_bad_mb"] <= float(longest_cap))
                    & (part[genome_col] >= float(bar))
                )
                for tag in ("released_merge", "released_keep"):
                    hit = keep & (part["population"] == tag)
                    total = part["population"] == tag
                    rows.append(
                        {
                            "mod": label,
                            "ploidy": ploidy,
                            "rule": rule,
                            "total_cap_mb": float(total_cap),
                            "longest_cap_mb": float(longest_cap),
                            "genome_bar": float(bar),
                            "population": tag,
                            "n_pass": int(hit.sum()),
                            "n_total": int(total.sum()),
                            "frac_pass": float(hit.sum() / max(1, total.sum())),
                        }
                    )
    grid = pd.DataFrame(rows)
    grid_path = out / f"{prefix}.three_gate.{ploidy}.grid.tsv"
    grid.to_csv(grid_path, sep="\t", index=False, float_format="%.6f")
    written["grid"] = grid_path

    # Unlabeled density valleys: the reference labels are themselves a threshold
    # artefact, so the honest way to place a cap is to look for a bin range that is
    # dominated by one side regardless of the label. Bins are fixed-width and
    # reported with the label split, not used to score anything.
    bins_rows = []
    for axis_name, edges in (
        (
            genome_col,
            # Coarse well below the decision point, 0.001 wide where the bar is
            # chosen. An open lower bin would silently drop the obviously-kept
            # pairs, which are exactly the ones that make the cliff visible.
            np.concatenate(
                (
                    np.array([0.0, 0.90, 0.95, 0.97, 0.98, 0.985]),
                    np.round(np.arange(0.988, 1.0005, 0.001), 4),
                )
            ),
        ),
        (
            "total_bad_mb",
            np.array([0, 25, 50, 100, 150, 200, 250, 300, 350,
                      400, 500, 750, 1000, np.inf]),
        ),
        (
            "longest_bad_mb",
            np.array([0, 1, 2, 3, 5, 10, 20, 50, 100, np.inf]),
        ),
    ):
        values = part[axis_name].to_numpy()
        for lo, hi in zip(edges[:-1], edges[1:]):
            hit = (values >= lo) & (values < hi)
            if not hit.any():
                continue
            bins_rows.append(
                {
                    "mod": label,
                    "ploidy": ploidy,
                    "rule": rule,
                    # "genome" stays metric-agnostic so the table does not
                    # change shape when the bar moves to another reduction.
                    "axis": "genome" if axis_name == genome_col else axis_name,
                    "bin_lo": float(lo),
                    "bin_hi": float(hi),
                    "n": int(hit.sum()),
                    "n_merge": int((hit & (part["population"] == "released_merge")).sum()),
                    "n_keep": int((hit & (part["population"] == "released_keep")).sum()),
                }
            )
    bins_path = out / f"{prefix}.three_gate.{ploidy}.bins.tsv"
    pd.DataFrame(bins_rows).to_csv(
        bins_path, sep="\t", index=False, float_format="%.6f"
    )
    written["bins"] = bins_path

    logger.info(
        "%s/%s: three-gate report written to %s (%s pairs)", label, ploidy, out, len(part)
    )
    return written


def write_identical_run_report(
    *,
    bin_root: str | Path,
    mod: str,
    label: str,
    out_dir: str | Path,
    bridge_min: float,
    decisions_tsv: str | Path,
    ploidy_samples_tsv: str | Path,
    max_gap_windows: int = 1,
    close_bad_gap_windows: int = 0,
    good_floors: Sequence[float] = (),
    mismatch_caps: Sequence[int] = (1,),
    window_mb: float = 1.0,
    max_bad_grid: Sequence[float] = (2, 3, 5, 8, 10, 15, 20, 30),
    max_n_bad_ge_2mb: int = 2,
    prefix: str = "all.sample.combine_gate",
    cache_path: str | Path | None = None,
) -> dict[str, Path]:
    """Chained-window chaining: tables and figures, no ``low`` threshold.

    Publishes the per-pair bad-stretch table, the length distribution of the
    longest bad stretch for both reference populations, and the sweep of
    ``longest bad stretch <= N`` against the released labels. The genome bar is
    reported alongside so the two decisions stay separable.

    ``good_floors`` is the window IBS at or above which a window counts as
    continuous. Exactly 1.0 is the strict reading, but a duplicate's
    non-identical windows sit near 0.989-0.992 (p10 ~0.983) — a few mismatched
    homozygous calls, not a different genome — so the default keeps them and
    only genuine drops break a run. Several floors produce several rows per pair,
    which is how the floor itself gets chosen.
    """
    out = _ensure_dir(out_dir)
    bins = load_window_bins(bin_root, cache_path=cache_path)
    genome = genome_ibs_reductions(bins)
    ploidy = ploidy_of_pairs(decisions_tsv, ploidy_samples_tsv)

    # One row set per candidate window rule. The mismatch ceiling is the
    # resolution-free form: the site error rate (~4e-4) is a per-site quantity,
    # so "at most k mismatched homozygous sites" means the same thing in a
    # 45-site window and a 1000-site one, while an IBS floor does not.
    rules: list[dict[str, object]] = [
        {"rule": f"mismatch<={cap}", "good_floor": np.nan,
         "good_max_mismatch": int(cap)}
        for cap in mismatch_caps
    ] + [
        {"rule": f"ibs>={floor:g}", "good_floor": float(floor),
         "good_max_mismatch": np.nan}
        for floor in good_floors
    ]

    per_subgenome_frames: list[pd.DataFrame] = []
    pair_frames: list[pd.DataFrame] = []
    for spec in rules:
        floor = spec["good_floor"]
        cap = spec["good_max_mismatch"]
        per_subgenome = identical_run_summary(
            bins,
            bridge_min=bridge_min,
            max_gap_windows=max_gap_windows,
            close_bad_gap_windows=close_bad_gap_windows,
            window_mb=window_mb,
            good_min=None if np.isnan(floor) else float(floor),
            good_max_mismatch=None if np.isnan(cap) else int(cap),
        )
        per_subgenome["rule"] = spec["rule"]
        per_subgenome["good_floor"] = floor
        per_subgenome["good_max_mismatch"] = cap
        per_subgenome_frames.append(per_subgenome)

        pairs = aggregate_identical_runs(per_subgenome).merge(
            genome, on=["window_set", "pair"], how="left"
        )
        pairs["ploidy"] = pairs["pair"].map(ploidy)
        pairs["rule"] = spec["rule"]
        pairs["good_floor"] = floor
        pairs["good_max_mismatch"] = cap
        pairs["mod"] = label
        pairs["genome_pass"] = pairs["genome_worst"] >= float(bridge_min)
        pair_frames.append(pairs)
        logger.info("%s: window rule %s done", label, spec["rule"])

    per_subgenome_all = pd.concat(per_subgenome_frames, ignore_index=True)
    per_subgenome_path = out / f"{prefix}.ibs1_runs.per_subgenome.tsv"
    per_subgenome_all.to_csv(
        per_subgenome_path, sep="	", index=False, float_format="%.6f"
    )

    pairs_all = pd.concat(pair_frames, ignore_index=True)
    pairs_path = out / f"{prefix}.ibs1_runs.per_pair.tsv"
    pairs_all.to_csv(pairs_path, sep="	", index=False, float_format="%.6f")

    rows: list[dict[str, object]] = []
    for spec in rules:
        rule_name = spec["rule"]
        part = pairs_all.loc[pairs_all["rule"] == rule_name]
        for max_bad in max_bad_grid:
            for n_bad in (max_n_bad_ge_2mb, 999):
                keep = (
                    part["genome_pass"]
                    & (part["longest_bad_mb"] <= float(max_bad))
                    & (part["n_bad_ge_2mb"] <= n_bad)
                )
                for tag in ("dup", "fail"):
                    hit = keep & (part["window_set"] == tag)
                    total = part["window_set"] == tag
                    rows.append(
                        {
                            "mod": label,
                            "bridge_min": bridge_min,
                            "rule": rule_name,
                            "good_floor": spec["good_floor"],
                            "max_bad_run_mb": float(max_bad),
                            "max_n_bad_ge_2mb": n_bad if n_bad < 999 else -1,
                            "population": tag,
                            "n_pass": int(hit.sum()),
                            "n_total": int(total.sum()),
                            "frac_pass": float(hit.sum() / max(1, total.sum())),
                        }
                    )
    sweep = pd.DataFrame(rows)
    sweep_path = out / f"{prefix}.ibs1_runs.sweep.tsv"
    sweep.to_csv(sweep_path, sep="	", index=False, float_format="%.6f")

    summary = pd.DataFrame(
        [
            {
                "mod": label,
                "bridge_min": bridge_min,
                "rule": spec["rule"],
                "good_floor": spec["good_floor"],
                "population": tag,
                "n_pairs": int(
                    ((pairs_all["rule"] == spec["rule"])
                     & (pairs_all["window_set"] == tag)).sum()
                ),
                "genome_pass": int(
                    (
                        (pairs_all["rule"] == spec["rule"])
                        & (pairs_all["window_set"] == tag)
                        & pairs_all["genome_pass"]
                    ).sum()
                ),
                "identical_frac_p50": float(
                    part.loc[part["window_set"] == tag, "identical_frac"].median()
                ),
                "longest_bad_p50": float(
                    part.loc[part["window_set"] == tag, "longest_bad_mb"].median()
                ),
                "longest_bad_p90": float(
                    part.loc[
                        part["window_set"] == tag, "longest_bad_mb"
                    ].quantile(0.9)
                ),
                "n_bad_ge_5mb_p50": float(
                    part.loc[part["window_set"] == tag, "n_bad_ge_5mb"].median()
                ),
            }
            for spec in rules
            for part in [pairs_all.loc[pairs_all["rule"] == spec["rule"]]]
            for tag in ("dup", "fail")
        ]
    )
    summary_path = out / f"{prefix}.ibs1_runs.summary.tsv"
    summary.to_csv(summary_path, sep="	", index=False, float_format="%.6f")

    primary = str(rules[0]["rule"])
    part = pairs_all.loc[pairs_all["rule"] == primary].copy()
    part["population"] = part["window_set"].map(
        {"dup": "released_merge", "fail": "released_keep"}
    )

    # Figure 1: longest bad stretch, duplicates against keep-apart pairs.
    plot_grouped_histogram(
        part,
        "longest_bad_mb",
        "population",
        ["released_merge", "released_keep"],
        POPULATION_COLORS,
        title=f"{label}: longest stretch outside the chained windows "
              f"({primary}, {len(part)} reference pairs)",
        filename=str(out / f"{prefix}.ibs1_runs.longest_bad.hist.png"),
        xlabel="longest bad stretch (Mb)",
        ylabel="fraction of pairs",
        hue_labels=POPULATION_LABELS,
        xlim=(0.0, float(part["longest_bad_mb"].max()) or 2.0),
        bins=40,
        figure_size=(11, 6),
    )

    # Figure 2: the operating curve at the primary floor.
    curve = sweep.loc[sweep["max_n_bad_ge_2mb"] == -1].pivot_table(
        index=["rule", "max_bad_run_mb"],
        columns="population",
        values="frac_pass",
    ).reset_index()
    primary_curve = curve.loc[curve["rule"] == primary].rename(
        columns={"dup": "duplicates_retained", "fail": "keep_apart_admitted"}
    )
    plot_multi_line_series(
        primary_curve,
        "max_bad_run_mb",
        [
            {"y_col": "duplicates_retained", "label": "duplicates retained",
             "color": POPULATION_COLORS["released_merge"], "marker": "o"},
            {"y_col": "keep_apart_admitted", "label": "keep-apart pairs admitted",
             "color": POPULATION_COLORS["released_keep"], "marker": "s"},
        ],
        title=f"{label}: chained-window gate, genome bar {bridge_min:g}, "
              f"window rule {primary}",
        filename=str(out / f"{prefix}.ibs1_runs.operating_curve.png"),
        x_label="maximum tolerated bad stretch (Mb)",
        y_label="fraction of pairs",
        figure_size=(11, 6),
    )

    if len(rules) > 1:
        # Figure 3: how the window floor trades duplicates for admitted pairs.
        floor_curve = curve.rename(
            columns={"dup": "duplicates_retained", "fail": "keep_apart_admitted"}
        )
        floor_curve["rule_index"] = [
            list(floor_curve["rule"]).index(name)
            for name in floor_curve["rule"]
        ]
        plot_multi_line_series(
            floor_curve,
            "rule_index",
            [
                {"y_col": "duplicates_retained", "label": "duplicates retained",
                 "color": POPULATION_COLORS["released_merge"], "marker": "o"},
                {"y_col": "keep_apart_admitted",
                 "label": "keep-apart pairs admitted",
                 "color": POPULATION_COLORS["released_keep"], "marker": "s"},
            ],
            title=f"{label}: window rule vs gate outcome, one line per "
                  f"bad-stretch limit",
            filename=str(out / f"{prefix}.ibs1_runs.rule_sweep.png"),
            x_label="window rule index (" +
                    ", ".join(str(r["rule"]) for r in rules) + ")",
            y_label="fraction of pairs",
            figure_size=(11, 6),
        )

    # Stacked bars over every combine pair: the whole population on one axis, so
    # the released duplicates can be seen against everything the release split.
    stacked_paths: list[Path] = []
    # total_bad_mb genuinely spans orders of magnitude, so it is published with
    # every axis combination: log x log (the default), both linear, and each axis
    # logged on its own. The linear-x versions re-bin on a linear grid, because
    # log-spaced edges on a linear axis would plot as a few wide bars near zero
    # and a dense smear on the right.
    # (suffix, x_log, y_log, explicit linear frame)
    axis_variants = (
        ("", True, True, None),
        (".linear", False, False, None),
        (".xlog", True, False, None),
        (".ylog", False, True, None),
        # The 1-1000 Mb band is where both populations still overlap: the whole
        # linear frame runs to the 99.5th percentile, which compresses this part.
        (".linear.1_1000mb", False, False, (1.0, 1000.0)),
    )
    for spec in rules:
        for metric, bin_width, max_value in (
            ("total_bad_mb", 1.0, 20_000.0),
            ("longest_bad_mb", 1.0, 1_000.0),
        ):
            if metric not in pairs_all:
                continue
            variants = axis_variants if metric == "total_bad_mb" else axis_variants[:1]
            for suffix, x_log, log_y, linear_xlim in variants:
                stacked_paths.append(
                    bad_length_stacked_figure(
                        pairs_all,
                        metric=metric,
                        label=label,
                        rule=str(spec["rule"]),
                        out=out,
                        prefix=f"{prefix}.{_slug(str(spec['rule']))}",
                        bin_width=bin_width,
                        max_value=max_value,
                        log_y=log_y,
                        x_log=x_log,
                        linear_xlim=linear_xlim,
                        suffix=suffix,
                    )
                )

    # Stacked bars over every combine pair: the whole population on one axis, so
    # the released duplicates can be seen against everything the release split.
    stacked_paths: list[Path] = []
    # total_bad_mb genuinely spans orders of magnitude, so it is published with
    # every axis combination: log x log (the default), both linear, and each axis
    # logged on its own. The linear-x versions re-bin on a linear grid, because
    # log-spaced edges on a linear axis would plot as a few wide bars near zero
    # and a dense smear on the right.
    # (suffix, x_log, y_log, explicit linear frame)
    axis_variants = (
        ("", True, True, None),
        (".linear", False, False, None),
        (".xlog", True, False, None),
        (".ylog", False, True, None),
        # The 1-1000 Mb band is where both populations still overlap: the whole
        # linear frame runs to the 99.5th percentile, which compresses this part.
        (".linear.1_1000mb", False, False, (1.0, 1000.0)),
    )
    for spec in rules:
        for metric, bin_width, max_value in (
            ("total_bad_mb", 1.0, 20_000.0),
            ("longest_bad_mb", 1.0, 1_000.0),
        ):
            if metric not in pairs_all:
                continue
            variants = axis_variants if metric == "total_bad_mb" else axis_variants[:1]
            for suffix, x_log, log_y, linear_xlim in variants:
                stacked_paths.append(
                    bad_length_stacked_figure(
                        pairs_all,
                        metric=metric,
                        label=label,
                        rule=str(spec["rule"]),
                        out=out,
                        prefix=f"{prefix}.{_slug(str(spec['rule']))}",
                        bin_width=bin_width,
                        max_value=max_value,
                        log_y=log_y,
                        x_log=x_log,
                        linear_xlim=linear_xlim,
                        suffix=suffix,
                    )
                )

    logger.info(
        "%s: chained-window report written to %s (rules %s)",
        label,
        out,
        ", ".join(str(spec["rule"]) for spec in rules),
    )
    return {
        "per_subgenome": per_subgenome_path,
        "per_pair": pairs_path,
        "sweep": sweep_path,
        "summary": summary_path,
    }


def write_pair_window_track(
    *,
    bin_root: str | Path,
    pair: str,
    window_set: str,
    label: str,
    out_dir: str | Path,
    bridge_min: float,
    good_max_mismatch: int | None = None,
    good_min: float | None = None,
    max_gap_windows: int = 1,
    window_mb: float = 1.0,
    prefix: str = "all.sample.combine_gate",
    cache_path: str | Path | None = None,
) -> dict[str, Path]:
    """Per-window track of one pair, with the stretches the rule calls bad.

    Without a picture the gate reads as a number; this shows the actual windows
    along each chromosome, which ones the rule accepted, and where the bad
    stretches sit. ``window_set`` is ``dup`` or ``fail`` (the reference label of
    the pair in the scan, not a reopened judgement).
    """
    out = _ensure_dir(out_dir)
    bins = load_window_bins(bin_root, cache_path=cache_path)
    sub = bins.loc[
        (bins["window_set"] == window_set) & (bins["pair"] == pair)
    ].copy()
    if sub.empty:
        raise ValueError(f"{pair}: no windows in the {window_set} set")

    per_subgenome = identical_run_summary(
        sub.assign(window_set=window_set),
        bridge_min=bridge_min,
        max_gap_windows=max_gap_windows,
        window_mb=window_mb,
        good_min=good_min,
        good_max_mismatch=good_max_mismatch,
    )
    table_path = out / f"{prefix}.pair_track.{_slug(pair)}.{label}.tsv"
    per_subgenome.to_csv(table_path, sep="\t", index=False, float_format="%.6f")

    sub["mismatch"] = sub["n_comp"].astype(int) - sub["n_match"].astype(int)
    if good_max_mismatch is not None:
        sub["is_good"] = sub["mismatch"] <= int(good_max_mismatch)
    elif good_min is not None:
        sub["is_good"] = sub["hom_ibs"] >= float(good_min)
    else:
        sub["is_good"] = np.isclose(sub["hom_ibs"], 1.0, atol=1e-12)

    y_low = max(0.80, float(sub["hom_ibs"].min()) - 0.01)
    for subgenome, part in sub.groupby("subgenome", sort=True):
        chrom_order = sorted(part["chrom"].astype(str).unique(), key=_natural_chrom_key)
        panels = []
        for chrom in chrom_order:
            chrom_part = part.loc[part["chrom"].astype(str) == chrom].sort_values(
                "bin_start"
            )
            if chrom_part.empty:
                continue
            x = chrom_part["bin_start"].to_numpy(dtype=np.float64) / 1e6
            y = chrom_part["hom_ibs"].to_numpy(dtype=np.float64)
            good = chrom_part["is_good"].to_numpy(dtype=bool)
            colors = ["#2ca02c" if flag else "#d62728" for flag in good]
            # Shade contiguous bad stretches so a single-window break and a
            # multi-Mb one are both visible at their own scale.
            bands: list[dict] = []
            bad = ~good
            index = 0
            while index < len(bad):
                if not bad[index]:
                    index += 1
                    continue
                start_index = index
                while index + 1 < len(bad) and bad[index + 1]:
                    index += 1
                bands.append(
                    {
                        "start": float(x[start_index]) - 0.5 * window_mb,
                        "end": float(x[index]) + 0.5 * window_mb,
                        "color": "#d62728",
                        "alpha": 0.16,
                    }
                )
                index += 1
            panels.append(
                {
                    "x": x,
                    "y": y,
                    "colors": colors,
                    "bands": bands,
                    "title": (
                        f"{chrom}: {len(x)} windows, "
                        f"{int((~good).sum())} bad"
                    ),
                }
            )
        if not panels:
            continue
        plot_track_panels(
            panels,
            x_label="position on the chromosome (Mb)",
            y_label="window hom-SNP IBS",
            filename=str(
                out / f"{prefix}.pair_track.{_slug(pair)}.{label}.{subgenome}.png"
            ),
            suptitle=(
                f"{label} / {pair} / subgenome {subgenome} ({window_set} reference): "
                + (
                    f"window continuous when <= {good_max_mismatch} mismatches"
                    if good_max_mismatch is not None
                    else f"window continuous at IBS >= {good_min:g}"
                    if good_min is not None
                    else "window continuous only at IBS = 1"
                )
            ),
            y_lim=(y_low, 1.002),
            figure_size=(15, 1.45),
            marker_size=2.0,
            legend_map={
                "#2ca02c": "continuous window",
                "#d62728": "bad window / bad stretch",
            },
        )

    logger.info("%s: pair track for %s written to %s", label, pair, out)
    return {"per_subgenome": table_path}


def _natural_chrom_key(chrom: str) -> tuple[int, str]:
    """Sort 1A, 2A, ... 10A numerically rather than lexically."""
    token = str(chrom)
    digits = ""
    while token and (token[0].isdigit() or token[0] in "-"):
        digits += token[0]
        token = token[1:]
    try:
        number = int(digits)
    except ValueError:
        number = 10_000
    return (number, token)


def _slug(text: str, limit: int = 60) -> str:
    """Filesystem-safe token for a pair name."""
    cleaned = "".join(
        char if char.isalnum() or char in "-_." else "_" for char in str(text)
    )
    return cleaned[:limit]


def write_window_gate_report(
    *,
    bin_root: str | Path,
    mod: str,
    label: str,
    out_dir: str | Path,
    prefix: str = "all.sample.combine_gate",
    lows: Sequence[float] = DEFAULT_LOW_GRID,
    quantiles: Sequence[float] = DEFAULT_WINDOW_QUANTILES,
    marks: Sequence[float] = DEFAULT_LOW_MARKS,
    strata: Sequence[tuple[int, int]] = DEFAULT_STRATA,
    xlim: tuple[float, float] = (0.85, 1.0),
    tail_xlim: tuple[float, float] = (0.85, 0.98),
    ratio_low_edge: float = 0.99,
    ratio_band_width: float = 0.0005,
    hist_bins: int = 30,
    max_plot_windows: int = 400_000,
    cache_path: str | Path | None = None,
) -> dict[str, Path]:
    """Window-level tables and figures for one test set."""
    out = _ensure_dir(out_dir)
    bins = load_window_bins(bin_root, cache_path=cache_path)
    tested = bins.loc[bins["is_tested"].astype(bool)]
    dup = tested.loc[tested["window_set"] == "dup"]
    fail = tested.loc[tested["window_set"] == "fail"]
    if dup.empty or fail.empty:
        raise ValueError(f"{label}: both the duplicate and failed-pair sets are required")

    reference = window_reference_table(
        bins, mod=mod, quantiles=quantiles, strata=strata
    )
    reference_path = out / f"{prefix}.window_ibs_reference.tsv"
    reference.to_csv(reference_path, sep="\t", index=False, float_format="%.6f")

    noise = low_noise_table(bins, mod=mod, lows=lows, strata=strata)
    noise_path = out / f"{prefix}.low_window_noise.tsv"
    noise.to_csv(noise_path, sep="\t", index=False, float_format="%.6f")

    # Window-level crossover: dense bands near 1.0 where the keep-apart
    # population overtakes duplicates. This is the figure that reads `low` off
    # the distributions instead of the run-length gate.
    ratio = window_density_ratio_table(
        bins,
        mod=mod,
        low_edge=ratio_low_edge,
        high_edge=1.0,
        band_width=ratio_band_width,
    )
    ratio_path = out / f"{prefix}.window_ibs.density_ratio.tsv"
    ratio.to_csv(ratio_path, sep="\t", index=False, float_format="%.6f")
    crossover = density_crossover(ratio)
    dup_values = dup["hom_ibs"].to_numpy(dtype=np.float64)
    fail_values = fail["hom_ibs"].to_numpy(dtype=np.float64)
    closed = bool(np.isfinite(crossover))
    crossover_table = pd.DataFrame(
        [
            {
                "mod": mod,
                "crossover_ibs": crossover,
                "ratio_band_low_edge": ratio_low_edge,
                "ratio_band_width": ratio_band_width,
                "bands_dup_dominated": int((ratio["ratio"] < 1.0).sum()),
                "dup_share_below": (
                    float((dup_values < crossover).mean()) if closed else np.nan
                ),
                "fail_share_below": (
                    float((fail_values < crossover).mean()) if closed else np.nan
                ),
                "note": (
                    f"duplicates dominate down to {crossover:.4f}"
                    if closed
                    else "no duplicate-dominated band in range: this test set "
                    "cannot fix `low` from the window crossover"
                ),
            }
        ]
    )
    crossover_path = out / f"{prefix}.window_ibs.crossover.tsv"
    crossover_table.to_csv(crossover_path, sep="\t", index=False, float_format="%.6f")

    mark_colors = {0.99: "#d62728", 0.98: "#d62728", 0.95: "#9467bd",
                   0.93: "#8c564b", 0.90: "#2ca02c"}
    thresholds = [
        {
            "value": value,
            "label": f"low = {value:g}",
            "color": mark_colors.get(value, "black"),
            "linestyle": "--",
        }
        for value in marks
    ]

    # The window table has a huge point mass at exactly 1.0 and values are
    # quantised by the informative-site count, so one frame cannot serve both
    # purposes: the overview puts the mass in context, the tail frame (log
    # density, narrower axis) is where ``low`` is actually read off.
    dup_sample = dup.sample(n=min(max_plot_windows, len(dup)), random_state=0)
    fail_sample = fail.sample(n=min(max_plot_windows, len(fail)), random_state=0)

    plot_grouped_histogram(
        dup_sample[["hom_ibs"]].assign(population="released_merge"),
        "hom_ibs",
        "population",
        ["released_merge"],
        POPULATION_COLORS,
        title=(
            f"{label}: tested 1 Mb window hom-SNP IBS of released duplicates "
            f"({len(dup):,} windows)"
        ),
        filename=str(out / f"{prefix}.window_ibs.hist.png"),
        xlabel="window hom-SNP IBS",
        ylabel="density",
        xlim=xlim,
        bins=hist_bins,
        hue_labels=POPULATION_LABELS,
        thresholds_v=thresholds,
        figure_size=(11, 6),
    )

    plot_grouped_histogram(
        pd.concat(
            [
                dup_sample[["hom_ibs"]].assign(population="released_merge"),
                fail_sample[["hom_ibs"]].assign(population="released_keep"),
            ],
            ignore_index=True,
        ),
        "hom_ibs",
        "population",
        ["released_merge", "released_keep"],
        POPULATION_COLORS,
        title=f"{label}: window hom-SNP IBS, duplicates vs keep-apart pairs",
        filename=str(out / f"{prefix}.window_ibs.vs_keep.hist.png"),
        xlabel="window hom-SNP IBS",
        ylabel="density",
        xlim=xlim,
        bins=hist_bins,
        hue_labels=POPULATION_LABELS,
        thresholds_v=thresholds,
        figure_size=(11, 6),
    )

    plot_grouped_histogram(
        pd.concat(
            [
                dup_sample[["hom_ibs"]].assign(population="released_merge"),
                fail_sample[["hom_ibs"]].assign(population="released_keep"),
            ],
            ignore_index=True,
        ).loc[lambda frame: frame["hom_ibs"] <= max(tail_xlim)],
        "hom_ibs",
        "population",
        ["released_merge", "released_keep"],
        POPULATION_COLORS,
        title=f"{label}: window hom-SNP IBS tail, duplicates vs keep-apart pairs",
        filename=str(out / f"{prefix}.window_ibs.tail.hist.png"),
        xlabel="window hom-SNP IBS",
        ylabel="density (log)",
        xlim=tail_xlim,
        bins=hist_bins,
        hue_labels=POPULATION_LABELS,
        thresholds_v=thresholds,
        log_y=True,
        figure_size=(11, 6),
    )

    # The frame the threshold is read off: dense bands just below 1.0, where
    # duplicates and keep-apart pairs actually swap rank.
    plot_grouped_histogram(
        pd.concat(
            [
                dup_sample[["hom_ibs"]].assign(population="released_merge"),
                fail_sample[["hom_ibs"]].assign(population="released_keep"),
            ],
            ignore_index=True,
        ),
        "hom_ibs",
        "population",
        ["released_merge", "released_keep"],
        POPULATION_COLORS,
        title=f"{label}: window hom-SNP IBS, duplicates vs keep-apart pairs, "
              f"{ratio_low_edge:g}-1",
        filename=str(out / f"{prefix}.window_ibs.near_one.hist.png"),
        xlabel="window hom-SNP IBS",
        ylabel="density (log)",
        xlim=(ratio_low_edge, 1.0),
        bins=max(10, int(round((1.0 - ratio_low_edge) / ratio_band_width))),
        hue_labels=POPULATION_LABELS,
        thresholds_v=[
            {"value": 0.995, "label": "0.995", "color": "#9467bd",
             "linestyle": "--"},
            {"value": 0.99, "label": "0.99", "color": "#8c564b",
             "linestyle": "--"},
        ],
        log_y=True,
        figure_size=(11, 6),
    )

    # Density ratio curve: keep-apart share over duplicate share. The curve
    # crossing parity is the window-level crossover, i.e. the candidate `low`.
    curve = ratio.loc[ratio["ratio"].notna()].copy()
    if not curve.empty:
        curve["parity"] = 1.0
        plot_multi_line_series(
            curve,
            "band_mid",
            [
                {"y_col": "ratio",
                 "label": "keep-apart share / duplicate share",
                 "color": POPULATION_COLORS["released_keep"], "marker": "o",
                 "markersize": 4},
                {"y_col": "parity", "label": "parity (equal density)",
                 "color": "#7f7f7f", "linestyle": "--", "linewidth": 1.0},
            ],
            title=(
                f"{label}: window IBS density ratio near 1.0"
                + (
                    f"; crossover {crossover:.4f}"
                    if np.isfinite(crossover)
                    else "; no duplicate-dominated band in range"
                )
            ),
            filename=str(out / f"{prefix}.window_ibs.density_ratio.png"),
            x_label="window hom-SNP IBS",
            y_label="density ratio (log)",
            log_scale=True,
            xlim=(ratio_low_edge, 1.0),
            vlines=(
                [{"x": crossover, "label": f"crossover {crossover:.4f}",
                  "color": "#d62728", "linestyle": "-"}]
                if np.isfinite(crossover)
                else None
            ),
            figure_size=(11, 6),
        )

    frames: list[pd.DataFrame] = []
    palette: dict[str, str] = {}
    stratum_colors = ("#2a78d6", "#eb6834", "#1baf7a", "#8a5cf6")
    for position, (low_edge, high_edge) in enumerate(strata):
        mask = (dup["n_comp"] >= low_edge) & (dup["n_comp"] <= high_edge)
        if not mask.any():
            continue
        name = _stratum_label(low_edge, high_edge)
        palette[name] = stratum_colors[position % len(stratum_colors)]
        frames.append(
            dup.loc[mask]
            .sample(n=min(max_plot_windows // 2, int(mask.sum())), random_state=0)[
                ["hom_ibs"]
            ]
            .assign(population=name)
        )
    if frames:
        tail = pd.concat(frames, ignore_index=True)
        plot_grouped_histogram(
            tail.loc[tail["hom_ibs"] <= max(tail_xlim)],
            "hom_ibs",
            "population",
            list(palette),
            palette,
            title=f"{label}: window hom-SNP IBS tail by informative sites "
                  f"(released duplicates)",
            filename=str(out / f"{prefix}.window_ibs.by_ncomp.png"),
            xlabel="window hom-SNP IBS",
            ylabel="density (log)",
            hue_labels={
                name: name.replace("n_comp_", "").replace("_", "-") + " sites"
                for name in palette
            },
            xlim=tail_xlim,
            bins=hist_bins,
            log_y=True,
            figure_size=(11, 6),
        )

    logger.info(
        "%s: window gate report written to %s (crossover %s)",
        label,
        out,
        f"{crossover:.4f}" if np.isfinite(crossover) else "none",
    )
    return {
        "reference": reference_path,
        "noise": noise_path,
        "density_ratio": ratio_path,
        "crossover": crossover_path,
    }


def write_genome_gate_report(
    *,
    bin_root: str | Path,
    mod: str,
    label: str,
    out_dir: str | Path,
    random_pairs_tsv: str | Path,
    decisions_tsv: str | Path,
    ploidy_samples_tsv: str | Path,
    watkins_pairs_tsv: str | Path | None = None,
    bars: Sequence[float] = DEFAULT_BAR_GRID,
    metric: str = "worst",
    ploidies: Sequence[str] = PLOIDY_ORDER,
    xlim: tuple[float, float] | None = None,
    zoom_xlim: tuple[float, float] = (0.98, 1.0),
    hist_bins: int = 60,
    cache_path: str | Path | None = None,
) -> dict[str, Path]:
    """Genome-level tables and figures for one test set."""
    out = _ensure_dir(out_dir)
    bins = load_window_bins(bin_root, cache_path=cache_path)
    genome = genome_ibs_by_pair(bins, metric=metric)
    genome["ploidy"] = genome["pair"].map(
        ploidy_of_pairs(decisions_tsv, ploidy_samples_tsv)
    )
    random = load_random_pairs(random_pairs_tsv).rename(
        columns={"worst_ibs": "worst", "mean_ibs": "mean"}
    )
    watkins = (
        load_watkins_pairs(watkins_pairs_tsv).rename(
            columns={"worst_ibs": "worst", "mean_ibs": "mean"}
        )
        if watkins_pairs_tsv
        else pd.DataFrame(columns=["pair", "worst", "mean"])
    )

    values = pd.concat(
        [
            genome.loc[:, ["pair", "window_set", metric]].rename(
                columns={metric: "value"}
            ).assign(
                population=genome["window_set"].map(
                    {"dup": "released_merge", "fail": "released_keep"}
                )
            )[["population", "value"]],
            random.assign(population="random")[["population", metric]].rename(
                columns={metric: "value"}
            ),
            watkins.assign(population="watkins")[["population", metric]].rename(
                columns={metric: "value"}
            ),
        ],
        ignore_index=True,
    ).dropna(subset=["value"])
    values_path = out / f"all.sample.combine_gate.genome_ibs_values.{label}.tsv"
    values.to_csv(values_path, sep="\t", index=False, float_format="%.6f")

    summary = pd.DataFrame(
        [
            row
            for population, sub in values.groupby("population")
            if (
                row := summarise_distribution(
                    sub["value"], mod=label, population=population, metric=metric
                )
            )
        ]
    )
    summary_path = out / "all.sample.combine_gate.genome_ibs_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False, float_format="%.6f")

    watkins_values = watkins[metric].to_numpy(dtype=np.float64)
    sweep = bar_sweep_table(
        genome,
        mod=label,
        metric=metric,
        bars=bars,
        random_values=random[metric].to_numpy(dtype=np.float64),
        watkins_values=watkins_values,
    )
    sweep_path = out / "all.sample.combine_gate.genome_bar_sweep.tsv"
    sweep.to_csv(sweep_path, sep="\t", index=False, float_format="%.6f")

    # The pooled sweep hides each class's own level, which is the only thing that
    # decides a polyploid library. Published per ploidy, with precision (what
    # share of what the bar admits is actually a released duplicate).
    ploidy_sweep = ploidy_bar_sweep_table(
        genome, mod=label, metric=metric, bars=bars, ploidies=ploidies
    )
    ploidy_sweep_path = out / "all.sample.combine_gate.genome_bar_sweep.by_ploidy.tsv"
    ploidy_sweep.to_csv(
        ploidy_sweep_path, sep="\t", index=False, float_format="%.6f"
    )
    if not ploidy_sweep.empty:
        curve = ploidy_sweep.copy()
        curve["dup_kept_pct"] = 100.0 * curve["dup_kept_frac"]
        curve["fail_admitted_pct"] = 100.0 * (
            curve["fail_admitted"] / curve["fail_total"].replace(0, np.nan)
        )
        for column, name, colour, marker in (
            ("dup_kept_pct", "released duplicates kept", "#eb6834", "o"),
            ("fail_admitted_pct", "released keep-apart admitted", "#1baf7a", "s"),
        ):
            plot_multi_line_series(
                curve.assign(**{column: curve[column]}),
                "bar",
                [
                    {
                        "y_col": column,
                        "label": name,
                        "color": colour,
                        "marker": marker,
                    }
                ],
                title=(
                    f"{label}: genome bar per ploidy class, {name} (%) "
                    f"({metric}-subgenome hom-SNP IBS)"
                ),
                filename=str(
                    out / f"all.sample.combine_gate.bar_by_ploidy.{column.split('_')[0]}.png"
                ),
                x_label="genome hom-SNP IBS bar",
                y_label="percent of class pairs",
                figure_size=(11, 6),
            )

    _plot_genome_populations(
        genome=genome,
        random=random,
        watkins=watkins,
        metric=metric,
        label=label,
        out=out,
        ploidies=ploidies,
        xlim=xlim,
        zoom_xlim=zoom_xlim,
        hist_bins=hist_bins,
    )

    curve = sweep.rename(
        columns={
            "dup_lost_frac": "duplicates_lost",
            "keep_merged_frac": "released_keep_merged",
            "random_above_frac": "random_pairs_above_bar",
        }
    )
    y_specs = [
        {"y_col": "duplicates_lost", "label": "duplicates lost",
         "color": POPULATION_COLORS["released_merge"], "marker": "o"},
        {"y_col": "released_keep_merged",
         "label": "released-keep pairs merged",
         "color": POPULATION_COLORS["released_keep"], "marker": "s"},
    ]
    if "random_pairs_above_bar" in curve:
        y_specs.append(
            {"y_col": "random_pairs_above_bar",
             "label": "random pairs above bar",
             "color": POPULATION_COLORS["random"], "marker": "^"}
        )
    plot_multi_line_series(
        curve,
        "bar",
        y_specs,
        title=f"{label}: genome-bar trade-off ({metric} subgenome IBS)",
        filename=str(out / "all.sample.combine_gate.bar_tradeoff.png"),
        x_label="genome hom-SNP IBS bar",
        y_label="fraction",
        figure_size=(11, 6),
    )
    logger.info("%s: genome gate report written to %s", label, out)
    return {
        "summary": summary_path,
        "sweep": sweep_path,
        "sweep_by_ploidy": ploidy_sweep_path,
        "values": values_path,
    }


def _panel_xlim(values: pd.Series) -> tuple[float, float]:
    """Distribution frame from the pooled 0.1th percentile, as the by-ploidy figure.

    The whole range is kept on the right (the duplicate spike is at 1.0); only
    the empty left shoulder is trimmed, and never below 0.
    """
    array = values.to_numpy(dtype=np.float64)
    array = array[np.isfinite(array)]
    low = max(0.0, float(np.quantile(array, 0.001)) - 0.02) if array.size else 0.0
    return (low, 1.0)


def _plot_genome_populations(
    *,
    genome: pd.DataFrame,
    random: pd.DataFrame,
    watkins: pd.DataFrame,
    metric: str,
    label: str,
    out: Path,
    ploidies: Sequence[str],
    xlim: tuple[float, float] | None,
    zoom_xlim: tuple[float, float],
    hist_bins: int,
    watkins_separate: bool = True,
) -> None:
    """One histogram panel per ploidy class with the null and reference overlays.

    ``genome`` must already carry a ``ploidy`` column; pairs whose class is
    ``cross`` or unknown appear in no panel rather than in several. Watkins is
    drawn as its own coloured bars in the shared panel and, because it merges
    unconditionally and sits far above every other group, once more on its own
    axis so its lower tail stays readable.

    ``xlim`` defaults to the same rule the published by-ploidy figure uses: the
    panel starts at the 0.1th percentile of the pooled values minus 0.02, so a
    group whose null sits far from 1.0 (AABBDD on `test_common_only`) still has
    its whole left shoulder inside the frame.
    """
    watkins_label = PLOIDY_ORDER[-1]
    for ploidy in ploidies:
        local = genome.loc[genome["ploidy"] == ploidy]
        frames = [
            random.loc[random["ploidy"] == ploidy, [metric]].rename(
                columns={metric: "value"}
            ).assign(population="random"),
            local.loc[:, ["window_set", metric]].rename(
                columns={metric: "value"}
            ).assign(
                population=local["window_set"].map(
                    {"dup": "released_merge", "fail": "released_keep"}
                )
            )[["population", "value"]],
        ]
        include_watkins = ploidy == watkins_label and not watkins.empty
        if include_watkins:
            frames.append(
                watkins.loc[:, [metric]].rename(columns={metric: "value"}).assign(
                    population="watkins"
                )
            )
        panel = pd.concat(frames, ignore_index=True).dropna(subset=["value"])
        if panel.empty:
            continue
        order = [
            name
            for name in ("random", "released_merge", "released_keep", "watkins")
            if name in set(panel["population"])
        ]
        bounds = xlim or _panel_xlim(panel["value"])
        plot_grouped_histogram(
            panel,
            "value",
            "population",
            order,
            POPULATION_COLORS,
            title=f"{label} / {ploidy}: {metric}-subgenome genome hom-SNP IBS",
            filename=str(
                out / f"all.sample.combine_gate.genome_ibs.{label}.{ploidy}.png"
            ),
            xlabel=f"{metric}-subgenome genome hom-SNP IBS",
            ylabel="density",
            hue_labels=POPULATION_LABELS,
            xlim=bounds,
            bins=hist_bins,
            figure_size=(11, 6),
        )

        # Zoom on the decision band: the full frame puts the null in context but
        # squeezes everything near 1.0 into one bin, which is exactly where the
        # bar is chosen. Log density keeps the pair bars visible next to a null
        # that is one to two orders of magnitude more numerous. Values outside
        # the frame are dropped by the histogram edges, so no pre-filter is
        # needed and each group is normalised on its in-band mass.
        plot_grouped_histogram(
            panel,
            "value",
            "population",
            order,
            POPULATION_COLORS,
            title=f"{label} / {ploidy}: {metric}-subgenome genome hom-SNP IBS, "
                  f"{zoom_xlim[0]:g}-{zoom_xlim[1]:g}",
            filename=str(
                out
                / f"all.sample.combine_gate.genome_ibs.{label}.{ploidy}.zoom.png"
            ),
            xlabel=f"{metric}-subgenome genome hom-SNP IBS",
            ylabel="density (log)",
            hue_labels=POPULATION_LABELS,
            xlim=zoom_xlim,
            # A 0.02-wide band with four bar series needs wide bars to stay
            # separable, so the zoom uses a third of the overview bin count.
            bins=max(10, hist_bins // 3),
            log_y=True,
            figure_size=(11, 6),
        )

        if include_watkins and watkins_separate:
            # Watkins against the hexaploid null only: the two groups are far
            # apart, so a narrow axis shows the lower tail of each without the
            # merge/keep-apart bars pushing the scale.
            own = pd.concat(
                [
                    random.loc[random["ploidy"] == ploidy, [metric]].rename(
                        columns={metric: "value"}
                    ).assign(population="random"),
                    watkins.loc[:, [metric]].rename(
                        columns={metric: "value"}
                    ).assign(population="watkins"),
                ],
                ignore_index=True,
            ).dropna(subset=["value"])
            plot_grouped_histogram(
                own,
                "value",
                "population",
                ["random", "watkins"],
                POPULATION_COLORS,
                title=f"{label} / {ploidy}: Watkins pairs vs random "
                      f"({metric}-subgenome genome hom-SNP IBS)",
                filename=str(
                    out / f"all.sample.combine_gate.genome_ibs.{label}.watkins.png"
                ),
                xlabel=f"{metric}-subgenome genome hom-SNP IBS",
                ylabel="density",
                hue_labels=POPULATION_LABELS,
                xlim=xlim or _panel_xlim(own["value"]),
                bins=hist_bins,
                figure_size=(11, 6),
            )


def write_segment_gate_report(
    *,
    bin_root: str | Path,
    mod: str,
    label: str,
    out_dir: str | Path,
    lows: Sequence[float] = DEFAULT_LOW_GRID,
    min_runs: Sequence[float] = DEFAULT_MIN_RUNS,
    min_comp: int = 100,
    min_sites: int = 500,
    skip: int = 1,
    min_covered: float = 0.5,
    cache_path: str | Path | None = None,
) -> dict[str, Path]:
    """Segment-rate table and figures for one test set."""
    out = _ensure_dir(out_dir)
    bins = load_window_bins(bin_root, cache_path=cache_path)
    table = segment_rate_table(
        bins,
        mod=label,
        lows=lows,
        min_runs=min_runs,
        min_comp=min_comp,
        min_sites=min_sites,
        skip=skip,
        min_covered=min_covered,
    )
    table_path = out / "all.sample.combine_gate.segment_rate.tsv"
    table.to_csv(table_path, sep="\t", index=False, float_format="%.6f")

    for min_run in min_runs:
        part = table.loc[table["min_run_mb"] == min_run].sort_values("low")
        if part.empty:
            continue
        plot_multi_line_series(
            part,
            "low",
            [
                {"y_col": "dup_frac", "label": "duplicates given a low segment",
                 "color": "#1f77b4", "marker": "o"},
                {"y_col": "fail_frac", "label": "failed pairs given a low segment",
                 "color": "#ff7f0e", "marker": "s"},
            ],
            title=f"{label}: segment rate vs `low` (min run {min_run:g} Mb)",
            filename=str(
                out / f"all.sample.combine_gate.segment_rate.{label}.{int(min_run)}Mb.png"
            ),
            x_label="window low-IBS threshold",
            y_label="fraction of pairs",
            figure_size=(11, 6),
        )
    logger.info("%s: segment gate report written to %s", label, out)
    return {"segment_rate": table_path}


def write_test_set_comparison(
    *,
    entries: Sequence[Mapping[str, object]],
    out_dir: str | Path,
    decisions_tsv: str | Path,
    ploidy_samples_tsv: str | Path,
    metric: str = "worst",
    bars: Sequence[float] = DEFAULT_BAR_GRID,
    cache_dir: str | Path | None = None,
) -> dict[str, Path]:
    """Cross-test-set separation table and figure.

    Each entry supplies ``bin_root``, ``mod`` (column value) and ``label`` (short
    name used in titles and file names). The genome metrics of every entry are
    scored against the same released decision table, so the comparison is on one
    label set even though the underlying scans differ.
    """
    out = _ensure_dir(out_dir)
    pair_ploidy = ploidy_of_pairs(decisions_tsv, ploidy_samples_tsv)
    cache_root = Path(cache_dir) if cache_dir else None
    frames: list[pd.DataFrame] = []
    sweeps: list[pd.DataFrame] = []
    for entry in entries:
        label = str(entry["label"])
        bins = load_window_bins(
            entry["bin_root"],
            cache_path=(cache_root / f"{label}.bins.pkl") if cache_root else None,
        )
        genome = genome_ibs_by_pair(bins, metric=metric)
        frames.append(separation_table(genome, mod=label, pair_ploidy=pair_ploidy))
        sweeps.append(bar_sweep_table(genome, mod=label, metric=metric, bars=bars))

    separation = pd.concat(frames, ignore_index=True)
    separation_path = out / "all.sample.combine_gate.test_set_separation.tsv"
    separation.to_csv(
        separation_path, sep="\t", index=False, float_format="%.6f"
    )
    sweep = pd.concat(sweeps, ignore_index=True)
    sweep_path = out / "all.sample.combine_gate.test_set_bar_sweep.tsv"
    sweep.to_csv(sweep_path, sep="\t", index=False, float_format="%.6f")

    plot = separation.loc[separation["metric"] == metric].sort_values(
        ["ploidy", "mod"]
    )
    if not plot.empty:
        # AUCs here all sit above 0.9, so the bars show the separation error
        # (1 - AUC) instead: a 0.0087 and a 0.0 stay distinguishable, and lower
        # is unambiguously better.
        categories = [f"{row.ploidy}\n{row.mod}" for row in plot.itertuples()]
        plot_categorical_bar_chart(
            categories,
            [1.0 - float(value) for value in plot["auc"]],
            title="Test-set separation of released duplicates vs keep-apart "
                  f"({metric} subgenome IBS); lower is better",
            ylabel="1 - AUC (separation error)",
            filename=str(out / "all.sample.combine_gate.test_set_separation.png"),
            colors=[
                TEST_SET_COLORS.get(str(mod), "steelblue")
                for mod in plot["mod"]
            ],
            value_formatter=lambda value: f"{value:.4f}",
            figure_size=(11, 5),
        )
    logger.info("cross-test-set comparison written to %s", out)
    return {"separation": separation_path, "sweep": sweep_path}


# --------------------------------------------------------------------------- #
# bad breadth (how widely the bad windows are spread)
# --------------------------------------------------------------------------- #
def bad_breadth_table(
    bins: pd.DataFrame,
    *,
    region_mbs: Sequence[float] = (5.0, 10.0, 20.0, 50.0),
    max_mismatch: int = 2,
) -> pd.DataFrame:
    """Per pair: what share of fixed-size regions contains a bad window.

    ``bad_pct_judged`` counts how *much* of the scored genome is bad and
    ``longest_bad_mb`` measures the worst single block; neither says how many
    places the bad windows touch. A pair whose bad windows are one per region
    everywhere and a pair with the same total concentrated in one block score
    identically on the share, so this is the natural third description.

    Definitions, kept simple so the number is auditable:

    * a window is **bad** when it fails the mismatch rule on its own
      (``n_comp - n_match > max_mismatch``) - the per-window form of the gate's
      rule, not the chained-run complement, because "does this place look bad" is
      a per-window question;
    * a **region** is ``bin_start // region_mb`` *within one chromosome and
      subgenome*, so regions never straddle a boundary and the same coordinates on
      the A and D genomes are different regions;
    * **breadth** is regions with at least one bad window over regions with at
      least one *tested* window, so a subgenome that is absent from a chromosome
      is not penalised for the missing data.

    Several region sizes are returned because the answer depends on the scale: a
    pair needs only a few hundred bad windows to touch every 10 Mb region, while
    at 50 Mb the same pair touches only where its blocks actually sit.

    Returns one row per (pair, region_mb).
    """
    required = {"pair", "subgenome", "chrom", "bin_start", "n_comp", "n_match"}
    missing = required - set(bins.columns)
    if missing:
        raise KeyError(f"bins have no {sorted(missing)}")
    tested = bins.loc[bins["is_tested"].astype(bool)]
    if tested.empty:
        raise ValueError("no tested windows")
    mismatch = tested["n_comp"].to_numpy(dtype=np.int64) - tested["n_match"].to_numpy(
        dtype=np.int64
    )
    # A negative count means n_match exceeded n_comp, which is a data error rather
    # than a perfect match; dropping those windows is safer than counting them.
    usable = mismatch >= 0
    part = tested.loc[usable]
    bad = mismatch[usable] > int(max_mismatch)
    frame = pd.DataFrame(
        {
            "pair": part["pair"].to_numpy(dtype=object),
            "subgenome": part["subgenome"].to_numpy(dtype=object),
            "chrom": part["chrom"].to_numpy(dtype=object),
            "bin_start": part["bin_start"].to_numpy(dtype=np.int64),
            "bad": bad.astype(np.int8),
        }
    )

    rows: list[dict[str, object]] = []
    for region_mb in region_mbs:
        width = float(region_mb) * 1_000_000.0
        if width <= 0:
            raise ValueError(f"region_mb must be positive, got {region_mb}")
        frame["region"] = (frame["bin_start"] // width).astype(np.int64)
        # One row per (pair, subgenome, chromosome, region). Only the aggregate is
        # kept, because the region detail is millions of rows and nothing outside
        # this function reads it.
        grouped = frame.groupby(
            ["pair", "subgenome", "chrom", "region"], sort=False, observed=True
        )["bad"].agg(n_windows="size", n_bad="sum")
        grouped = grouped.reset_index()
        grouped["touched"] = (grouped["n_bad"] > 0).astype(np.int8)
        grouped["density"] = grouped["n_bad"] / grouped["n_windows"]
        per_pair = grouped.groupby("pair", sort=False, observed=True).agg(
            n_regions=("touched", "size"),
            n_regions_touched=("touched", "sum"),
            n_bad_windows=("n_bad", "sum"),
            n_test_windows=("n_windows", "sum"),
            worst_region_bad_frac=("density", "max"),
        )
        per_pair = per_pair.reset_index()
        per_pair["breadth_pct"] = (
            100.0
            * per_pair["n_regions_touched"].astype(float)
            / per_pair["n_regions"].replace(0, np.nan)
        )
        per_pair["region_mb"] = float(region_mb)
        per_pair["bad_windows_per_touched_region"] = np.where(
            per_pair["n_regions_touched"] > 0,
            per_pair["n_bad_windows"] / per_pair["n_regions_touched"].replace(0, np.nan),
            0.0,
        )
        rows.append(per_pair)
    result = pd.concat(rows, ignore_index=True)
    return result.loc[
        :,
        [
            "pair",
            "region_mb",
            "n_test_windows",
            "n_bad_windows",
            "n_regions",
            "n_regions_touched",
            "breadth_pct",
            "bad_windows_per_touched_region",
            "worst_region_bad_frac",
        ],
    ]


def bad_breadth_report(
    bins: pd.DataFrame,
    pairs: pd.DataFrame,
    *,
    label: str,
    rule: str,
    ploidies: Sequence[str],
    out_dir: str | Path,
    prefix: str,
    region_mbs: Sequence[float] = (5.0, 10.0, 20.0, 50.0),
    plot_region_mbs: Sequence[float] | None = None,
    max_mismatch: int = 2,
    candidate_total_mb: float = 400.0,
    candidate_longest_mb: float = 8.0,
    candidate_bar: float = 0.996,
    candidate_share: float | None = None,
    caps: Sequence[float] = (5, 10, 15, 20, 25, 30, 40, 60, 80, 100),
    genome_metric: str = "pooled",
) -> dict[str, Path]:
    """Breadth distribution and its sweep, per ploidy and region size.

    Published because the question "could breadth be a gate" needs an artefact to
    point at, not only a number in a log: the stacked frame shows where the two
    reference populations sit, and the scatter against the bad share shows whether
    breadth adds a direction the share lacks.

    The **residual** frames (``*.residual.*``) restrict to the pairs that already
    clear the bar and the block ceiling, which is the only subset where a new cap
    could matter. On the full population every candidate is dominated by pairs the
    other two ceilings already reject, so a cap fitted there would look far better
    than it is.

    ``candidate_share`` is optional and only draws the reference line for the
    adopted bad-share cap, so the reader can see whether breadth would move that
    boundary.
    """
    out = _ensure_dir(out_dir)
    genome_col = f"genome_{genome_metric}"
    table = bad_breadth_table(bins, region_mbs=region_mbs, max_mismatch=max_mismatch)
    table_path = out / f"{prefix}.bad_breadth.per_pair.tsv"
    # Per-region-size rows, so a reader can compare scales without re-running.
    table.to_csv(table_path, sep="\t", index=False, float_format="%.6f")

    keep = [
        col
        for col in (
            "pair",
            "ploidy",
            genome_col,
            "total_bad_mb",
            "longest_bad_mb",
            "bad_frac_judged",
            "window_set",
        )
        if col in pairs.columns
    ]
    part_base = pairs.loc[pairs["rule"] == rule, keep].copy()
    if genome_col not in part_base:
        raise ValueError(f"{genome_col} missing; re-run the identical-run stage")
    part_base["bad_pct_judged"] = 100.0 * part_base["bad_frac_judged"]
    merged = table.merge(part_base, on="pair", how="inner")
    if merged.empty:
        raise ValueError(f"{label}: no pair in the breadth table matched the scan")
    merged["population"] = merged["window_set"].map(
        {"dup": "released_merge", "fail": "released_keep"}
    )

    plot_sizes = [float(item) for item in (plot_region_mbs or region_mbs)]
    written: dict[str, Path] = {"per_pair": table_path}
    sweep_rows: list[dict[str, object]] = []
    for ploidy in ploidies:
        part = merged.loc[merged["ploidy"] == ploidy]
        if part.empty:
            continue
        if part["population"].nunique() < 2:
            logger.info("%s/%s: one reference population only, no figures", label, ploidy)
            continue
        pass_bar = part[genome_col] >= float(candidate_bar)
        pass_longest = part["longest_bad_mb"] <= float(candidate_longest_mb)
        # The residual set is every cap the gate applies, so a breadth cap is only
        # ever asked to decide among pairs the other ceilings already accepted.
        residual = pass_bar & pass_longest
        if "total_bad_mb" in part:
            residual = residual & (part["total_bad_mb"] <= float(candidate_total_mb))

        for region_mb in plot_sizes:
            frame = part.loc[part["region_mb"] == region_mb]
            if frame.empty:
                continue
            residual_frame = frame.loc[residual.reindex(frame.index, fill_value=False)]
            for suffix, subset, note in (
                ("", frame, "all scanned pairs"),
                (
                    ".residual",
                    residual_frame,
                    f"only pairs clearing bar >= {candidate_bar:g}, block <= "
                    f"{candidate_longest_mb:g} Mb",
                ),
            ):
                if subset.empty or subset["population"].nunique() < 2:
                    continue
                stem = f"{prefix}.bad_breadth.{ploidy}.{region_mb:g}Mb"
                # --- distribution ---------------------------------------- #
                edges = np.arange(0.0, 102.0, 2.0)
                counts = {}
                for population in ("released_merge", "released_keep"):
                    values = subset.loc[
                        subset["population"] == population, "breadth_pct"
                    ]
                    counts[population] = np.histogram(
                        values.dropna().clip(0.0, 100.0), bins=edges
                    )[0]
                guides = []
                for cap in caps:
                    hit = subset["breadth_pct"] <= float(cap)
                    sweep_rows.append(
                        {
                            "mod": label,
                            "ploidy": ploidy,
                            "rule": rule,
                            "region_mb": float(region_mb),
                            "frame": suffix.lstrip(".") or "all",
                            "cap_pct": float(cap),
                            "n_pass": int(hit.sum()),
                            "n_merge": int(
                                (
                                    hit
                                    & (subset["population"] == "released_merge")
                                ).sum()
                            ),
                            "n_keep": int(
                                (hit & (subset["population"] == "released_keep")).sum()
                            ),
                            "n_pairs": int(len(subset)),
                        }
                    )
                # Label only the caps where the verdict changes, so the legend
                # does not repeat one plateau three times.
                seen: set[tuple[int, int]] = set()
                for cap in caps:
                    hit = subset["breadth_pct"] <= float(cap)
                    outcome = (
                        int((hit & (subset["population"] == "released_merge")).sum()),
                        int((hit & (subset["population"] == "released_keep")).sum()),
                    )
                    if outcome in seen:
                        continue
                    seen.add(outcome)
                    guides.append(
                        {
                            "value": float(cap),
                            "label": f"{cap:g}%: {outcome[0]} merge / {outcome[1]} keep",
                            "color": "#444444",
                            "linestyle": ":",
                        }
                    )
                    if len(guides) >= 3:
                        break
                plot_stacked_hist_counts(
                    edges,
                    counts,
                    title=(
                        f"{label} / {ploidy}: share of {region_mb:g} Mb regions with a "
                        f"bad window ({rule}, {len(subset)} pairs)\n{note}"
                    ),
                    filename=str(out / f"{stem}{suffix}.stacked.png"),
                    x_label=(
                        f"regions containing a bad window "
                        f"(% of {region_mb:g} Mb regions tested)"
                    ),
                    y_label="combine pairs",
                    hue_order=["released_merge", "released_keep"],
                    palette=POPULATION_COLORS,
                    hue_labels=POPULATION_LABELS,
                    log_scale=True,
                    figure_size=(11, 6),
                    reference_lines=guides,
                )
                written[f"{ploidy}_{region_mb:g}Mb{suffix}_stacked"] = (
                    out / f"{stem}{suffix}.stacked.png"
                )

            # --- breadth against the bad share, on the residual set ---------- #
            if residual_frame.empty or residual_frame["population"].nunique() < 2:
                continue
            reference_lines = []
            if candidate_share is not None:
                reference_lines.append(
                    {
                        "axis": "y",
                        "value": 100.0 * float(candidate_share),
                        "label": f"adopted share cap {100.0 * candidate_share:.2f}%",
                        "color": "#444444",
                        "linestyle": "--",
                    }
                )
            offset = int(
                (residual_frame["bad_pct_judged"] > 12.0).sum()
            )
            compare = out / f"{stem}.residual.vs_share.png"
            plot_scatter_two_categories(
                residual_frame,
                x_col="breadth_pct",
                y_col="bad_pct_judged",
                category_col="population",
                category_labels=POPULATION_LABELS,
                category_colors=POPULATION_COLORS,
                title=(
                    f"{label} / {ploidy}: region breadth against bad share, "
                    f"{region_mb:g} Mb regions ({rule}, {len(residual_frame)} pairs "
                    f"clearing bar and block)"
                    + (f"; {offset} above 12 % off frame" if offset else "")
                ),
                filename=str(compare),
                xlabel=f"regions with a bad window (% of {region_mb:g} Mb regions)",
                ylabel="bad share of judged windows (%)",
                xlim=(0.0, 100.0),
                ylim=(0.0, 12.0),
                legend_below=True,
                legend_ncol=1,
                reference_lines=reference_lines,
            )
            written[f"{ploidy}_{region_mb:g}Mb_residual_vs_share"] = compare

    sweep_path = out / f"{prefix}.bad_breadth.{'-'.join(ploidies)}.sweep.tsv"
    pd.DataFrame(sweep_rows).to_csv(
        sweep_path, sep="\t", index=False, float_format="%.6f"
    )
    written["sweep"] = sweep_path
    logger.info("%s: bad-breadth report written to %s (%s rows)", label, out, len(table))
    return written


# --------------------------------------------------------------------------- #
# scanning a cohort that has no published window scan
# --------------------------------------------------------------------------- #
def prepare_cohort_scan_inputs(
    pairs: pd.DataFrame,
    workdir: str | Path,
    *,
    min_coverage: float = 1.0,
    subgenomes: Sequence[str] = ("A", "B", "D"),
) -> dict[str, Path]:
    """Write the pair list plus one PLINK ``--keep`` file per subgenome.

    The window scan reads every SNP in the bfile and pays for the sample count in
    it, not for the number of pairs, so subsetting the bed to the samples the
    selected pairs actually use is worth a separate step. This is also where the
    coverage filter is applied, once, so the scan and the keep lists cannot
    disagree about which pairs are in scope.

    Returns ``{"pairs": path}`` plus one ``keep_<SG>`` entry per subgenome.
    """
    out = _ensure_dir(workdir)
    required = {"sample1", "sample2", "coverage1", "coverage2"}
    missing = required - set(pairs.columns)
    if missing:
        raise KeyError(f"pairs table has no {sorted(missing)}")
    part = pairs.loc[
        (pd.to_numeric(pairs["coverage1"], errors="coerce") >= float(min_coverage))
        & (pd.to_numeric(pairs["coverage2"], errors="coerce") >= float(min_coverage))
    ].copy()
    if part.empty:
        raise ValueError(
            f"no pair has both endpoints at >= {min_coverage:g}x coverage"
        )
    part["sample1"] = part["sample1"].astype(str)
    part["sample2"] = part["sample2"].astype(str)
    pairs_path = out / "cohort.pairs.tsv"
    part.drop_duplicates(subset=["sample1", "sample2"]).to_csv(
        pairs_path, sep="\t", index=False
    )
    written: dict[str, Path] = {"pairs": pairs_path}
    samples = sorted(set(part["sample1"]) | set(part["sample2"]))
    for subgenome in subgenomes:
        keep_path = out / f"keep.{subgenome}.txt"
        # PLINK ``--keep`` takes FID and IID. The vmap4 bfiles use FID ``0`` and the
        # sample name as IID, so repeating the name in both columns matches
        # nothing and plink exits with "No samples remaining after main filters".
        keep_path.write_text("".join(f"0\t{name}\n" for name in samples))
        written[f"keep_{subgenome}"] = keep_path
    logger.info(
        "%s: %s pairs, %s samples (both endpoints >= %gx); keep lists in %s",
        "cohort",
        len(part),
        len(samples),
        min_coverage,
        out,
    )
    return written


def coverage_filtered_scan_report(
    pairs: pd.DataFrame,
    *,
    bed_prefixes: Mapping[str, str | Path],
    label: str,
    out_dir: str | Path,
    prefix: str,
    subgenomes: Sequence[str] = ("A", "B", "D"),
    min_coverage: float = 1.0,
    window_bp: int = 1_000_000,
    min_hom: int = 50,
    good_max_mismatch: int = 2,
    bridge_min: float = 0.985,
    candidate_bar: float = 0.996,
    candidate_longest_mb: float = 8.0,
    candidate_share: float = 0.03,
    genome_metric: str = "pooled",
) -> dict[str, Path]:
    """Score a pair cohort on the gate's three quantities, from raw bfiles.

    Exists for the one cohort the pipeline never scanned: pairs whose endpoints
    are all Watkins merge on curation, so no identical-run table covers them and
    they therefore have no ``bad_pct``, ``longest_bad_mb`` or per-window trace.
    Without this they can only be described by the whole-genome IBS an earlier
    table happened to publish, which answers none of the questions the gate asks.

    Windows are computed with the *same* parameters as the published scan
    (``window_bp`` 1 Mb on the linear vmap4 reference, ``min_hom`` 50 informative
    sites for a window to be scored) and the bad-block structure uses the same
    ``mismatch <= 2`` rule, so a value here is directly comparable to a value in
    ``*.ibs1_runs.per_pair.tsv``. ``bridge_min`` must match the published test set
    for the same reason: it only governs whether a single bad window can be
    bridged, but that is enough to shift ``total_bad_mb``.

    ``min_coverage`` filters on **both** endpoints (``coverage1`` and
    ``coverage2``), not on the minimum of the pair, because the question being
    asked is what a well-measured pair looks like; a pair with one thin sample is
    a measurement problem rather than an identity question.

    Published: a per-pair table (both IBS measurements, the three gate
    quantities, and the verdict each ceiling would give), a cap sweep, and the
    distribution panels.
    """
    out = _ensure_dir(out_dir)
    required = {"sample1", "sample2", "coverage1", "coverage2"}
    missing = required - set(pairs.columns)
    if missing:
        raise KeyError(f"pairs table has no {sorted(missing)}")
    # A table read with dtype=str arrives with coverage as text, so coerce before
    # comparing - otherwise the filter raises instead of selecting.
    coverage1 = pd.to_numeric(pairs["coverage1"], errors="coerce")
    coverage2 = pd.to_numeric(pairs["coverage2"], errors="coerce")
    part = pairs.loc[
        (coverage1 >= float(min_coverage)) & (coverage2 >= float(min_coverage))
    ].copy()
    if part.empty:
        raise ValueError(
            f"{label}: no pair has both endpoints at >= {min_coverage:g}x coverage"
        )
    part["coverage1"] = coverage1.loc[part.index]
    part["coverage2"] = coverage2.loc[part.index]
    part["sample1"] = part["sample1"].astype(str)
    part["sample2"] = part["sample2"].astype(str)
    part["pair_key"] = [
        f"{first}__{second}"
        for first, second in zip(part["sample1"], part["sample2"])
    ]
    part = part.drop_duplicates("pair_key").reset_index(drop=True)
    # ``windowed_hom_ibs`` selects by this column, so a caller that only knows the
    # pair list does not have to work out which subgenomes each sample carries.
    part["subgenomes"] = "".join(subgenomes)
    # It also emits these two unconditionally, so a caller's table without them
    # would fail on the column projection rather than on anything informative.
    if "set" not in part.columns:
        part["set"] = label
    if "germplasm_name" not in part.columns:
        part["germplasm_name"] = ""

    window_frames: list[pd.DataFrame] = []
    total_frames: list[pd.DataFrame] = []
    for subgenome in subgenomes:
        prefix_path = bed_prefixes.get(subgenome)
        if prefix_path is None:
            logger.info("%s: no bfile for subgenome %s, skipped", label, subgenome)
            continue
        windows, totals = windowed_hom_ibs(
            prefix_path,
            part,
            subgenome,
            window_bp=window_bp,
            min_hom=min_hom,
            # Only the pair-level values are needed here, and the cohort background
            # costs a median over every sample pair per window - at a few thousand
            # samples that is the whole run time.
            compute_background=False,
        )
        if windows.empty:
            continue
        window_frames.append(windows)
        total_frames.append(totals)
    if not window_frames:
        raise ValueError(f"{label}: no subgenome produced any window")

    windows = pd.concat(window_frames, ignore_index=True)
    totals = pd.concat(total_frames, ignore_index=True)

    # The scan's own genome-wide identity: site-weighted over every shared
    # subgenome, i.e. the same reduction the gate calls ``genome_pooled``. It is
    # carried next to the pair table's own ``hom_ibs`` so the two can be compared
    # rather than assumed equal.
    pooled = (
        totals.groupby("pair_key", sort=False)[["n_comp_total", "n_match_total"]]
        .sum()
        .reset_index()
    )
    pooled["scan_pooled_ibs"] = np.divide(
        pooled["n_match_total"],
        pooled["n_comp_total"],
        out=np.full(len(pooled), np.nan),
        where=pooled["n_comp_total"].to_numpy() > 0,
    )
    # The window table calls the pair ``pair_key``; everything downstream uses
    # ``pair``, so the rename happens once here rather than at each merge.
    pooled = pooled.rename(columns={"pair_key": "pair"})

    scan = windows.rename(columns={"pair_key": "pair", "start": "bin_start"}).copy()
    scan["window_set"] = "watkins"
    per_subgenome = identical_run_summary(
        scan,
        bridge_min=float(bridge_min),
        max_gap_windows=1,
        window_mb=window_bp / 1e6,
        good_max_mismatch=int(good_max_mismatch),
    )
    per_pair = aggregate_identical_runs(per_subgenome)
    per_pair = per_pair.merge(pooled, on="pair", how="left")

    table = part.merge(
        per_pair,
        left_on="pair_key",
        right_on="pair",
        how="left",
    )
    table["bad_pct_judged"] = 100.0 * table["bad_frac_judged"]
    if genome_metric == "pooled":
        table["genome_ibs"] = table["scan_pooled_ibs"]
    else:
        table["genome_ibs"] = table[f"genome_{genome_metric}"]

    # Where the pair table already published a whole-genome IBS, keep it: the two
    # are computed from different site sets and the difference is worth seeing.
    if "hom_ibs" in table.columns:
        table["table_hom_ibs"] = pd.to_numeric(table["hom_ibs"], errors="coerce")
    table["pass_bar"] = (table["genome_ibs"] >= float(candidate_bar)).astype(bool)
    table["pass_longest"] = (
        table["longest_bad_mb"] <= float(candidate_longest_mb)
    ).astype(bool)
    table["pass_share"] = (
        table["bad_frac_judged"] <= float(candidate_share)
    ).astype(bool)
    table["gate_pass"] = table["pass_bar"] & table["pass_longest"] & table["pass_share"]
    table["failed_on"] = [
        "+".join(side for side, ok in zip(("bar", "longest", "share"), (a, b, c)) if not ok)
        or "passes"
        for a, b, c in zip(table["pass_bar"], table["pass_longest"], table["pass_share"])
    ]

    written: dict[str, Path] = {}
    table_path = out / f"{prefix}.per_pair.tsv"
    table.to_csv(table_path, sep="\t", index=False, float_format="%.6f")
    written["per_pair"] = table_path

    # How many would clear each ceiling - the point of the exercise, since these
    # pairs merge unconditionally today.
    sweep_rows = [
        {
            "label": label,
            "min_coverage": float(min_coverage),
            "n_pairs": int(len(table)),
            "n_with_scan": int(table["judged_mb"].notna().sum()),
            "candidate_bar": float(candidate_bar),
            "candidate_longest_mb": float(candidate_longest_mb),
            "candidate_share": float(candidate_share),
            "n_pass_bar": int(table["pass_bar"].sum()),
            "n_pass_longest": int(table["pass_longest"].sum()),
            "n_pass_share": int(table["pass_share"].sum()),
            "n_pass_gate": int(table["gate_pass"].sum()),
            "median_bad_pct": float(table["bad_pct_judged"].median()),
            "median_longest_mb": float(table["longest_bad_mb"].median()),
            "median_genome_ibs": float(table["genome_ibs"].median()),
            # Quantiles, from the bad side: large for the two ceilings that upper-bound
            # a quantity, small for the identity that lower-bounds one.
            **{
                f"q{share:.0%}_{field}": float(
                    pd.to_numeric(table[column], errors="coerce").quantile(
                        share if worse_is_high else 1.0 - share
                    )
                )
                for field, column, worse_is_high in (
                    ("bad_pct", "bad_pct_judged", True),
                    ("longest_mb", "longest_bad_mb", True),
                    ("genome_ibs", "genome_ibs", False),
                )
                for share in (0.75, 0.90, 0.99)
            },
        }
    ]
    sweep_path = out / f"{prefix}.sweep.tsv"
    pd.DataFrame(sweep_rows).to_csv(sweep_path, sep="\t", index=False)
    written["sweep"] = sweep_path

    written.update(
        cohort_gate_distribution_report(
            table,
            label=label,
            out_dir=out,
            prefix=prefix,
            candidate_bar=candidate_bar,
            candidate_longest_mb=candidate_longest_mb,
            candidate_share=candidate_share,
            genome_metric=genome_metric,
            min_coverage=min_coverage,
        )
    )

    logger.info(
        "%s: %s of %s pairs scored; %s pass the v2 gate (bar %s, block %s, share %s)",
        label,
        int(table["judged_mb"].notna().sum()),
        len(table),
        int(table["gate_pass"].sum()),
        int(table["pass_bar"].sum()),
        int(table["pass_longest"].sum()),
        int(table["pass_share"].sum()),
    )
    return written



def _quantile_guides(
    values: pd.Series,
    *,
    worse_is_high: bool,
    unit: str = "",
    quantiles: Sequence[float] = (0.75, 0.90, 0.99),
) -> list[dict[str, object]]:
    """Guide lines at the cohort quantiles, read from the bad side.

    ``worse_is_high`` fixes the direction: a share or a block length is worse when
    it is large, so the 75th/90th/99th percentiles are the ones worth drawing; an
    identity is worse when it is small, so the same three labels describe the 25th,
    10th and 1st percentiles. Labelling them by the share of the cohort they leave
    on the bad side means the three panels read the same way even though the
    identity axis runs the other direction.

    Quantiles are taken over every finite value, including those outside the drawn
    window, because the ceiling has to be placed against the whole cohort rather
    than against the part that happens to fit on the axis.
    """
    numeric = pd.to_numeric(values, errors="coerce").dropna()
    if numeric.empty:
        return []
    palette = ("#1b9e77", "#d95f02", "#7570b3")
    guides: list[dict[str, object]] = []
    for share, color in zip(quantiles, palette):
        probability = share if worse_is_high else 1.0 - share
        value = float(numeric.quantile(probability))
        shown = f"{value:.2f}" if unit == "%" else (
            f"{value:.1f}" if unit == " Mb" else f"{value:.5f}"
        )
        guides.append(
            {
                "value": value,
                "label": f"q{share * 100:g} {shown}{unit}",
                "color": color,
                "linestyle": "--",
            }
        )
    return guides


def cohort_gate_distribution_report(
    table: pd.DataFrame,
    *,
    label: str,
    out_dir: str | Path,
    prefix: str,
    candidate_bar: float = 0.996,
    candidate_longest_mb: float = 8.0,
    candidate_share: float = 0.03,
    genome_metric: str = "pooled",
    min_coverage: float = 1.0,
    suffix: str = "",
) -> dict[str, Path]:
    """Draw the distribution panels for an already-scored pair table.

    Split from ``coverage_filtered_scan_report`` so the figures can be redrawn
    from a published per-pair table without repeating the window scan, which is
    the expensive half. ``table`` needs the gate columns the scan writes
    (``bad_pct_judged``, ``longest_bad_mb``, ``genome_ibs``, ``gate_pass``) plus
    ``coverage1``/``coverage2`` for the depth panels.

    ``min_coverage`` filters on **both** endpoints. Passing a floor above the one
    the table was scanned at is the normal case: the scan covers >= 1x, and the
    question "what does the same cohort look like at >= 2x" is a subset. Every
    statistic here - including the quantiles the guide lines sit on - is then
    recomputed on that subset, which is the point: the centiles move with depth.

    ``suffix`` goes into every output filename, so two depth floors can be
    published side by side instead of one overwriting the other.
    """
    out = _ensure_dir(out_dir)
    written: dict[str, Path] = {}

    if {"coverage1", "coverage2"}.issubset(table.columns):
        depth = pd.concat(
            [
                pd.to_numeric(table["coverage1"], errors="coerce"),
                pd.to_numeric(table["coverage2"], errors="coerce"),
            ],
            axis=1,
        ).min(axis=1)
        keep = depth >= float(min_coverage)
        if not keep.any():
            raise ValueError(
                f"{label}: no pair has both endpoints >= {min_coverage:g}x"
            )
        table = table.loc[keep].copy()
    elif min_coverage > 1.0:
        raise KeyError(
            f"{label}: a {min_coverage:g}x floor needs coverage1/coverage2 in the table"
        )

    name_stem = f"{prefix}{suffix}"

    # The numbers the guide lines sit on, so a reader does not have to measure them
    # off a 300 dpi panel. Written before the figures because the panels reuse them.
    quantile_rows = []
    for field, column, axis_label, worse_is_high, unit in (
        ("bad_pct", "bad_pct_judged", "bad share of judged windows (%)", True, "%"),
        ("longest_mb", "longest_bad_mb", "longest bad block (Mb)", True, " Mb"),
        ("genome_ibs", "genome_ibs", GENOME_METRIC_LABELS[genome_metric], False, ""),
    ):
        values = pd.to_numeric(table[column], errors="coerce").dropna()
        if values.empty:
            continue
        row = {
            "metric": field,
            "axis_label": axis_label,
            "direction": "high is bad" if worse_is_high else "low is bad",
            "n_pairs": int(len(values)),
            "median": float(values.median()),
        }
        for share in (0.75, 0.90, 0.99):
            probability = share if worse_is_high else 1.0 - share
            row[f"q{share * 100:g}"] = float(values.quantile(probability))
        row["unit"] = unit.strip() or "IBS"
        quantile_rows.append(row)
    if quantile_rows:
        quantile_path = out / f"{name_stem}.quantiles.tsv"
        pd.DataFrame(quantile_rows).to_csv(
            quantile_path, sep="\t", index=False, float_format="%.6f"
        )
        written["quantiles"] = quantile_path

    # --- figures ------------------------------------------------------------ #
    # Every axis is linear. On a log count axis the tail reads as comparable to the
    # mode, which overstates how exceptional a pair at 10 % bad share is; the reader
    # has to be able to see that the distribution is dominated by the first few bars.
    stem = f"{name_stem}.distribution"
    for name, column, axis_label, window in (
        ("bad_pct", "bad_pct_judged", "bad share of judged windows (%)", (0.0, 20.0)),
        ("longest_mb", "longest_bad_mb", "longest bad block (Mb)", (0.0, 100.0)),
        ("genome_ibs", "genome_ibs", GENOME_METRIC_LABELS[genome_metric], (0.95, 1.0)),
    ):
        values = pd.to_numeric(table[column], errors="coerce").dropna()
        if values.empty:
            continue
        below = int((values < window[0]).sum())
        above = int((values > window[1]).sum())
        note = window[1] if name == "genome_ibs" else window[0]
        axis_note = f"{window[0]:g}-{window[1]:g}"
        if above:
            axis_note += f"; {above} above {note:g} not drawn"
        if below:
            axis_note += f"; {below} below {window[0]:g} not drawn"
        # Everything inside the window is drawn; points outside are counted in the
        # label rather than pooled into an edge bar, which would invent a mode.
        inside = values[(values >= window[0]) & (values <= window[1])]
        edge = np.linspace(window[0], window[1], 61)
        counts = np.histogram(inside, bins=edge)[0]
        guides = []
        if name == "bad_pct":
            guides.append(
                {
                    "value": 100.0 * float(candidate_share),
                    "label": f"adopted share cap {100.0 * candidate_share:.2f}%",
                    "color": "#444444",
                    "linestyle": "-",
                }
            )
        elif name == "longest_mb":
            guides.append(
                {
                    "value": float(candidate_longest_mb),
                    "label": f"adopted block cap {candidate_longest_mb:g} Mb",
                    "color": "#444444",
                    "linestyle": "-",
                }
            )
        else:
            guides.append(
                {
                    "value": float(candidate_bar),
                    "label": f"adopted bar {candidate_bar:g}",
                    "color": "#1f77b4",
                    "linestyle": "-",
                }
            )
        # Quantiles give the position of the candidate ceiling inside the cohort,
        # which the ceiling itself cannot show: the same 3 % cap is lenient if the
        # cohort median is above it and strict if the 99th percentile is below it.
        # The three have to be read from the same direction as the ceiling - large
        # is bad for a share or a block length, small is bad for an identity - so a
        # high quantile is drawn for the first two and a low quantile for the last.
        guides.extend(
            _quantile_guides(
                values,
                worse_is_high=(name != "genome_ibs"),
                unit="%" if name == "bad_pct" else (" Mb" if name == "longest_mb" else ""),
            )
        )
        path = out / f"{stem}.{name}.png"
        plot_stacked_hist_counts(
            edge,
            {"pairs": counts},
            title=(
                f"{label}: {column.replace('_', ' ')} per pair "
                f"({len(inside)} of {len(values)} pairs on the frame; "
                f"both endpoints >= {min_coverage:g}x)"
            ),
            filename=str(path),
            x_label=f"{axis_label} ({axis_note})",
            y_label="combine pairs",
            hue_order=["pairs"],
            palette={"pairs": "#4c72b0"},
            hue_labels={"pairs": f"{label} pairs"},
            log_scale=False,
            figure_size=(11, 6),
            reference_lines=guides,
        )
        written[name] = path    # The two criteria on one panel, coloured by the whole verdict: a pair can only
    # be judged on both at once, and a scatter makes the corner visible.
    scored = table.dropna(subset=["bad_pct_judged", "genome_ibs"]).copy()
    if not scored.empty:
        scored["gate_state"] = np.where(
            scored["gate_pass"], "passes gate", "fails gate"
        )
        off = int((scored["bad_pct_judged"] > 20.0).sum())
        path = out / f"{stem}.share_vs_genome_ibs.png"
        plot_scatter_two_categories(
            scored,
            x_col="bad_pct_judged",
            y_col="genome_ibs",
            category_col="gate_state",
            category_labels=GATE_STATE_LABELS,
            category_colors=GATE_STATE_COLORS,
            category_sizes={"passes gate": 34, "fails gate": 14},
            category_alphas={"passes gate": 0.85, "fails gate": 0.35},
            title=(
                f"{label}: bad share against genome IBS ({len(scored)} pairs with a "
                f"scan; both endpoints >= {min_coverage:g}x)\n"
                f"{int(scored['gate_pass'].sum())} pass the v2 gate "
                f"(share <= {100.0 * candidate_share:.1f}%, block <= "
                f"{candidate_longest_mb:g} Mb, bar >= {candidate_bar:g})"
                + (f"; {off} above 20 % off frame" if off else "")
            ),
            filename=str(path),
            xlabel="bad share of judged windows (%)",
            ylabel=GENOME_METRIC_LABELS[genome_metric],
            xlim=(0.0, 20.0),
            ylim=(0.90, 1.0),
            legend_below=True,
            legend_ncol=4,
            reference_lines=[
                {
                    "axis": "x",
                    "value": 100.0 * float(candidate_share),
                    "label": f"share <= {100.0 * candidate_share:.2f}%",
                    "color": "#444444",
                    "linestyle": "-",
                },
                {
                    "axis": "y",
                    "value": float(candidate_bar),
                    "label": f"bar >= {candidate_bar:g}",
                    "color": "#1f77b4",
                    "linestyle": "-",
                },
            ]
            # Centiles on both axes: the corner the gate draws is only meaningful
            # next to where the cohort actually sits.
            + [
                {**guide, "axis": "x"}
                for guide in _quantile_guides(
                    scored["bad_pct_judged"], worse_is_high=True, unit="%"
                )
            ]
            + [
                {**guide, "axis": "y"}
                for guide in _quantile_guides(
                    scored["genome_ibs"], worse_is_high=False
                )
            ],
        )
        written["share_vs_genome_ibs"] = path


    # --- depth ----------------------------------------------------------------- #
    # The ceilings are absolute, so a thinly covered pair can fail them purely
    # because fewer sites reach the homozygous floor. Drawing the verdict against
    # depth is what tells the two apart.
    if {"coverage1", "coverage2"}.issubset(table.columns):
        depth = table.copy()
        depth["coverage_min"] = depth[["coverage1", "coverage2"]].min(axis=1)
        depth = depth.loc[depth["coverage_min"] > 0]
        for name, column, axis_label, window in (
            ("coverage_vs_bad_pct", "bad_pct_judged", "bad share of judged windows (%)", (0.0, 20.0)),
            ("coverage_vs_genome_ibs", "genome_ibs", GENOME_METRIC_LABELS[genome_metric], (0.95, 1.0)),
        ):
            panel = depth.dropna(subset=[column, "coverage_min"])
            if panel.empty:
                continue
            panel = panel.assign(
                gate_state=np.where(panel["gate_pass"], "passes gate", "fails gate")
            )
            path = out / f"{stem}.{name}.png"
            plot_scatter_two_categories(
                panel,
                x_col="coverage_min",
                y_col=column,
                category_col="gate_state",
                category_labels=GATE_STATE_LABELS,
                category_colors=GATE_STATE_COLORS,
                category_sizes={"passes gate": 34, "fails gate": 14},
                category_alphas={"passes gate": 0.85, "fails gate": 0.35},
                title=(
                    f"{label}: {column.replace('_', ' ')} against the thinner endpoint "
                    f"({len(panel)} pairs)\n"
                    f"{int(panel['gate_pass'].sum())} pass the v2 gate"
                ),
                filename=str(path),
                xlabel="coverage of the thinner endpoint (x)",
                ylabel=axis_label,
                xlim=(1.0, 15.0),
                ylim=window,
                legend_below=True,
                legend_ncol=4,
                reference_lines=[
                    {
                        "axis": "y",
                        "value": (
                            100.0 * float(candidate_share)
                            if name == "coverage_vs_bad_pct"
                            else float(candidate_bar)
                        ),
                        "label": (
                            f"share <= {100.0 * candidate_share:.2f}%"
                            if name == "coverage_vs_bad_pct"
                            else f"bar >= {candidate_bar:g}"
                        ),
                        "color": "#444444",
                        "linestyle": "-",
                    },
                ]
                + [
                    {**guide, "axis": "y"}
                    for guide in _quantile_guides(
                        panel[column],
                        worse_is_high=(name == "coverage_vs_bad_pct"),
                        unit="%" if name == "coverage_vs_bad_pct" else "",
                    )
                ],
            )
            written[name] = path

    return written

