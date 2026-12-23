"""TE context around dropped sites: inside TE versus outside, and flank sanity.

The earlier TE metaplot used 2 kb flanks on both sides of each intact copy. In
wheat most of the genome is annotated as repeat, so those flanks can already sit
on a neighbouring element. This module measures that directly:

* genome-wide TE coverage from the same annotation;
* how much of each intact copy's 2 kb flank falls inside any TE;
* dropped-site rate inside TE versus outside TE, per F;
* dropped-site rate by distance from the nearest TE boundary;
* the metaplot recomputed with flank assignments limited to sites that are not
  in any TE ("clean flank"), so the body-versus-flank comparison cannot be
  driven by neighbouring elements.

A site is dropped when MAC > 0 and the selfing-model upper tail at F is below
``alpha``.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial
from genetics.genomics.variant.te_drop_profile import (
    _parse_f_values,
    plot_drop_profile,
    profile_bins_for_te,
)
from infra.utils.errors import fail
from infra.utils.io import IndexedFastaReader, save_df_to_tsv

logger = logging.getLogger(__name__)

DEFAULT_ALPHA = 1e-6
DEFAULT_F_VALUES: tuple[float, ...] = (0.2, 0.4, 0.6, 0.8, 0.9)
DEFAULT_FLANK_BP = 2000
DEFAULT_FLANK_BIN_BP = 100
DEFAULT_BODY_BINS = 20
DISTANCE_BINS: tuple[tuple[str, int, int | None], ...] = (
    ("in_te", 0, 0),
    ("out_1_500", 1, 500),
    ("out_501_2000", 501, 2000),
    ("out_2001_10000", 2001, 10000),
    ("out_gt_10000", 10001, None),
)


def merge_copy_intervals(
    copies_by_chrom: dict[str, np.ndarray],
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Merge per-copy start/end arrays into disjoint sorted intervals."""
    merged: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for chrom, copies in copies_by_chrom.items():
        if copies is None or len(copies) == 0:
            continue
        arr = np.asarray(copies, dtype=np.int64)
        order = np.argsort(arr[:, 0], kind="mergesort")
        starts = arr[order, 0]
        ends = arr[order, 1]
        running_max = np.maximum.accumulate(ends)
        new_group = np.ones(len(starts), dtype=bool)
        new_group[1:] = starts[1:] > running_max[:-1]
        group_index = np.flatnonzero(new_group)
        merged[chrom] = (starts[group_index], np.maximum.reduceat(ends, group_index))
    return merged


def overlap_length(
    query_start: np.ndarray,
    query_end: np.ndarray,
    starts: np.ndarray,
    ends: np.ndarray,
) -> np.ndarray:
    """Total overlap in bp between each closed query interval and merged intervals."""
    query_start = np.asarray(query_start, dtype=np.int64)
    query_end = np.asarray(query_end, dtype=np.int64)
    out = np.zeros(query_start.shape, dtype=np.int64)
    if len(starts) == 0 or len(query_start) == 0:
        return out
    index = np.searchsorted(ends, query_start, side="left")
    index = np.clip(index, 0, len(starts) - 1)
    for offset in range(len(starts)):
        j = index + offset
        in_range = j < len(starts)
        if not np.any(in_range):
            break
        jj = np.where(in_range, j, 0)
        candidate = in_range & (starts[jj] <= query_end)
        if not np.any(candidate):
            break
        piece = np.minimum(query_end, ends[jj]) - np.maximum(query_start, starts[jj]) + 1
        out = np.where(candidate, out + np.maximum(piece, 0), out)
    return out


def positions_in_intervals(
    chrom: np.ndarray,
    pos: np.ndarray,
    merged: dict[str, tuple[np.ndarray, np.ndarray]],
) -> np.ndarray:
    """True where the position falls inside a merged interval."""
    hit = np.zeros(len(pos), dtype=bool)
    for name in pd.unique(chrom):
        starts, ends = merged.get(str(name), (None, None))
        if starts is None or len(starts) == 0:
            continue
        mask = chrom == name
        site_pos = pos[mask]
        index = np.searchsorted(starts, site_pos, side="right") - 1
        inside = np.zeros(site_pos.shape, dtype=bool)
        has = index >= 0
        if np.any(has):
            inside[has] = site_pos[has] <= ends[index[has]]
        hit[mask] = inside
    return hit


def distance_to_intervals(pos: np.ndarray, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    """Distance in bp from each position to the nearest merged interval (0 inside)."""
    pos = np.asarray(pos, dtype=np.int64)
    if len(starts) == 0:
        return np.full(pos.shape, np.iinfo(np.int64).max, dtype=np.int64)
    index = np.searchsorted(starts, pos, side="right") - 1
    distance = np.full(pos.shape, np.iinfo(np.int64).max, dtype=np.int64)
    inside = np.zeros(pos.shape, dtype=bool)
    has_left = index >= 0
    if np.any(has_left):
        inside[has_left] = pos[has_left] <= ends[index[has_left]]
    distance[inside] = 0
    left = has_left & ~inside
    if np.any(left):
        distance[left] = pos[left] - ends[index[left]]
    nxt = index + 1
    right = (nxt < len(starts)) & ~inside
    if np.any(right):
        distance[right] = np.minimum(distance[right], starts[nxt[right]] - pos[right])
    return distance


def te_genome_coverage(
    merged: dict[str, tuple[np.ndarray, np.ndarray]],
    chrom_lengths: dict[str, int],
) -> pd.DataFrame:
    """Annotated TE bp and fraction for every chromosome in the length table."""
    rows = []
    for chrom, length in sorted(chrom_lengths.items()):
        starts, ends = merged.get(chrom, (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)))
        te_bp = int(np.maximum(np.minimum(ends, int(length)) - starts + 1, 0).sum()) if len(starts) else 0
        rows.append(
            {
                "chrom": chrom,
                "length_bp": int(length),
                "te_bp": te_bp,
                "frac_te": (te_bp / length) if length else np.nan,
            }
        )
    return pd.DataFrame(rows)


def flank_te_overlap_stats(
    copies_by_chrom: dict[str, np.ndarray],
    merged: dict[str, tuple[np.ndarray, np.ndarray]],
    *,
    flank_bp: int = DEFAULT_FLANK_BP,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-side flank overlap with any TE, and a percentile summary.

    A copy's upstream flank is ``start - flank_bp`` to ``start - 1`` and the
    downstream flank is ``end + 1`` to ``end + flank_bp``. Returned fractions
    are overlap bp divided by the flank length.
    """
    frames = []
    for chrom, copies in copies_by_chrom.items():
        starts, ends = merged.get(chrom, (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)))
        if len(starts) == 0 or len(copies) == 0:
            continue
        arr = np.asarray(copies, dtype=np.int64)
        copy_start = arr[:, 0]
        copy_end = arr[:, 1]
        up = overlap_length(copy_start - flank_bp, copy_start - 1, starts, ends) / float(flank_bp)
        down = overlap_length(copy_end + 1, copy_end + flank_bp, starts, ends) / float(flank_bp)
        frames.append(
            pd.DataFrame(
                {
                    "chrom": chrom,
                    "start": copy_start,
                    "end": copy_end,
                    "upstream_te_frac": up,
                    "downstream_te_frac": down,
                }
            )
        )
    if not frames:
        fail("No intact copy had a usable flank")
    table = pd.concat(frames, ignore_index=True)
    table["either_te_frac"] = table[["upstream_te_frac", "downstream_te_frac"]].max(axis=1)
    rows = []
    for column in ("upstream_te_frac", "downstream_te_frac", "either_te_frac"):
        values = table[column].to_numpy(dtype=float)
        quantiles = np.percentile(values, [10, 25, 50, 75, 90])
        rows.append(
            {
                "metric": column,
                "n_copies": int(len(values)),
                "mean": float(values.mean()),
                "p10": float(quantiles[0]),
                "p25": float(quantiles[1]),
                "median": float(quantiles[2]),
                "p75": float(quantiles[3]),
                "p90": float(quantiles[4]),
                "frac_ge_0.5": float((values >= 0.5).mean()),
                "frac_ge_0.9": float((values >= 0.9).mean()),
                "frac_eq_0": float((values <= 0.0).mean()),
            }
        )
    return pd.DataFrame(rows), table


def _drop_table(
    sites: pd.DataFrame,
    f_values: Sequence[float] | str,
    alpha: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, tuple[float, ...]]:
    f_parsed = _parse_f_values(f_values)
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    het = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n_called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    tested = mac > 0
    dropped = np.vstack(
        [
            tested
            & (
                np.asarray(p_excess_het_binomial(het, mac, f_panel, n_diploid=n_called))
                < float(alpha)
            )
            for f_panel in f_parsed
        ]
    )
    return tested, dropped, mac, f_parsed


def enrich_te_vs_non_te(
    sites: pd.DataFrame,
    in_te: np.ndarray,
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    *,
    alpha: float = DEFAULT_ALPHA,
) -> pd.DataFrame:
    """Dropped rate inside TE versus outside, per group and F.

    ``fold`` is the in-TE rate divided by the outside rate; ``odds_ratio`` comes
    from the 2x2 table dropped/retained by in-TE/outside.
    """
    tested, dropped, _mac, f_parsed = _drop_table(sites, f_values, alpha)
    groups = [("All", np.ones(len(sites), dtype=bool))]
    if "subgenome" in sites.columns:
        labels = pd.unique(sites["subgenome"])
        groups.extend((str(label), sites["subgenome"].to_numpy() == label) for label in labels)
    rows = []
    for f_index, f_panel in enumerate(f_parsed):
        f_drop = dropped[f_index]
        for label, mask in groups:
            base = tested & mask
            n_tested_in = int((base & in_te).sum())
            n_drop_in = int((base & in_te & f_drop).sum())
            n_tested_out = int((base & ~in_te).sum())
            n_drop_out = int((base & ~in_te & f_drop).sum())
            rate_in = n_drop_in / n_tested_in if n_tested_in else np.nan
            rate_out = n_drop_out / n_tested_out if n_tested_out else np.nan
            odds, p_value = fisher_exact(
                [
                    [n_drop_in, n_tested_in - n_drop_in],
                    [n_drop_out, n_tested_out - n_drop_out],
                ]
            )
            rows.append(
                {
                    "group": label,
                    "F": float(f_panel),
                    "alpha": float(alpha),
                    "n_tested_in_te": n_tested_in,
                    "n_drop_in_te": n_drop_in,
                    "rate_in_te": rate_in,
                    "n_tested_out_te": n_tested_out,
                    "n_drop_out_te": n_drop_out,
                    "rate_out_te": rate_out,
                    "fold_in_over_out": (rate_in / rate_out) if rate_out else np.nan,
                    "odds_ratio": odds,
                    "fisher_p": p_value,
                }
            )
    return pd.DataFrame(rows)


def drop_rate_by_distance(
    sites: pd.DataFrame,
    in_te: np.ndarray,
    distance: np.ndarray,
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    *,
    alpha: float = DEFAULT_ALPHA,
    bins: Sequence[tuple[str, int, int | None]] = DISTANCE_BINS,
) -> pd.DataFrame:
    """Dropped rate per distance-to-TE bin, per F."""
    tested, dropped, _mac, f_parsed = _drop_table(sites, f_values, alpha)
    rows = []
    for f_index, f_panel in enumerate(f_parsed):
        f_drop = dropped[f_index]
        for label, low, high in bins:
            if label == "in_te":
                mask = tested & in_te
            else:
                mask = tested & ~in_te & (distance >= low)
                if high is not None:
                    mask &= distance <= high
            n_tested = int(mask.sum())
            n_drop = int((mask & f_drop).sum())
            rows.append(
                {
                    "F": float(f_panel),
                    "alpha": float(alpha),
                    "distance_bin": label,
                    "n_tested": n_tested,
                    "n_drop": n_drop,
                    "frac_drop": (n_drop / n_tested) if n_tested else np.nan,
                }
            )
    return pd.DataFrame(rows)


def _flank_bin_mask(n_bins: int, flank_bins: int, body_bins: int) -> np.ndarray:
    mask = np.zeros(n_bins, dtype=bool)
    mask[:flank_bins] = True
    mask[flank_bins + body_bins:] = True
    return mask


def count_profile_clean_flanks(
    sites: pd.DataFrame,
    copies_by_chrom: dict[str, np.ndarray],
    in_te: np.ndarray,
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    *,
    alpha: float = DEFAULT_ALPHA,
    flank_bp: int = DEFAULT_FLANK_BP,
    flank_bin_bp: int = DEFAULT_FLANK_BIN_BP,
    body_bins: int = DEFAULT_BODY_BINS,
) -> pd.DataFrame:
    """Like ``count_drop_profile`` but flank bins keep only sites outside any TE."""
    f_parsed = _parse_f_values(f_values)
    tested, dropped, _mac, _ = _drop_table(sites, f_values, alpha)
    del tested
    flank_bins = int(flank_bp) // int(flank_bin_bp)
    n_bins = 2 * flank_bins + int(body_bins)
    is_flank_bin = _flank_bin_mask(n_bins, flank_bins, int(body_bins))
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    n_sites = np.zeros(n_bins, dtype=np.int64)
    n_drop = np.zeros((len(f_parsed), n_bins), dtype=np.int64)
    for name, copies in copies_by_chrom.items():
        mask = chrom == name
        if not np.any(mask):
            continue
        chrom_pos = pos[mask]
        chrom_drop = dropped[:, mask]
        allow = ~in_te[mask]
        order = np.argsort(chrom_pos, kind="mergesort")
        chrom_pos = chrom_pos[order]
        chrom_drop = chrom_drop[:, order]
        allow = allow[order]
        for start, end, strand in np.asarray(copies, dtype=np.int64):
            left = int(np.searchsorted(chrom_pos, int(start) - flank_bp, side="left"))
            right = int(np.searchsorted(chrom_pos, int(end) + flank_bp, side="right"))
            if left == right:
                continue
            bins = profile_bins_for_te(
                chrom_pos[left:right],
                int(start),
                int(end),
                int(strand),
                flank_bp=int(flank_bp),
                flank_bin_bp=int(flank_bin_bp),
                body_bins=int(body_bins),
            )
            keep = bins >= 0
            keep &= (~is_flank_bin[np.clip(bins, 0, n_bins - 1)]) | allow[left:right]
            if not np.any(keep):
                continue
            kept = bins[keep]
            np.add.at(n_sites, kept, 1)
            window_drop = chrom_drop[:, left:right][:, keep]
            for index in range(window_drop.shape[0]):
                np.add.at(n_drop[index], kept, window_drop[index])
        logger.info("Clean-flank profile: %s done", name)

    layout = pd.DataFrame(
        {
            "bin": np.arange(n_bins),
            "plot_x": np.concatenate(
                [
                    (-flank_bp + (np.arange(flank_bins) + 0.5) * flank_bin_bp),
                    (np.arange(body_bins) + 0.5) / body_bins * flank_bp,
                    (flank_bp + (np.arange(flank_bins) + 0.5) * flank_bin_bp),
                ]
            ),
            "region": ["upstream"] * flank_bins + ["body"] * body_bins + ["downstream"] * flank_bins,
        }
    )
    frames = []
    for f_index, f_panel in enumerate(f_parsed):
        part = layout.copy()
        part["F"] = float(f_panel)
        part["alpha"] = float(alpha)
        part["n_assignments"] = n_sites
        part["n_drop"] = n_drop[f_index]
        part["frac_drop"] = np.divide(
            n_drop[f_index],
            n_sites,
            out=np.full(n_bins, np.nan),
            where=n_sites > 0,
        )
        frames.append(part)
    return pd.concat(frames, ignore_index=True)


def region_summary(profile: pd.DataFrame, variant: str) -> pd.DataFrame:
    """Dropped fraction per region, per F, for one profile variant."""
    summary = (
        profile.groupby(["F", "region"], as_index=False)
        .agg(n_assignments=("n_assignments", "sum"), n_drop=("n_drop", "sum"))
        .sort_values(["F", "region"])
    )
    summary["frac_drop"] = summary["n_drop"] / summary["n_assignments"].where(
        summary["n_assignments"] > 0
    )
    summary["variant"] = variant
    return summary[["F", "variant", "region", "n_assignments", "n_drop", "frac_drop"]]


def run_te_context_check(
    gcount_dir: str | Path,
    te_gff: str | Path,
    fasta_path: str | Path,
    fasta_fai: str | Path,
    output_prefix: str | Path,
    *,
    subgenomes: Sequence[str] | str = ("A", "B", "D", "Others"),
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    alpha: float = DEFAULT_ALPHA,
    flank_bp: int = DEFAULT_FLANK_BP,
    flank_bin_bp: int = DEFAULT_FLANK_BIN_BP,
    body_bins: int = DEFAULT_BODY_BINS,
) -> None:
    """Write the TE-context tables and the clean-flank profile figure."""
    from genetics.genomics.variant.te_drop_profile import (
        _parse_subgenomes,
        count_drop_profile,
        load_profile_sites,
        load_te_copy_sets,
    )

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    prefix = str(output_prefix)
    f_parsed = _parse_f_values(f_values)

    logger.info("Loading TE annotation")
    all_copies, intact_copies = load_te_copy_sets(te_gff)
    merged = merge_copy_intervals(all_copies)
    with IndexedFastaReader(fasta_path, fasta_fai) as reader:
        chrom_lengths = reader.chromosome_lengths()

    coverage = te_genome_coverage(merged, chrom_lengths)
    coverage.loc[len(coverage)] = {
        "chrom": "genome",
        "length_bp": int(coverage["length_bp"].sum()),
        "te_bp": int(coverage["te_bp"].sum()),
        "frac_te": float(coverage["te_bp"].sum() / coverage["length_bp"].sum()),
    }
    save_df_to_tsv(coverage, f"{prefix}.genome_te_coverage.tsv", float_format="%.6g")

    flank_summary, _flank_table = flank_te_overlap_stats(
        intact_copies,
        merged,
        flank_bp=int(flank_bp),
    )
    save_df_to_tsv(flank_summary, f"{prefix}.flank_te_overlap_summary.tsv", float_format="%.6g")
    logger.info(
        "Flank in TE: median upstream %.3f, downstream %.3f; share with either >= 0.9: %.3f",
        float(flank_summary.loc[0, "median"]),
        float(flank_summary.loc[1, "median"]),
        float(flank_summary.loc[2, "frac_ge_0.9"]),
    )

    logger.info("Loading test_v2 geno-counts")
    sites = load_profile_sites(gcount_dir, _parse_subgenomes(subgenomes))
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    in_te = positions_in_intervals(chrom, pos, merged)
    distance = np.zeros(len(sites), dtype=np.int64)
    for name in pd.unique(chrom):
        starts, ends = merged.get(str(name), (None, None))
        mask = chrom == name
        if starts is None or len(starts) == 0:
            distance[mask] = np.iinfo(np.int64).max
            continue
        distance[mask] = distance_to_intervals(pos[mask], starts, ends)
    tested_mask = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float) > 0
    outside_distance = distance[~in_te]
    logger.info(
        "Tested sites %s; in TE %s (%.1f%%); outside median distance %s bp",
        int(tested_mask.sum()),
        int((tested_mask & in_te).sum()),
        100.0 * (tested_mask & in_te).sum() / max(int(tested_mask.sum()), 1),
        int(np.median(outside_distance)) if outside_distance.size else -1,
    )

    enrichment = enrich_te_vs_non_te(sites, in_te, f_parsed, alpha=float(alpha))
    save_df_to_tsv(enrichment, f"{prefix}.te_vs_non_te.tsv", float_format="%.6g")

    by_distance = drop_rate_by_distance(sites, in_te, distance, f_parsed, alpha=float(alpha))
    save_df_to_tsv(by_distance, f"{prefix}.te_distance_bins.tsv", float_format="%.6g")

    logger.info("Profiling intact copies with all flanks")
    plain = count_drop_profile(
        sites,
        intact_copies,
        f_parsed,
        alpha=float(alpha),
        flank_bp=int(flank_bp),
        flank_bin_bp=int(flank_bin_bp),
        body_bins=int(body_bins),
    )
    logger.info("Profiling intact copies with TE-free flanks")
    clean = count_profile_clean_flanks(
        sites,
        intact_copies,
        in_te,
        f_parsed,
        alpha=float(alpha),
        flank_bp=int(flank_bp),
        flank_bin_bp=int(flank_bin_bp),
        body_bins=int(body_bins),
    )
    save_df_to_tsv(plain, f"{prefix}.profile_all_flanks.tsv", float_format="%.6g")
    save_df_to_tsv(clean, f"{prefix}.profile_clean_flanks.tsv", float_format="%.6g")
    compare = pd.concat(
        [
            region_summary(plain, "all_flanks"),
            region_summary(clean, "clean_flanks"),
        ],
        ignore_index=True,
    )
    save_df_to_tsv(compare, f"{prefix}.regions_compare.tsv", float_format="%.6g")
    plot_drop_profile(
        clean,
        f"{prefix}.clean_flanks.png",
        flank_bp=int(flank_bp),
        alpha=float(alpha),
        element_name="intact TE",
        title_suffix=", flanks outside any TE",
    )
