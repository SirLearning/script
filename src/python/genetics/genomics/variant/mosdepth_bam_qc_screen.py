"""Screen mosdepth and 1 Mb window output for BAMs whose depth signals a defect.

Two independent questions, both answered without re-reading a BAM:

**Does the per-site depth follow a Poisson distribution?**
A library whose reads are spread evenly produces a per-site depth distribution that is
Poisson with the sample's own mean, so the variance equals the mean and the *Fano factor*
``var / mean`` is 1. A library whose reads pile onto a small part of the genome is
massively overdispersed: P0255 scores 7-10 while a healthy 0.35x library scores 1.05.
``mosdepth.global.dist.txt`` carries the full per-chromosome depth distribution, so the
Fano factor is exact and needs no sampling. It is computed per subgenome, because mixing
subgenomes with different means produces overdispersion for a legitimate reason.

**Is the coverage uniform at the megabase scale?**
The ``1 Mb`` window table written by ``bam_genotype``/``mapq_depth_bin`` gives a mean
depth per window. The coefficient of variation of those window means measures spatial
uniformity (P0255 4.4, a healthy 0.35x library 0.26). The window table also carries the
MAPQ composition, which exposes alignment-quality defects that depth alone cannot.

Both statistics grow with depth (repeat-rich regions scale with coverage), so each is
divided by the median of depth-matched peers before being thresholded. Everything else
the module reports is a direct depth-independent quantity: organelle and chrUn share, the
weakest logical chromosome, and the p99.9-depth tail.

Paths come from the caller; nothing here writes to a publish tree.
"""

from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from infra.wheat import ref_v1
from infra.utils.graph import SUBGENOME_PURPLE, TWO_CATEGORY_BLUE, TWO_CATEGORY_RED

SEGMENT_CHR_IDS = tuple(i for i in ref_v1.get_chr_ids() if 1 <= i <= 42)
COHORT_ORDER = (
    "01A",
    "02AB",
    "03ABD",
    "04D",
    "05HZNU",
    "06Nature",
    "07S",
    "08WAP",
    "09Watkins",
    "10new_D",
    "11CAMP",
)

# Cutoffs. The two dispersion ratios are relative to depth-matched peers, so one value
# covers the whole 0.05x-50x range.
DEFAULT_THRESHOLDS: dict[str, float] = {
    "empty_library_max_depth": 0.05,
    "fano_site_ratio_max": 3.0,
    "window_cv_ratio_max": 3.0,
    "subgenome_coverage_ratio_min": 0.5,
    "tail_ratio_max": 15.0,
    "tail_ratio_min_depth": 1.0,
    "organelle_frac_max": 0.025,
    "unplaced_frac_max": 0.05,
    "chr_min_frac_min": 0.50,
    # Subgenome share may deviate this much (fraction of the peer share) before the
    # composition rule fires. The cohort 99th percentile is 0.059 and the 99.9th 0.155,
    # so 0.10 sits above normal library noise yet below AB_0144's 13% B deficit.
    "subgenome_share_dev_max": 0.10,
    # Below 1x the per-subgenome share is too noisy to compare.
    "subgenome_share_min_depth": 1.0,
    "min_bin_samples": 50,
    "min_group_samples": 20,
    "n_depth_bins": 20,
}

FLAG_LABELS = {
    "empty_library": "almost no usable reads (below 0.05x genome mean)",
    "poisson_site": "per-site depth is not Poisson (Fano factor far above cohort peers)",
    "window_uneven": "coverage is not uniform at the 1 Mb scale",
    "coverage_breadth": "covers under half of what an evenly spread library at its depth would",
    "tail": "extreme high-depth tail",
    "organelle": "excess organelle reads",
    "unplaced": "excess chrUn reads",
    "chr_dropout": "a chromosome carries under half its share of reads",
    "subgenome_imbalance": "a subgenome carries a different share of reads than peers",
}


def sample_name_from_path(path: str | Path) -> str:
    """Strip the mosdepth suffix and read-processing infixes to get the taxon name."""
    base = Path(path).name.split(".mosdepth.")[0]
    for suffix in (
        ".rmdup.bam",
        ".sorted.bam",
        "_deduped.bam",
        ".bam",
        ".rmdup",
        ".sorted",
        "_deduped",
    ):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return base


def _subgenome_chr_ids() -> dict[str, tuple[int, ...]]:
    """``{'A': (1, 2, 3, ...), ...}`` over the segment contigs."""
    out: dict[str, tuple[int, ...]] = {}
    for sub in ("A", "B", "D"):
        ids = tuple(int(i) for i in ref_v1.get_chr_ids_of_subgenome(sub))
        out[sub] = tuple(i for i in ids if i in SEGMENT_CHR_IDS)
    return out


def _contig_subgenome(chr_id: int) -> str:
    """``1`` and ``2`` both belong to ``A``; the caller filters non-segment contigs."""
    return ref_v1.get_chromosome(chr_id)[-1]


def _read_summary(path: Path) -> dict[str, tuple[int, int]]:
    """Return ``{contig: (length, bases)}`` from a mosdepth summary."""
    out: dict[str, tuple[int, int]] = {}
    with open(path, encoding="utf-8") as handle:
        next(handle, None)
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            out[parts[0]] = (int(parts[1]), int(parts[2]))
    return out


def _read_max_depth(path: Path) -> dict[str, int]:
    """Return ``{contig: max depth}`` from a mosdepth summary."""
    out: dict[str, int] = {}
    with open(path, encoding="utf-8") as handle:
        next(handle, None)
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 6:
                out[parts[0]] = int(parts[5])
    return out


def _depth_density(cumulative: dict[int, float]) -> list[tuple[int, float]]:
    """Convert a cumulative ``{depth: cum}`` block into ``[(depth, density)]``.

    ``cum`` is the fraction of bases at or above that depth, so the density at depth
    ``d`` is ``cum(d) - cum(next present depth)``. Iterating ascending and subtracting the
    *next present* depth keeps the result exact even if a depth value is absent.
    """
    depths = sorted(cumulative)
    out = []
    for i, depth in enumerate(depths):
        upper = cumulative[depths[i + 1]] if i + 1 < len(depths) else 0.0
        density = cumulative[depth] - upper
        if density > 0:
            out.append((depth, density))
    return out


def _read_depth_profile(
    path: Path,
    lengths: dict[int, int],
) -> tuple[dict[str, dict[str, float]], dict[int, int]]:
    """One pass over ``global.dist`` -> per-subgenome moments and per-contig p99.9.

    Returns ``(subgenome_stats, p999)`` where each subgenome block holds ``n_bases``,
    ``mean``, ``var``, ``fano``, ``frac_depth_0`` and ``n_contigs``.
    """
    blocks: dict[int, dict[int, float]] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3 or not parts[0].isdigit():
                continue
            chrom = int(parts[0])
            if chrom not in lengths:
                continue
            blocks.setdefault(chrom, {})[int(float(parts[1]))] = float(parts[2])

    acc: dict[str, dict[str, float]] = {}
    p999: dict[int, int] = {}
    for chrom, cumulative in blocks.items():
        sub = _contig_subgenome(chrom)
        block = acc.setdefault(
            sub,
            {"n_bases": 0.0, "sum_d": 0.0, "sum_d2": 0.0, "zero": 0.0, "n_contigs": 0.0},
        )
        length = float(lengths[chrom])
        block["n_contigs"] += 1.0
        # p99.9 depth: cum grows as depth falls, so the first entry reaching 0.001 from
        # the top is the 99.9th percentile.
        for depth in sorted(cumulative, reverse=True):
            if cumulative[depth] >= 0.001:
                p999[chrom] = depth
                break
        for depth, density in _depth_density(cumulative):
            n = density * length
            block["n_bases"] += n
            block["sum_d"] += depth * n
            block["sum_d2"] += float(depth) ** 2 * n
            if depth == 0:
                block["zero"] += n

    stats: dict[str, dict[str, float]] = {}
    for sub, block in acc.items():
        n = block["n_bases"]
        if n <= 0:
            continue
        mean = block["sum_d"] / n
        var = block["sum_d2"] / n - mean * mean
        stats[sub] = {
            "n_bases": n,
            "mean": mean,
            "var": max(var, 0.0),
            "fano": (max(var, 0.0) / mean) if mean > 0 else float("nan"),
            "frac_depth_0": block["zero"] / n,
            "n_contigs": block["n_contigs"],
        }
    return stats, p999


def _weighted_mean(values: dict[int, float], lengths: dict[int, int]) -> float:
    total = sum(lengths.values())
    if total <= 0:
        return float("nan")
    return sum(values.get(c, 1.0) * lengths[c] for c in lengths) / total


def measure_sample(summary_path: str | Path, dist_path: str | Path) -> dict[str, object] | None:
    """Derive the depth-profile metrics for one sample."""
    summary_path = Path(summary_path)
    try:
        contigs = _read_summary(summary_path)
    except OSError:
        return None
    if not contigs:
        return None

    lengths = {
        int(c): v[0] for c, v in contigs.items() if c.isdigit() and int(c) in SEGMENT_CHR_IDS
    }
    bases = {
        int(c): v[1] for c, v in contigs.items() if c.isdigit() and int(c) in SEGMENT_CHR_IDS
    }
    if not lengths:
        return None

    all_bases = sum(v[1] for v in contigs.values() if v[0] != "total")
    seg_length = float(sum(lengths.values()))
    seg_bases = float(sum(bases.values()))
    mean = seg_bases / seg_length

    try:
        sub_stats, p999 = _read_depth_profile(Path(dist_path), lengths)
    except OSError:
        return None
    if not sub_stats:
        return None

    # Only subgenomes that actually carry reads are judged: a DD sample's A and B are
    # empty by design, not by defect.
    best_sub_mean = max(s["mean"] for s in sub_stats.values())
    present = {
        sub: s
        for sub, s in sub_stats.items()
        if best_sub_mean > 0 and s["mean"] >= 0.30 * best_sub_mean
    }

    def _covered(sub_key: str) -> float:
        return 1.0 - sub_stats[sub_key]["frac_depth_0"]

    expected = {sub: 1.0 - float(np.exp(-s["mean"])) for sub, s in sub_stats.items()}
    coverage_ratios = [
        _covered(sub) / expected[sub]
        for sub in present
        if expected.get(sub, 0) > 0
    ]
    fanos = [s["fano"] for s in present.values() if np.isfinite(s["fano"])]
    # Subgenome composition (share of the populated read mass). Reported because raw
    # depth cannot separate "this line is a diploid AB" from "this line lost a third of
    # its B genome": both change the per-subgenome means, and the chromosome-level
    # aneuploidy caller works on single chromosomes, not on the subgenome totals.
    present_total = sum(sub_stats[sub]["mean"] for sub in present)
    shares = {
        sub: (sub_stats[sub]["mean"] / present_total if present_total > 0 else float("nan"))
        for sub in present
    }
    share_dev = {
        sub: abs(share - 1.0 / len(present)) for sub, share in shares.items()
    } if present else {}

    frac0 = _weighted_mean({c: sub_stats[_contig_subgenome(c)]["frac_depth_0"] for c in lengths}, lengths)
    covered = 1.0 - frac0
    covered_mean = mean / covered if covered > 0 else float("nan")
    p999_values = np.array([p999[c] for c in lengths if c in p999], dtype=float)
    depth_p999 = float(np.median(p999_values)) if p999_values.size else float("nan")
    expected_genome = 1.0 - float(np.exp(-mean)) if np.isfinite(mean) else float("nan")

    logical: dict[str, list[int]] = {}
    for chr_id in lengths:
        logical.setdefault(ref_v1.get_chromosome(chr_id), []).append(chr_id)
    logical_means = np.array(
        [sum(bases[c] for c in ids) / sum(lengths[c] for c in ids) for ids in logical.values()],
        dtype=float,
    )
    median_chr = float(np.median(logical_means)) if logical_means.size else float("nan")

    mit = contigs.get("43", (0, 0))[1]
    chl = contigs.get("44", (0, 0))[1]
    unplaced = contigs.get("0", (0, 0))[1]

    return {
        "sample": sample_name_from_path(summary_path),
        "genome_mean": round(mean, 6),
        "frac_depth_0": round(frac0, 6),
        "covered_fraction": round(covered, 6),
        "covered_mean": round(covered_mean, 4),
        "genome_coverage_ratio": round(covered / expected_genome, 6)
        if expected_genome > 0
        else float("nan"),
        "sg_coverage_ratio_min": round(min(coverage_ratios), 6) if coverage_ratios else float("nan"),
        "fano_site_max": round(max(fanos), 4) if fanos else float("nan"),
        "fano_site_median": round(float(np.median(fanos)), 4) if fanos else float("nan"),
        "fano_A": round(sub_stats["A"]["fano"], 4) if "A" in sub_stats else float("nan"),
        "fano_B": round(sub_stats["B"]["fano"], 4) if "B" in sub_stats else float("nan"),
        "fano_D": round(sub_stats["D"]["fano"], 4) if "D" in sub_stats else float("nan"),
        # NaN for a subgenome the sample does not carry, so it never enters the max.
        "sg_share_A": round(shares.get("A", float("nan")), 6) if "A" in present else float("nan"),
        "sg_share_B": round(shares.get("B", float("nan")), 6) if "B" in present else float("nan"),
        "sg_share_D": round(shares.get("D", float("nan")), 6) if "D" in present else float("nan"),
        "sg_share_dev_max": round(max(share_dev.values()), 6) if share_dev else float("nan"),
        "depth_p999": depth_p999,
        "tail_ratio": round(depth_p999 / mean, 2)
        if mean > 0 and np.isfinite(depth_p999)
        else float("nan"),
        "organelle_frac": round((mit + chl) / all_bases, 6) if all_bases else float("nan"),
        "unplaced_frac": round(unplaced / all_bases, 6) if all_bases else float("nan"),
        "chr_min_frac": round(float(logical_means.min() / median_chr), 4)
        if median_chr > 0
        else float("nan"),
        "cv_logical_chr": round(
            float(logical_means.std(ddof=0) / logical_means.mean())
            if logical_means.size and logical_means.mean() > 0
            else float("nan"),
            4,
        ),
        "max_depth": max(_read_max_depth(summary_path).values(), default=0),
        "summary_path": str(summary_path),
    }


def measure_window_dispersion(tsv_path: str | Path) -> dict[str, object] | None:
    """Window-level uniformity and MAPQ composition from one ``mapq_depth_bin`` table.

    ``window_cv_max`` is the coefficient of variation of the 1 Mb window mean depths,
    taken over the subgenome that carries reads and then maximised across the subgenomes
    that carry reads. Reads spread evenly give a small value regardless of depth
    (0.2-0.6 in this cohort); reads concentrated in a few blocks give a large one (P0255
    is 5.0).

    Restricting to the populated subgenomes matters: an ``A``-only line has no reads on
    B/D by design, and including those empty contigs would make any non-ABD sample look
    catastrophically uneven.
    """
    tsv_path = Path(tsv_path)
    by_sub: dict[str, list[float]] = {}
    total_reads = 0.0
    low_mq = 0.0
    try:
        with open(tsv_path, encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            try:
                i_chr = header.index("logical_chr")
                i_mean = header.index("bin_mean_depth")
                i_total = header.index("total_reads")
                i_low = (header.index("mq_0_10"), header.index("mq_10_20"))
            except ValueError:
                return None
            for line in handle:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= i_mean:
                    continue
                by_sub.setdefault(parts[i_chr][-1], []).append(float(parts[i_mean]))
                total_reads += float(parts[i_total])
                low_mq += float(parts[i_low[0]]) + float(parts[i_low[1]])
    except OSError:
        return None
    if not by_sub:
        return None

    stats: dict[str, tuple[float, float, float]] = {}
    for sub, values in by_sub.items():
        arr = np.asarray(values, dtype=float)
        mean = float(arr.mean())
        if mean <= 0:
            continue
        stats[sub] = (mean, float(arr.std() / mean), float((arr == 0).mean()))
    if not stats:
        return None

    best_mean = max(v[0] for v in stats.values())
    present = {s: v for s, v in stats.items() if v[0] >= 0.30 * best_mean}
    cv_max = max(v[1] for v in present.values())
    zero_frac = max(v[2] for v in present.values())
    mean_max = max(v[0] for v in present.values())

    return {
        "sample": tsv_path.name.replace(".mapq_depth_bin.tsv", ""),
        "n_windows": int(sum(len(v) for v in by_sub.values())),
        "window_mean": round(mean_max, 4),
        "window_cv_max": round(cv_max, 4),
        "window_zero_frac_max": round(zero_frac, 6),
        "window_sg_present": "".join(sorted(present)),
        "mapq_low_frac": round(low_mq / total_reads, 6) if total_reads > 0 else float("nan"),
        "window_tsv": str(tsv_path),
    }


def attach_window_dispersion(
    frame: pd.DataFrame,
    mapq_dir: str | Path,
    *,
    workers: int | None = None,
) -> pd.DataFrame:
    """Join the window metrics onto a mosdepth table by sample name.

    The window tables carry no cohort column, so a sample name that exists in more than
    one cohort (``D_0565`` is both the old ``04D`` alignment and its ``10new_D``
    realignment) cannot be attributed. Those names are left unjoined instead of being
    silently matched to whichever table happens to exist — mis-joining them would credit
    the realigned BAM with the old alignment's uniformity.
    """
    mapq_dir = Path(mapq_dir)
    if not mapq_dir.is_dir():
        raise FileNotFoundError(mapq_dir)
    files = sorted(mapq_dir.glob("*.mapq_depth_bin.tsv"))
    if not files:
        raise FileNotFoundError(f"no *.mapq_depth_bin.tsv under {mapq_dir}")

    workers = workers or min(64, os.cpu_count() or 8)
    rows: list[dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for row in pool.map(measure_window_dispersion, files, chunksize=16):
            if row is not None:
                rows.append(row)
    window = pd.DataFrame(rows)
    if window.empty:
        raise ValueError("every window table failed to parse")

    ambiguous: set[str] = set()
    if "cohort" in frame.columns:
        counts = frame.groupby("sample")["cohort"].nunique()
        ambiguous = set(counts[counts > 1].index)
        if ambiguous:
            print(
                f"Window metrics: {len(ambiguous)} sample name(s) exist in more than one "
                f"cohort and are left unjoined (e.g. {sorted(ambiguous)[:3]})"
            )

    merged = frame.merge(window, on="sample", how="left")
    if ambiguous:
        mask = merged["sample"].isin(ambiguous)
        merged.loc[mask, [c for c in window.columns if c != "sample"]] = np.nan
    print(
        f"Window metrics: {window.shape[0]} tables, "
        f"{int(merged['window_tsv'].notna().sum())} of {len(merged)} samples matched."
    )
    return merged


def add_peer_ratios(
    frame: pd.DataFrame,
    *,
    columns: tuple[str, ...] = ("fano_site_max", "window_cv_max"),
    value_col: str = "genome_mean",
    group_col: str | None = "cohort",
    n_bins: int = 20,
    min_bin_samples: int = 50,
    min_group_samples: int = 20,
) -> pd.DataFrame:
    """Divide each metric by the median of comparable samples.

    Both dispersion statistics scale with the library, not just with a defect: they rise
    with depth (repeat-rich regions contribute more at higher coverage) and they rise
    systematically for material that does not match the reference ploidy (an ``A``-only
    line or an ``S`` genome maps against the ABD reference, so its local pile-ups are
    dozens of times heavier — the ``01A`` median is 6.9 and ``07S`` is 48, against 1.9
    for WAP). Thresholding the raw value would therefore flag whole cohorts.

    Peers are chosen hierarchically, most specific first:

    1. same cohort **and** same depth bin (``>= min_bin_samples``),
    2. same cohort (``>= min_group_samples``),
    3. same depth bin across all cohorts,
    4. the global median.

    The result reads as "how many times more dispersed than comparable libraries", which
    is the quantity that separates P0255 (×5.4 against WAP) from an ordinary ``01A``
    sample (×1.0-1.5 against ``01A``).
    """
    out = frame.copy()
    depth = pd.to_numeric(out[value_col], errors="coerce")
    try:
        bins = pd.qcut(depth, n_bins, duplicates="drop")
    except ValueError:
        bins = pd.Series(["all"] * len(out), index=out.index)
    out["_depth_bin"] = bins.astype(str)
    has_group = bool(group_col) and group_col in out.columns
    groups = out[group_col].astype(str) if has_group else pd.Series(["all"] * len(out), index=out.index)

    for column in columns:
        if column not in out.columns:
            out[f"{column}_peer_median"] = np.nan
            out[f"{column}_ratio"] = np.nan
            continue
        raw = pd.to_numeric(out[column], errors="coerce")
        coll = raw.dropna()
        global_median = float(coll.median()) if not coll.empty else float("nan")
        peer = pd.Series(global_median, index=out.index, dtype=float)

        # Step 3: depth bin across cohorts.
        depth_median = pd.Series(np.nan, index=out.index, dtype=float)
        for _, idx in out.groupby("_depth_bin").groups.items():
            sub = raw.loc[idx].dropna()
            if len(sub) >= min_bin_samples:
                depth_median.loc[idx] = float(sub.median())
        peer = depth_median.fillna(peer).astype(float)

        # Step 2: whole cohort. A cohort smaller than ``min_group_samples`` cannot define
        # its own baseline, and borrowing another cohort's median would compare material
        # against the reference under a different ploidy (the 10-sample 07S cohort scores
        # 48 against a 2.7 global median purely for that reason). Those rows are left
        # unjudged instead of flagged.
        if has_group:
            cohort_median = pd.Series(np.nan, index=out.index, dtype=float)
            for _, idx in out.groupby(groups).groups.items():
                sub = raw.loc[idx].dropna()
                if len(sub) >= min_group_samples:
                    cohort_median.loc[idx] = float(sub.median())
            peer = cohort_median.astype(float)

            # Step 1: cohort x depth bin.
            combo = pd.Series(np.nan, index=out.index, dtype=float)
            for _, idx in out.groupby([groups, out["_depth_bin"]]).groups.items():
                sub = raw.loc[idx].dropna()
                if len(sub) >= min_bin_samples:
                    combo.loc[idx] = float(sub.median())
            peer = combo.fillna(peer).astype(float)

        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(peer.to_numpy(dtype=float) > 0, raw / peer, np.nan)
        out[f"{column}_peer_median"] = peer.round(4)
        out[f"{column}_ratio"] = np.round(ratio, 4)

    return out.drop(columns="_depth_bin")


def flag_bam_quality(
    frame: pd.DataFrame,
    thresholds: dict[str, float] | None = None,
) -> pd.DataFrame:
    """Add one boolean column per rule plus ``flag_count`` / ``flags`` / ``flag_reason``."""
    limits = dict(DEFAULT_THRESHOLDS)
    if thresholds:
        limits.update(thresholds)

    out = add_peer_ratios(
        frame,
        columns=("fano_site_max", "window_cv_max", "sg_share_A", "sg_share_B", "sg_share_D"),
        n_bins=int(limits["n_depth_bins"]),
        min_bin_samples=int(limits["min_bin_samples"]),
        min_group_samples=int(limits["min_group_samples"]),
    )
    # How far each populated subgenome sits from what comparable libraries carry. The
    # peer shares are renormalised over the subgenomes this sample actually populates,
    # otherwise a line that lost a whole subgenome (present = {A, B}) would be compared
    # against A/B/D peers and every such sample would look imbalanced by construction.
    share_cols = {}
    peer_cols = {}
    for sub in ("A", "B", "D"):
        share_col = f"sg_share_{sub}"
        peer_col = f"sg_share_{sub}_peer_median"
        if share_col in out.columns and peer_col in out.columns:
            share_cols[sub] = pd.to_numeric(out[share_col], errors="coerce")
            peer_cols[sub] = pd.to_numeric(out[peer_col], errors="coerce")
    if share_cols:
        share_frame = pd.DataFrame(share_cols)
        peer_frame = pd.DataFrame(peer_cols).where(share_frame.notna())
        peer_total = peer_frame.sum(axis=1, min_count=1)
        dev = (share_frame / peer_frame.div(peer_total, axis=0) - 1.0).abs()
        out["sg_share_ratio_dev_max"] = dev.max(axis=1, skipna=True)
    else:
        out["sg_share_ratio_dev_max"] = np.nan
    mean = pd.to_numeric(out["genome_mean"], errors="coerce")
    fano_ratio = pd.to_numeric(out.get("fano_site_max_ratio"), errors="coerce")
    window_ratio = pd.to_numeric(out.get("window_cv_max_ratio"), errors="coerce")
    coverage_ratio = pd.to_numeric(out.get("sg_coverage_ratio_min"), errors="coerce")

    rules = {
        "empty_library": mean < limits["empty_library_max_depth"],
        "poisson_site": fano_ratio > limits["fano_site_ratio_max"],
        "window_uneven": window_ratio > limits["window_cv_ratio_max"],
        "coverage_breadth": coverage_ratio < limits["subgenome_coverage_ratio_min"],
        # Below ~1x the 99.9th-percentile depth is one or two reads, so the ratio to the
        # mean is large for any library and says nothing about pile-up.
        "tail": (
            pd.to_numeric(out["tail_ratio"], errors="coerce") > limits["tail_ratio_max"]
        )
        & (mean >= limits["tail_ratio_min_depth"]),
        "organelle": pd.to_numeric(out["organelle_frac"], errors="coerce")
        > limits["organelle_frac_max"],
        "unplaced": pd.to_numeric(out["unplaced_frac"], errors="coerce")
        > limits["unplaced_frac_max"],
        "chr_dropout": pd.to_numeric(out["chr_min_frac"], errors="coerce")
        < limits["chr_min_frac_min"],
        # A subgenome far from its stoichiometric share is a composition problem, not a
        # depth problem: AB_0144 carries 22% less B than every other 02AB library while
        # its total depth looks normal. Chromosome-level dosage cannot see this.
        "subgenome_imbalance": (
            pd.to_numeric(out["sg_share_ratio_dev_max"], errors="coerce")
            > limits["subgenome_share_dev_max"]
        )
        & (mean >= limits["subgenome_share_min_depth"]),
    }
    for name, mask in rules.items():
        out[name] = mask.fillna(False).astype(bool)
    flag_columns = list(rules)
    out["flag_count"] = out[flag_columns].sum(axis=1).astype(int)
    out["flags"] = out[flag_columns].apply(
        lambda row: "|".join(name for name in flag_columns if bool(row[name])), axis=1
    )
    out["flag_reason"] = out["flags"].apply(
        lambda value: "; ".join(FLAG_LABELS[name] for name in value.split("|") if name)
    )
    # Below 1x a library cannot cover most of the genome; the column marks those rows
    # without suppressing them.
    out["undepth_flag"] = mean < 1.0
    return out.sort_values(["flag_count", "genome_mean"], ascending=[False, True]).reset_index(
        drop=True
    )


# Rules that describe the *library*, not the chromosome dosage. ``chr_dropout`` is
# deliberately excluded: a chromosome that carries half its share of reads is the
# aneuploidy signature, so folding it into "bad sample" would mislabel a real genotype.
# ``subgenome_imbalance`` is included but is not the same thing: a collapsed subgenome
# falls below the 30% presence cut and drops out of the share calculation, so whole-
# subgenome losses stay with the aneuploidy caller. What survives here is a partial,
# peaky loss the chromosome-level caller tolerates, which is a library problem.
SAMPLE_DEFECT_RULES = (
    "empty_library",
    "poisson_site",
    "window_uneven",
    "coverage_breadth",
    "tail",
    "organelle",
    "subgenome_imbalance",
)

CLASS_ORDER = ("aneuploidy", "poor_sample", "unplaced_only", "pass")
# Short labels become the legend entries; ``CLASS_NOTES`` carries the explanation that
# used to be inline so the legend stays the width the repo's other figures use.
CLASS_LABELS = {
    "aneuploidy": "aneuploidy",
    "poor_sample": "poor sample",
    "unplaced_only": "chrUn excess only",
    "pass": "pass",
}
CLASS_NOTES = {
    "aneuploidy": "independent chromosome-depth call (aneuploidy_check)",
    "poor_sample": "library / alignment defect from this screen",
    "unplaced_only": "chrUn excess only, a batch effect",
    "pass": "passes every rule",
}
# Aneuploidy is a genotype call and poor sample is a data defect, so they get the two
# accessible contrast colours; the batch-only class is the neutral purple used for "D".
CLASS_PALETTE = {
    "aneuploidy": TWO_CATEGORY_BLUE,
    "poor_sample": TWO_CATEGORY_RED,
    "unplaced_only": SUBGENOME_PURPLE,
    "pass": "#c8c8c8",
}

# Reference line for the Fano panels: a Poisson depth distribution has variance equal
# to its mean, so ``Fano factor = 1``. Drawn as a thin solid neutral line, deliberately
# unlike the dashed red screen cutoff, so a theoretical reference is never mistaken for
# a pass/fail boundary.
POISSON_FANO_LINE = {
    "value": 1.0,
    "label": "Fano = 1 (Poisson)",
    "color": "#4d4d4d",
    "linestyle": "-",
}


def load_aneuploidy_calls(path: str | Path) -> set[str]:
    """Sample ids flagged by the independent chromosome-depth aneuploidy caller.

    Reads the published ``sample_aneuploidy_summary.tsv`` and keeps the rows whose
    ``aneuploid_flag`` is true. Using that table rather than this module's own
    ``chr_dropout`` rule keeps the two labels independent: a sample is called aneuploid
    because a chromosome dosage test said so, not because this screen noticed it.

    Its ``sample`` column carries the raw file stem (``JZ174_deduped``), so names are
    normalised with ``sample_name_from_path`` to join against the screened table.
    """
    frame = pd.read_csv(path, sep="\t")
    if "sample" not in frame.columns or "aneuploid_flag" not in frame.columns:
        raise ValueError(f"{path} lacks the sample / aneuploid_flag columns")
    flagged = frame["aneuploid_flag"].fillna(False).astype(bool)
    return {sample_name_from_path(str(name)) for name in frame.loc[flagged, "sample"]}


def classify_samples(
    screened: pd.DataFrame,
    aneuploidy: set[str] | None = None,
) -> pd.DataFrame:
    """Assign one display class per sample.

    Precedence is ``aneuploidy`` > ``poor_sample`` > ``unplaced_only`` > ``pass``.
    Aneuploidy wins because a sample can be both aneuploid and low quality, and the
    genotype call is the more consequential fact; the ``flags`` column still carries the
    full rule list for anyone who needs the detail.
    """
    out = screened.copy()
    for rule in SAMPLE_DEFECT_RULES:
        if rule not in out.columns:
            out[rule] = False

    defect = out[list(SAMPLE_DEFECT_RULES)].fillna(False).astype(bool).any(axis=1)
    unplaced_only = out["unplaced"].fillna(False).astype(bool) if "unplaced" in out else False
    aneu = out["sample"].astype(str).isin(aneuploidy or set())

    classes = np.where(aneu, "aneuploidy", np.where(defect, "poor_sample", np.where(unplaced_only, "unplaced_only", "pass")))
    out["sample_class"] = classes
    return out


def collect_mosdepth_outputs(
    depth_root: str | Path,
    cohorts: tuple[str, ...] = COHORT_ORDER,
) -> list[tuple[str, str, str]]:
    """List ``(cohort, summary_path, dist_path)`` for every complete mosdepth pair.

    ``cohorts`` is read oldest-first, and a later cohort's copy of the same sample token
    replaces an earlier one. A re-aligned BAM often gets mosdepth rerun into a new cohort
    folder (e.g. ``10new_D``) while the superseded folder (``04D``) still holds the old
    depth files; without this rule the screen reports both copies and the stale one keeps
    raising flags the current BAM no longer deserves.
    """
    depth_root = Path(depth_root)
    jobs: dict[str, tuple[str, str, str]] = {}
    for cohort in cohorts:
        folder = depth_root / cohort
        if not folder.is_dir():
            continue
        for summary in sorted(folder.glob("*.mosdepth.summary.txt")):
            dist = folder / summary.name.replace(
                ".mosdepth.summary.txt", ".mosdepth.global.dist.txt"
            )
            if dist.exists():
                sample = sample_name_from_path(summary)
                jobs[sample] = (cohort, str(summary), str(dist))
    return list(jobs.values())


def _measure_job(job: tuple[str, str, str]) -> dict[str, object] | None:
    cohort, summary_path, dist_path = job
    row = measure_sample(summary_path, dist_path)
    if row is None:
        return None
    row["cohort"] = cohort
    return row


def screen_mosdepth_outputs(
    depth_root: str | Path,
    cohorts: tuple[str, ...] = COHORT_ORDER,
    *,
    workers: int | None = None,
) -> pd.DataFrame:
    """Measure every sample with a mosdepth summary + global.dist pair."""
    jobs = collect_mosdepth_outputs(depth_root, cohorts)
    if not jobs:
        raise FileNotFoundError(f"no mosdepth summary/global.dist pairs under {depth_root}")
    workers = workers or min(64, os.cpu_count() or 8)
    rows: list[dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for row in pool.map(_measure_job, jobs, chunksize=16):
            if row is not None:
                rows.append(row)
    frame = pd.DataFrame(rows)
    if frame.empty:
        raise ValueError("every mosdepth file failed to parse")
    return frame.sort_values(["cohort", "sample"]).reset_index(drop=True)


def summarize_flags(screened: pd.DataFrame) -> pd.DataFrame:
    """One row per rule: how many samples trip it, and the share of the cohort."""
    rows = []
    total = len(screened)
    for name, description in FLAG_LABELS.items():
        if name not in screened.columns:
            continue
        count = int(screened[name].sum())
        rows.append(
            {
                "flag": name,
                "description": description,
                "n_samples": count,
                "fraction": round(count / total, 6) if total else 0.0,
            }
        )
    return pd.DataFrame(rows)


def pick_outliers(
    screened: pd.DataFrame,
    *,
    limit: int = 50,
    min_flag_count: int = 1,
) -> pd.DataFrame:
    """Flagged samples ordered by how many rules they trip, then by depth."""
    hit = screened[screened["flag_count"] >= min_flag_count].copy()
    return hit.sort_values(["flag_count", "genome_mean"], ascending=[False, True]).head(limit)


def read_window_depths(tsv_path: str | Path) -> np.ndarray:
    """1 Mb window mean depths for the subgenome that carries reads."""
    tsv_path = Path(tsv_path)
    by_sub: dict[str, list[float]] = {}
    with open(tsv_path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        i_chr = header.index("logical_chr")
        i_mean = header.index("bin_mean_depth")
        for line in handle:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= i_mean:
                continue
            by_sub.setdefault(parts[i_chr][-1], []).append(float(parts[i_mean]))
    if not by_sub:
        return np.array([], dtype=float)
    means = {sub: float(np.mean(v)) for sub, v in by_sub.items() if np.mean(v) > 0}
    if not means:
        return np.array([], dtype=float)
    best = max(means.values())
    kept = [sub for sub, m in means.items() if m >= 0.30 * best]
    return np.concatenate([np.asarray(by_sub[sub], dtype=float) for sub in kept])


def plot_window_depth_distribution(
    samples: dict[str, np.ndarray],
    output_png: str | Path,
    *,
    highlight: str | None = None,
    n_bins: int = 40,
) -> Path:
    """Window-mean depth distribution, each normalised by its own mean.

    A library whose reads are spread evenly puts almost every 1 Mb window within a
    factor of two of its own mean. A pile-up library spreads the windows over orders of
    magnitude, with a large block of near-empty windows. Normalising by the sample mean
    puts all samples on one axis so the *shape* is comparable regardless of depth.
    """
    import matplotlib.pyplot as plt
    import seaborn as sns

    from infra.utils.graph import (
        LEGEND_FONT_SIZE,
        TICK_FONT_SIZE,
        TITLE_FONT_SIZE,
        X_LABEL_FONT_SIZE,
        Y_LABEL_FONT_SIZE,
    )

    output_png = Path(output_png)
    output_png.parent.mkdir(parents=True, exist_ok=True)
    series = {
        name: values / float(values.mean())
        for name, values in samples.items()
        if values.size and np.isfinite(values.mean()) and values.mean() > 0
    }
    if not series:
        raise ValueError("no sample has a positive window mean")

    cmap = plt.get_cmap("viridis")
    ordered = sorted(series, key=lambda n: float(np.std(series[n])))
    colors = {
        name: cmap(0.1 + 0.8 * i / max(1, len(ordered) - 1)) for i, name in enumerate(ordered)
    }

    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(10, 6))
    edges = np.logspace(-3, 2.2, n_bins + 1)
    centers = np.sqrt(edges[:-1] * edges[1:])
    for name in ordered:
        values = series[name]
        counts, _ = np.histogram(values, bins=edges)
        frac = counts / counts.sum() if counts.sum() else counts
        ax.step(
            centers,
            frac,
            where="mid",
            color=colors[name],
            linewidth=2.4 if name == highlight else 1.5,
            zorder=5 if name == highlight else 2,
            label=f"{name} (CV {float(np.std(values)):.2f})",
        )
    ax.set_xscale("log")
    ax.set_xlim(1e-3, 1e2)
    ax.set_title(
        "1 Mb window mean depth, normalised by each sample's own mean",
        fontsize=TITLE_FONT_SIZE,
    )
    ax.set_xlabel("Window mean depth / sample mean depth", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel("Fraction of windows", fontsize=Y_LABEL_FONT_SIZE)
    ax.tick_params(axis="both", which="major", labelsize=TICK_FONT_SIZE)
    ax.axvline(1.0, color="#999999", linestyle=":", linewidth=1.2, zorder=1)
    # Repo convention: legend below the axes, no frame.
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.0, -0.15),
        fontsize=LEGEND_FONT_SIZE,
        frameon=False,
    )
    fig.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved window depth distribution to {output_png}")
    return output_png


def _plot_screen_panel(
    frame: pd.DataFrame,
    y_col: str,
    y_label: str,
    title: str,
    png: Path,
    *,
    threshold: float | None,
    threshold_label: str,
    log_y: bool = False,
    ylim: tuple[float, float] | None = None,
    normal_band: tuple[float, float] | None = None,
    highlight: str | None,
    reference_lines: list[dict] | None = None,
) -> Path:
    """Depth-versus-metric scatter drawn through the shared infra helper.

    ``plot_scatter_with_thresholds`` supplies the repo conventions: shared font
    constants, the legend below the axes, ``dpi=300`` with ``bbox_inches="tight"`` and
    the threshold line. ``sample_class`` is the hue, so aneuploidy and poor samples stay
    distinguishable in both the points and the legend. The figure is rendered with
    ``save=False`` so an optional euploid band and y-limit can be added before saving.

    ``reference_lines`` adds neutral reference values (e.g. the Fano factor of 1 that a
    Poisson depth distribution sits on) as thin solid lines, kept visually distinct from
    the red screen cutoff so a reference is never read as a pass/fail boundary.
    """
    import matplotlib.pyplot as plt

    from infra.utils.graph import plot_scatter_with_thresholds

    work = frame.copy()
    if "sample_class" not in work.columns:
        work = classify_samples(work)
    # The helper titles the legend with the hue column, so give it a display name.
    work["sample class"] = (
        work["sample_class"].map(CLASS_LABELS).fillna(work["sample_class"].astype(str))
    )
    for column in ("genome_mean", y_col):
        work[column] = pd.to_numeric(work[column], errors="coerce")
    work = work.dropna(subset=["genome_mean", y_col, "sample class"])

    thresholds_h = None
    if threshold is not None:
        thresholds_h = [
            {
                "value": threshold,
                "label": threshold_label,
                "color": TWO_CATEGORY_RED,
                "linestyle": "--",
                "linewidth": 1.4,
            }
        ]
    if reference_lines:
        # Appended after the cutoff: the helper draws them in order, so the red
        # screen limit stays the more prominent line if the two ever coincide.
        thresholds_h = (thresholds_h or []) + list(reference_lines)

    ax = plot_scatter_with_thresholds(
        work,
        "genome_mean",
        y_col,
        title=title,
        filename=None,
        thresholds_h=thresholds_h,
        xlabel="Genome mean depth (chr1-42)",
        ylabel=y_label,
        group_col="sample class",
        hue_palette={CLASS_LABELS[name]: CLASS_PALETTE[name] for name in CLASS_ORDER},
        hue_order=[CLASS_LABELS[name] for name in CLASS_ORDER],
        highlight_ids=[highlight] if highlight else None,
        id_col="sample",
        highlight_color="#111111",
        highlight_marker="*",
        highlight_size=260,
        log_x=True,
        log_y=log_y,
        alpha=0.6,
        s=20,
        figure_size=(11, 7),
        save=False,
    )

    if normal_band is not None:
        ax.axhspan(
            normal_band[0],
            normal_band[1],
            color=SUBGENOME_PURPLE,
            alpha=0.10,
            linewidth=0,
            zorder=0,
        )
    if ylim is not None:
        ax.set_ylim(*ylim)

    fig = ax.get_figure()
    fig.savefig(str(png), dpi=300, bbox_inches="tight")
    plt.close(fig)
    return Path(png)


def plot_quality_screen(
    screened: pd.DataFrame,
    output_dir: str | Path,
    stem: str,
    *,
    highlight: str | None = "P0255",
    thresholds: dict[str, float] | None = None,
    aneuploidy: set[str] | None = None,
) -> dict[str, Path]:
    """Depth-versus-metric scatters, with aneuploidy and poor samples distinguished.

    ``aneuploidy`` is the independent chromosome-depth call set; pass it so the two
    failure modes stay separate on the figures. Without it every flagged sample renders
    as a poor sample.
    """
    limits = dict(DEFAULT_THRESHOLDS)
    if thresholds:
        limits.update(thresholds)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    frame = screened.copy()
    if "flag_count" not in frame.columns:
        frame = flag_bam_quality(frame, limits)
    frame = classify_samples(frame, aneuploidy)

    counts = frame["sample_class"].value_counts().to_dict()
    print("Sample classes: " + ", ".join(f"{k}={counts.get(k, 0)}" for k in CLASS_ORDER))

    paths: dict[str, Path] = {}
    paths["poisson"] = _plot_screen_panel(
        frame,
        "fano_site_max_ratio",
        "Fano factor / cohort median",
        "Per-site depth dispersion against its own Poisson expectation\n"
        "above the red line: depth is not Poisson for this cohort's depth",
        output_dir / f"{stem}.fano_ratio_vs_depth.png",
        threshold=limits["fano_site_ratio_max"],
        threshold_label=f"threshold ratio = {limits['fano_site_ratio_max']}",
        log_y=True,
        highlight=highlight,
    )
    # Same panel on a linear y axis. The log version compresses the bulk of the
    # cohort (ratio 0.18-14.3, median ~1.0) into a narrow band, so the reader
    # cannot see how many samples sit just above the cutoff; the linear version
    # shows that mass directly and is published alongside rather than replacing it.
    paths["poisson_linear"] = _plot_screen_panel(
        frame,
        "fano_site_max_ratio",
        "Fano factor / cohort median",
        "Per-site depth dispersion against its own Poisson expectation (linear y)\n"
        "solid line: Fano = 1 (Poisson); above the red line: depth is not Poisson",
        output_dir / f"{stem}.fano_ratio_vs_depth.linear.png",
        threshold=limits["fano_site_ratio_max"],
        threshold_label=f"threshold ratio = {limits['fano_site_ratio_max']}",
        log_y=False,
        ylim=(0.0, 16.0),
        highlight=highlight,
        reference_lines=[POISSON_FANO_LINE],
    )
    paths["window"] = _plot_screen_panel(
        frame,
        "window_cv_max_ratio",
        "1 Mb window CV / cohort median",
        "Window-depth uniformity against cohort peers\n"
        "above the red line: coverage is not uniform at the 1 Mb scale",
        output_dir / f"{stem}.window_cv_ratio_vs_depth.png",
        threshold=limits["window_cv_ratio_max"],
        threshold_label=f"threshold ratio = {limits['window_cv_ratio_max']}",
        log_y=True,
        highlight=highlight,
    )
    paths["organelle"] = _plot_screen_panel(
        frame,
        "organelle_frac",
        "Share of aligned bases on Mit + Chl",
        "Organelle read share against genome mean depth\n"
        "above the red line: excess mitochondrion/chloroplast reads",
        output_dir / f"{stem}.organelle_vs_depth.png",
        threshold=limits["organelle_frac_max"],
        threshold_label=f"threshold = {limits['organelle_frac_max']:.1%}",
        highlight=highlight,
    )
    paths["coverage"] = _plot_screen_panel(
        frame,
        "sg_coverage_ratio_min",
        "Covered fraction / evenly-spread expectation",
        "Coverage breadth against an evenly spread library at the same depth\n"
        "below the red line: reads pile up on a small part of the subgenome",
        output_dir / f"{stem}.coverage_ratio_vs_depth.png",
        threshold=limits["subgenome_coverage_ratio_min"],
        threshold_label=f"threshold = {limits['subgenome_coverage_ratio_min']}",
        ylim=(0.0, 1.1),
        highlight=highlight,
    )
    paths["tail"] = _plot_screen_panel(
        frame,
        "tail_ratio",
        "p99.9 depth / mean depth",
        "High-depth tail against genome mean depth\n"
        "above the red line: extreme pile-up tail for that depth",
        output_dir / f"{stem}.tail_ratio_vs_depth.png",
        threshold=limits["tail_ratio_max"],
        threshold_label=f"threshold = {limits['tail_ratio_max']} (applies at >= 1x)",
        log_y=True,
        highlight=highlight,
    )
    paths["dosage"] = _plot_screen_panel(
        frame,
        "chr_min_frac",
        "Weakest chromosome / median chromosome depth",
        "Chromosome dosage — where aneuploidy separates from sample quality\n"
        "orange below the green band: a chromosome carries a deviant share of reads",
        output_dir / f"{stem}.chr_dosage_vs_depth.png",
        threshold=limits["chr_min_frac_min"],
        threshold_label=f"screen cutoff = {limits['chr_min_frac_min']} (full-loss only)",
        ylim=(0.0, 1.05),
        normal_band=(0.85, 1.05),
        highlight=highlight,
    )
    paths["subgenome"] = _plot_screen_panel(
        frame,
        "sg_share_ratio_dev_max",
        "Worst subgenome share deviation from peers (fraction)",
        "Subgenome composition — a partial subgenome loss that chromosome dosage misses\n"
        "A/B/D share of the populated read mass, compared with the same cohort",
        output_dir / f"{stem}.subgenome_share_vs_depth.png",
        threshold=limits["subgenome_share_dev_max"],
        threshold_label=(
            f"screen cutoff = {limits['subgenome_share_dev_max']:.0%} from peer median"
        ),
        highlight=highlight,
    )
    return paths


def replot_fano_depth_linear(
    table_path: str | Path,
    png: str | Path,
    *,
    highlight: str | None = "P0255",
    thresholds: dict[str, float] | None = None,
    ylim: tuple[float, float] = (0.0, 16.0),
) -> Path:
    """Redraw only the Fano-ratio panel with a linear y axis from a published table.

    Exists so an existing screen can gain the linear-axis figure without re-reading
    8,000 mosdepth directories: ``plot_quality_screen`` already writes both axes on a
    fresh run, and this function reproduces the linear one from the per-sample table
    it publishes (``*.flagged.tsv``), which carries every input the panel needs.
    """
    limits = dict(DEFAULT_THRESHOLDS)
    if thresholds:
        limits.update(thresholds)
    frame = pd.read_csv(Path(table_path), sep="\t")
    return _plot_screen_panel(
        frame,
        "fano_site_max_ratio",
        "Fano factor / cohort median",
        "Per-site depth dispersion against its own Poisson expectation (linear y)\n"
        "solid line: Fano = 1 (Poisson); above the red line: depth is not Poisson",
        Path(png),
        threshold=limits["fano_site_ratio_max"],
        threshold_label=f"threshold ratio = {limits['fano_site_ratio_max']}",
        log_y=False,
        ylim=ylim,
        highlight=highlight,
        reference_lines=[POISSON_FANO_LINE],
    )
