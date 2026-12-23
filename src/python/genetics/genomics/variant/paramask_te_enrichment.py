"""TE enrichment of ParaMask multicopy regions.

ParaMask writes one ``finalClass.bed`` per IWGSC contig. Column 4 is
``type:0-single-copy;1-multi-copy`` and columns 2-3 are 1-based inclusive
coordinates on that contig. Those are the same contig ids the PLINK pfiles use
(0-44), so a linear RefSeq v1.0 position is ``contig_pos + ref_start``.

Enrichment compares multicopy and single-copy sites: the fraction of each class
that falls inside a TE feature. ``fold`` is the multicopy fraction divided by
the single-copy fraction, and the odds ratio comes from the 2x2 table
multicopy/single-copy by inside/outside the feature. A fold of 1 means the
feature does not separate the two classes.

``min_maf`` restricts the site set. ParaMask classified only sites that passed
MAF >= 0.05 on the 500-sample panel, so the MAF >= 0.05 stratum is the
comparable one; the unfiltered stratum is reported for context.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from genetics.genomics.variant.ltr_element_profile import dominant_superfamily
from genetics.genomics.variant.te_context_enrichment import (
    merge_copy_intervals,
    positions_in_intervals,
    te_genome_coverage,
)
from genetics.genomics.variant.te_drop_profile import (
    _parse_subgenomes,
    load_profile_sites,
)
from infra.utils.errors import fail
from infra.utils.graph import plot_bar_chart
from infra.utils.io import IndexedFastaReader, save_df_to_tsv
from infra.wheat.ref_v1 import get_ref_v1_chr_name, plink_segment_to_ref_position

logger = logging.getLogger(__name__)

TE_TYPES = frozenset({"repeat_region", "nested_repeat", "repeat_fragment"})
INTACT_TYPES = frozenset({"repeat_region", "nested_repeat"})
CLASS_TYPES = frozenset({"repeat_region", "nested_repeat"})
DEFAULT_TOP_SUPERFAMILIES = 6
DEFAULT_MIN_MAF = 0.05
FEATURE_ALL = "all_te"
FEATURE_INTACT = "intact_te"


def load_paramask_segments(bed_paths: Sequence[str | Path]) -> pd.DataFrame:
    """Every ParaMask segment with its class: 1 multicopy, 0 single-copy."""
    frames = []
    type_col = "type:0-single-copy;1-multi-copy"
    for path in bed_paths:
        bed = Path(path)
        if not bed.is_file():
            fail(f"ParaMask bed not found: {bed}", exc=FileNotFoundError)
        table = pd.read_csv(bed, sep="\t")
        if not {"Chromosome", "Start", "End", type_col}.issubset(table.columns):
            fail(f"{bed} lacks the ParaMask columns; got {list(table.columns)}")
        part = table[["Chromosome", "Start", "End", type_col]].copy()
        part.columns = ["contig", "start", "end", "multicopy"]
        frames.append(part)
    if not frames:
        fail("No ParaMask bed files supplied")
    segments = pd.concat(frames, ignore_index=True)
    segments["contig"] = segments["contig"].astype(str)
    segments["start"] = segments["start"].astype(np.int64)
    segments["end"] = segments["end"].astype(np.int64)
    segments["multicopy"] = segments["multicopy"].astype(np.int64)
    bad = segments["end"] < segments["start"]
    if bad.any():
        fail(f"{int(bad.sum())} ParaMask segments end before they start")
    return segments


def load_paramask_multicopy(bed_paths: Sequence[str | Path]) -> pd.DataFrame:
    """Multicopy segments (``type == 1``) from ParaMask ``finalClass.bed`` files."""
    segments = load_paramask_segments(bed_paths)
    multicopy = segments.loc[segments["multicopy"] == 1, ["contig", "start", "end"]].copy()
    if multicopy.empty:
        fail("ParaMask beds hold no multicopy segment")
    logger.info(
        "ParaMask multicopy: %s segments on %s contigs",
        len(multicopy),
        multicopy["contig"].nunique(),
    )
    return multicopy


def multicopy_linear_index(multicopy: pd.DataFrame) -> dict[str, np.ndarray]:
    """Merged linear RefSeq v1.0 intervals per chromosome, as start/end/strand."""
    grouped: dict[str, list[tuple[int, int]]] = {}
    contig_ids = pd.to_numeric(multicopy["contig"], errors="coerce")
    if contig_ids.isna().any():
        fail("ParaMask contig ids are not numeric")
    for contig, start, end in zip(
        contig_ids.to_numpy(dtype=int),
        multicopy["start"].to_numpy(),
        multicopy["end"].to_numpy(),
    ):
        chrom = get_ref_v1_chr_name(int(contig))
        _name, ref_start = plink_segment_to_ref_position(int(contig), 0)
        grouped.setdefault(chrom, []).append((int(start) + int(ref_start), int(end) + int(ref_start)))
    arrays = {
        chrom: np.column_stack(
            [
                np.asarray(rows, dtype=np.int64),
                np.ones(len(rows), dtype=np.int64),
            ]
        ).reshape(-1, 3)
        for chrom, rows in grouped.items()
    }
    return merge_copy_intervals(arrays)


def load_te_feature_indexes(
    gff_path: str | Path,
    *,
    top_superfamilies: int = DEFAULT_TOP_SUPERFAMILIES,
) -> dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]:
    """Merged TE intervals for the union, the intact subset, and top superfamilies.

    The union covers ``repeat_region``, ``nested_repeat`` and ``repeat_fragment``.
    The intact subset is ``status=complete`` on the first two, excluding
    ``soloLTR``. Superfamily intervals come from the dominant ``compo`` family
    of ``repeat_region`` and ``nested_repeat`` rows and are limited to the
    ``top_superfamilies`` largest by interval count.
    """
    path = Path(gff_path)
    if not path.is_file():
        fail(f"TE GFF not found: {path}", exc=FileNotFoundError)
    union: dict[str, list[tuple[int, int]]] = {}
    intact: dict[str, list[tuple[int, int]]] = {}
    classes: dict[str, dict[str, list[tuple[int, int]]]] = {}
    with path.open() as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in TE_TYPES:
                continue
            chrom = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            union.setdefault(chrom, []).append((start, end))
            if parts[2] not in CLASS_TYPES:
                continue
            attributes = parts[8]
            dom = dominant_superfamily(attributes)
            if dom is not None:
                code = dom[0].split("_", 1)[0]
                classes.setdefault(code, {}).setdefault(chrom, []).append((start, end))
            if "status=complete" not in attributes or "soloLTR=" in attributes:
                continue
            intact.setdefault(chrom, []).append((start, end))
    if not union:
        fail(f"No TE rows in {path}")

    indexes: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]] = {
        FEATURE_ALL: {
            chrom: _merge_rows(rows) for chrom, rows in union.items()
        },
        FEATURE_INTACT: {
            chrom: _merge_rows(rows) for chrom, rows in intact.items()
        },
    }
    ranked = sorted(classes.items(), key=lambda item: -sum(len(v) for v in item[1].values()))
    for code, groups in ranked[: max(int(top_superfamilies), 0)]:
        indexes[code] = {chrom: _merge_rows(rows) for chrom, rows in groups.items()}
    logger.info(
        "TE features: %s (all TE), %s (intact), superfamilies %s",
        len(indexes[FEATURE_ALL]),
        len(indexes[FEATURE_INTACT]),
        [code for code in indexes if code not in (FEATURE_ALL, FEATURE_INTACT)],
    )
    return indexes


def _merge_rows(rows: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    arr = np.asarray(sorted(rows), dtype=np.int64)
    starts = arr[:, 0]
    ends = arr[:, 1]
    running_max = np.maximum.accumulate(ends)
    new_group = np.ones(len(starts), dtype=bool)
    new_group[1:] = starts[1:] > running_max[:-1]
    group_index = np.flatnonzero(new_group)
    return starts[group_index], np.maximum.reduceat(ends, group_index)


def _enrichment_row(
    feature: str,
    stratum: str,
    multicopy: np.ndarray,
    feature_hit: np.ndarray,
    tested: np.ndarray,
) -> dict:
    base = tested
    mc = base & multicopy
    sc = base & ~multicopy
    mc_in = int((mc & feature_hit).sum())
    sc_in = int((sc & feature_hit).sum())
    n_mc = int(mc.sum())
    n_sc = int(sc.sum())
    frac_mc = mc_in / n_mc if n_mc else np.nan
    frac_sc = sc_in / n_sc if n_sc else np.nan
    fold = frac_mc / frac_sc if frac_sc else np.nan
    odds, p_value = fisher_exact([[mc_in, n_mc - mc_in], [sc_in, n_sc - sc_in]])
    return {
        "stratum": stratum,
        "feature": feature,
        "n_multicopy": n_mc,
        "n_multicopy_in_feature": mc_in,
        "frac_multicopy_in_feature": frac_mc,
        "n_singlecopy": n_sc,
        "n_singlecopy_in_feature": sc_in,
        "frac_singlecopy_in_feature": frac_sc,
        "fold_multicopy_over_singlecopy": fold,
        "odds_ratio": odds,
        "fisher_p": p_value,
    }


def enrich_multicopy_in_te(
    sites: pd.DataFrame,
    multicopy: np.ndarray,
    feature_indexes: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]],
    *,
    min_maf_values: Sequence[float] = (0.0, DEFAULT_MIN_MAF),
    subgenomes: Sequence[str] | None = None,
) -> pd.DataFrame:
    """Multicopy versus single-copy TE fractions, per feature and MAF stratum."""
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n_called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    maf = np.divide(mac, 2.0 * n_called, out=np.zeros_like(mac), where=n_called > 0)
    tested_all = mac > 0
    hits = {
        feature: positions_in_intervals(chrom, pos, index)
        for feature, index in feature_indexes.items()
    }
    rows = []
    for min_maf in min_maf_values:
        maf_floor = float(min_maf)
        stratum = f"maf_ge_{maf_floor:g}" if maf_floor > 0 else "all_sites"
        tested = tested_all & (maf > maf_floor)
        for feature, hit in hits.items():
            row = _enrichment_row(feature, stratum, multicopy, hit, tested)
            row["min_maf"] = maf_floor
            rows.append(row)
        if not subgenomes or "subgenome" not in sites.columns:
            continue
        subgenome_col = sites["subgenome"].to_numpy()
        for label in subgenomes:
            sub_tested = tested & (subgenome_col == label)
            if int(sub_tested.sum()) == 0:
                continue
            for feature, hit in hits.items():
                row = _enrichment_row(
                    feature,
                    f"{stratum}:{label}",
                    multicopy,
                    hit,
                    sub_tested,
                )
                row["subgenome"] = label
                row["min_maf"] = maf_floor
                rows.append(row)
    return pd.DataFrame(rows)


def multicopy_te_bp(
    multicopy_index: dict[str, tuple[np.ndarray, np.ndarray]],
    single_index: dict[str, tuple[np.ndarray, np.ndarray]],
    te_index: dict[str, tuple[np.ndarray, np.ndarray]],
) -> pd.DataFrame:
    """Multicopy and single-copy bp, and how much of each falls inside a feature."""

    def _totals(
        segments: dict[str, tuple[np.ndarray, np.ndarray]],
        feature: dict[str, tuple[np.ndarray, np.ndarray]],
    ) -> tuple[int, int]:
        total_bp = 0
        inside_bp = 0
        for chrom, (starts, ends) in segments.items():
            te_starts, te_ends = feature.get(
                chrom, (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
            )
            total_bp += int((ends - starts + 1).sum())
            if len(te_starts) == 0:
                continue
            for start, end in zip(starts, ends):
                j = max(int(np.searchsorted(te_starts, start, side="right")) - 1, 0)
                while j < len(te_starts) and te_starts[j] <= end:
                    piece = min(end, te_ends[j]) - max(start, te_starts[j]) + 1
                    inside_bp += max(int(piece), 0)
                    j += 1
        return total_bp, inside_bp

    rows = []
    for name, feature in te_index.items():
        mc_bp, mc_in = _totals(multicopy_index, feature)
        sc_bp, sc_in = _totals(single_index, feature)
        frac_mc = (mc_in / mc_bp) if mc_bp else np.nan
        frac_sc = (sc_in / sc_bp) if sc_bp else np.nan
        rows.append(
            {
                "feature": name,
                "multicopy_bp": mc_bp,
                "multicopy_bp_in_feature": mc_in,
                "frac_multicopy_bp_in_feature": frac_mc,
                "singlecopy_bp": sc_bp,
                "singlecopy_bp_in_feature": sc_in,
                "frac_singlecopy_bp_in_feature": frac_sc,
                "fold_multicopy_over_singlecopy_bp": (frac_mc / frac_sc) if frac_sc else np.nan,
            }
        )
    return pd.DataFrame(rows)


def run_paramask_te_enrichment(
    bed_paths: Sequence[str | Path],
    te_gff: str | Path,
    gcount_dir: str | Path,
    output_prefix: str | Path,
    *,
    subgenomes: Sequence[str] | str = ("A", "B", "D", "Others"),
    min_maf_values: Sequence[float] = (0.0, DEFAULT_MIN_MAF),
    fasta_path: str | Path | None = None,
    fasta_fai: str | Path | None = None,
    top_superfamilies: int = DEFAULT_TOP_SUPERFAMILIES,
) -> None:
    """Write the multicopy TE enrichment table, bp summary, and a fold bar chart."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    prefix = str(output_prefix)
    labels = _parse_subgenomes(subgenomes)

    multicopy = load_paramask_multicopy(bed_paths)
    segments = load_paramask_segments(bed_paths)
    single = segments.loc[segments["multicopy"] == 0, ["contig", "start", "end"]].copy()
    mc_index = multicopy_linear_index(multicopy)
    sc_index = multicopy_linear_index(single)
    features = load_te_feature_indexes(te_gff, top_superfamilies=int(top_superfamilies))

    sites = load_profile_sites(gcount_dir, labels)
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    multicopy_hit = positions_in_intervals(chrom, pos, mc_index)
    contigs = pd.to_numeric(multicopy["contig"], errors="coerce").astype(int).unique()
    site_contig = pd.to_numeric(sites["CHROM"], errors="coerce")
    on_paramask = site_contig.isin(contigs).to_numpy()
    logger.info(
        "Sites on a ParaMask contig %s of %s; multicopy %s (%.2f%% of those)",
        int(on_paramask.sum()),
        len(sites),
        int(multicopy_hit.sum()),
        100.0 * multicopy_hit.sum() / max(int(on_paramask.sum()), 1),
    )

    table = enrich_multicopy_in_te(
        sites,
        multicopy_hit,
        features,
        min_maf_values=min_maf_values,
        subgenomes=labels,
    )
    table["n_sites_on_paramask_contig"] = int(on_paramask.sum())
    save_df_to_tsv(table, f"{prefix}.multicopy_te_enrichment.tsv", float_format="%.6g")

    bp = multicopy_te_bp(mc_index, sc_index, features)
    save_df_to_tsv(bp, f"{prefix}.multicopy_te_bp.tsv", float_format="%.6g")

    if fasta_path and fasta_fai:
        with IndexedFastaReader(fasta_path, fasta_fai) as reader:
            lengths = reader.chromosome_lengths()
        coverage = te_genome_coverage(features[FEATURE_ALL], lengths)
        save_df_to_tsv(coverage, f"{prefix}.genome_te_coverage.tsv", float_format="%.6g")

    ordered = [
        FEATURE_ALL,
        FEATURE_INTACT,
        *[code for code in features if code not in (FEATURE_ALL, FEATURE_INTACT)],
    ]
    for stratum in ("all_sites", "maf_ge_0.05"):
        part = table[table["stratum"] == stratum]
        if part.empty:
            continue
        part = part.set_index("feature").reindex(ordered).reset_index()
        part = part.dropna(subset=["fold_multicopy_over_singlecopy"])
        if part.empty:
            continue
        values = part["fold_multicopy_over_singlecopy"].to_numpy(dtype=float)
        top = float(np.nanmax(values))
        plot_bar_chart(
            names=part["feature"].tolist(),
            values=values.tolist(),
            title=(
                "ParaMask multicopy sites in TE: fold over single-copy sites"
                f" ({stratum}; fold 1 = no enrichment)"
            ),
            ylabel="Fold (multicopy / single-copy fraction in feature)",
            filename=f"{prefix}.multicopy_te_fold.{stratum}.png",
            ylim=(0.0, top * 1.18 if top > 0 else 1.05),
            color="#8172b3",
        )
    logger.info("Wrote ParaMask multicopy TE enrichment under %s", prefix)
