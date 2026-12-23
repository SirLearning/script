"""Excess-het drop contrast on ParaMask multicopy sites, per sub-genome.

The drop curves in ``paramask_drop_curves`` report a crude multicopy /
single-copy ratio. That ratio is confounded by MAC: the excess-heterozygosity
test has almost no resolution at low MAC, and multicopy regions are enriched
for low-MAC sites, so part of any crude ratio is a MAC-composition artefact.
This module adds the missing pieces, mirroring the homoeolog-triad suite:

``contrast``   per sub-genome and per F: site counts and drop fractions for
               multicopy and single-copy sites, the crude fold and Fisher odds
               ratio, and the MAC-stratified Mantel-Haenszel odds ratio with a
               Robins-Breslow-Greenland 95 % interval. Read the MH column.
``region``     the same sites split by position class (HC exon, HC gene
               non-exon, intergenic) inside multicopy and inside single-copy,
               plus the exon / non-exon contrast within multicopy, because a
               copy-number or mis-assembly mechanism should not care about
               coding sequence while a mapping artefact should.
``bp``         multicopy and single-copy bp, so a per-Mb drop density can be
               compared with the per-site fractions.

Multicopy membership is by ParaMask reference interval, because the BED files
only mark intervals: every test_v2 site gets a verdict, whether or not ParaMask
classified that exact site.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from genetics.genomics.variant.paramask_te_enrichment import (
    load_paramask_multicopy,
    load_paramask_segments,
    multicopy_linear_index,
)
from genetics.genomics.variant.te_context_enrichment import positions_in_intervals
from genetics.genomics.variant.te_drop_profile import (
    _parse_subgenomes,
    load_profile_sites,
)
from infra.utils.errors import fail
from infra.utils.graph import (
    plot_bar_chart,
    plot_categorical_bar_chart,
    plot_multi_line_series,
    plot_point_interval,
)
from infra.utils.io import save_df_to_tsv
from infra.wheat.ref_v1 import get_ref_v1_chr_name, plink_segment_to_ref_position

logger = logging.getLogger(__name__)

SUBGENOMES = ("A", "B", "D", "Others")
F_VALUES: tuple[float, ...] = (0.2, 0.4, 0.6, 0.8, 0.9)
OPERATING_F = 0.6
OPERATING_ALPHA = 1e-6
MAC_BINS: tuple[tuple[int, int | None], ...] = (
    (1, 5),
    (6, 10),
    (11, 20),
    (21, 50),
    (51, 100),
    (101, None),
)
SUBGENOME_COLORS = {"A": "#4c78a8", "B": "#54a24b", "D": "#f58518", "Others": "#8c8c8c"}
CLASS_COLORS = {"multicopy": "#c44e52", "singlecopy": "#4c78a8"}
#: Single bar colour of the region-class and multicopy-share figures, matching
#: the triad region drop-rate panel so the two read side by side.
REGION_SHARE_COLOR = "#c44e52"
REGION_CLASSES = ("triad_gene", "other_gene", "intergenic")
REGION_LABELS = {
    "triad_gene": "triad",
    "other_gene": "other",
    "intergenic": "intergenic",
}


def _merge_intervals(rows: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    """Sort and merge closed intervals into a searchable start/end index."""
    if not rows:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    rows.sort()
    merged: list[tuple[int, int]] = []
    start, end = rows[0]
    for next_start, next_end in rows[1:]:
        if next_start <= end:
            end = max(end, next_end)
        else:
            merged.append((start, end))
            start, end = next_start, next_end
    merged.append((start, end))
    starts = np.fromiter((row[0] for row in merged), dtype=np.int64, count=len(merged))
    ends = np.fromiter((row[1] for row in merged), dtype=np.int64, count=len(merged))
    return starts, ends


def _mac_bin_label(mac: float) -> str:
    value = int(mac)
    for low, high in MAC_BINS:
        if high is None:
            if value >= low:
                return f">={low}"
        elif low <= value <= high:
            return f"{low}-{high}"
    return f"<{MAC_BINS[0][0]}"


def mh_odds_ratio(
    mac: np.ndarray,
    universe: np.ndarray,
    case: np.ndarray,
    exposed: np.ndarray,
) -> tuple[float, float, float]:
    """Mantel-Haenszel odds ratio of ``case`` for ``exposed``, stratified by MAC.

    ``universe`` restricts every 2x2 table to the eligible sites, so masking
    with ``~case`` or ``~exposed`` cannot pull in rows from outside it.
    Returns ``(odds, ci_low, ci_high)`` with a Robins-Breslow-Greenland
    interval, or NaNs when the odds ratio is undefined.
    """
    labels = np.array([_mac_bin_label(value) for value in mac], dtype=object)
    sum_pr = 0.0
    sum_qs = 0.0
    sum_ps_qr = 0.0
    for low, high in MAC_BINS:
        label = f">={low}" if high is None else f"{low}-{high}"
        in_bin = labels == label
        a = int((universe & in_bin & case & exposed).sum())
        b = int((universe & in_bin & case & ~exposed).sum())
        c = int((universe & in_bin & ~case & exposed).sum())
        d = int((universe & in_bin & ~case & ~exposed).sum())
        total = a + b + c + d
        if not total:
            continue
        sum_pr += a * d / total
        sum_qs += b * c / total
        sum_ps_qr += (a * d * (b + c)) / (total ** 2)
        sum_ps_qr += (b * c * (a + d)) / (total ** 2)
    if sum_pr <= 0 or sum_qs <= 0:
        return float("nan"), float("nan"), float("nan")
    odds = sum_pr / sum_qs
    se = float(np.sqrt(sum_ps_qr / (2.0 * sum_pr * sum_qs)))
    return odds, float(np.exp(np.log(odds) - 1.96 * se)), float(np.exp(np.log(odds) + 1.96 * se))


def _safe_fisher(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    if min(a, b, c, d) <= 0:
        return float("nan"), float("nan")
    odds, p_value = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return float(odds), float(p_value)


def load_gene_exon_triad_indexes(
    gff_path: str | Path,
    triad_gene_ids: set[str] | None = None,
) -> tuple[
    dict[str, tuple[np.ndarray, np.ndarray]],
    dict[str, tuple[np.ndarray, np.ndarray]],
    dict[str, tuple[np.ndarray, np.ndarray]],
]:
    """Merged HC gene-body, HC exon and homoeolog-triad gene intervals.

    All three indexes are on linear RefSeq v1.0 coordinates. The Lulab GFF
    writes each ``mRNA`` before its ``exon`` children in the same chromosome
    block, so one pass resolves exon -> mRNA -> gene and, at the same time,
    keeps the gene rows whose id is in ``triad_gene_ids`` for the triad index.
    """
    path = Path(gff_path)
    if not path.is_file():
        fail(f"GFF not found: {path}", exc=FileNotFoundError)
    triad_ids = set(triad_gene_ids or ())
    gene_rows: dict[str, list[tuple[int, int]]] = {}
    exon_rows: dict[str, list[tuple[int, int]]] = {}
    triad_rows: dict[str, list[tuple[int, int]]] = {}
    mrna_to_gene: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feature = parts[2]
            if feature not in ("gene", "mRNA", "exon"):
                continue
            chrom_id = int(parts[0])
            if feature == "mRNA":
                mrna_id = None
                parent = None
                for item in parts[8].split(";"):
                    key, _sep, value = item.partition("=")
                    if key == "ID":
                        mrna_id = value
                    elif key == "Parent":
                        parent = value
                if mrna_id and parent:
                    mrna_to_gene[mrna_id] = parent
                continue
            chrom = get_ref_v1_chr_name(chrom_id)
            _, ref_start = plink_segment_to_ref_position(chrom_id, 0)
            span = (int(parts[3]) + ref_start, int(parts[4]) + ref_start)
            if feature == "gene":
                gene_rows.setdefault(chrom, []).append(span)
                if triad_ids:
                    gene_id = None
                    for item in parts[8].split(";"):
                        key, _sep, value = item.partition("=")
                        if key == "ID":
                            gene_id = value
                            break
                    if gene_id in triad_ids:
                        triad_rows.setdefault(chrom, []).append(span)
            else:
                parent = None
                for item in parts[8].split(";"):
                    key, _sep, value = item.partition("=")
                    if key == "Parent":
                        parent = value.split(",")[0]
                        break
                if parent is not None and parent in mrna_to_gene:
                    exon_rows.setdefault(chrom, []).append(span)
    genes = {chrom: _merge_intervals(rows) for chrom, rows in gene_rows.items()}
    exons = {chrom: _merge_intervals(rows) for chrom, rows in exon_rows.items()}
    triads = {chrom: _merge_intervals(rows) for chrom, rows in triad_rows.items()}
    logger.info(
        "HC genes %d bp, HC exons %d bp, triad genes %d bp",
        int(sum((ends - starts + 1).sum() for starts, ends in genes.values())),
        int(sum((ends - starts + 1).sum() for starts, ends in exons.values())),
        int(sum((ends - starts + 1).sum() for starts, ends in triads.values())),
    )
    return genes, exons, triads


def load_gene_and_exon_indexes(
    gff_path: str | Path,
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray]], dict[str, tuple[np.ndarray, np.ndarray]]]:
    """Merged HC gene-body and HC exon intervals, without the triad split."""
    genes, exons, _triads = load_gene_exon_triad_indexes(gff_path)
    return genes, exons


def load_triad_gene_ids(triad_table: str | Path) -> set[str]:
    """v1.1 gene ids of the homoeolog triads from the triad-groups table."""
    path = Path(triad_table)
    if not path.is_file():
        fail(f"Triad groups table not found: {path}", exc=FileNotFoundError)
    table = pd.read_csv(path, sep="\t", dtype=str)
    missing = [column for column in ("A", "B", "D") if column not in table.columns]
    if missing:
        fail(f"{path} lacks triad member columns: {missing}")
    genes = set()
    for column in ("A", "B", "D"):
        genes.update(table[column].dropna().astype(str))
    logger.info("triad gene ids: %d", len(genes))
    return genes


def _interval_bp(index: dict[str, tuple[np.ndarray, np.ndarray]]) -> int:
    return int(sum(int((ends - starts + 1).sum()) for starts, ends in index.values()))


def _drop_matrix(
    sites: pd.DataFrame, f_values: Sequence[float], alpha: float
) -> np.ndarray:
    """``len(f_values) x len(sites)`` boolean matrix: is the site dropped?"""
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    het = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").fillna(0).to_numpy(dtype=float)
    called = pd.to_numeric(sites["Total_Samples"], errors="coerce").fillna(0).to_numpy(dtype=float)
    from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial

    rows = []
    for f_value in f_values:
        p_excess = np.asarray(
            p_excess_het_binomial(het, mac, float(f_value), n_diploid=called), dtype=float
        )
        rows.append((mac > 0) & (p_excess < float(alpha)))
    return np.vstack(rows)


def multicopy_contrast(
    sites: pd.DataFrame,
    multicopy: np.ndarray,
    *,
    f_values: Sequence[float] = F_VALUES,
    alpha: float = OPERATING_ALPHA,
    subgenomes: Sequence[str] = SUBGENOMES,
) -> pd.DataFrame:
    """MAC-adjusted multicopy versus single-copy drop contrast, per sub-genome and F."""
    dropped = _drop_matrix(sites, f_values, alpha)
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    tested = mac > 0
    subgenome = sites["subgenome"].to_numpy()
    rows = []
    for index, f_value in enumerate(f_values):
        drop_row = dropped[index]
        for name in subgenomes:
            universe = tested & (subgenome == name)
            if not universe.any():
                continue
            case = universe & multicopy
            control = universe & ~multicopy
            n_case = int(case.sum())
            n_control = int(control.sum())
            d_case = int((case & drop_row).sum())
            d_control = int((control & drop_row).sum())
            frac_case = d_case / n_case if n_case else float("nan")
            frac_control = d_control / n_control if n_control else float("nan")
            odds, p_value = _safe_fisher(
                d_case, n_case - d_case, d_control, n_control - d_control
            )
            mh, mh_low, mh_high = mh_odds_ratio(mac, universe, drop_row, multicopy)
            rows.append(
                {
                    "subgenome": name,
                    "F": float(f_value),
                    "alpha": float(alpha),
                    "n_tested": int(universe.sum()),
                    "n_multicopy": n_case,
                    "n_multicopy_drop": d_case,
                    "frac_multicopy_drop": frac_case,
                    "n_singlecopy": n_control,
                    "n_singlecopy_drop": d_control,
                    "frac_singlecopy_drop": frac_control,
                    "fold_multicopy_over_singlecopy": (
                        frac_case / frac_control if frac_control else float("nan")
                    ),
                    "odds_ratio": odds,
                    "fisher_p": p_value,
                    "mh_odds_ratio": mh,
                    "mh_ci_low": mh_low,
                    "mh_ci_high": mh_high,
                }
            )
    return pd.DataFrame(rows)


def multicopy_share_by_region(
    sites: pd.DataFrame,
    multicopy: np.ndarray,
    gene_index: dict[str, tuple[np.ndarray, np.ndarray]],
    triad_index: dict[str, tuple[np.ndarray, np.ndarray]],
    *,
    subgenomes: Sequence[str] = SUBGENOMES,
) -> pd.DataFrame:
    """Share of multicopy sites inside each sub-genome x region class.

    Region classes are ``triad_gene``, ``other_gene`` and ``intergenic``, the
    same partition as the drop-rate table. The value is
    ``n_multicopy / n_tested`` inside that cell, so the bars are composition of
    the tested sites, not a drop rate, and they do not sum to one across cells.
    """
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    tested = mac > 0
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    in_triad = positions_in_intervals(chrom, pos, triad_index)
    in_gene = positions_in_intervals(chrom, pos, gene_index)
    class_of = np.where(in_triad, "triad_gene", np.where(in_gene, "other_gene", "intergenic"))
    subgenome = sites["subgenome"].to_numpy()
    rows = []
    for name in subgenomes:
        sg = subgenome == name
        if not np.any(sg & tested):
            continue
        for region in REGION_CLASSES:
            sel = tested & sg & (class_of == region)
            n_tested = int(sel.sum())
            n_multicopy = int((sel & multicopy).sum())
            rows.append(
                {
                    "subgenome": name,
                    "region_class": region,
                    "region_label": REGION_LABELS[region],
                    "n_tested": n_tested,
                    "n_multicopy": n_multicopy,
                    "frac_multicopy": n_multicopy / n_tested if n_tested else float("nan"),
                }
            )
    return pd.DataFrame(rows)


def _multicopy_share_figure(
    share: pd.DataFrame,
    prefix: str,
    *,
    subgenomes: Sequence[str] = ("A", "B", "D"),
) -> None:
    """Nine bars: sub-genome x region class, y = share of sites that are multicopy.

    Restricted to A/B/D by default so the x order matches the triad drop-rate
    figure; Others has no triad gene body and would add three noisy bars. Bars
    use one colour, matching that figure, so the two panels read side by side.
    """
    if share.empty:
        fail("Multicopy-share table is empty; nothing to plot")
    indexed = share.set_index(["subgenome", "region_class"])
    labels: list[str] = []
    values: list[float] = []
    present = [name for name in subgenomes if name in set(share["subgenome"].astype(str))]
    for name in present:
        for region in REGION_CLASSES:
            if (name, region) not in indexed.index:
                continue
            labels.append(f"{name} {REGION_LABELS[region]}")
            value = float(indexed.loc[(name, region), "frac_multicopy"])
            values.append(value if np.isfinite(value) else 0.0)
    peak = max(values) if values else 0.0
    plot_bar_chart(
        names=labels,
        values=values,
        title=(
            "ParaMask multicopy share of the tested test_v2 sites by sub-genome and "
            "region class"
        ),
        ylabel="Fraction of tested sites that are multicopy",
        filename=f"{prefix}.multicopy_share.f{OPERATING_F:g}.png",
        ylim=(0.0, peak * 1.25 if peak > 0 else 0.05),
        color=REGION_SHARE_COLOR,
        rotate_xlabels=45,
        figure_size=(11, 5),
    )


def multicopy_region_classes(
    sites: pd.DataFrame,
    multicopy: np.ndarray,
    gene_index: dict[str, tuple[np.ndarray, np.ndarray]],
    triad_index: dict[str, tuple[np.ndarray, np.ndarray]],
    *,
    f_value: float = OPERATING_F,
    alpha: float = OPERATING_ALPHA,
) -> pd.DataFrame:
    """Drop table by region class, pooled over sub-genomes.

    Region classes are ``triad_gene`` (a homoeolog-triad gene body),
    ``other_gene`` (any other HC gene body) and ``intergenic``. Triad wins over
    other-gene when gene models overlap, so the three classes partition the
    tested sites. Sites from every sub-genome are pooled, because the contrast
    asked for is copy class x region class, not per sub-genome.
    """
    dropped = _drop_matrix(sites, [f_value], alpha)[0]
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    tested = mac > 0
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    in_triad = positions_in_intervals(chrom, pos, triad_index)
    in_gene = positions_in_intervals(chrom, pos, gene_index)
    class_of = np.where(in_triad, "triad_gene", np.where(in_gene, "other_gene", "intergenic"))
    rows = []
    for label in ("multicopy", "singlecopy"):
        block = tested & (multicopy if label == "multicopy" else ~multicopy)
        for region in REGION_CLASSES:
            sel = block & (class_of == region)
            n_tested = int(sel.sum())
            n_drop = int((sel & dropped).sum())
            odds, p_value = _safe_fisher(
                n_drop,
                n_tested - n_drop,
                int((block & ~(class_of == region) & dropped).sum()),
                int((block & ~(class_of == region) & ~dropped).sum()),
            )
            rows.append(
                {
                    "copy_class": label,
                    "F": float(f_value),
                    "alpha": float(alpha),
                    "region_class": region,
                    "n_tested": n_tested,
                    "n_drop": n_drop,
                    "frac_drop": n_drop / n_tested if n_tested else float("nan"),
                    "odds_vs_other_regions": odds,
                    "fisher_p_vs_other_regions": p_value,
                }
            )
    table = pd.DataFrame(rows)
    mh_rows = []
    for region in REGION_CLASSES:
        universe = tested & (class_of == region)
        mh, mh_low, mh_high = mh_odds_ratio(mac, universe, dropped, multicopy)
        mh_rows.append(
            {
                "region_class": region,
                "mh_odds_multicopy_vs_singlecopy": mh,
                "mh_ci_low": mh_low,
                "mh_ci_high": mh_high,
            }
        )
    return table.merge(pd.DataFrame(mh_rows), on="region_class", how="left")


def multicopy_exon_contrast(
    sites: pd.DataFrame,
    multicopy: np.ndarray,
    exon_index: dict[str, tuple[np.ndarray, np.ndarray]],
    *,
    f_values: Sequence[float] = F_VALUES,
    alpha: float = OPERATING_ALPHA,
    subgenomes: Sequence[str] = SUBGENOMES,
) -> pd.DataFrame:
    """Within multicopy sites: HC exon versus non-exon drop rate, MAC-adjusted."""
    dropped = _drop_matrix(sites, f_values, alpha)
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    tested = mac > 0
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    in_exon = positions_in_intervals(chrom, pos, exon_index)
    subgenome = sites["subgenome"].to_numpy()
    rows = []
    for index, f_value in enumerate(f_values):
        drop_row = dropped[index]
        for name in subgenomes:
            universe = tested & (subgenome == name) & multicopy
            if not universe.any():
                continue
            exon = universe & in_exon
            nonexon = universe & ~in_exon
            n_exon = int(exon.sum())
            n_nonexon = int(nonexon.sum())
            d_exon = int((exon & drop_row).sum())
            d_nonexon = int((nonexon & drop_row).sum())
            frac_exon = d_exon / n_exon if n_exon else float("nan")
            frac_nonexon = d_nonexon / n_nonexon if n_nonexon else float("nan")
            odds, p_value = _safe_fisher(
                d_exon, n_exon - d_exon, d_nonexon, n_nonexon - d_nonexon
            )
            mh, mh_low, mh_high = mh_odds_ratio(mac, universe, drop_row, in_exon)
            rows.append(
                {
                    "subgenome": name,
                    "F": float(f_value),
                    "alpha": float(alpha),
                    "n_tested_exon": n_exon,
                    "n_drop_exon": d_exon,
                    "frac_drop_exon": frac_exon,
                    "n_tested_nonexon": n_nonexon,
                    "n_drop_nonexon": d_nonexon,
                    "frac_drop_nonexon": frac_nonexon,
                    "fold_exon_over_nonexon": (
                        frac_exon / frac_nonexon if frac_nonexon else float("nan")
                    ),
                    "odds_ratio": odds,
                    "fisher_p": p_value,
                    "mh_odds_ratio": mh,
                    "mh_ci_low": mh_low,
                    "mh_ci_high": mh_high,
                }
            )
    return pd.DataFrame(rows)


def _contrast_figures(table: pd.DataFrame, prefix: str) -> None:
    """Bar chart at the operating F plus the MAC-adjusted odds ratio across F."""
    release = table[np.isclose(pd.to_numeric(table["F"], errors="coerce"), OPERATING_F)]
    if release.empty:
        fail(f"No F={OPERATING_F} rows in the multicopy contrast table")
    names: list[str] = []
    values: list[float] = []
    categories: list[str] = []
    estimates: list[float] = []
    ci_low: list[float] = []
    ci_high: list[float] = []
    groups: list[str] = []
    for row in release.itertuples(index=False):
        names.extend(
            [f"{row.subgenome} multicopy", f"{row.subgenome} single-copy"]
        )
        values.extend([row.frac_multicopy_drop, row.frac_singlecopy_drop])
        categories.append(f"{row.subgenome} F={OPERATING_F:g}")
        groups.append(row.subgenome)
        estimates.append(float(row.mh_odds_ratio))
        ci_low.append(float(row.mh_ci_low))
        ci_high.append(float(row.mh_ci_high))
    cleaned = [float(item) if np.isfinite(item) else 0.0 for item in values]
    peak = max(cleaned) if cleaned else 0.0
    plot_bar_chart(
        names=names,
        values=cleaned,
        title=(
            "test_v2 excess-het drop rate, ParaMask multicopy vs single-copy "
            f"(F={OPERATING_F:g}, P<{OPERATING_ALPHA:g})"
        ),
        ylabel="Fraction of tested sites dropped",
        filename=f"{prefix}.drop_rate.f{OPERATING_F:g}.png",
        ylim=(0.0, peak * 1.25 if peak > 0 else 0.05),
        color="#c44e52",
        rotate_xlabels=45,
        figure_size=(11, 5),
    )

    plot_point_interval(
        categories=categories,
        estimates=estimates,
        ci_low=ci_low,
        ci_high=ci_high,
        title=(
            "MAC-adjusted drop odds, ParaMask multicopy vs single-copy "
            f"(F={OPERATING_F:g}, P<{OPERATING_ALPHA:g}, 95% CI)"
        ),
        filename=f"{prefix}.mh_odds_ci.f{OPERATING_F:g}.png",
        xlabel="Sub-genome",
        ylabel="Mantel-Haenszel odds ratio (log scale)",
        group_labels=groups,
        figure_size=(9, 5),
    )

    wide = table.pivot_table(
        index="F", columns="subgenome", values="mh_odds_ratio", aggfunc="first"
    ).reset_index()
    wide["neg_log10_F"] = -np.log10(pd.to_numeric(wide["F"], errors="coerce"))
    plot_multi_line_series(
        wide,
        x_col="neg_log10_F",
        y_specs=[
            {
                "y_col": name,
                "label": f"{name} sub-genome",
                "color": SUBGENOME_COLORS.get(name, "#8c8c8c"),
                "linewidth": 1.8,
                "marker": "o",
            }
            for name in subgenomes_in(wide)
        ],
        title="MAC-adjusted drop odds of multicopy sites vs single-copy sites",
        filename=f"{prefix}.mh_odds_vs_F.png",
        x_label="-log10(F)",
        y_label="Mantel-Haenszel odds ratio (log scale)",
        xticks=[-np.log10(value) for value in F_VALUES],
        xticklabels=[f"{value:g}" for value in F_VALUES],
        log_scale=True,
    )


def _region_class_figure(regions: pd.DataFrame, prefix: str) -> None:
    """Six bars: region class (triad / other / intergenic) x copy class.

    All sub-genomes are pooled. Colour encodes multicopy versus single-copy and
    the x label encodes the region class, so the two axes of the contrast stay
    separate.
    """
    if regions.empty:
        fail("Region-class table is empty; nothing to plot")
    copy_order = ["multicopy", "singlecopy"]
    indexed = regions.set_index(["copy_class", "region_class"])
    labels: list[str] = []
    values: list[float] = []
    colors: list[str] = []
    for region in REGION_CLASSES:
        for copy_class in copy_order:
            if (copy_class, region) not in indexed.index:
                continue
            labels.append(f"{REGION_LABELS[region]}\n{copy_class}")
            value = float(indexed.loc[(copy_class, region), "frac_drop"])
            values.append(value if np.isfinite(value) else 0.0)
            colors.append(CLASS_COLORS[copy_class])
    if not labels:
        fail("Region-class table has no rows to plot")
    peak = max(values) if values else 0.0
    plot_categorical_bar_chart(
        labels,
        values,
        title=(
            "test_v2 excess-het drop rate by region class, ParaMask multicopy vs "
            f"single-copy, all sub-genomes pooled (F={OPERATING_F:g}, P<{OPERATING_ALPHA:g})"
        ),
        ylabel="Fraction of tested sites dropped",
        filename=f"{prefix}.region_class.f{OPERATING_F:g}.png",
        colors=colors,
        ylim=(0.0, peak * 1.25 if peak > 0 else 0.05),
        value_formatter=lambda value: f"{value:.2f}",
        figure_size=(10, 5),
        rotate_xlabels=0,
    )


def _exon_contrast_figure(exon: pd.DataFrame, prefix: str) -> None:
    """Within multicopy sites: exon versus non-exon drop rate and its MAC odds."""
    if exon.empty:
        fail("Exon contrast table is empty; nothing to plot")
    release = exon[np.isclose(pd.to_numeric(exon["F"], errors="coerce"), OPERATING_F)]
    names: list[str] = []
    values: list[float] = []
    for row in release.itertuples(index=False):
        names.extend([f"{row.subgenome} HC exon", f"{row.subgenome} non-exon"])
        values.extend([row.frac_drop_exon, row.frac_drop_nonexon])
    cleaned = [float(item) if np.isfinite(item) else 0.0 for item in values]
    peak = max(cleaned) if cleaned else 0.0
    plot_bar_chart(
        names=names,
        values=cleaned,
        title=(
            "Multicopy sites only: HC exon vs non-exon drop rate, by sub-genome "
            f"(F={OPERATING_F:g}, P<{OPERATING_ALPHA:g})"
        ),
        ylabel="Fraction of tested sites dropped",
        filename=f"{prefix}.exon_contrast.drop_rate.f{OPERATING_F:g}.png",
        ylim=(0.0, peak * 1.25 if peak > 0 else 0.05),
        color="#54a24b",
        rotate_xlabels=45,
        figure_size=(11, 5),
    )

    wide = exon.pivot_table(
        index="F", columns="subgenome", values="mh_odds_ratio", aggfunc="first"
    ).reset_index()
    wide["neg_log10_F"] = -np.log10(pd.to_numeric(wide["F"], errors="coerce"))
    plot_multi_line_series(
        wide,
        x_col="neg_log10_F",
        y_specs=[
            {
                "y_col": name,
                "label": f"{name} sub-genome",
                "color": SUBGENOME_COLORS.get(name, "#8c8c8c"),
                "linewidth": 1.8,
                "marker": "o",
            }
            for name in subgenomes_in(wide)
        ],
        title="Multicopy sites: MAC-adjusted exon vs non-exon drop odds",
        filename=f"{prefix}.exon_contrast.mh_odds_vs_F.png",
        x_label="-log10(F)",
        y_label="Mantel-Haenszel odds ratio (log scale)",
        xticks=[-np.log10(value) for value in F_VALUES],
        xticklabels=[f"{value:g}" for value in F_VALUES],
        log_scale=True,
    )


def subgenomes_in(frame: pd.DataFrame) -> list[str]:
    """Sub-genome columns present in a pivoted table, in canonical order."""
    return [name for name in SUBGENOMES if name in frame.columns]


def run_paramask_multicopy_contrast(
    bed_paths: Sequence[str | Path],
    gff_path: str | Path,
    gcount_dir: str | Path,
    output_prefix: str | Path,
    *,
    subgenomes: Sequence[str] | str = SUBGENOMES,
    f_values: Sequence[float] = F_VALUES,
    alpha: float = OPERATING_ALPHA,
    triad_table: str | Path | None = None,
) -> dict[str, pd.DataFrame]:
    """Write the contrast, region-class and exon tables plus their figures.

    ``triad_table`` is the triad-groups table (columns ``A``, ``B``, ``D``); when
    given, the region-class figure splits gene bodies into homoeolog triads and
    other HC genes. Without it every gene body falls in ``other_gene``.
    """
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    prefix = str(output_prefix)
    labels = _parse_subgenomes(subgenomes)

    multicopy = load_paramask_multicopy(bed_paths)
    segments = load_paramask_segments(bed_paths)
    single = segments.loc[segments["multicopy"] == 0, ["contig", "start", "end"]].copy()
    mc_index = multicopy_linear_index(multicopy)
    sc_index = multicopy_linear_index(single)

    sites = load_profile_sites(gcount_dir, labels)
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    multicopy_hit = positions_in_intervals(chrom, pos, mc_index)
    covered = np.isin(pd.to_numeric(sites["CHROM"], errors="coerce").to_numpy(), 
                      pd.to_numeric(multicopy["contig"], errors="coerce").astype(int).unique())
    logger.info(
        "test_v2 sites %d on a ParaMask contig, %d multicopy (%.2f%%)",
        int(covered.sum()),
        int(multicopy_hit.sum()),
        100.0 * multicopy_hit.sum() / max(int(covered.sum()), 1),
    )

    triad_ids = load_triad_gene_ids(triad_table) if triad_table else None
    gene_index, exon_index, triad_index = load_gene_exon_triad_indexes(gff_path, triad_ids)

    contrast = multicopy_contrast(
        sites, multicopy_hit, f_values=f_values, alpha=alpha, subgenomes=labels
    )
    contrast["n_sites_on_paramask_contig"] = int(covered.sum())
    save_df_to_tsv(contrast, f"{prefix}.contrast.tsv", float_format="%.6g")
    _contrast_figures(contrast, prefix)

    regions = multicopy_region_classes(
        sites, multicopy_hit, gene_index, triad_index,
        f_value=OPERATING_F, alpha=alpha,
    )
    save_df_to_tsv(regions, f"{prefix}.region_class.f{OPERATING_F:g}.tsv", float_format="%.6g")
    _region_class_figure(regions, prefix)

    share = multicopy_share_by_region(
        sites, multicopy_hit, gene_index, triad_index, subgenomes=labels
    )
    save_df_to_tsv(
        share, f"{prefix}.multicopy_share.f{OPERATING_F:g}.tsv", float_format="%.6g"
    )
    _multicopy_share_figure(share, prefix)

    exon = multicopy_exon_contrast(
        sites, multicopy_hit, exon_index,
        f_values=f_values, alpha=alpha, subgenomes=labels,
    )
    save_df_to_tsv(exon, f"{prefix}.exon_contrast.tsv", float_format="%.6g")
    _exon_contrast_figure(exon, prefix)

    bp_rows = []
    for name, index in (("multicopy", mc_index), ("singlecopy", sc_index)):
        total_bp = _interval_bp(index)
        exon_bp = 0
        for chrom_name, (starts, ends) in index.items():
            exon_starts, exon_ends = exon_index.get(
                chrom_name, (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
            )
            if len(exon_starts) == 0:
                continue
            for start, end in zip(starts, ends):
                j = max(int(np.searchsorted(exon_starts, start, side="right")) - 1, 0)
                while j < len(exon_starts) and exon_starts[j] <= end:
                    exon_bp += max(
                        int(min(end, exon_ends[j]) - max(start, exon_starts[j]) + 1), 0
                    )
                    j += 1
        bp_rows.append(
            {
                "copy_class": name,
                "bp": total_bp,
                "bp_in_hc_exon": exon_bp,
                "frac_bp_in_hc_exon": exon_bp / total_bp if total_bp else float("nan"),
            }
        )
    save_df_to_tsv(
        pd.DataFrame(bp_rows), f"{prefix}.bp_by_class.tsv", float_format="%.6g"
    )
    logger.info("Wrote ParaMask multicopy contrast under %s", prefix)
    return {"contrast": contrast, "regions": regions, "exon": exon}
