"""Publish the homoeolog-triad excess-het drop results.

The three analyses (region-level triad enrichment, CDS-identity stratification,
and the direct homoeolog-base allele match) are run-local drivers that write
tables into their `01projects/vmap4` run folders. This module is the publishing
half: it reads those finished tables, renames them to the `<mod>.<topic>` stats
convention, redraws the figures through `infra.utils.graph`, and writes
everything into the Nextflow process work directory. ``publishDir`` in
``subworkflows/tmp/triad_drop_publish.nf`` copies the result into
``{job}/stats/{mod}/{plots,info}``.

All paths are arguments; nothing here knows about data1 or the run folders.
"""

from __future__ import annotations

import logging
import os

import numpy as np
import pandas as pd

from infra.utils.errors import fail
from infra.utils.graph import plot_bar_chart, plot_multi_line_series, plot_point_interval
from infra.utils.io import load_df_from_tsv, save_df_to_tsv

logger = logging.getLogger(__name__)

SUBGENOMES = ("A", "B", "D")
SUBGENOME_COLORS = {"A": "#4c78a8", "B": "#54a24b", "D": "#f58518"}
RELEASE_F = 0.6
F_VALUES = (0.2, 0.4, 0.6, 0.8, 0.9)


def _require(path: str, label: str) -> pd.DataFrame:
    if not os.path.exists(path):
        fail(f"Missing {label} table: {path}")
    frame = load_df_from_tsv(path)
    if frame.empty:
        fail(f"{label} table is empty: {path}")
    return frame


def _bar_values(values) -> tuple[list[float], float]:
    """Bars cannot hold NaN; return finite values plus their peak."""
    cleaned = [float(item) if item is not None and np.isfinite(item) else 0.0 for item in values]
    peak = max(cleaned) if cleaned else 0.0
    return cleaned, peak


def publish_triad_region(source_dir: str, prefix: str, output_dir: str = ".") -> None:
    """Copy the region-level triad tables and redraw two figures.

    ``source_dir`` is the run folder of the region analysis; ``prefix`` is the
    published stem, e.g. ``test_v2.triad_region``.
    """
    overall = _require(
        os.path.join(source_dir, "test_v2.triad_enrichment.p1e-6.tsv"), "region enrichment"
    )
    strata = _require(
        os.path.join(source_dir, "test_v2.triad_mac_strata.p1e-6.tsv"), "region MAC strata"
    )
    exon = _require(
        os.path.join(source_dir, "test_v2.triad_exon_contrast.p1e-6.tsv"), "region exon contrast"
    )
    save_df_to_tsv(overall, os.path.join(output_dir, f"{prefix}.p1e-6.tsv"), float_format="%.6g")
    save_df_to_tsv(
        strata, os.path.join(output_dir, f"{prefix}.mac_strata.p1e-6.tsv"), float_format="%.6g"
    )
    save_df_to_tsv(
        exon, os.path.join(output_dir, f"{prefix}.exon_contrast.p1e-6.tsv"), float_format="%.6g"
    )

    release = overall[np.isclose(pd.to_numeric(overall["F"], errors="coerce"), RELEASE_F)]
    if release.empty:
        fail(f"No F={RELEASE_F} rows in the region enrichment table")
    names: list[str] = []
    values: list[float] = []
    for row in release.itertuples(index=False):
        names.extend([f"{row.subgenome} triad", f"{row.subgenome} other", f"{row.subgenome} inter"])
        values.extend([row.frac_drop_triad, row.frac_drop_other_gene, row.frac_drop_intergenic])
    cleaned, peak = _bar_values(values)
    plot_bar_chart(
        names=names,
        values=cleaned,
        title=(
            "test_v2 excess-het drop rate by homoeolog-triad region class "
            f"(F={RELEASE_F}, P<1e-6)"
        ),
        ylabel="Fraction of tested sites dropped",
        filename=os.path.join(output_dir, f"{prefix}.drop_rate.f{RELEASE_F:g}.png"),
        ylim=(0.0, peak * 1.25 if peak > 0 else 0.05),
        color="#c44e52",
        rotate_xlabels=45,
        figure_size=(11, 5),
    )

    fold = overall.pivot_table(
        index="F", columns="subgenome", values="fold_triad_vs_other_gene", aggfunc="first"
    ).reset_index()
    fold["neg_log10_F"] = -np.log10(pd.to_numeric(fold["F"], errors="coerce"))
    save_df_to_tsv(
        fold, os.path.join(output_dir, f"{prefix}.fold_vs_F.tsv"), float_format="%.6g"
    )
    plot_multi_line_series(
        fold,
        x_col="neg_log10_F",
        y_specs=[
            {
                "y_col": name,
                "label": f"{name} subgenome",
                "color": SUBGENOME_COLORS[name],
                "linewidth": 1.8,
                "marker": "o",
            }
            for name in SUBGENOMES
            if name in fold.columns
        ],
        title="Triad vs other-gene drop-rate fold across F",
        filename=os.path.join(output_dir, f"{prefix}.fold_vs_F.png"),
        x_label="-log10(F)",
        y_label="Drop-rate fold (triad / other HC gene)",
        xticks=[-np.log10(value) for value in F_VALUES],
        xticklabels=[f"{value:g}" for value in F_VALUES],
    )
    logger.info("Published %s region tables and figures to %s", prefix, output_dir)


def publish_triad_identity(source_dir: str, prefix: str, output_dir: str = ".") -> None:
    """Copy the CDS-identity tables and redraw the drop-rate and CI figures."""
    overall = _require(
        os.path.join(source_dir, "test_v2.triad_identity_drop.p1e-6.tsv"), "identity drop"
    )
    exon = _require(
        os.path.join(source_dir, "test_v2.triad_identity_exon.p1e-6.tsv"), "identity exon"
    )
    trend = _require(
        os.path.join(source_dir, "test_v2.triad_identity_trend.p1e-6.tsv"), "identity trend"
    )
    save_df_to_tsv(overall, os.path.join(output_dir, f"{prefix}.p1e-6.tsv"), float_format="%.6g")
    save_df_to_tsv(exon, os.path.join(output_dir, f"{prefix}.exon.p1e-6.tsv"), float_format="%.6g")
    save_df_to_tsv(trend, os.path.join(output_dir, f"{prefix}.trend.p1e-6.tsv"), float_format="%.6g")

    bins = list(dict.fromkeys(overall["identity_bin"].astype(str)))
    release = overall[np.isclose(pd.to_numeric(overall["F"], errors="coerce"), RELEASE_F)]
    if release.empty:
        fail(f"No F={RELEASE_F} rows in the identity drop table")
    names: list[str] = []
    values: list[float] = []
    categories: list[str] = []
    estimates: list[float] = []
    ci_low: list[float] = []
    ci_high: list[float] = []
    groups: list[str] = []
    indexed = release.set_index(["subgenome", "identity_bin"])
    for name in SUBGENOMES:
        for label in bins:
            if (name, label) not in indexed.index:
                continue
            row = indexed.loc[(name, label)]
            names.append(f"{name} {label}")
            values.append(row["frac_drop"])
            categories.append(f"{name} {label}")
            groups.append(name)
            estimates.append(float(row["mh_odds_vs_other_gene"]))
            ci_low.append(float(row["mh_odds_ci_low"]))
            ci_high.append(float(row["mh_odds_ci_high"]))
    cleaned, peak = _bar_values(values)
    plot_bar_chart(
        names=names,
        values=cleaned,
        title=(
            f"test_v2 excess-het drop rate by homoeolog CDS identity bin (F={RELEASE_F}, P<1e-6)"
        ),
        ylabel="Fraction of tested sites dropped",
        filename=os.path.join(output_dir, f"{prefix}.drop_rate.f{RELEASE_F:g}.png"),
        ylim=(0.0, peak * 1.25 if peak > 0 else 0.05),
        color="#c44e52",
        rotate_xlabels=45,
        figure_size=(15, 5),
    )
    plot_point_interval(
        categories=categories,
        estimates=estimates,
        ci_low=ci_low,
        ci_high=ci_high,
        title=(
            "MAC-adjusted drop odds vs other HC genes by homoeolog CDS identity "
            f"(F={RELEASE_F}, 95% CI)"
        ),
        filename=os.path.join(output_dir, f"{prefix}.mh_odds_ci.f{RELEASE_F:g}.png"),
        xlabel="Subgenome and CDS identity bin (pid_min)",
        ylabel="Mantel-Haenszel odds ratio (log scale)",
        group_labels=groups,
        figure_size=(14, 5),
    )
    logger.info("Published %s identity tables and figures to %s", prefix, output_dir)


def publish_triad_allele_match(source_dir: str, prefix: str, output_dir: str = ".") -> None:
    """Copy the allele-match tables and redraw the odds and match-rate figures."""
    summary = _require(
        os.path.join(source_dir, "test_v2.triad_allele_match.summary.tsv"), "allele match summary"
    )
    sites = _require(
        os.path.join(source_dir, "test_v2.triad_allele_match.sites.tsv"), "allele match sites"
    )
    save_df_to_tsv(summary, os.path.join(output_dir, f"{prefix}.tsv"), float_format="%.6g")
    save_df_to_tsv(sites, os.path.join(output_dir, f"{prefix}.sites.tsv"), float_format="%.6g")

    categories: list[str] = []
    estimates: list[float] = []
    ci_low: list[float] = []
    ci_high: list[float] = []
    groups: list[str] = []
    for name in SUBGENOMES:
        block = summary[summary["subgenome"] == name]
        for row in block.itertuples(index=False):
            categories.append(f"{name} F={row.F:g}")
            groups.append(name)
            estimates.append(float(row.mh_odds_ratio))
            ci_low.append(float(row.mh_ci_low))
            ci_high.append(float(row.mh_ci_high))
    plot_point_interval(
        categories=categories,
        estimates=estimates,
        ci_low=ci_low,
        ci_high=ci_high,
        title="Homoeolog-base match in excess-het drops vs retained CDS sites (95% CI)",
        filename=os.path.join(output_dir, f"{prefix}.mh_odds.png"),
        xlabel="Subgenome and inbreeding coefficient F",
        ylabel="Mantel-Haenszel odds ratio (log scale)",
        group_labels=groups,
        figure_size=(13, 5),
    )

    wide = summary.pivot_table(
        index="F", columns="subgenome", values="frac_match_dropped", aggfunc="first"
    ).reset_index()
    wide["neg_log10_F"] = -np.log10(pd.to_numeric(wide["F"], errors="coerce"))
    plot_multi_line_series(
        wide,
        x_col="neg_log10_F",
        y_specs=[
            {
                "y_col": name,
                "label": f"{name} subgenome",
                "color": SUBGENOME_COLORS[name],
                "linewidth": 1.8,
                "marker": "o",
            }
            for name in SUBGENOMES
            if name in wide.columns
        ],
        title="Fraction of dropped CDS sites whose ALT equals a homoeolog base",
        filename=os.path.join(output_dir, f"{prefix}.match_rate.png"),
        x_label="-log10(F)",
        y_label="Homoeolog-match fraction (dropped sites)",
        xticks=[-np.log10(value) for value in F_VALUES],
        xticklabels=[f"{value:g}" for value in F_VALUES],
    )
    logger.info("Published %s allele-match tables and figures to %s", prefix, output_dir)


def publish_triad_drop_suite(
    region_dir: str,
    identity_dir: str,
    allele_dir: str,
    prefix_region: str,
    prefix_identity: str,
    prefix_allele: str,
    output_dir: str = ".",
) -> None:
    """Publish all three homoeolog-triad analyses into ``output_dir``."""
    publish_triad_region(region_dir, prefix_region, output_dir)
    publish_triad_identity(identity_dir, prefix_identity, output_dir)
    publish_triad_allele_match(allele_dir, prefix_allele, output_dir)
