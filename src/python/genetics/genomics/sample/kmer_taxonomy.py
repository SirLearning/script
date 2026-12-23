"""Alignment-free taxonomic classification reporting from sourmash output.

The classification itself is done by ``sourmash sketch/search/gather`` against
prebuilt reference sketches: reads are reduced to a MinHash sketch and compared
by k-mer containment, so no alignment and no wheat reference are involved. This
module is the reporting half - it turns the tool CSVs into tables and figures.

Two questions are answered with different sourmash verbs, and both are reported
because they fail differently:

``search``  ranked containment - which reference genomes contain most of the
            sample's k-mers. Good for "what is the closest genome", blind to
            mixtures (every hit is scored against the whole query).
``gather``  greedy decomposition - how much of the sample can be explained, and
            by which genomes, allowing several organisms. This is what separates
            "one organism" from "contaminated library".

A nominated reference can also be scored directly (``reference_containment``):
the containment of the sample's k-mers in one specific genome is the sharpest
single number, because it does not depend on what else is in the database.
"""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.graph import (
    plot_bar_chart,
    plot_categorical_bar_chart,
    plot_stacked_proportion_barh,
)
from infra.utils.io import load_df_from_tsv, save_df_to_tsv

logger = logging.getLogger(__name__)

#: Triticeae genera (wheat and its wild relatives in the tribe).
TRITICEAE_TOKENS = (
    "Triticum",
    "Aegilops",
    "Secale",
    "Hordeum",
    "Thinopyrum",
    "Dasypyrum",
    "Amblyopyrum",
    "Taeniatherum",
    "Eremopyrum",
    "Leymus",
    "Psathyrostachys",
    "Elymus",
    "Hordeum",
)

#: Rice and its close relatives.
ORYZA_TOKENS = ("Oryza", "rice", "Leersia", "Zizania", "Potamophila")

GROUP_COLORS = {
    "Triticeae": "#3b6ea5",
    "Oryza": "#d1701f",
    "other plants": "#8c8c8c",
    "fungi": "#6a8f3c",
    "other eukaryotes": "#a4639c",
    "bacteria/viruses": "#b0b0b0",
    "unexplained": "#e8e8e8",
}


def _read_sourmash_csv(path: str | Path) -> pd.DataFrame:
    """Read a sourmash ``search``/``gather`` CSV (comma separated, header row).

    sourmash writes a **zero-byte** file when nothing passes the threshold, so an
    empty file is a legitimate "no hits" answer rather than an error.
    """
    target = Path(path)
    if not target.exists() or target.stat().st_size == 0:
        logger.info("sourmash output is empty (no hits): %s", target.name)
        return pd.DataFrame()
    try:
        frame = pd.read_csv(target, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()
    if frame.empty:
        return frame
    return frame


def assign_taxon_group(reference: str) -> str:
    """Bucket a sourmash signature name into a coarse taxonomic group.

    The signature name starts with the accession and then carries the assembly
    and organism, e.g. ``GCF_018294505.1 IWGSC CS RefSeq v2.1 Triticum aestivum``,
    so genus matching on the whole string is sufficient. Anything unrecognised
    falls back to "other plants", which keeps the fallback visible in the figure
    instead of silently merging it into a named clade.
    """
    text = str(reference)
    if any(token in text for token in TRITICEAE_TOKENS):
        return "Triticeae"
    if any(token in text for token in ORYZA_TOKENS):
        return "Oryza"
    return "other plants"


def load_containment_table(
    path: str | Path,
    query: str,
    database: str,
) -> pd.DataFrame:
    """Ranked containment hits as ``query/database/reference/containment/ani``.

    sourmash writes the containment metric in the ``similarity`` column when
    ``--containment`` is used, so the column is renamed here rather than being
    passed around under a misleading name.
    """
    frame = _read_sourmash_csv(path)
    if frame.empty:
        return pd.DataFrame(
            columns=["query", "database", "reference", "containment", "ani"]
        )
    out = pd.DataFrame(
        {
            "query": query,
            "database": database,
            "reference": frame["name"].astype(str),
            "containment": pd.to_numeric(frame.get("similarity"), errors="coerce"),
            "ani": pd.to_numeric(frame.get("ani"), errors="coerce"),
        }
    )
    return out.dropna(subset=["containment"]).reset_index(drop=True)


def load_gather_table(path: str | Path, query: str, database: str) -> pd.DataFrame:
    """Greedy-decomposition rows with the query fraction each reference explains."""
    frame = _read_sourmash_csv(path)
    if frame.empty:
        return pd.DataFrame(
            columns=["query", "database", "reference", "f_unique_to_query",
                     "f_orig_query", "group"]
        )
    out = pd.DataFrame(
        {
            "query": query,
            "database": database,
            "reference": frame["name"].astype(str),
            "f_unique_to_query": pd.to_numeric(
                frame.get("f_unique_to_query"), errors="coerce"
            ),
            "f_orig_query": pd.to_numeric(frame.get("f_orig_query"), errors="coerce"),
        }
    ).dropna(subset=["f_unique_to_query"])
    out["group"] = out["reference"].map(assign_taxon_group)
    return out.reset_index(drop=True)


def summarise_explained(
    gather: pd.DataFrame,
    extra_groups: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Fraction of each query's k-mer set explained by each taxonomic group.

    ``extra_groups`` remaps database tags to group names for the non-plant
    reference sets, where the signature names are single microbial genomes and
    genus matching would scatter them across hundreds of buckets.

    An ``unexplained`` column is added so every row sums to one: the size of that
    column is the headline result when a sample does not belong to any database.
    """
    if gather.empty:
        return pd.DataFrame()
    work = gather.copy()
    if extra_groups:
        mapped = work["database"].map(extra_groups)
        work["group"] = mapped.fillna(work["group"])
    wide = (
        work.groupby(["query", "group"])["f_unique_to_query"]
        .sum()
        .unstack(fill_value=0.0)
    )
    wide = wide.reindex(sorted(wide.columns), axis=1)
    wide["unexplained"] = (1.0 - wide.sum(axis=1)).clip(lower=0.0)
    return wide


def _short_reference(reference: str, width: int = 46) -> str:
    """Trim a signature name for axis labels, keeping the organism visible."""
    text = " ".join(str(reference).split())
    return text if len(text) <= width else text[: width - 1] + "\u2026"


def plot_top_containment(
    containment: pd.DataFrame,
    output_prefix: str | Path,
    *,
    database: str = "plants",
    top_n: int = 10,
) -> list[Path]:
    """One bar chart per query with its top-``top_n`` reference containments.

    Bars are coloured by taxonomic group so the reader can see at a glance
    whether the top hits are one clade or a mixture.
    """
    written: list[Path] = []
    prefix = Path(output_prefix)
    if containment.empty or "database" not in containment.columns:
        logger.warning("plot_top_containment: no containment rows; %s skipped", prefix.name)
        return written
    subset = containment.loc[containment["database"] == database]
    if subset.empty:
        return written

    for query, part in subset.groupby("query", sort=False):
        top = part.nlargest(top_n, "containment").iloc[::-1]
        labels = [_short_reference(name, 52) for name in top["reference"]]
        groups = [assign_taxon_group(name) for name in top["reference"]]
        colours = [GROUP_COLORS.get(group, "#999999") for group in groups]
        out = prefix.parent / f"{prefix.name}.containment.{database}.{query}.png"
        plot_categorical_bar_chart(
            labels,
            top["containment"].tolist(),
            title=(
                f"{query} - top {len(top)} {database} references "
                "(k-mer containment)"
            ),
            ylabel="Containment (query k-mers found in reference)",
            filename=str(out),
            colors=colours,
            ylim=(0.0, max(0.05, float(top["containment"].max()) * 1.35)),
            value_formatter=lambda v: f"{v:.3f}",
            figure_size=(9.5, 5.2),
            rotate_xlabels=28,
        )
        written.append(out)
    return written


def plot_explained_composition(
    composition: pd.DataFrame,
    output_prefix: str | Path,
    *,
    title: str = "k-mer mass explained by reference set",
) -> Path | None:
    """Stacked proportion bars: one row per sample, one segment per group."""
    if composition.empty:
        return None
    out = Path(f"{output_prefix}.explained_composition.png")
    column_order = [
        column
        for column in ("Triticeae", "Oryza", "other plants", "fungi",
                       "other eukaryotes", "bacteria/viruses", "unexplained")
        if column in composition.columns
    ]
    ordered = composition.loc[:, column_order]
    plot_stacked_proportion_barh(
        ordered,
        title=title,
        filename=str(out),
        x_label="Fraction of the sample's k-mer set",
        stack_col_title="Reference group",
        palette_map=GROUP_COLORS,
        figure_size=(10, 0.85 * len(ordered) + 2.6),
        row_order=list(ordered.index[::-1]),
    )
    return out


def plot_reference_containment(
    reference_containment: pd.DataFrame,
    output_prefix: str | Path,
    *,
    reference_label: str = "reference",
) -> Path | None:
    """Bars of one nominated reference's containment, one per sample.

    This is the plot to trust when the database is incomplete: it compares every
    sample against the same genome, so a low bar cannot be blamed on missing
    references.
    """
    if reference_containment.empty or "containment" not in reference_containment.columns:
        return None
    out = Path(f"{output_prefix}.reference_containment.png")
    ordered = reference_containment.sort_values("containment", ascending=False)
    plot_bar_chart(
        ordered["query"].tolist(),
        ordered["containment"].tolist(),
        title=f"Containment in {reference_label}",
        ylabel="Containment (sample k-mers found in the reference)",
        filename=str(out),
        ylim=(0.0, max(0.05, float(ordered["containment"].max()) * 1.3)),
        color="#3b6ea5",
        figure_size=(8.5, 4.6),
        rotate_xlabels=20,
    )
    return out


def _read_manifest(path: str | Path) -> pd.DataFrame:
    """Read a three-column manifest of ``label``/``tag``/``path`` rows."""
    frame = load_df_from_tsv(path)
    if frame is None or frame.empty:
        return pd.DataFrame()
    frame.columns = [str(column).strip().lstrip("#") for column in frame.columns]
    return frame.astype(str)


def run_kmer_taxonomy_report(
    search_manifest: str | Path,
    gather_manifest: str | Path,
    output_prefix: str | Path,
    *,
    reference_manifest: str | Path | None = None,
    database_groups: dict[str, str] | None = None,
    top_n: int = 10,
) -> dict[str, object]:
    """Write the full taxonomy report (tables + figures) from manifest inputs.

    Manifests keep the Nextflow side simple: every screen process appends one row
    per (sample, database) pair and this function reads them by column, so the
    pipeline never builds long comma-joined strings.

    ``database_groups`` maps a database tag to the group it should be counted
    under in the composition figure (e.g. ``{"fungi": "fungi"}``); plant
    databases are split by genus inside :func:`assign_taxon_group` instead.
    """
    prefix = Path(output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    search_frames: list[pd.DataFrame] = []
    for row in _read_manifest(search_manifest).itertuples(index=False):
        label, database, path = row[0], row[1], row[2]
        frame = load_containment_table(path, label, database)
        if not frame.empty:
            search_frames.append(frame)
    containment = (
        pd.concat(search_frames, ignore_index=True) if search_frames else pd.DataFrame()
    )
    if not containment.empty:
        save_df_to_tsv(
            containment.sort_values(["query", "database", "containment"],
                                    ascending=[True, True, False]),
            f"{prefix}.containment.tsv",
        )

    gather_frames: list[pd.DataFrame] = []
    for row in _read_manifest(gather_manifest).itertuples(index=False):
        label, database, path = row[0], row[1], row[2]
        frame = load_gather_table(path, label, database)
        if not frame.empty:
            gather_frames.append(frame)
    gather = (
        pd.concat(gather_frames, ignore_index=True) if gather_frames else pd.DataFrame()
    )

    composition = summarise_explained(gather, database_groups)
    if not composition.empty:
        # reset_index keeps the sample label: save_df_to_tsv writes no index column
        save_df_to_tsv(composition.reset_index(), f"{prefix}.explained.tsv")

    written: dict[str, object] = {
        "containment": f"{prefix}.containment.tsv" if not containment.empty else None,
        "explained": f"{prefix}.explained.tsv" if not composition.empty else None,
        "plots": [],
    }

    plots: list[str] = []
    plots.extend(str(p) for p in plot_top_containment(containment, prefix, top_n=top_n))
    composition_plot = plot_explained_composition(composition, prefix)
    if composition_plot:
        plots.append(str(composition_plot))

    if reference_manifest:
        ref_rows: list[dict[str, object]] = []
        for row in _read_manifest(reference_manifest).itertuples(index=False):
            label, reference, path = row[0], row[1], row[2]
            hits = load_containment_table(path, label, "reference")
            if hits.empty:
                continue
            best = hits.nlargest(1, "containment").iloc[0]
            ref_rows.append(
                {
                    "query": label,
                    "reference": reference,
                    "containment": float(best["containment"]),
                    "ani": float(best["ani"]) if pd.notna(best["ani"]) else np.nan,
                }
            )
        if ref_rows:
            reference_containment = pd.DataFrame(ref_rows)
            save_df_to_tsv(
                reference_containment, f"{prefix}.reference_containment.tsv"
            )
            written["reference_containment"] = f"{prefix}.reference_containment.tsv"
            ref_plot = plot_reference_containment(
                reference_containment,
                prefix,
                reference_label=str(reference_containment["reference"].iloc[0]),
            )
            if ref_plot:
                plots.append(str(ref_plot))

    written["plots"] = plots
    logger.info(
        "k-mer taxonomy report: %s queries, %s plots",
        containment["query"].nunique() if not containment.empty else 0,
        len(plots),
    )
    return written
