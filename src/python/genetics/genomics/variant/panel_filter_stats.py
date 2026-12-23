"""Step summaries and figures for the release sample filter and f3 site filter.

Inputs are the per-chromosome ``filter_gcount_panel`` counts tables and the
sample filter tables written by
:mod:`genetics.genomics.sample.release_sample_filter`. Every figure is drawn
with :mod:`infra.utils.graph`; tables go through :mod:`infra.utils.io`.
"""

from __future__ import annotations

import logging

import pandas as pd

from infra.utils.errors import fail
from infra.utils.graph import plot_categorical_bar_chart, plot_stacked_bar_chart
from infra.utils.io import load_df_generic, save_df_to_tsv

LOG = logging.getLogger(__name__)

SUB_GENOME_ORDER = ("A", "B", "D", "Others")
#: ``(counts column, step label)`` in filter order; ``n_rows`` is the input.
SITE_STEPS = (
    ("n_rows", "Input sites"),
    ("n_polymorphic", "Polymorphic after sample filter"),
    ("n_mac", "MAC >= 5"),
    ("n_mac_popdep", "PopDep keep80"),
    ("n_pass", "Excess het P > alpha"),
)
#: Stack segment of the sites removed between two consecutive steps.
SITE_REMOVED = {
    "n_polymorphic": "Monomorphic after sample filter",
    "n_mac": "MAC < 5",
    "n_mac_popdep": "Outside PopDep keep80",
    "n_pass": "Excess heterozygosity",
    "n_snp": "Indel",
    "n_het": "Excess heterozygosity",
}
SITE_COLORS = {
    "Kept": "#4c72b0",
    "Indel": "#c4a35a",
    "Excess heterozygosity": "#c44e52",
    "Outside PopDep keep80": "#dd8452",
    "MAC < 5": "#8c8c8c",
    "Monomorphic after sample filter": "#d9d9d9",
}
SAMPLE_STEP_LABELS = {
    "excluded_sample": "Excluded sample",
    "low_depth": "Depth < min",
    "cohort": "Not hexaploid / relative",
}
SAMPLE_COLORS = {
    "Kept": "#4c72b0",
    "Not hexaploid / relative": "#dd8452",
    "Depth < min": "#8c8c8c",
    "Excluded sample": "#c44e52",
    "hexaploid": "#4c72b0",
    "tetraploid": "#55a868",
    "strangulata": "#8172b3",
}
MILLION = 1e6


def load_site_counts(count_paths) -> pd.DataFrame:
    """Concatenate per-chromosome counts tables, ordered by chromosome."""
    frames = [load_df_generic(str(path)) for path in count_paths]
    frames = [frame for frame in frames if frame is not None and not frame.empty]
    if not frames:
        fail("no site filter counts tables to summarize")
    counts = pd.concat(frames, ignore_index=True)
    missing = [column for column, _label in SITE_STEPS if column not in counts.columns]
    if missing or "chrom" not in counts.columns or "sub_genome" not in counts.columns:
        fail(f"site counts lack columns {missing + ['chrom', 'sub_genome']}")
    return counts.sort_values("chrom").reset_index(drop=True)


def site_steps(counts: pd.DataFrame) -> tuple[tuple[str, str], ...]:
    """Filter steps present in ``counts``.

    The het step is kept only when a chromosome ran it. ``n_snp`` follows when
    indels were removed. ``n_het`` is the fixed-F excess-het step on a finished
    SNP release and comes last.
    """
    if "het_filter" in counts.columns and not counts["het_filter"].astype(str).str.lower().eq("true").any():
        steps = SITE_STEPS[:-1]
    else:
        steps = SITE_STEPS
    if "n_snp" in counts.columns:
        steps = steps + (("n_snp", "Indels removed"),)
    if "n_het" in counts.columns:
        f_note = ""
        if "f_panel" in counts.columns:
            values = pd.to_numeric(counts["f_panel"], errors="coerce").dropna().unique()
            if len(values) == 1:
                f_note = f" F={values[0]:g},"
        steps = steps + (("n_het", f"Excess het{f_note} P > alpha"),)
    return steps


def site_step_totals(counts: pd.DataFrame) -> pd.DataFrame:
    """Remaining and removed sites after each step, genome-wide."""
    rows = []
    n_input = float(counts["n_rows"].sum())
    previous = None
    for column, label in site_steps(counts):
        remaining = int(counts[column].sum())
        rows.append(
            {
                "step": label,
                "n_remaining": remaining,
                "n_removed": 0 if previous is None else previous - remaining,
                "pct_of_input": 100.0 * remaining / n_input if n_input else 0.0,
                "pct_of_previous": 100.0 if not previous else 100.0 * remaining / previous,
            }
        )
        previous = remaining
    return pd.DataFrame(rows)


def site_removed_breakdown(counts: pd.DataFrame, group_col: str) -> pd.DataFrame:
    """Kept sites plus the sites each step removed, one row per ``group_col``."""
    columns = [column for column, _ in site_steps(counts)]
    grouped = counts.groupby(group_col, sort=False)[columns].sum()
    out = pd.DataFrame(index=grouped.index)
    out["Kept"] = grouped[columns[-1]]
    for previous, column in reversed(list(zip(columns[:-1], columns[1:]))):
        out[SITE_REMOVED[column]] = grouped[previous] - grouped[column]
    return out


def _order_sub_genomes(frame: pd.DataFrame) -> pd.DataFrame:
    order = [label for label in SUB_GENOME_ORDER if label in frame.index]
    return frame.loc[order + [label for label in frame.index if label not in order]]


def ana_site_filter_steps(count_paths, output_prefix: str, *, alpha: float = 1e-6) -> pd.DataFrame:
    """Write the site filter step tables and figures under ``output_prefix``."""
    counts = load_site_counts(count_paths)
    totals = site_step_totals(counts)
    totals["step"] = totals["step"].str.replace("alpha", f"{alpha:g}", regex=False)
    save_df_to_tsv(counts, f"{output_prefix}.by_chr.tsv", float_format="%.6g")
    save_df_to_tsv(totals, f"{output_prefix}.steps.tsv")

    by_chr = site_removed_breakdown(counts, "chrom")
    by_sg = _order_sub_genomes(site_removed_breakdown(counts, "sub_genome"))
    save_df_to_tsv(by_sg.reset_index(), f"{output_prefix}.by_subgenome.tsv")

    # Bar labels are padded for values above 1, so small panels stay in raw counts.
    scale, unit = (MILLION, "Sites (million)") if totals["n_remaining"].max() >= MILLION else (1.0, "Sites")
    plot_categorical_bar_chart(
        totals["step"].tolist(),
        (totals["n_remaining"] / scale).tolist(),
        "Sites remaining after each filter step",
        unit,
        f"{output_prefix}.steps.png",
        value_formatter=(lambda value: f"{value:,.1f}") if scale > 1 else (lambda value: f"{value:,.0f}"),
        figure_size=(10, 6),
    )
    plot_stacked_bar_chart(
        by_chr / scale,
        "Sites kept and removed per chromosome",
        f"{output_prefix}.by_chr.png",
        x_label="Chromosome",
        y_label=unit,
        stack_col_title="Filter outcome",
        stack_colors=SITE_COLORS,
        figure_size=(18, 6),
        rotate_xlabels=90,
    )
    plot_stacked_bar_chart(
        by_sg / scale,
        "Sites kept and removed per sub-genome",
        f"{output_prefix}.by_subgenome.png",
        x_label="Sub-genome",
        y_label=unit,
        stack_col_title="Filter outcome",
        stack_colors=SITE_COLORS,
        figure_size=(8, 6),
        rotate_xlabels=None,
    )
    kept_column = site_steps(counts)[-1][0]
    LOG.info("site filter: %d input, %d kept", int(counts["n_rows"].sum()), int(counts[kept_column].sum()))
    return totals


def ana_sample_filter_steps(steps_path, composition_path, output_prefix: str) -> None:
    """Figures of the sample filter: removal by step and kept composition."""
    steps = load_df_generic(str(steps_path))
    composition = load_df_generic(str(composition_path))
    if steps is None or steps.empty:
        fail(f"empty sample filter steps table: {steps_path}")

    removed = steps[steps["step"] != "input"].pivot(index="sub_genome", columns="step", values="n_removed")
    kept = steps.groupby("sub_genome", sort=False)["n_remaining"].last()
    frame = pd.DataFrame({"Kept": kept})
    for step, label in SAMPLE_STEP_LABELS.items():
        frame[label] = removed[step] if step in removed.columns else 0
    frame = _order_sub_genomes(frame)
    save_df_to_tsv(frame.reset_index(), f"{output_prefix}.steps_wide.tsv")
    plot_stacked_bar_chart(
        frame,
        "Merged samples kept and removed per sub-genome",
        f"{output_prefix}.steps.png",
        x_label="Sub-genome",
        y_label="Samples",
        stack_col_title="Filter outcome",
        stack_colors=SAMPLE_COLORS,
        figure_size=(8, 6),
        rotate_xlabels=None,
    )

    if composition is not None and not composition.empty:
        by_class = composition.pivot_table(
            index="sub_genome", columns="ploidy_class", values="n_samples", aggfunc="sum", fill_value=0
        )
        by_class = _order_sub_genomes(by_class)
        save_df_to_tsv(by_class.reset_index(), f"{output_prefix}.kept_by_class.tsv")
        plot_stacked_bar_chart(
            by_class,
            "Kept samples by class",
            f"{output_prefix}.kept_by_class.png",
            x_label="Sub-genome",
            y_label="Samples",
            stack_col_title="Class",
            stack_colors=SAMPLE_COLORS,
            figure_size=(8, 6),
            rotate_xlabels=None,
        )


#: Colour segments of the v4 site filter (sample removal then missing-rate drop).
V4_SITE_COLORS = {
    "Kept": "#4c72b0",
    "Missing rate >= threshold": "#c44e52",
}


def ana_v4_filter_stats(
    count_paths,
    removed_paths,
    output_prefix: str,
    *,
    max_missing: float = 0.5,
    min_mac: int = 1,
) -> pd.DataFrame:
    """
    Summarise ``v4_filtered``: sample removal, missing-rate cut, MAC floor.

    ``count_paths`` are the per-chromosome counts tables written by
    ``release_v4_filter_chr`` (``chrom``, ``sub_genome``, ``n_sites_before``,
    ``n_sites_geno_pass``, ``n_sites_pass``, ``n_sites_monomorphic``,
    ``n_samples_after``). ``removed_paths`` are the per-subgenome removed-sample
    tables; they are concatenated for the audit table.

    Two site steps are reported separately: after the F_MISS cut
    (``n_sites_geno_pass``) and after the MAC floor (``n_sites_pass``), with the
    difference as ``n_sites_monomorphic``. Older counts tables without the split
    columns still work; the extra columns are then omitted.

    Writes ``{output_prefix}.by_chr.tsv``, ``{output_prefix}.by_subgenome.tsv``
    (sites kept / dropped per step, drop share, samples after removal),
    ``{output_prefix}.removed_samples.tsv`` and a stacked bar per sub-genome.
    """
    frames = [load_df_generic(str(path)) for path in count_paths]
    frames = [frame for frame in frames if frame is not None and not frame.empty]
    if not frames:
        fail("no v4 filter counts tables to summarize")
    counts = pd.concat(frames, ignore_index=True)
    required = {"chrom", "sub_genome", "n_sites_before", "n_samples_after", "n_sites_pass"}
    missing = required - set(counts.columns)
    if missing:
        fail(f"v4 counts lack columns {sorted(missing)}")
    counts = counts.sort_values("chrom").reset_index(drop=True)
    # A chromosome where nothing passes writes counts but no psam, so its
    # n_samples_after is the input count; report the post-removal count instead so
    # the per-sub-genome maximum is not inflated by such a row.
    zero = counts["n_sites_pass"] == 0
    if zero.any():
        counts.loc[zero, "n_samples_after"] = (
            counts.loc[zero, "n_samples_before"] - counts.loc[zero, "n_removed_samples"]
        )
    save_df_to_tsv(counts, f"{output_prefix}.by_chr.tsv", float_format="%.6g")

    counts["n_sites_dropped"] = counts["n_sites_before"] - counts["n_sites_pass"]
    step_cols = [c for c in ("n_sites_geno_pass", "n_sites_monomorphic") if c in counts.columns]
    grouped = counts.groupby("sub_genome", sort=False)[
        ["n_sites_before", "n_sites_pass", "n_sites_dropped"] + step_cols
    ].sum()
    samples = counts.groupby("sub_genome", sort=False)["n_samples_after"].max()
    grouped["n_samples_after"] = samples
    grouped["frac_dropped"] = grouped["n_sites_dropped"] / grouped["n_sites_before"].replace(0, pd.NA)
    grouped = _order_sub_genomes(grouped)
    save_df_to_tsv(
        grouped.reset_index(), f"{output_prefix}.by_subgenome.tsv", float_format="%.6g"
    )

    removed = []
    for path in removed_paths:
        frame = load_df_generic(str(path))
        if frame is not None and not frame.empty:
            removed.append(frame)
    if removed:
        save_df_to_tsv(pd.concat(removed, ignore_index=True), f"{output_prefix}.removed_samples.tsv")

    plot_df = grouped[["n_sites_pass", "n_sites_dropped"]].rename(
        columns={
            "n_sites_pass": "Kept",
            "n_sites_dropped": "Missing rate >= threshold",
        }
    )
    scale, unit = (
        (MILLION, "Sites (million)")
        if float(plot_df.to_numpy().max()) >= MILLION
        else (1.0, "Sites")
    )
    plot_stacked_bar_chart(
        plot_df / scale,
        f"Sites kept and dropped by F_MISS >= {max_missing:g} per sub-genome",
        f"{output_prefix}.by_subgenome.png",
        x_label="Sub-genome",
        y_label=unit,
        stack_col_title="Filter outcome",
        stack_colors=V4_SITE_COLORS,
        figure_size=(8, 6),
        rotate_xlabels=None,
    )
    return grouped.reset_index()
