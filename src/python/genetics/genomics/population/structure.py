"""Population-structure panels from a cohort PCA plus the sample metadata table.

The PCA itself is computed by ``plink2 --pca`` in the pipeline; this module only
turns the eigenvector/eigenvalue files and the cohort metadata into tables and
figures. Colouring dimensions come from metadata (origin country, biological
status, duplicate-group size, sequencing depth), never from the genotype data,
so a cluster on the plot can be traced back to a passport fact.

Two deliberate conventions:

* Missing metadata becomes an explicit ``No data`` level instead of being
  dropped. Roughly 43% of the WAP panel has no MCPD biological status, and
  silently dropping those samples would change the cohort the figure describes.
* Categorical dimensions with many levels are capped: the largest
  ``max_categories`` levels keep their own colour and the rest fold into
  ``Other``. The full distribution still reaches the info tables. The cap is per
  dimension, so ``evolution_classified`` can keep all ~37 of its curated classes
  while a noisy dimension stays legible.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.plink.results_io import (
    load_plink2_eigenval,
    load_plink2_eigenvec,
)
from genetics.genomics.population.palettes import (
    EVOLUTION_COLORS,
    EVOLUTION_FALLBACK,
    evolution_color,
    evolution_rank,
    normalize_evolution_level,
    status_color,
)
from infra.utils.graph import plot_bar_chart, plot_scatter_with_thresholds
from infra.utils.io import load_df_from_tsv, save_df_to_tsv

NA_LABEL = "No data"
OTHER_LABEL = "Other"


def order_evolution_levels(levels: list[str]) -> list[str]:
    """Legend order along the evolution axis: wild relatives first, cultivars last.

    ``cap_categories`` returns levels by descending count, which puts the biggest
    cultivar block at the top of the legend and makes the axis read backwards. The
    named classes are re-sorted by their position in ``EVOLUTION_ORDER``; any class
    the table does not name keeps its count order after them, and the two synthetic
    levels ("Other", "No data") stay at the end so they never interrupt the axis.
    """
    named = sorted(
        (level for level in levels if evolution_rank(level) is not None),
        key=evolution_rank,
    )
    unnamed = [
        level for level in levels
        if evolution_rank(level) is None and level not in (OTHER_LABEL, NA_LABEL)
    ]
    tail = [level for level in levels if level in (OTHER_LABEL, NA_LABEL)]
    return named + unnamed + tail

# Metadata columns the structure figures colour by, in figure order.
DEFAULT_COLOR_DIMENSIONS = (
    "country_name",
    "biological_status",
    "evolution_classified",
    "dup_group_size",
    "depth_tier",
)

# Categorical palette: tab20 is colour-blind safer than a raw rainbow, and these
# levels stay distinguishable at the 25-point marker size used for the scatter.
_CATEGORY_PALETTE = (
    "#4c72b0", "#c44e52", "#55a868", "#8172b3", "#ccb974", "#64b5cd",
    "#937860", "#8c8c8c", "#da8bc3", "#b47cc7", "#8c564b", "#bcbd22",
)


def _sample_column(df: pd.DataFrame, label: str) -> str:
    for candidate in ("Sample", "IID", "#IID", "sample"):
        if candidate in df.columns:
            return candidate
    raise ValueError(f"{label}: no sample identifier column in {list(df.columns)[:8]}")


def load_cohort_pca(
    eigenvec_path: str | Path,
    eigenval_path: str | Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load a PLINK2 ``.eigenvec``/``.eigenval`` pair.

    The eigenvector table is normalised to a single ``Sample`` column so it can
    join against the cohort metadata table.
    """
    pcs = load_plink2_eigenvec(str(eigenvec_path))
    sample_col = _sample_column(pcs, str(eigenvec_path))
    if sample_col != "Sample":
        pcs = pcs.rename(columns={sample_col: "Sample"})
    pcs = pcs.drop(columns=[column for column in ("FID",) if column in pcs.columns])
    if pcs["Sample"].duplicated().any():
        duplicated = int(pcs["Sample"].duplicated().sum())
        raise ValueError(f"{eigenvec_path}: {duplicated} duplicated sample IDs")
    eigen = load_plink2_eigenval(str(eigenval_path))
    return pcs.reset_index(drop=True), eigen


def _tier_depth(values: pd.Series, edges: tuple[float, ...] = (2.0, 3.0, 5.0, 10.0)) -> pd.Series:
    """Bucket genome mean depth into fixed tiers so colour levels stay meaningful."""
    numeric = pd.to_numeric(values, errors="coerce")
    labels = []
    for value in numeric:
        if pd.isna(value):
            labels.append(NA_LABEL)
            continue
        label = f"<{edges[0]:g}x"
        for index, edge in enumerate(edges):
            upper = edges[index + 1] if index + 1 < len(edges) else None
            if value >= edge and (upper is None or value < upper):
                label = f"{edge:g}-{upper:g}x" if upper is not None else f">={edge:g}x"
                break
        labels.append(label)
    return pd.Series(labels, index=values.index, dtype="object")


def _dup_group_tier(values: pd.Series) -> pd.Series:
    """Collapse combine-group size into singleton / pair / larger."""
    numeric = pd.to_numeric(values, errors="coerce")

    def label(value: float) -> str:
        if pd.isna(value):
            return NA_LABEL
        size = int(value)
        if size <= 1:
            return "singleton"
        if size == 2:
            return "pair"
        return "3+ (family)"

    return numeric.map(label).astype("object")


def attach_cohort_meta(
    pcs: pd.DataFrame,
    meta_path: str | Path,
    *,
    dimensions: tuple[str, ...] = DEFAULT_COLOR_DIMENSIONS,
    in_structure_only: bool = True,
) -> pd.DataFrame:
    """Join metadata columns onto the PCA scores by sample name.

    ``dup_group_size`` and ``genome_mean`` are turned into categorical tiers so
    they can colour a scatter; the raw numbers stay in the output table.
    """
    meta = load_df_from_tsv(meta_path)
    sample_col = _sample_column(meta, str(meta_path))
    if sample_col != "Sample":
        meta = meta.rename(columns={sample_col: "Sample"})
    meta = meta.drop_duplicates("Sample")

    keep = ["Sample"] + [column for column in dimensions if column in meta.columns]
    # Raw numeric columns needed to derive the categorical tiers, plus the audit
    # columns that let a cluster be traced back to a passport fact.
    keep += [
        column
        for column in (
            "in_structure",
            "combine_final_name",
            "germplasm_name_cn",
            "genome_mean",
            "dup_group_size",
        )
        if column in meta.columns and column not in keep
    ]
    meta = meta[keep]

    merged = pcs.merge(meta, on="Sample", how="left")
    if in_structure_only and "in_structure" in merged.columns:
        flag = merged["in_structure"].astype(str).str.lower().isin({"true", "1", "yes"})
        dropped = int((~flag).sum())
        if dropped:
            print(f"[Info] {dropped} sample(s) fail depth/BAM QC; excluded from the panels")
        merged = merged.loc[flag].reset_index(drop=True)

    if "dup_group_size" in merged.columns:
        merged["dup_group_size_tier"] = _dup_group_tier(merged["dup_group_size"])
        if "dup_group_size" in dimensions:
            dimensions = tuple(
                "dup_group_size_tier" if column == "dup_group_size" else column
                for column in dimensions
            )
    if "genome_mean" in merged.columns:
        merged["depth_tier"] = _tier_depth(merged["genome_mean"])

    for column in dimensions:
        if column in merged.columns:
            merged[column] = merged[column].astype("object").where(
                merged[column].notna(), NA_LABEL
            )
            blank = merged[column].astype(str).str.strip().eq("")
            merged.loc[blank, column] = NA_LABEL
    return merged


def cap_categories(series: pd.Series, max_categories: int) -> tuple[pd.Series, list[str]]:
    """Keep the largest ``max_categories`` levels, fold the remainder into ``Other``."""
    counts = series.astype(str).value_counts()
    if len(counts) <= max_categories:
        return series.astype(str), list(counts.index)
    kept = list(counts.index[:max_categories])
    capped = series.astype(str).where(series.astype(str).isin(kept), OTHER_LABEL)
    return capped, kept + [OTHER_LABEL]


def resolve_max_categories(
    max_categories: int | dict[str, int], dimension: str, default: int = 8
) -> int:
    """Per-dimension cap, falling back to ``default``.

    ``evolution_classified`` needs its own, much larger cap: it carries ~37 curated
    classes that are each biologically meaningful (seven landrace regions, the
    domesticated non-bread wheats, the D-donor lineage, the minor hexaploid types),
    and folding 29 of them into "Other" hides exactly the distinction the panel
    exists to show. The palette already names every class, so no colour repeats.
    """
    if isinstance(max_categories, dict):
        return int(max_categories.get(dimension, default))
    return int(max_categories)


def _palette(
    levels: list[str],
    dimension: str | None = None,
    overrides: dict[str, str] | None = None,
) -> dict[str, str]:
    """Colour map for one PCA panel.

    ``biological_status`` uses the diverging red-to-blue gradient from
    :mod:`genetics.genomics.population.palettes`, the same one the composite strips
    use, so a sample keeps its colour between the PCA panel and the composite figure.
    The gradient encodes domestication intensity and must not be handed out
    positionally: a rare class would otherwise take the deep-blue "improved cultivar"
    colour. ``evolution_classified`` uses its named table for the same reason and so
    that cultivars stay blue and wild relatives stay brown across figures. Every other
    dimension stays on the categorical palette.

    ``overrides`` pins specific levels, which matters when the same dimension is
    drawn on several sub-genomes: the categorical palette is handed out in level
    order, and level order follows level counts, so a project with a different rank
    in A and D would otherwise change colour between the two figures. A level that
    is not pinned keeps its default colour.
    """
    colors = {}
    index = 0
    # Named-palette dimensions need a fallback that cannot collide with a named
    # colour: an evolution class curated after this table was written must not be
    # drawn in the same blue as "Cultivar (CL)".
    named = EVOLUTION_COLORS if dimension == "evolution_classified" else None
    spare = [
        c for c in EVOLUTION_FALLBACK if named is None or c not in named.values()
    ] if dimension == "evolution_classified" else []
    spare_index = 0
    for level in levels:
        # The status table wins for that dimension, including its own "Other"
        # midpoint grey and its pale "No data": the composite draws those exact
        # values, and a different grey here would break the cross-figure match.
        status = status_color(level) if dimension == "biological_status" else None
        evolution = evolution_color(level) if dimension == "evolution_classified" else None
        if status is not None:
            colors[level] = status
        elif evolution is not None:
            colors[level] = evolution
        elif level == OTHER_LABEL:
            colors[level] = "#d9d9d9"
        elif level == NA_LABEL:
            colors[level] = "#bdbdbd"
        elif spare:
            colors[level] = spare[spare_index % len(spare)]
            spare_index += 1
        else:
            colors[level] = _CATEGORY_PALETTE[index % len(_CATEGORY_PALETTE)]
            index += 1
    if overrides:
        colors = {level: overrides.get(level, colors[level]) for level in levels}
    return colors


def plot_cohort_pca(
    pcs: pd.DataFrame,
    eigen: pd.DataFrame,
    prefix: str,
    *,
    dimensions: tuple[str, ...] = DEFAULT_COLOR_DIMENSIONS,
    x_pc: str = "PC1",
    y_pc: str = "PC2",
    max_categories: int | dict[str, int] = 8,
    point_size: float = 22.0,
    point_alpha: float = 0.65,
    palettes: dict[str, dict[str, str]] | None = None,
) -> list[Path]:
    """Write one PC1/PC2 scatter per metadata dimension plus a scree bar.

    ``palettes`` maps a dimension to a ``{level: colour}`` table that pins the
    colours of that panel; unpinned levels keep the default palette. Use it when
    the same dimension is drawn for several sub-genomes and a level must keep one
    colour across them.

    ``max_categories`` is either one cap for every dimension or a
    ``{dimension: cap}`` table. Pass a table to let a dimension keep all its
    levels while the others stay legible.
    """
    if x_pc not in pcs.columns or y_pc not in pcs.columns:
        raise ValueError(f"{prefix}: PCA table lacks {x_pc}/{y_pc}")

    ratios = dict(zip(eigen["PC"], eigen["ExplainedVarianceRatio"], strict=False))
    x_label = f"{x_pc} ({100 * ratios.get(x_pc, float('nan')):.1f}%)"
    y_label = f"{y_pc} ({100 * ratios.get(y_pc, float('nan')):.1f}%)"

    written: list[Path] = []
    for dimension in dimensions:
        if dimension not in pcs.columns:
            print(f"[Warning] {dimension}: not in the PCA table, skipping panel")
            continue
        cap = resolve_max_categories(max_categories, dimension)
        # "unsure (no <study>)" and "unsure <type>" all mean the same unknown; they
        # collapse onto one level so the legend does not list entries that cannot be
        # told apart. The colour lookup normalises too, but the label has to be
        # canonical before the cap is applied or the variants survive as levels.
        if dimension == "evolution_classified":
            pcs = pcs.assign(
                **{dimension: pcs[dimension].map(normalize_evolution_level)}
            )
        capped, levels = cap_categories(pcs[dimension], cap)
        if dimension == "evolution_classified":
            # Legend order follows the evolution axis, not level counts.
            levels = order_evolution_levels(levels)
        frame = pcs.assign(**{dimension: capped})
        filename = Path(f"{prefix}.pca.{dimension}.png")
        plot_scatter_with_thresholds(
            data=frame,
            x_col=x_pc,
            y_col=y_pc,
            title=f"WAP population structure by {dimension.replace('_', ' ')}",
            filename=str(filename),
            xlabel=x_label,
            ylabel=y_label,
            group_col=dimension,
            hue_palette=_palette(
                levels,
                dimension,
                overrides=palettes.get(dimension) if palettes else None,
            ),
            hue_order=levels,
            s=point_size,
            alpha=point_alpha,
            id_col="Sample",
            # A legend of 30+ entries in one column is taller than the plot, so it
            # is laid out in as many columns as keep the row count near ten.
            legend_ncol=max(1, -(-len(levels) // 10)),
        )
        written.append(filename)

    scree = Path(f"{prefix}.pca.variance.png")
    plot_bar_chart(
        names=eigen["PC"].tolist(),
        values=eigen["ExplainedVarianceRatio"].tolist(),
        title="PCA explained variance ratio",
        ylabel="Variance ratio",
        filename=str(scree),
        ylim=(0.0, 1.0),
    )
    written.append(scree)
    return written


def summarize_cohort_pca(
    pcs: pd.DataFrame,
    eigen: pd.DataFrame,
    prefix: str,
    *,
    dimensions: tuple[str, ...] = DEFAULT_COLOR_DIMENSIONS,
    x_pc: str = "PC1",
    y_pc: str = "PC2",
) -> dict[str, Path]:
    """Write the PC variance table, the scores table and per-dimension summaries."""
    paths = {
        "scores": Path(f"{prefix}.pca.scores.tsv"),
        "variance": Path(f"{prefix}.pca.variance.tsv"),
        "summary": Path(f"{prefix}.pca.group_summary.tsv"),
    }
    save_df_to_tsv(pcs, paths["scores"])
    save_df_to_tsv(eigen, paths["variance"])

    rows: list[dict] = []
    for dimension in dimensions:
        if dimension not in pcs.columns:
            continue
        for level, group in pcs.groupby(dimension, dropna=False):
            rows.append(
                {
                    "dimension": dimension,
                    "level": str(level),
                    "n": int(len(group)),
                    "pc1_mean": float(np.nanmean(group[x_pc])),
                    "pc1_sd": float(np.nanstd(group[x_pc])),
                    "pc2_mean": float(np.nanmean(group[y_pc])),
                    "pc2_sd": float(np.nanstd(group[y_pc])),
                }
            )
    summary = pd.DataFrame(rows)
    save_df_to_tsv(summary, paths["summary"])
    return paths


def run_cohort_pca_panels(
    eigenvec_path: str | Path,
    eigenval_path: str | Path,
    meta_path: str | Path,
    prefix: str,
    *,
    dimensions: tuple[str, ...] = DEFAULT_COLOR_DIMENSIONS,
    max_categories: int | dict[str, int] = 8,
    in_structure_only: bool = True,
) -> dict[str, Path]:
    """End-to-end: load PCA, join metadata, write tables and one panel per dimension."""
    pcs, eigen = load_cohort_pca(eigenvec_path, eigenval_path)
    joined = attach_cohort_meta(
        pcs, meta_path, dimensions=dimensions, in_structure_only=in_structure_only
    )
    print(f"PCA table: {len(joined)} samples x {sum(c.startswith('PC') for c in joined.columns)} PCs")
    print(f"  PC1 {100 * eigen['ExplainedVarianceRatio'].iloc[0]:.2f}%"
          f" | PC2 {100 * eigen['ExplainedVarianceRatio'].iloc[1]:.2f}%")

    paths = summarize_cohort_pca(joined, eigen, prefix, dimensions=dimensions)
    for panel in plot_cohort_pca(joined, eigen, prefix, dimensions=dimensions,
                                 max_categories=max_categories):
        paths[panel.stem] = panel
    return paths
