"""Composite figure: ancestry bars, dendrogram and annotation strips in one panel.

This is the layout used by Sansaloni et al. 2020 (Nat Commun 11:4572, Fig 1b):
ancestry proportions stacked on top, a dendrogram hanging below it, and
categorical annotation strips underneath, all on one shared leaf ordering. It
lets a reader see at once whether an ancestry block coincides with a tree clade
and with a passport category.

Three details make the panel honest rather than decorative:

* **One ordering for everything.** The leaf order comes from the tree's traversal
  order, and the admixture bars and strips are reindexed to it. Any other choice
  (e.g. sorting by dominant component) would draw blocks that the tree does not
  actually support.
* **Every categorical level is labelled or explicitly folded into "Other".**
  Country has 103 levels and location 207, most with one or two samples. Levels
  below ``min_level_count`` are folded, and the number folded is printed, so a
  thin strip is never mistaken for evidence.
* **Missing annotations are drawn as their own grey track segment** rather than
  left blank, because ~57% of this cohort has no MCPD biological status and a
  blank gap reads as "no data row" instead of "no data value".
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import re

from infra.utils.io import load_df_from_tsv, save_df_to_tsv
from .palettes import (
    EVOLUTION_COLORS,
    EVOLUTION_FALLBACK,
    POPULATION_COLORS,
    POPULATION_FALLBACK,
    STATUS_COLORS,
    evolution_rank,
    normalize_evolution_level,
    population_rank,
)
from .tree import Node, leaf_names, parse_newick
from .tree_plot import COMPONENT_COLORS

NA_COLOR = "#d9d9d9"
OTHER_COLOR = "#b0b0b0"
COUNTRY_COLORS = (
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
    "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5",
)


BRANCH_SCALE_MODES = ("length", "sqrt", "rank", "align")
# Save resolution. Needed to convert a stroke width in points into the pixels it
# actually occupies, which is what decides whether branches overlap.
SAVE_DPI = 300
# Whether the horizontal bar at the root depth is drawn. "always" is the plain
# rectangular dendrogram; "auto" omits it only for a binary root whose children
# are one tip and the rest of the tree, where the bar carries no split.
ROOT_CONNECTOR_MODES = ("always", "auto")

BRANCH_SCALE_AXIS_LABELS = {
    "length": "Distance from root (branch length)",
    "sqrt": "Distance from root (sqrt scale)",
    "rank": "Clade depth (node rank)",
    "align": "Clade depth (tips aligned)",
}


def rectangular_layout(root: Node, *, branch_scale: str = "length"):
    """Assign each leaf an x slot and each node a depth, for a rectangular tree.

    Leaves are numbered 0..n-1 in traversal order; an internal node sits at the
    mean x of its children. ``branch_scale`` decides what the depth axis measures:

    ``length``
        Cumulative branch length from the root, normalised so the deepest tip
        reaches 1.0. Every branch is drawn proportional to its evolutionary
        distance, which is what iTOL shows for the same newick.
    ``sqrt``
        Square root of the cumulative length under the same normalisation. This is
        a monotone transform of the depth axis, in the sense a log axis is: the
        ordering of nodes is unchanged, but the 20-300x span between the shallowest
        and the deepest tip is compressed so short internal branches stay visible
        instead of collapsing into a comb.
    ``rank``
        Node rank, i.e. the number of edges from the root, normalised by the
        maximum rank. Every edge spans the same depth regardless of the data,
        which is the "all branches look equal" picture.

    ``align``
        Tips forced to depth 1.0 while internal nodes keep cumulative length. This
        aligns every tip on one edge, but on an unbalanced tree each terminal edge
        must then run from its own parent all the way to that edge: at 5,270 tips
        that draws one full-height vertical line per tip and the panel reads as a
        barcode. It is kept for small, balanced trees only; ``rank`` is the mode to
        use for a large cladogram.

    A tree whose branch lengths are absent or all zero falls back to ``rank`` with
    a printed warning, because a length axis would divide by zero.
    """
    if branch_scale not in BRANCH_SCALE_MODES:
        raise ValueError(
            f"branch_scale must be one of {BRANCH_SCALE_MODES}, got {branch_scale!r}"
        )

    leaves = leaf_names(root)
    x: dict[int, float] = {}
    order: dict[str, int] = {name: i for i, name in enumerate(leaves)}
    leaf_nodes: dict[str, Node] = {}
    distance: dict[int, float] = {}
    rank: dict[int, int] = {}

    def walk(node: Node, dist: float, level: int) -> float:
        distance[id(node)] = dist
        rank[id(node)] = level
        if node.is_leaf:
            x[id(node)] = float(order[node.name])
            leaf_nodes[node.name] = node
            return x[id(node)]
        children_x = [
            walk(child, dist + (child.length or 0.0), level + 1)
            for child in node.children
        ]
        x[id(node)] = float(np.mean(children_x))
        return x[id(node)]

    walk(root, 0.0, 0)

    span = max(distance.values()) if distance else 0.0
    if branch_scale == "align" and span > 0.0:
        # Cladogram with aligned tips, but internal depths still follow cumulative
        # branch length. Using node rank for the internals instead squeezes the whole
        # branching structure into the top few percent -- on the 5,270-tip D tree only
        # 63 distinct ranks exist, so nearly every internal node sits at rank 1-5 --
        # and each of the 5,270 terminal branches then spans almost the full panel,
        # which renders as a solid dark curtain. Length-based internals keep the
        # structure spread out and leave short terminal stubs, which is the point of
        # the aligned-tips view.
        depth = {key: value / span for key, value in distance.items()}
        for name in order:
            depth[id(leaf_nodes[name])] = 1.0
        return x, depth, leaves

    if branch_scale == "rank" or span <= 0.0:
        if branch_scale != "rank":
            print(
                "[warn] tree carries no usable branch lengths "
                f"(total depth {span:g}); falling back to node rank"
            )
        max_rank = max(rank.values()) if rank else 0
        depth = {
            key: (value / max_rank if max_rank else 0.0) for key, value in rank.items()
        }
        return x, depth, leaves

    if branch_scale == "sqrt":
        depth = {key: float(np.sqrt(value / span)) for key, value in distance.items()}
    else:
        depth = {key: value / span for key, value in distance.items()}
    return x, depth, leaves


def _cap_levels(
    series: pd.Series,
    max_levels: int,
    min_count: int,
    *,
    fold_non_ascii: bool = True,
) -> tuple[pd.Series, dict]:
    """Keep the largest levels, fold rare ones into Other, keep missing as NA.

    Levels containing non-ASCII characters are folded too when ``fold_non_ascii``
    is set: the figure fonts carry no CJK glyphs (no CJK font is installed), so a
    Chinese province name would be drawn as empty boxes. Folding keeps the strip
    truthful instead of printing tofu; the count is reported so the loss is
    visible in the levels table rather than silent.
    """
    values = series.astype("object")
    present = values[values.notna()].astype(str)

    non_ascii_levels: set[str] = set()
    if fold_non_ascii:
        non_ascii_levels = {
            level for level in present.unique()
            if any(ord(char) > 127 for char in level)
        }

    countable = present[~present.isin(non_ascii_levels)]
    counts = countable.value_counts()

    keep = [level for level, count in counts.items() if count >= min_count]
    if len(keep) > max_levels:
        keep = list(counts.index[:max_levels])

    capped = values.where(values.isna(), values.astype(str))
    capped = capped.where(capped.isna() | capped.isin(keep), "Other")
    info = {
        "n_levels_total": int(len(present.unique())),
        "n_levels_kept": int(len(set(capped.dropna()) & set(keep))),
        "n_folded": int((capped == "Other").sum()),
        "n_missing": int(capped.isna().sum()),
        "n_non_ascii_levels": int(len(non_ascii_levels)),
        "n_non_ascii_samples": int(present.isin(non_ascii_levels).sum()),
    }
    return capped, info


def _strip_colors(
    levels: list[str], palette, *, fallback: tuple[str, ...] | None = None
) -> dict[str, str]:
    """Assign a colour to every level of one annotation strip.

    ``palette`` may be a sequence (colours handed out in order) or a mapping
    (looked up by level name). A mapping is required where the colour carries
    meaning — the biological-status gradient — because positional assignment would
    let a rare class take the "most domesticated" blue.

    ``fallback`` colours a level that the mapping does not name. Without it such a
    level gets grey, which for taxonomy would make a newly curated subspecies look
    like missing data.
    """
    colors: dict[str, str] = {}
    if isinstance(palette, dict):
        spare = [c for c in (fallback or ()) if c not in palette.values()]
        spare_index = 0
        for level in levels:
            if level in palette:
                colors[level] = palette[level]
            elif level == "Other":
                colors[level] = OTHER_COLOR
            elif level == "No data":
                colors[level] = NA_COLOR
            elif spare:
                colors[level] = spare[spare_index % len(spare)]
                spare_index += 1
            else:
                colors[level] = "#bdbdbd"
        return colors

    index = 0
    for level in levels:
        if level == "Other":
            colors[level] = OTHER_COLOR
        elif level == "No data":
            colors[level] = NA_COLOR
        else:
            colors[level] = palette[index % len(palette)]
            index += 1
    return colors


DEFAULT_ANNOTATION_FIELDS = (
    "biological_status",
    "area_coarse",
    "evolution_classified",
    # Which sequencing project the accession came from. On a mixed cohort (v3 4DTv
    # trees) this is the one row that says the tips are not a single population.
    "population",
)

# Bootstrap support is encoded as branch colour rather than a printed number: on a
# 5,000-tip panel an internal node is a few pixels tall, so labels overlap into an
# unreadable block. Three classes match the thresholds the tree figures already
# quote (>=95%, >=70%, below).
SUPPORT_KEYS = ("high", "mid", "low", "unknown")
SUPPORT_COLORS = {
    "high": "#1b7837",
    "mid": "#f0a830",
    "low": "#b2182b",
    "unknown": "#9e9e9e",
}

# The legend must name the statistic the tree actually carries. The NJ panels use
# block-bootstrap frequencies, FastTree writes SH-like local support (an aLRT-style
# test), and IQ-TREE writes UFBoot. Calling all of them "Bootstrap" would tell a
# reader the numbers are comparable when they are not.
SUPPORT_KIND_LABELS = {
    "bootstrap": "Bootstrap",
    "sh-like": "SH-like support",
    "ufboot": "UFBoot",
}


def support_labels(kind: str = "bootstrap") -> dict[str, str]:
    """Legend labels for the three support classes, naming the actual statistic."""

    name = SUPPORT_KIND_LABELS.get(kind, kind)
    return {
        "high": f"{name} >= 95%",
        "mid": f"{name} 70-95%",
        "low": f"{name} < 70%",
        "unknown": "No support value",
    }


SUPPORT_LABELS = support_labels()


def support_class(label: str | None) -> str:
    """Bucket an internal newick label into a support class.

    Two writers are in use and they do not agree on scale: ``bootstrap_support``
    writes a percentage (``97``), while FastTree writes a 0-1 fraction (``0.992``).
    Both are normalised here, because reading ``0.992`` as a percentage would put
    every well-supported FastTree branch in the "below 70%" class.

    An empty internal label is ``bootstrap_support``'s way of writing "below the
    cut it was told to print". A non-numeric label means the tree carries some
    other annotation, which is reported as ``unknown`` rather than guessed.
    """

    text = (label or "").strip()
    if not text:
        return "low"
    try:
        value = float(text)
    except ValueError:
        return "unknown"
    # FastTree/SH-like support is a fraction; NJ block bootstrap is a percentage.
    if value <= 1.0:
        value *= 100.0
    if value >= 95.0:
        return "high"
    if value >= 70.0:
        return "mid"
    return "low"

# Low-saturation coarse-area palette, shared with the map land fill so a strip
# colour and its land tint always correspond. Kept muted so the saturated ancestry
# pies remain the visual focus and no area can be mistaken for a component.
AREA_COARSE_COLORS = {
    "West Asia": "#d6c3a5",
    "South & Central Asia": "#c9c99f",
    "East Asia": "#a9c3a5",
    "Europe": "#a7bdd2",
    "Africa": "#d3b1aa",
    "Americas": "#a5c4c0",
    "Oceania": "#c9c3b6",
}

# Taxonomy: one colour per taxon, named rather than positional because the panel is
# 97.5% bread wheat and the row exists to make the exceptions findable. Bread wheat
# takes the quiet neutral so the rare subspecies are the ones that catch the eye.
TAXONOMY_COLORS = {
    "Triticum aestivum subsp. aestivum": "#c2b8a3",
    "Triticum turgidum subsp. durum": "#b5793a",
    "Triticum aestivum subsp. sphaerococcum": "#7b5aa6",
    "Triticum fungicidum": "#2f7f7f",
    "No data": NA_COLOR,
}

# Fallback order for any taxon not named above, so a newly curated subspecies still
# gets a stable, distinct colour instead of colliding with an existing one.
TAXONOMY_FALLBACK = (
    "#8c6d31", "#4e79a7", "#9c755f", "#59a14f", "#af7aa1", "#76b7b2",
)

# Evolution classes are capped much less aggressively than country: the strip is
# the biological content of the panel, so folding "Durum" or "Domesticated emmer"
# into Other would remove the comparison the row exists to show. The cut is a
# count (>= 20 accessions) rather than a fixed number of levels, so every class
# that is actually present at scale survives.
EVOLUTION_MIN_COUNT = 1
EVOLUTION_MAX_LEVELS = 64

# The coarse tier keeps a positional palette; it is only used when explicitly
# asked for and those levels have no intrinsic order.
AREA_COLORS = (
    "#4c72b0", "#dd8452", "#55a868", "#c44e52", "#8172b3",
    "#937860", "#da8bc3", "#17becf", "#ccb974", "#64b5cd",
    "#b47cc7", "#bcbd22", "#7f7f7f", "#e377c2", "#aec7e8",
)


def build_composite_table(
    eigen_or_q: str | Path,
    clusters: str | Path,
    meta: str | Path,
    tree: str | Path,
    prefix: str,
    *,
    k: int,
    annotation_fields: tuple[str, ...] = DEFAULT_ANNOTATION_FIELDS,
    max_levels: int = 10,
    min_level_count: int = 5,
    area_map: dict[str, str] | None = None,
    area_aliases: dict[str, dict[str, str]] | None = None,
    area_coarse_map: dict[str, str] | None = None,
) -> tuple[pd.DataFrame, dict[str, dict], list[str]]:
    """Assemble the per-tip table in tree order: Q values plus capped annotations.

    ``area_map`` enables the ``area`` annotation: countries are normalised through
    ``area_aliases`` and bucketed into the broad geographic tiers. Both are passed
    in rather than read here so the module stays free of resource paths.
    ``area_coarse_map`` adds the second, six-region tier as ``area_coarse``.
    """
    q = load_df_from_tsv(eigen_or_q)
    q_cols = [c for c in q.columns if str(c).startswith("Q")]
    if not q_cols:
        raise ValueError(f"{eigen_or_q}: no Q columns")

    cluster_frame = load_df_from_tsv(clusters)
    meta_frame = load_df_from_tsv(meta)

    empty_aliases = {"country": {}, "place": {}, "cn_province": {}}
    if area_map is not None:
        from .area import add_area_column

        meta_frame = add_area_column(
            meta_frame, area_map, area_aliases or empty_aliases
        )
    if area_coarse_map is not None:
        from .area import add_area_column

        meta_frame = add_area_column(
            meta_frame,
            area_coarse_map,
            area_aliases or empty_aliases,
            out_col="area_coarse",
        )

    root = parse_newick(Path(tree).read_text(encoding="utf-8"))
    _, _, leaves = rectangular_layout(root)

    frame = pd.DataFrame({"sample": leaves})
    frame = frame.merge(q[["sample"] + q_cols], on="sample", how="left")
    frame = frame.merge(cluster_frame, on="sample", how="left")

    meta_cols = ["sample"] + [c for c in annotation_fields if c in meta_frame.columns]
    frame = frame.merge(meta_frame[meta_cols], on="sample", how="left", suffixes=("", "_meta"))

    info: dict[str, dict] = {}
    for field in annotation_fields:
        if field not in frame.columns:
            continue
        # Broad geography is the point of the area tracks, so they are never
        # capped: folding a real area into "Other" would hide exactly the grouping
        # the row exists to show. Country keeps the cap because it has >100 levels.
        #
        # Population is uncapped for the same reason: it has at most a handful of
        # levels and each one is a distinct provenance, so folding would merge two
        # sequencing projects into one colour.
        #
        # Taxonomy is uncapped for the same reason: 97.5% of this panel is
        # Triticum aestivum subsp. aestivum, so the row exists precisely to make the
        # handful of durum / sphaerococcum / fungicidum accessions findable. Folding
        # them into "Other" would remove the only information the row carries.
        #
        # Evolution class uses its own cut (EVOLUTION_MIN_COUNT / EVOLUTION_MAX_LEVELS)
        # rather than the generic one: it is the biological content of the panel, so
        # the threshold is a sample count that keeps every class present at scale,
        # not the generic level budget sized for passport columns.
        if field in {"area", "area_coarse", "taxonomy", "population"}:
            capped, stats = _cap_levels(
                frame[field], max_levels=64, min_count=1
            )
        elif field == "evolution_classified":
            # Same normalisation as the PCA panels: every "unsure ..." variant is one
            # stated unknown, so the strip and the scatter legend stay in step.
            frame[field] = frame[field].map(normalize_evolution_level)
            capped, stats = _cap_levels(
                frame[field],
                max_levels=EVOLUTION_MAX_LEVELS,
                min_count=EVOLUTION_MIN_COUNT,
            )
        else:
            capped, stats = _cap_levels(
                frame[field], max_levels=max_levels, min_count=min_level_count
            )
        frame[field] = capped.fillna("No data").astype(str)
        info[field] = stats
        if stats["n_folded"] or stats["n_missing"] or stats["n_non_ascii_levels"]:
            print(
                f"  {field}: {stats['n_levels_total']} levels -> "
                f"{stats['n_levels_kept']} shown, {stats['n_folded']} folded to Other, "
                f"{stats['n_missing']} missing"
                + (
                    f", {stats['n_non_ascii_samples']} samples in "
                    f"{stats['n_non_ascii_levels']} non-Latin levels folded "
                    "(no CJK glyphs in the figure fonts)"
                    if stats["n_non_ascii_levels"]
                    else ""
                )
            )

    paths = Path(f"{prefix}.composite.k{k}.tips.tsv")
    save_df_to_tsv(frame, paths)
    print(f"composite tips: {len(frame)} rows x {len(frame.columns)} columns")
    if frame[q_cols].isna().any().any():
        print("[Warning] some tips have no Q row; their bars will be empty")
    return frame, info, q_cols


def plot_composite(
    frame: pd.DataFrame,
    tree: str | Path,
    q_cols: list[str],
    filename: str | Path,
    *,
    k: int,
    annotation_fields: tuple[str, ...] = DEFAULT_ANNOTATION_FIELDS,
    title: str = "WAP population structure",
    figure_size: tuple[float, float] = (26.0, 13.0),
    bar_height: float = 4.0,
    tree_height: float = 4.6,
    tree_aspect: float | None = 0.5,
    strip_height: float = 0.42,
    tree_color: str = "#4d4d4d",
    tree_linewidth: float = 1.4,
    map_layer: dict | None = None,
    font_scale: float = 1.6,
    highlight: dict[str, str] | None = None,
    highlight_label: str = "Highlighted tips",
    branch_scale: str = "length",
    root_connector: str = "always",
    auto_linewidth: bool = True,
    support: str = "auto",
    support_kind: str = "bootstrap",
) -> Path:
    """Draw ancestry bars, dendrogram and annotation strips on one leaf ordering.

    ``font_scale`` multiplies every text size in the panel (title, axis labels,
    tick labels, legend entries). The canvas is 26 in wide and is normally viewed
    downscaled, so the sizes that read well while editing (8-15 pt) are too small
    once the figure is fitted to a page; the default scales them up for that use.
    The legend band grows with the text so entries cannot collide.

    ``map_layer`` optionally adds a pie map **below** the strips, the way
    Sansaloni et al. 2020 pair a sampling map with the structure panel. Expected
    keys: ``table`` (the per-origin ancestry table), ``polygons`` (basemap rings),
    ``extent``, and optionally ``label_top``.

    The map keeps ``aspect="equal"`` so the geography is not distorted, and its
    panel height is derived from ``extent``: the map spans the full panel width and
    the figure grows taller to fit it. ``figure_size[1]`` therefore only applies
    when no map is drawn -- with a map it is a floor, not a target.

    ``highlight`` recolours the branch that ends at each named leaf. Keys are tip
    labels and values are colours. The coloured stretch runs from the leaf up
    through every ancestor whose descendant leaves are all in ``highlight``, so
    the mark stays visible on a tree with thousands of tips. A name that is not
    on the tree is reported and skipped. ``highlight_label`` is that legend
    group's title.

    Fields named in ``annotation_fields`` but absent from ``frame`` are skipped with
    a warning: a strip with no data cannot be drawn, and silently shrinking the
    panel would hide the omission.

    ``support`` controls branch colouring by bootstrap support. ``"auto"`` colours
    only when the tree actually carries support labels on internal nodes, so a raw
    rapidnj tree is drawn in one colour instead of being falsely binned as weak.
    ``True`` forces the binning, ``False`` disables it.

    ``support_kind`` names the statistic in the legend: ``"bootstrap"`` for the NJ
    block bootstrap, ``"sh-like"`` for FastTree, ``"ufboot"`` for IQ-TREE. The three
    are not interchangeable, so the legend must not call them all "Bootstrap".
    """
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from .geo_map import draw_pies_on_axes, draw_polygons_on_axes

    missing_fields = [field for field in annotation_fields if field not in frame.columns]
    if missing_fields:
        print(
            f"[Warning] {filename}: no column for {', '.join(missing_fields)}; "
            "those strip(s) are skipped"
        )
    annotation_fields = tuple(
        field for field in annotation_fields if field in frame.columns
    )

    # Resolve the support mode once, from the tree text: a raw rapidnj newick has
    # no internal labels, and binning it would paint every branch as weak.
    _tree_text = Path(tree).read_text(encoding="utf-8")
    # Both writers are accepted: NJ block bootstrap writes a percentage ("97"),
    # FastTree SH-like support writes a fraction ("0.992").
    _has_support = bool(
        re.search(r"\)\d+(?:\.\d+)?(?=[:,)])", _tree_text)
    )
    draw_support = _has_support if support == "auto" else bool(support)
    if draw_support and not _has_support:
        print(
            f"[Warning] {filename}: support requested but {Path(tree).name} has no "
            "internal labels; every branch would be drawn as unsupported"
        )

    # Layout, top to bottom: ancestry bars, dendrogram, annotation strips, map,
    # then one legend band across the full width. The map sits at the bottom and
    # every legend shares that band, per this project's plotting convention.
    #
    # Panel heights below are **inches**, not weights. Weights were the earlier
    # scheme and they forced the map to be both shorter and narrower than its box:
    # the map keeps `aspect="equal"`, so a height weight that is too small makes
    # Matplotlib shrink the axes in *both* directions to preserve the data aspect,
    # and the map ended up about half the canvas width. Deriving the map height from
    # its extent instead makes it span the full panel width exactly, and the figure
    # grows to fit rather than squeezing the other panels.
    left, right = 0.045, 0.995
    n_tips = len(frame)
    x_positions = np.arange(n_tips)
    gap_in = 0.04
    top_margin_in = 0.55 * font_scale  # room for the ancestry-panel title
    fig_width_in, fig_height_in = figure_size
    panel_width_in = (right - left) * fig_width_in

    # Branch stroke width must follow tip density. One tip occupies
    # ``panel_width_px / n_tips`` pixels, and a stroke wider than that gap makes
    # neighbouring terminal branches overlap: at 5,270 tips the panel gives 1.6 px
    # per tip while a 1.4 pt stroke at 300 dpi is 5.8 px, so the whole
    # terminal-branch region filled to a solid dark block. The requested width is
    # kept for small trees and clamped to 70% of the gap for large ones, which
    # leaves visible white between strokes instead of merging them.
    # ``auto_linewidth=False`` bypasses the clamp and draws ``tree_linewidth`` as
    # given; that is the pre-clamp look, where dense terminal branches merge into a
    # solid band, which some readers prefer because the tree reads as a silhouette.
    panel_width_px = panel_width_in * SAVE_DPI
    px_per_tip = panel_width_px / max(n_tips, 1)
    max_linewidth = px_per_tip * 72.0 / SAVE_DPI * 0.7
    effective_linewidth = (
        min(tree_linewidth, max(max_linewidth, 0.05))
        if auto_linewidth
        else tree_linewidth
    )
    # Antialiasing smears a sub-pixel stroke over the neighbouring pixels, so at this
    # density the white gaps between strokes disappear and the terminal-branch region
    # reads as a solid dark curtain. Turning it off keeps each stroke one pixel wide
    # with visible separation; above ~2.5 px per tip the smooth edges look better.
    dense_tree = px_per_tip < 2.5
    if branch_scale == "align" and px_per_tip < 3.0:
        print(
            f"[warn] align at {px_per_tip:.2f} px per tip draws one full-height "
            "terminal line per tip (a barcode); use branch_scale='rank' instead"
        )
    if effective_linewidth < tree_linewidth * 0.95:
        print(
            f"tree stroke: {tree_linewidth:g} pt clamped to {effective_linewidth:.3g} pt "
            f"({px_per_tip:.2f} px per tip at {SAVE_DPI} dpi)"
        )

    # Tree panel aspect. The dendrogram carries one tip per sample across the full
    # panel width, so its height is what decides whether the clades are readable: at
    # the old 4.6 in on a 26 in canvas (~1:5.4) a 2,000-tip tree collapsed into a
    # solid band. ``tree_aspect`` is the height/width ratio, so the panel scales with
    # the canvas instead of being pinned to one inch value; 0.5 draws it 1:2.
    # ``tree_height`` stays as the fallback for a fixed height (``tree_aspect=None``).
    if tree_aspect is not None:
        tree_height = panel_width_in * float(tree_aspect)

    panel_heights_in = [bar_height, tree_height] + [strip_height] * len(
        annotation_fields
    )
    if map_layer is not None:
        extent = map_layer.get("extent") or (-170.0, 180.0, -58.0, 78.0)
        span_x = abs(float(extent[1]) - float(extent[0])) or 1.0
        span_y = abs(float(extent[3]) - float(extent[2])) or 1.0
        panel_heights_in.append(panel_width_in * span_y / span_x)

    # A legend group can be as tall as the field with the most levels, so the band
    # is sized from that row count rather than a fixed fraction of the figure. Row
    # height follows the text size, otherwise larger fonts overlap vertically.
    legend_rows = len(q_cols)
    for field in annotation_fields:
        legend_rows = max(legend_rows, frame[field].astype(str).nunique() + 2)
    if highlight:
        legend_rows = max(legend_rows, len(highlight) + 2)
    legend_band_in = (
        0.6 + 0.24 * legend_rows * font_scale if (annotation_fields or map_layer) else 0.3
    )

    n_panels = len(panel_heights_in)
    total_height_in = (
        top_margin_in
        + sum(panel_heights_in)
        + gap_in * (n_panels - 1)
        + legend_band_in
    )
    if map_layer is None:
        # Without a map the height is a pure layout choice, so honour the caller.
        total_height_in = max(total_height_in, fig_height_in)

    fig = plt.figure(figsize=(fig_width_in, total_height_in))
    # Position panels top-down in inches, then convert to figure fractions.
    cursor = total_height_in - top_margin_in
    axes = []
    for height in panel_heights_in:
        bottom_in = cursor - height
        axes.append(
            fig.add_axes(
                [
                    left,
                    bottom_in / total_height_in,
                    right - left,
                    height / total_height_in,
                ]
            )
        )
        cursor = bottom_in - gap_in

    ax_bar, ax_tree, *rest = axes
    ax_strips = rest[: len(annotation_fields)]
    ax_map = rest[len(annotation_fields)] if map_layer is not None else None

    if ax_map is not None:
        draw_polygons_on_axes(
            ax_map,
            map_layer["polygons"],
            area_of=map_layer.get("area_of"),
            area_colors=map_layer.get("area_colors"),
        )
        draw_pies_on_axes(
            ax_map,
            map_layer["table"],
            q_cols=q_cols,
            max_radius=map_layer.get("max_radius", 6.0),
            min_radius=map_layer.get("min_radius", 0.6),
            label_top=map_layer.get("label_top", 0),
            alpha=map_layer.get("alpha", 1.0),
        )
        extent = map_layer.get("extent")
        if extent is not None:
            ax_map.set_xlim(extent[0], extent[1])
            ax_map.set_ylim(extent[2], extent[3])
        ax_map.set_aspect("equal")
        ax_map.set_xticks([])
        ax_map.set_yticks([])
        for spine in ax_map.spines.values():
            spine.set_visible(False)
        # No title and no legend on the map: the box is sized to the extent, so a
        # title would sit in the 0.04 in gap and collide with the strip above, and
        # the component/area legends already live in the shared band below.

    # --- ancestry bars -----------------------------------------------------
    values = frame[q_cols].fillna(0.0).to_numpy(dtype=float)
    bottom = np.zeros(n_tips)
    for index, col in enumerate(q_cols):
        ax_bar.bar(
            x_positions,
            values[:, index],
            bottom=bottom,
            width=1.0,
            color=COMPONENT_COLORS[index % len(COMPONENT_COLORS)],
            linewidth=0,
        )
        bottom += values[:, index]
    ax_bar.set_ylim(0, 1.0)
    ax_bar.set_xlim(-0.5, n_tips - 0.5)
    ax_bar.set_ylabel(f"Ancestry proportion (K={k})", fontsize=12 * font_scale)
    ax_bar.set_xticks([])
    ax_bar.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax_bar.tick_params(labelsize=9 * font_scale)
    # No legend here: the components are listed once, in the band under the figure.
    ax_bar.set_title(title, fontsize=15 * font_scale, pad=10 * font_scale)

    # --- dendrogram --------------------------------------------------------
    root = parse_newick(Path(tree).read_text(encoding="utf-8"))
    x_of, depth_of, leaves = rectangular_layout(root, branch_scale=branch_scale)
    if len(leaves) != n_tips:
        raise ValueError(f"{tree}: {len(leaves)} tips but {n_tips} rows in the table")
    # Record the axis actually used: a figure whose dendrogram is topological
    # looks plausible but carries no distance information, so it must be stated.
    spans = [abs(depth_of[id(child)] - depth_of[id(node)]) for node in _walk(root) for child in node.children]
    distinct = len({round(span, 9) for span in spans})
    print(
        f"dendrogram depth axis: {branch_scale} "
        f"({distinct} distinct branch spans over {len(spans)} edges)"
    )

    segments = []
    # A binary root whose two children are one tip and the rest of the tree turns
    # the root connector into a bar along the top edge with nothing split beneath
    # it: the tree already hangs from the other child. With
    # ``root_connector="auto"`` that bar is omitted only in exactly that case. A
    # star root (all children are tips) and a multifurcating root (one tip but two
    # or more subtrees) keep the bar, because there it is the only link between
    # the remaining children. Only the bar is dropped; the children's own branches
    # are still drawn, so the leaves keep their positions and the lone tip's
    # terminal branch is unaffected.
    if root_connector not in ROOT_CONNECTOR_MODES:
        raise ValueError(
            f"root_connector must be one of {ROOT_CONNECTOR_MODES}, "
            f"got {root_connector!r}"
        )
    hide_root_connector = (
        root_connector == "auto"
        and len(root.children) == 2
        and sum(child.is_leaf for child in root.children) == 1
    )
    if hide_root_connector:
        print("root connector: omitted (binary root: one tip and one subtree)")
    # Bootstrap support is carried as the internal label of the child node. A
    # 5,000-tip panel has no room to print a number per node (each node is a few
    # pixels tall), so support is encoded as branch colour instead: the vertical
    # drop of each child's branch takes the class of that child's support.
    support_segments: dict[str, list] = {key: [] for key in SUPPORT_KEYS}
    for node in _walk(root):
        if node.is_leaf:
            continue
        node_d = depth_of[id(node)]
        child_xs = [x_of[id(child)] for child in node.children]
        child_ds = [depth_of[id(child)] for child in node.children]
        # Horizontal connector at the parent depth, spanning the children. It
        # belongs to the parent node, so it takes the parent's class.
        if not (hide_root_connector and node is root):
            segments.append([(min(child_xs), node_d), (max(child_xs), node_d)])
        for child_x, child_d, child in zip(child_xs, child_ds, node.children):
            if draw_support and not child.is_leaf:
                key = support_class(child.name)
                support_segments[key].append([(child_x, node_d), (child_x, child_d)])
            else:
                segments.append([(child_x, node_d), (child_x, child_d)])
    from matplotlib.collections import LineCollection

    ax_tree.add_collection(
        LineCollection(
            segments, colors=tree_color, linewidths=effective_linewidth,
            capstyle="butt", antialiaseds=not dense_tree,
        )
    )
    if draw_support:
        for key, drawing in support_segments.items():
            if not drawing:
                continue
            ax_tree.add_collection(
                LineCollection(
                    drawing,
                    colors=SUPPORT_COLORS[key],
                    linewidths=max(effective_linewidth * 1.6, 0.4),
                    capstyle="butt", antialiaseds=not dense_tree,
                )
            )
    highlight_handles: list = []
    if highlight:
        # A node is "pure" when every leaf under it is one of the named tips.
        # Colouring that whole path, not only the last rank, is what stays
        # visible: on this cohort one rank is about 2% of the tree panel.
        highlight_names = set(highlight)
        pure: dict[int, str] = {}

        def _mark_pure(node: Node) -> tuple[set[str], int]:
            if node.is_leaf:
                if node.name in highlight:
                    pure[id(node)] = highlight[node.name]
                    return {node.name}, 1
                return set(), 1
            names: set[str] = set()
            total = 0
            for child in node.children:
                child_names, child_total = _mark_pure(child)
                names |= child_names
                total += child_total
            # Every leaf under this node is named, not merely "it contains
            # some named leaves". Otherwise the path back to the root is
            # coloured too, because those names are always a subset.
            if names and len(names) == total and names <= highlight_names:
                pure[id(node)] = next(
                    highlight[name] for name in highlight if name in names
                )
            return names, total

        _mark_pure(root)
        present = set()

        def _collect_leaves(node: Node) -> None:
            if node.is_leaf:
                if node.name in highlight:
                    present.add(node.name)
                return
            for child in node.children:
                _collect_leaves(child)

        _collect_leaves(root)
        missing = [name for name in highlight if name not in present]
        colour_segments: dict[str, list] = {}
        for node in _walk(root):
            has_pure_child = any(id(child) in pure for child in node.children)
            if node.is_leaf or (id(node) not in pure and not has_pure_child):
                continue
            node_d = depth_of[id(node)]
            child_xs = [x_of[id(child)] for child in node.children]
            if id(node) in pure and all(id(child) in pure for child in node.children):
                colour_segments.setdefault(pure[id(node)], []).append(
                    [(min(child_xs), node_d), (max(child_xs), node_d)]
                )
            for child, child_x in zip(node.children, child_xs):
                if id(child) not in pure:
                    continue
                colour_segments.setdefault(pure[id(child)], []).append(
                    [(child_x, node_d), (child_x, depth_of[id(child)])]
                )
        # Thick enough that the stroke is still a few pixels after the 26 in
        # panel is fitted to a page. The grey tree underneath is about 1.4 pt.
        highlight_lw = max(effective_linewidth * 3.5, 5.0)
        for colour, coloured in colour_segments.items():
            ax_tree.add_collection(
                LineCollection(
                    coloured,
                    colors=colour,
                    linewidths=highlight_lw,
                    capstyle="round",
                    joinstyle="round",
                    zorder=4,
                )
            )
        if len(colour_segments) == 1:
            colour = next(iter(colour_segments))
            highlight_handles = [
                plt.Line2D(
                    [], [], color=colour, linewidth=highlight_lw,
                    solid_capstyle="round", label=f"{len(present)} tips",
                )
            ]
        else:
            highlight_handles = [
                plt.Line2D(
                    [], [], color=highlight[name], linewidth=highlight_lw,
                    solid_capstyle="round", label=name,
                )
                for name in highlight
                if name in present
            ]
        print(f"highlight tips: {len(present)} drawn, missing {missing}")
    ax_tree.set_ylim(0.0, 1.05)
    ax_tree.set_xlim(-0.5, n_tips - 0.5)
    ax_tree.invert_yaxis()
    ax_tree.set_ylabel(
        BRANCH_SCALE_AXIS_LABELS[branch_scale], fontsize=11 * font_scale
    )
    # The depth axis is normalised so the deepest tip is 1.0. On a length axis that
    # hides the actual scale, so the tick labels are converted back to the tree's
    # own units: without them a reader cannot tell a 0.15 substitution/site tree
    # from a 0.0015 one, which is exactly the comparison these figures invite.
    depth_span = None
    if branch_scale == "length":
        cumulative: dict[int, float] = {}

        def _cumulative(node: Node, dist: float) -> None:
            cumulative[id(node)] = dist
            for child in node.children:
                _cumulative(child, dist + abs(child.length or 0.0))

        _cumulative(root, 0.0)
        depth_span = max(cumulative.values()) if cumulative else None
    if depth_span and depth_span > 0:
        ticks = [0.0, 0.5, 1.0]
        ax_tree.set_yticks(ticks)
        ax_tree.set_yticklabels(
            [f"{tick * depth_span:.4g}" for tick in ticks],
            fontsize=9 * font_scale,
        )
        ax_tree.tick_params(axis="y", length=0)
    else:
        ax_tree.set_yticks([])
    for spine in ("top", "right", "bottom"):
        ax_tree.spines[spine].set_visible(False)

    # --- annotation strips -------------------------------------------------
    strip_palettes = {
        "admix_cluster": COMPONENT_COLORS,
        "biological_status": STATUS_COLORS,
        "country_name": COUNTRY_COLORS,
        "location_name": COUNTRY_COLORS,
        "area": AREA_COLORS,
        "area_coarse": AREA_COARSE_COLORS,
        "taxonomy": TAXONOMY_COLORS,
        "evolution_classified": EVOLUTION_COLORS,
        "population": POPULATION_COLORS,
    }
    strip_fallbacks = {
        "taxonomy": TAXONOMY_FALLBACK,
        "evolution_classified": EVOLUTION_FALLBACK,
        "population": POPULATION_FALLBACK,
    }
    strip_labels = {
        "admix_cluster": f"ADMIXTURE K={k}",
        "biological_status": "Biological status",
        "country_name": "Country",
        "location_name": "Location",
        "area": "Area",
        "area_coarse": "Area",
        "taxonomy": "Taxonomy",
        "evolution_classified": "Evolution class",
        "population": "Population",
    }
    strip_legends: list[tuple[str, list]] = []
    for ax, field in zip(ax_strips, annotation_fields):
        levels = list(dict.fromkeys(frame[field].astype(str)))
        if field == "evolution_classified":
            # Follow the evolution axis instead of alphabetical order, so the strip
            # legend reads wild relatives -> landraces -> cultivars like the PCA one.
            ordered = sorted(
                levels,
                key=lambda v: (
                    evolution_rank(v) is None,
                    evolution_rank(v) if evolution_rank(v) is not None else 0,
                    v == "Other",
                    v == "No data",
                    v,
                ),
            )
        elif field == "population":
            # Largest contributing project first, so the legend mirrors the strip.
            ordered = sorted(
                levels,
                key=lambda v: (
                    population_rank(v) is None,
                    population_rank(v) if population_rank(v) is not None else 0,
                    v == "Other",
                    v == "No data",
                    v,
                ),
            )
        else:
            ordered = sorted(levels, key=lambda v: (v == "Other", v == "No data", v))
        colors = _strip_colors(
            ordered,
            strip_palettes.get(field, COUNTRY_COLORS),
            fallback=strip_fallbacks.get(field),
        )
        codes = np.array([ordered.index(v) for v in frame[field].astype(str)])

        # One contiguous rectangle per run instead of n_tips single-width bars.
        start = 0
        for index in range(1, n_tips + 1):
            if index == n_tips or codes[index] != codes[start]:
                ax.add_patch(
                    Rectangle(
                        (start - 0.5, 0.0),
                        index - start,
                        1.0,
                        facecolor=colors[ordered[codes[start]]],
                        linewidth=0,
                    )
                )
                start = index
        ax.set_xlim(-0.5, n_tips - 0.5)
        ax.set_ylim(0, 1)
        ax.set_xticks([])
        ax.set_yticks([0.5])
        ax.set_yticklabels([strip_labels.get(field, field)], fontsize=10 * font_scale)
        ax.tick_params(axis="y", length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)

        shown = [lv for lv in ordered if lv not in {"Other", "No data"}]
        # The taxonomy row is 97.5% bread wheat, so its rare levels occupy 1-4 tips
        # (~4 px at 300 dpi) and are effectively invisible in the strip itself. The
        # legend therefore carries the sample count for that row; without it a
        # one-accession subspecies is indistinguishable from a well-sampled one.
        # Evolution class gets the same treatment: its classes span 5 to 1,591
        # accessions, so the count is what makes the rare ones readable.
        counts = frame[field].astype(str).value_counts().to_dict()
        with_counts = field in {"taxonomy", "evolution_classified"}

        def _label(level: str) -> str:
            return f"{level} (n={counts.get(level, 0)})" if with_counts else level

        handles = [
            plt.Line2D([], [], marker="s", linestyle="", markersize=7 * font_scale,
                       markerfacecolor=colors[lv], markeredgecolor="none",
                       label=_label(lv))
            for lv in shown
        ]
        for extra, colour in (("Other", OTHER_COLOR), ("No data", NA_COLOR)):
            if extra in ordered:
                handles.append(
                    plt.Line2D([], [], marker="s", linestyle="",
                               markersize=7 * font_scale,
                               markerfacecolor=colour, markeredgecolor="none",
                               label=_label(extra))
                )
        strip_legends.append((strip_labels.get(field, field), handles))

    # Every legend shares one band under the whole figure, laid out left to right in
    # the same order as the layers above. A single band is used because the
    # right-margin approach put the country and area legends on top of each other as
    # soon as their entry counts grew, and because legends belong below the panel in
    # this project's figures.
    legend_groups: list[tuple[str, list]] = []
    component_handles = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=9 * font_scale,
                   markerfacecolor=COMPONENT_COLORS[i % len(COMPONENT_COLORS)],
                   markeredgecolor="white", label=f"C{i + 1}")
        for i in range(len(q_cols))
    ]
    legend_groups.append((f"Ancestry component (K={k})", component_handles))
    legend_groups.extend(strip_legends)
    if draw_support:
        support_handles = [
            plt.Line2D([], [], linestyle="-", linewidth=max(effective_linewidth * 1.6, 0.3),
                       color=SUPPORT_COLORS[key],
                       label=support_labels(support_kind)[key])
            for key in SUPPORT_KEYS
            if support_segments.get(key)
        ]
        if support_handles:
            legend_groups.append(("Branch support", support_handles))
    if highlight_handles:
        legend_groups.append((highlight_label, highlight_handles))

    # Width is allocated in proportion to entry count so a 16-level legend gets more
    # room than a 4-level one, and no group can run into its neighbour.
    weights = [0.7 + len(handles) for _, handles in legend_groups]
    total_weight = sum(weights) or 1.0
    cursor_x = 0.045
    # The band is reserved in inches, so convert its bottom edge back to a fraction
    # of the (possibly much taller) figure.
    band_bottom = 0.004
    band_width = 0.995 - 0.045
    for (title_text, handles), weight in zip(legend_groups, weights):
        group_width = band_width * weight / total_weight
        fig.legend(
            handles=handles,
            loc="lower left",
            bbox_to_anchor=(cursor_x, band_bottom),
            bbox_transform=fig.transFigure,
            fontsize=8.0 * font_scale,
            frameon=False,
            title=title_text,
            title_fontsize=8.5 * font_scale,
            handletextpad=0.4,
            borderaxespad=0.0,
            labelspacing=0.30,
            ncol=1,
        )
        cursor_x += group_width

    out = Path(filename)
    fig.savefig(out, dpi=SAVE_DPI, bbox_inches="tight", facecolor="white")
    print(f"Saved composite figure to {out}")
    plt.close(fig)
    return out


def _walk(node: Node):
    stack = [node]
    while stack:
        current = stack.pop()
        yield current
        stack.extend(reversed(current.children))


def run_composite_figure(
    q_path: str | Path,
    clusters_path: str | Path,
    meta_path: str | Path,
    tree_path: str | Path,
    prefix: str,
    *,
    k: int,
    annotation_fields: tuple[str, ...] = DEFAULT_ANNOTATION_FIELDS,
    max_levels: int = 10,
    min_level_count: int = 5,
    tree_linewidth: float = 1.4,
    map_inputs: dict | None = None,
    map_level: str = "country",
    map_extent: tuple[float, float, float, float] | None = (-170.0, 180.0, -58.0, 78.0),
    area_path: str | Path | None = None,
    title: str = "WAP population structure",
    highlight: dict[str, str] | None = None,
    highlight_label: str = "Highlighted tips",
    branch_scale: str = "length",
    root_connector: str = "always",
    auto_linewidth: bool = True,
    tree_aspect: float | None = 0.5,
    support_kind: str = "bootstrap",
) -> dict[str, Path]:
    """Build the table and the composite figure in one call.

    ``root_connector`` controls the horizontal bar drawn at the root's depth, which
    sits on the top edge of the tree panel. ``"auto"`` omits it only when the root is
    binary and one child is a single tip, i.e. when the other child is the rest of
    the tree and the bar carries no split; a star or multifurcating root keeps the
    bar. ``"always"`` keeps the plain rectangular dendrogram.

    ``map_inputs`` optionally adds a sampling map above the structure panel, the
    way Sansaloni et al. 2020 pair a map (Fig 1a) with a structure panel (Fig 1b).
    Expected keys: ``centroids``, ``aliases``, ``polygons`` (all file paths).

    ``area_path`` enables the ``area`` annotation row. Country labels are
    normalised through the alias table when one is available, so the same
    spellings that drive the map also drive the area lookup.

    ``tree_aspect`` is the dendrogram panel's height/width ratio (default 0.5, i.e.
    1:2). The tree is drawn with tips across the panel width and depth down its
    height, so a flat panel compresses every branch into a band; the ratio is used
    instead of a fixed inch height so the panel scales with the canvas.

    ``title`` is the ancestry-panel heading. The default matches the published
    neighbour-joining composites; a different tree should pass its own title so
    the figure is not mistaken for that panel.
    """
    area_map = None
    area_coarse_map = None
    area_aliases = None
    if area_path is not None and Path(area_path).exists():
        from .area import load_area_map
        from .geo_map import load_aliases

        area_map = load_area_map(area_path, "area")
        area_coarse_map = load_area_map(area_path, "area_coarse")
        if map_inputs:
            area_aliases = load_aliases(map_inputs["aliases"])
    elif {"area", "area_coarse"} & set(annotation_fields):
        print("[Warning] area requested but no area table given; row will be skipped")

    frame, info, q_cols = build_composite_table(
        q_path,
        clusters_path,
        meta_path,
        tree_path,
        prefix,
        k=k,
        annotation_fields=annotation_fields,
        max_levels=max_levels,
        min_level_count=min_level_count,
        area_map=area_map,
        area_aliases=area_aliases,
        area_coarse_map=area_coarse_map,
    )

    map_layer = None
    map_table_path = None
    if map_inputs:
        from infra.utils.io import load_df_from_tsv
        from .geo_map import (
            aggregate_ancestry,
            load_aliases,
            load_centroids,
            load_country_polygons,
        )

        q_frame = load_df_from_tsv(q_path)
        meta_frame = load_df_from_tsv(meta_path)
        centroids = load_centroids(map_inputs["centroids"])
        aliases = load_aliases(map_inputs["aliases"])
        map_table = aggregate_ancestry(
            q_frame, meta_frame, centroids, aliases, level=map_level
        )
        map_table_path = Path(f"{prefix}.map.k{k}.{map_level}.tsv")
        save_df_to_tsv(map_table, map_table_path)
        polygons = load_country_polygons(map_inputs["polygons"])

        # Tint the land by coarse area, using the same palette as the strip so the
        # two layers correspond. Every country on the basemap is coloured, from the
        # world classification, so no land is left neutral: a neutral country would
        # read as "area unknown" rather than "outside the cohort".
        from .area import load_area_map
        from .geo_map import AREA_COARSE_LAND, load_polygon_name_aliases, resolve_polygon_area

        area_of = None
        world_area_path = map_inputs.get("world_areas")
        if world_area_path is not None and Path(world_area_path).exists():
            area_of = resolve_polygon_area(
                polygons,
                load_area_map(world_area_path, "area_coarse"),
                aliases,
                load_polygon_name_aliases(map_inputs.get("polygon_names")),
            )
        elif area_coarse_map is not None:
            # Fallback: colour only the cohort countries.
            area_of = resolve_polygon_area(
                polygons,
                area_coarse_map,
                aliases,
                load_polygon_name_aliases(map_inputs.get("polygon_names")),
            )

        map_layer = {
            "table": map_table,
            "polygons": polygons,
            "extent": map_extent,
            "area_of": area_of,
            "area_colors": AREA_COARSE_LAND if area_of else None,
            # One pie per country, so markers no longer pile up inside a country and
            # the pies can be fully opaque. Translucency was only there to make
            # provincial overlap readable, and it washed the colours out against the
            # also-translucent land.
            "max_radius": map_inputs.get("max_radius", 6.0),
            "min_radius": map_inputs.get("min_radius", 0.6),
            "alpha": map_inputs.get("alpha", 1.0),
        }

    figure = Path(f"{prefix}.composite.k{k}.png")
    # Draw exactly the strips the table actually carries: build_composite_table
    # drops fields with no source column (e.g. area when no table was supplied),
    # and a strip requested but absent would raise instead of being skipped.
    drawn_fields = tuple(field for field in annotation_fields if field in frame.columns)
    plot_composite(
        frame,
        tree_path,
        q_cols,
        figure,
        k=k,
        annotation_fields=drawn_fields,
        title=title,
        tree_linewidth=tree_linewidth,
        map_layer=map_layer,
        figure_size=(26.0, 20.0) if map_layer is not None else (26.0, 13.0),
        highlight=highlight,
        highlight_label=highlight_label,
        branch_scale=branch_scale,
        root_connector=root_connector,
        auto_linewidth=auto_linewidth,
        tree_aspect=tree_aspect,
        support_kind=support_kind,
    )
    paths = {"tips": Path(f"{prefix}.composite.k{k}.tips.tsv"), "figure": figure}
    if map_table_path is not None:
        paths["map_table"] = map_table_path
    paths["levels"] = Path(f"{prefix}.composite.k{k}.levels.tsv")
    rows = [{"field": field, **stats} for field, stats in info.items()]
    if rows:
        save_df_to_tsv(pd.DataFrame(rows), paths["levels"])
    return paths
