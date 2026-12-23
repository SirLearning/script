"""Radial phylogeny figure: circular NJ tree with tips coloured by ancestry.

2,000-tip trees are unreadable with text labels, so this draws a radial
cladogram: arcs at constant radius, radial edges, and one coloured marker per
tip. Tip colour comes from the dominant ADMIXTURE component, which is what makes
the tree and the ancestry bars one figure instead of two.

Only matplotlib is used; no phylogenetics library is required.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.graph import LEGEND_FONT_SIZE, TICK_FONT_SIZE, TITLE_FONT_SIZE
from infra.utils.io import load_df_from_tsv
from .tree import Node, leaf_names, parse_newick, rotate_children_by_label

# Component colours: alternating cool/warm so adjacent components of a stacked bar
# stay distinguishable. Grey tones are deliberately excluded: they are reserved for
# "admixed" / "not_clustered" / unmatched tips, and a categorical level rendered in
# grey reads as missing data.
COMPONENT_COLORS = (
    "#4c72b0", "#dd8452", "#55a868", "#c44e52", "#8172b3", "#937860",
    "#da8bc3", "#17becf", "#ccb974", "#64b5cd", "#b47cc7", "#bcbd22",
)


def _assign_geometry(root: Node, total_angle: float = 2 * math.pi, use_branch_lengths: bool = False):
    """Give every node an angle and a root distance.

    Leaves are spread evenly around the circle in traversal order; an internal
    node sits at the mean angle of its children, which keeps sibling clades
    contiguous.

    ``use_branch_lengths=False`` draws a cladogram: depth comes from node rank,
    so topology is readable even when one class of branch (here the terminal
    ones) is two orders of magnitude longer than the rest. That is exactly the
    situation for a star-like NJ tree, where true branch lengths collapse every
    tip onto a ring.
    """
    leaves = leaf_names(root)
    n_leaves = len(leaves)
    if n_leaves < 2:
        raise ValueError("a radial tree needs at least two leaves")
    step = total_angle / n_leaves
    angle: dict[int, float] = {}
    radius: dict[int, float] = {}
    count: dict[int, int] = {}

    stack: list[tuple[Node, float, int]] = [(root, 0.0, 0)]
    depth_order: list[Node] = []
    max_rank = 1
    while stack:
        node, depth, rank = stack.pop()
        radius[id(node)] = depth if use_branch_lengths else float(rank)
        max_rank = max(max_rank, rank)
        depth_order.append(node)
        for child in reversed(node.children):
            stack.append((child, depth + (child.length or 0.0), rank + 1))
    if not use_branch_lengths and max_rank:
        radius = {key: value / max_rank for key, value in radius.items()}

    leaf_index = {name: i for i, name in enumerate(leaves)}
    for node in reversed(depth_order):
        if node.is_leaf:
            angle[id(node)] = leaf_index[node.name] * step
            count[id(node)] = 1
        else:
            children = node.children
            total = sum(count[id(child)] for child in children)
            angles = [angle[id(child)] for child in children]
            weights = [count[id(child)] for child in children]
            if max(angles) - min(angles) > total_angle / 2:
                angles = [a + total_angle if a < total_angle / 2 else a for a in angles]
            mean_angle = float(np.average(angles, weights=weights)) % total_angle
            angle[id(node)] = mean_angle
            count[id(node)] = total
    return angle, radius, leaves


def plot_radial_tree(
    newick_path: str | Path,
    filename: str | Path,
    *,
    component_table: str | Path | None = None,
    title: str = "Neighbour-joining tree",
    figure_size: tuple[float, float] = (13.0, 13.0),
    tip_size: float = 6.0,
    line_width: float = 0.25,
    draw_support: bool = False,
    use_branch_lengths: bool = False,
    tip_style: str = "ring",
    tip_length_frac: float = 0.045,
    tip_linewidth: float = 0.9,
    ring_linewidth: float = 24.0,
    rooting_label: str = "unrooted (root placement arbitrary)",
    rotate_by: dict[str, str] | None = None,
) -> Path:
    """Draw the tree as a radial cladogram, one coloured marker per tip.

    ``component_table`` colours the tips. Two shapes are accepted:

    * a ``*.admixture.k<K>.Q.tsv`` Q matrix, where each tip takes its dominant
      component;
    * a cluster table with a ``cluster`` or ``admix_cluster`` column, where the
      label is used as given.

    Without a table every tip is grey.

    ``use_branch_lengths`` defaults to False: a cladogram. The NJ tree of this
    cohort is star-like (terminal branches ~0.33, internal ~0.005), so honest
    branch lengths squash all 2,000 tips onto one ring and hide the topology.

    ``tip_style`` controls how the coloured tip marker is drawn:

    ``"ring"`` (default)
        A coloured annulus filling the whole circumference, one angular slot per
        tip. The slots abut, so at cohort scale this reads as a solid coloured
        band whose sector boundaries mark the cluster blocks. Clearest option for
        thousands of tips.
    ``"tick"``
        A short radial bar per tip, ``tip_length_frac`` of the tree radius long.
        Keeps the tips visually separate, which suits a few hundred tips.
    ``"dot"``
        A scatter marker of area ``tip_size``; fine below a few hundred tips.

    ``ring_linewidth`` is the band thickness in points for ``ring``;
    ``tip_linewidth`` is the bar thickness for ``tick``.

    ``rooting_label`` is printed under the title. It must state what was actually
    done to the tree: the builders emit *unrooted* trees, so a figure that says
    "midpoint-rooted" while no re-rooting happened is wrong, and that matters
    because rooting is the first thing a reader assumes is settled.

    ``rotate_by`` maps tip name to a group label; when given, the children of every
    node are reordered so those groups fall into contiguous arcs. Without it the
    angular order is the newick's own child order, i.e. the builder's join order,
    which reads as arbitrary even for a correctly rooted tree.
    """
    import matplotlib.pyplot as plt

    text = Path(newick_path).read_text(encoding="utf-8")
    root = parse_newick(text)
    if rotate_by:
        rotate_children_by_label(root, rotate_by)
    angle, radius, leaves = _assign_geometry(
        root, use_branch_lengths=use_branch_lengths
    )

    colors = {name: "#9e9e9e" for name in leaves}
    labels: dict[str, str] = {}
    if component_table is not None:
        frame = load_df_from_tsv(component_table)
        q_cols = [column for column in frame.columns if str(column).startswith("Q")]
        cluster_col = next(
            (c for c in ("admix_cluster", "cluster", "admix_cluster_confident")
             if c in frame.columns),
            None,
        )
        if q_cols and "sample" in frame.columns:
            dominant = frame[q_cols].to_numpy().argmax(axis=1)
            for sample, index in zip(frame["sample"], dominant):
                colors[str(sample)] = COMPONENT_COLORS[int(index) % len(COMPONENT_COLORS)]
                labels[str(sample)] = f"C{int(index) + 1}"
        elif cluster_col is not None and "sample" in frame.columns:
            levels = sorted({str(v) for v in frame[cluster_col]})
            # Keep "admixed" / "not_clustered" visually distinct from C1..CK.
            palette: dict[str, str] = {}
            index = 0
            for level in levels:
                if level in {"admixed", "not_clustered"}:
                    palette[level] = "#c9c9c9"
                else:
                    palette[level] = COMPONENT_COLORS[index % len(COMPONENT_COLORS)]
                    index += 1
            for sample, level in zip(frame["sample"], frame[cluster_col].astype(str)):
                colors[str(sample)] = palette[level]
                labels[str(sample)] = level
            print(f"tip colours from column '{cluster_col}' ({len(levels)} levels)")

        # Fail loudly on a bad join. Silently colouring every tip grey still
        # produces a plausible-looking figure, which is worse than an error: the
        # tips once failed to match because newick labels arrived quoted.
        matched = sum(1 for name in leaves if labels.get(name))
        frac = matched / len(leaves) if leaves else 0.0
        print(f"tips matched to the colour table: {matched}/{len(leaves)} ({frac:.1%})")
        if frac < 0.5:
            raise ValueError(
                f"{newick_path}: only {frac:.1%} of {len(leaves)} tips matched "
                f"{component_table}; refusing to draw a mostly-grey tree. "
                f"First tree tip {leaves[0]!r} vs first table key "
                f"{frame['sample'].iloc[0]!r}."
            )

    fig, ax = plt.subplots(figsize=figure_size)
    max_radius = max(radius.values()) or 1.0

    # Edges: an arc at the parent radius, then a radial segment to the child.
    for node in _walk_nodes(root):
        if node.is_leaf:
            continue
        parent_angle = angle[id(node)]
        parent_radius = radius[id(node)]
        for child in node.children:
            child_angle = angle[id(child)]
            child_radius = radius[id(child)]
            # Arc across the seam if the child sits on the other side of 0.
            a0, a1 = parent_angle, child_angle
            if abs(a1 - a0) > math.pi:
                if a0 < a1:
                    a0 += 2 * math.pi
                else:
                    a1 += 2 * math.pi
            arc = np.linspace(a0, a1, 8)
            ax.plot(
                parent_radius * np.cos(arc), parent_radius * np.sin(arc),
                color="#5c5c5c", linewidth=line_width, solid_capstyle="round",
            )
            ax.plot(
                [parent_radius * math.cos(child_angle), child_radius * math.cos(child_angle)],
                [parent_radius * math.sin(child_angle), child_radius * math.sin(child_angle)],
                color="#5c5c5c", linewidth=line_width, solid_capstyle="round",
            )
            if draw_support and child.name:
                try:
                    value = float(child.name)
                except ValueError:
                    value = None
                if value is not None and value >= 70:
                    mid = (parent_radius + child_radius) / 2
                    ax.text(
                        mid * math.cos(child_angle), mid * math.sin(child_angle),
                        f"{value:.0f}", fontsize=3.2, color="#b22222",
                        ha="center", va="center",
                    )

    tip_nodes = [node for node in _walk_nodes(root) if node.is_leaf]
    if tip_style == "ring":
        # A coloured annulus instead of per-tip markers. Consecutive tips that
        # share a colour are merged into one arc: drawing 2,000 separate 1.2 pt
        # segments leaves visible gaps (each segment is shorter than the band is
        # thick), while a merged arc is continuous and its ends are exactly the
        # cluster boundaries.
        from matplotlib.collections import LineCollection

        n_tips = len(tip_nodes)
        step = 2 * math.pi / n_tips
        ring_radius = max_radius * 1.02
        tip_colors = [colors.get(node.name, "#9e9e9e") for node in tip_nodes]

        # Runs of equal colour in traversal order, merged across the 0/2pi seam.
        runs: list[list] = []
        for index, colour in enumerate(tip_colors):
            if runs and runs[-1][2] == colour:
                runs[-1][1] = index
            else:
                runs.append([index, index, colour])
        if len(runs) > 1 and runs[0][2] == runs[-1][2]:
            # Same colour on both sides of the seam: extend the last run to the
            # first run's end and drop the first.
            runs[-1][1] = runs[0][1] + n_tips
            runs.pop(0)

        segments = []
        segment_colors = []
        for start, end, colour in runs:
            a0 = (start - 0.5) * step
            a1 = (end + 0.5) * step
            arc = np.linspace(a0, a1, max(3, int((a1 - a0) / 0.01)))
            segments.append(
                [
                    (ring_radius * math.cos(theta), ring_radius * math.sin(theta))
                    for theta in arc
                ]
            )
            segment_colors.append(colour)

        ax.add_collection(
            LineCollection(
                segments,
                colors=segment_colors,
                linewidths=ring_linewidth,
                capstyle="butt",
                zorder=3,
            )
        )
        # Report coverage so a gap is caught here rather than by eye on a
        # downscaled PNG: the runs must together span the whole circle.
        covered = sum((end + 0.5 - (start - 0.5)) * step for start, end, _ in runs)
        print(
            f"tip ring: {len(runs)} arc(s) covering "
            f"{100 * covered / (2 * math.pi):.1f}% of the circle"
        )
        band = max_radius * (1.02 + ring_linewidth / 220.0)
        ax.set_xlim(-band, band)
        ax.set_ylim(-band, band)
    elif tip_style == "tick":
        # Radial bars instead of dots. A scatter dot of a few pt^2 is invisible
        # once 2,000 tips share one circle (~1.2 pt each); a bar spanning that
        # width turns the tip ring into a readable coloured band.
        from matplotlib.collections import LineCollection

        segments = []
        segment_colors = []
        for node in tip_nodes:
            theta = angle[id(node)]
            inner = radius[id(node)]
            outer = inner + tip_length_frac * max_radius
            segments.append(
                [
                    (inner * math.cos(theta), inner * math.sin(theta)),
                    (outer * math.cos(theta), outer * math.sin(theta)),
                ]
            )
            segment_colors.append(colors.get(node.name, "#9e9e9e"))
        ax.add_collection(
            LineCollection(
                segments,
                colors=segment_colors,
                linewidths=tip_linewidth,
                capstyle="butt",
                zorder=3,
            )
        )
        # Keep the bars inside the axes: LineCollection does not autoscale.
        tip_extent = max_radius * (1.0 + tip_length_frac) * 1.02
        ax.set_xlim(-tip_extent, tip_extent)
        ax.set_ylim(-tip_extent, tip_extent)
    elif tip_style == "dot":
        tip_r = max_radius * 1.015
        ax.scatter(
            [tip_r * math.cos(angle[id(node)]) for node in tip_nodes],
            [tip_r * math.sin(angle[id(node)]) for node in tip_nodes],
            s=tip_size,
            c=[colors.get(node.name, "#9e9e9e") for node in tip_nodes],
            linewidths=0,
            zorder=3,
        )
    else:
        raise ValueError(
            f"{filename}: tip_style must be 'ring', 'tick' or 'dot', got {tip_style!r}"
        )

    if labels:
        present = sorted({labels[name] for name in leaves if name in labels})

        def legend_color(label: str) -> str:
            if label in {"admixed", "not_clustered"}:
                return "#c9c9c9"
            if label.startswith("C") and label[1:].isdigit():
                return COMPONENT_COLORS[(int(label[1:]) - 1) % len(COMPONENT_COLORS)]
            return "#9e9e9e"

        by_cluster = any(not c.startswith("C") or not c[1:].isdigit() for c in present)
        handles = [
            plt.Line2D([], [], marker="o", linestyle="", markersize=7,
                       markerfacecolor=legend_color(c),
                       markeredgecolor="none",
                       label=c if by_cluster else f"component {c}")
            for c in present
        ]
        ax.legend(
            handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5),
            fontsize=LEGEND_FONT_SIZE, frameon=False,
            title="Cluster" if by_cluster else "Dominant ancestry",
        )

    ax.set_title(
        f"{title}\n{len(leaves)} accessions, {rooting_label}",
        fontsize=TITLE_FONT_SIZE,
    )
    ax.set_aspect("equal")
    ax.axis("off")
    ax.tick_params(labelsize=TICK_FONT_SIZE)

    out = Path(filename)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"Saved radial tree to {out}")
    plt.close(fig)
    return out


def _walk_nodes(root: Node):
    """Depth-first generator over every node."""
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(reversed(node.children))


def summarize_support(support_tsv: str | Path, prefix: str) -> tuple[Path, pd.DataFrame]:
    """Bucket bootstrap support into the classes a figure legend needs."""
    from infra.utils.io import save_df_to_tsv

    table = load_df_from_tsv(support_tsv)
    values = table["support_pct"].astype(float)
    buckets = [
        ("< 50", int((values < 50).sum())),
        ("50-69", int(((values >= 50) & (values < 70)).sum())),
        ("70-89", int(((values >= 70) & (values < 90)).sum())),
        ("90-94", int(((values >= 90) & (values < 95)).sum())),
        (">= 95", int((values >= 95).sum())),
    ]
    summary = pd.DataFrame(buckets, columns=["support_class", "n_splits"])
    summary["n_splits_total"] = len(table)
    summary["n_replicates"] = int(table["n_replicates"].iloc[0]) if not table.empty else 0
    path = Path(f"{prefix}.nj.support.summary.tsv")
    save_df_to_tsv(summary, path)
    print(f"support classes: {dict(zip(summary['support_class'], summary['n_splits']))}")
    return path, summary
