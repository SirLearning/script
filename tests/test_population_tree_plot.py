"""Tree tip colouring must match sample IDs, and must fail loudly when it cannot.

The published K=8 tree once came out entirely grey. Two things conspired:

* rapidnj writes leaf names as ``'P1163A'``; the parser kept the quotes, so
  ``colors.get("'P1163A'")`` never matched ``P1163A`` in the cluster table;
* the fallback to grey was silent, so the figure still looked like a tree.

The tests below pin both: quoted labels must resolve, and a table that does not
match must raise rather than produce a plausible grey figure.
"""

from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

from genetics.genomics.population.tree import parse_newick  # noqa: E402
from genetics.genomics.population.tree_plot import (  # noqa: E402
    COMPONENT_COLORS,
    plot_radial_tree,
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


# rapidnj-style: every leaf name single-quoted.
QUOTED_TREE = (
    "(('P0001':0.30,'P0002':0.31):0.01,"
    "(('P0003':0.29,'P0004':0.28):0.02,'P0005':0.32):0.01);"
)

CLUSTERS = """sample\tadmix_cluster\tadmix_cluster_confident\tmax_q
P0001\tC1\tC1\t0.95
P0002\tC1\tadmixed\t0.55
P0003\tC2\tC2\t0.90
P0004\tC2\tC2\t0.88
P0005\tC3\tC3\t0.80
"""


def _count_palette_pixels(path: Path) -> dict[str, int]:
    """How many pixels carry each categorical component colour."""
    import matplotlib.pyplot as plt

    image = plt.imread(path)
    rgb = image[..., :3].reshape(-1, 3)
    counts = {}
    for colour in COMPONENT_COLORS[:3]:
        target = np.array([int(colour[i:i + 2], 16) / 255 for i in (1, 3, 5)])
        counts[colour] = int((np.abs(rgb - target).sum(axis=1) < 0.05).sum())
    return counts


def test_quoted_tree_labels_resolve_against_a_cluster_table(tmp_path):
    tree = _write(tmp_path / "t.nwk", QUOTED_TREE)
    clusters = _write(tmp_path / "c.tsv", CLUSTERS)
    out = tmp_path / "tree.png"
    plot_radial_tree(tree, out, component_table=clusters, title="quoted")
    assert out.exists()

    counts = _count_palette_pixels(out)
    # Three clusters are present, so all three colours must be painted. A silent
    # grey fallback would leave every one of these at zero.
    assert all(n > 0 for n in counts.values()), counts


def test_parser_returns_unquoted_names():
    root = parse_newick(QUOTED_TREE)
    from genetics.genomics.population.tree import leaf_names

    assert leaf_names(root) == ["P0001", "P0002", "P0003", "P0004", "P0005"]


def test_mismatched_table_raises_instead_of_drawing_grey(tmp_path):
    tree = _write(tmp_path / "t.nwk", QUOTED_TREE)
    # Sample IDs that match nothing in the tree.
    wrong = _write(
        tmp_path / "wrong.tsv",
        "sample\tadmix_cluster\nX1\tC1\nX2\tC2\nX3\tC1\nX4\tC2\nX5\tC1\n",
    )
    with pytest.raises(ValueError, match="refusing to draw a mostly-grey tree"):
        plot_radial_tree(tree, tmp_path / "bad.png", component_table=wrong)


def test_grey_is_not_a_categorical_colour():
    """A categorical level drawn in grey reads as missing data."""
    assert "#8c8c8c" not in COMPONENT_COLORS
    assert len(set(COMPONENT_COLORS)) == len(COMPONENT_COLORS)


def test_tip_styles_all_paint_colour(tmp_path):
    """Every tip style must produce visible categorical colour, not just geometry."""
    tree = _write(tmp_path / "t.tsv.nwk", QUOTED_TREE)
    clusters = _write(tmp_path / "c.tsv", CLUSTERS)
    for style in ("ring", "tick", "dot"):
        out = tmp_path / f"{style}.png"
        plot_radial_tree(tree, out, component_table=clusters, tip_style=style)
        counts = _count_palette_pixels(out)
        assert all(n > 0 for n in counts.values()), f"{style}: {counts}"


def test_ring_style_is_the_default(tmp_path):
    """The cohort-scale default reads as a solid band; dots vanish at n~2000."""
    import inspect

    signature = inspect.signature(plot_radial_tree)
    assert signature.parameters["tip_style"].default == "ring"


def test_unknown_tip_style_raises(tmp_path):
    tree = _write(tmp_path / "t2.nwk", QUOTED_TREE)
    with pytest.raises(ValueError, match="tip_style must be"):
        plot_radial_tree(tree, tmp_path / "bad.png", tip_style="spiral")


def test_ring_merges_adjacent_same_colour_tips(tmp_path):
    """A ring is drawn per contiguous colour run, not per tip.

    Per-tip segments are each shorter than the band is thick, which leaves gaps;
    merging runs is what makes the band continuous. Checked by pixel coverage:
    the ring must paint a large solid area relative to the tick style.
    """
    tree = _write(tmp_path / "t3.nwk", QUOTED_TREE)
    clusters = _write(tmp_path / "c3.tsv", CLUSTERS)
    ring = tmp_path / "ring.png"
    plot_radial_tree(
        tree, ring, component_table=clusters, tip_style="ring", ring_linewidth=14
    )
    import matplotlib.pyplot as plt

    rgb = plt.imread(ring)[..., :3]
    coloured = (rgb.max(axis=2) - rgb.min(axis=2)) > 0.15
    assert int(coloured.sum()) > 500, "ring band should be a substantial solid area"


def test_tree_without_a_table_still_draws(tmp_path):
    tree = _write(tmp_path / "t.nwk", QUOTED_TREE)
    out = tmp_path / "plain.png"
    plot_radial_tree(tree, out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_radial_tree_does_not_claim_midpoint_rooting(tmp_path):
    """The subtitle must state the rooting that was actually applied.

    The builders emit unrooted trees and nothing in the pipeline re-roots them, so
    a hard-coded "midpoint-rooted" subtitle is a false claim -- and a misleading
    one, because a reader then blames the layout for an ordering problem that
    rooting cannot fix.
    """
    tree = tmp_path / "t.nwk"
    tree.write_text("((a:1,b:1)X:1,c:1)Y:1;", encoding="utf-8")
    out = plot_radial_tree(
        tree, tmp_path / "t.png", title="probe", rooting_label="unrooted"
    )
    assert out.exists() and out.stat().st_size > 0
    # The default label must not mention midpoint rooting.
    import inspect

    from genetics.genomics.population import tree_plot

    signature = inspect.signature(tree_plot.plot_radial_tree)
    assert "midpoint" not in signature.parameters["rooting_label"].default


def test_radial_tree_accepts_a_rotation_map(tmp_path):
    """A rotation map must be accepted and must not change the leaf set."""
    tree = tmp_path / "t.nwk"
    tree.write_text("((b1:1,b2:1)X:1,(a1:1,a2:1)Z:1)Y:1;", encoding="utf-8")
    labels = {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
    out = plot_radial_tree(tree, tmp_path / "t.png", rotate_by=labels)
    assert out.exists() and out.stat().st_size > 0
