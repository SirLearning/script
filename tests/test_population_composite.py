"""Composite panel: ancestry bars + dendrogram + annotation strips on one ordering."""

import math
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")

from genetics.genomics.population.composite import (  # noqa: E402
    NA_COLOR,
    OTHER_COLOR,
    _cap_levels,
    build_composite_table,
    plot_composite,
    rectangular_layout,
    run_composite_figure,
)
from genetics.genomics.population.tree import leaf_names, parse_newick  # noqa: E402


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


TREE = "(('S1':0.3,'S2':0.31):0.01,('S3':0.29,'S4':0.28):0.02,'S5':0.32);"

Q = """sample\tQ1\tQ2\tQ3
S1\t0.90\t0.05\t0.05
S2\t0.80\t0.10\t0.10
S3\t0.10\t0.80\t0.10
S4\t0.05\t0.90\t0.05
S5\t0.10\t0.10\t0.80
"""

CLUSTERS = """sample\tadmix_cluster\tadmix_cluster_confident\tmax_q
S1\tC1\tC1\t0.90
S2\tC1\tC1\t0.80
S3\tC2\tC2\t0.80
S4\tC2\tC2\t0.90
S5\tC3\tC3\t0.80
"""

META = """sample\tbiological_status\tcountry_name\tlocation_name
S1\tTraditional cultivar/landrace\tChina\tHenan
S2\tAdvanced or improved cultivar\tChina\tHebei
S3\tTraditional cultivar/landrace\tTurkey\tAnkara
S4\t\tChina\t
S5\tAdvanced or improved cultivar\tIran\tFars
"""


@pytest.fixture(autouse=True)
def _isolate_composite_outputs(tmp_path, monkeypatch):
    """Keep relative output prefixes local to each test."""
    monkeypatch.chdir(tmp_path)


def _inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "tree": _write(tmp_path / "t.nwk", TREE),
        "q": _write(tmp_path / "x.admixture.k3.Q.tsv", Q),
        "clusters": _write(tmp_path / "x.clusters.k3.tsv", CLUSTERS),
        "meta": _write(tmp_path / "meta.tsv", META),
    }


def test_rectangular_layout_uses_tree_traversal_order():
    root = parse_newick(TREE)
    x_of, depth_of, leaves = rectangular_layout(root)
    assert leaves == leaf_names(root)
    # Leaves occupy consecutive integer slots in traversal order.
    assert sorted(x_of[id(n)] for n in _leaves(root)) == list(range(len(leaves)))
    # Depths are normalised to 0..1 and the root is at 0.
    assert min(depth_of.values()) == pytest.approx(0.0)
    assert max(depth_of.values()) == pytest.approx(1.0)


def _branch_spans(root, mode):
    """Depth difference of every parent -> child edge, in drawing units."""
    _, depth_of, _ = rectangular_layout(root, branch_scale=mode)
    spans = []

    def walk(node):
        for child in node.children:
            spans.append(abs(depth_of[id(child)] - depth_of[id(node)]))
            walk(child)

    walk(root)
    return spans


def test_depth_axis_follows_branch_length_by_default():
    # TREE has 0.01-0.02 internal lengths and 0.28-0.32 terminal ones, so the
    # spans must not come out equal.
    root = parse_newick(TREE)
    spans = _branch_spans(root, "length")
    assert len(set(round(span, 9) for span in spans)) == len(spans)
    assert max(spans) / min(spans) > 4
    _, depth_of, _ = rectangular_layout(root, branch_scale="length")
    leaves = _leaves(root)
    # The deepest tip reaches the end of the panel.
    assert max(depth_of[id(leaf)] for leaf in leaves) == pytest.approx(1.0)


def test_rank_axis_draws_every_branch_the_same_length():
    # This is the old behaviour, kept so the difference is testable: one rank step
    # for every edge, whatever the branch length says.
    root = parse_newick(TREE)
    spans = _branch_spans(root, "rank")
    assert len(set(round(span, 9) for span in spans)) == 1


def test_sqrt_axis_is_a_monotone_transform_of_length():
    root = parse_newick(TREE)
    _, depth_length, _ = rectangular_layout(root, branch_scale="length")
    _, depth_sqrt, _ = rectangular_layout(root, branch_scale="sqrt")
    nodes = sorted(depth_length, key=lambda key: depth_length[key])
    ordered_sqrt = [depth_sqrt[key] for key in nodes]
    assert ordered_sqrt == sorted(ordered_sqrt), "sqrt axis must keep the ordering"
    # Compression: a shallow node keeps more of the axis than it does under length.
    shallow = nodes[1]
    assert depth_sqrt[shallow] > depth_length[shallow]


def test_layout_rejects_an_unknown_branch_scale():
    with pytest.raises(ValueError, match="branch_scale"):
        rectangular_layout(parse_newick(TREE), branch_scale="linear")


def test_layout_falls_back_to_rank_without_branch_lengths(capsys):
    root = parse_newick("(('S1','S2'),'S3');")
    _, depth_of, _ = rectangular_layout(root, branch_scale="length")
    assert "falling back to node rank" in capsys.readouterr().out
    assert max(depth_of.values()) == pytest.approx(1.0)


def _leaves(node):
    stack = [node]
    out = []
    while stack:
        current = stack.pop()
        if current.is_leaf:
            out.append(current)
        else:
            stack.extend(reversed(current.children))
    return out


def test_cap_levels_folds_rare_levels_and_missing():
    series = pd.Series(["a"] * 10 + ["b"] * 6 + ["c"] * 2 + [None])
    capped, info = _cap_levels(series, max_levels=5, min_count=5)
    assert set(capped.dropna()) == {"a", "b", "Other"}
    assert info["n_folded"] == 2
    assert info["n_missing"] == 1


def test_cap_levels_folds_non_ascii_levels():
    """No CJK font is installed, so non-Latin levels must not reach the renderer."""
    series = pd.Series(["Henan"] * 8 + ["山东农业大学"] * 3 + ["Hebei"] * 5)
    capped, info = _cap_levels(series, max_levels=5, min_count=2)
    assert "山东农业大学" not in set(capped)
    assert info["n_non_ascii_levels"] == 1
    assert info["n_non_ascii_samples"] == 3
    # They are folded into Other, not silently dropped.
    assert (capped == "Other").sum() == 3


def test_build_composite_table_orders_rows_by_tree(tmp_path):
    inputs = _inputs(tmp_path)
    frame, info, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )
    # Rows follow the tree's leaf order, not the Q table's row order.
    assert frame["sample"].tolist() == leaf_names(parse_newick(TREE))
    assert q_cols == ["Q1", "Q2", "Q3"]
    assert "admix_cluster" in frame.columns
    # Missing values become an explicit level so the strip shows a grey segment.
    assert (frame["biological_status"] == "No data").sum() == 1


def test_build_composite_table_requires_q_columns(tmp_path):
    inputs = _inputs(tmp_path)
    bad = _write(tmp_path / "bad.tsv", "sample\tx\nS1\t1\n")
    with pytest.raises(ValueError, match="no Q columns"):
        build_composite_table(bad, inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3)


def test_composite_figure_draws_all_three_layers(tmp_path):
    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )
    out = tmp_path / "fig.png"
    plot_composite(frame, inputs["tree"], q_cols, out, k=3, figure_size=(10, 6))
    assert out.exists()

    import matplotlib.pyplot as plt

    rgb = plt.imread(out)[..., :3]
    # Ancestry bars: saturated component colours.
    saturated = (rgb.max(axis=2) - rgb.min(axis=2)) > 0.15
    assert saturated.mean() > 0.05, "admixture bars and strips should be coloured"
    # Tree: neutral grey lines, well below the bar area but present.
    grey = (
        (np.abs(rgb[..., 0] - rgb[..., 1]) < 0.05)
        & (np.abs(rgb[..., 1] - rgb[..., 2]) < 0.05)
        & (rgb.mean(axis=2) > 0.15)
        & (rgb.mean(axis=2) < 0.75)
    )
    assert grey.sum() > 200, "the dendrogram lines are missing"


def test_run_composite_figure_writes_table_and_levels(tmp_path):
    inputs = _inputs(tmp_path)
    paths = run_composite_figure(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )
    for key in ("figure", "tips", "levels"):
        assert paths[key].is_file()
        assert paths[key].resolve().parent == tmp_path.resolve()
    levels = pd.read_csv(paths["levels"], sep="\t")
    # No area table was supplied, so the area_coarse strip is skipped and only the
    # status row survives. The default set itself is asserted separately.
    assert set(levels["field"]) == {"biological_status"}


def test_default_fields_are_status_area_evolution_and_population():
    """Taxonomy was replaced by the evolution class; population was added."""
    from genetics.genomics.population.composite import DEFAULT_ANNOTATION_FIELDS

    assert DEFAULT_ANNOTATION_FIELDS == (
        "biological_status",
        "area_coarse",
        "evolution_classified",
        "population",
    )


def test_tree_panel_is_drawn_at_the_requested_aspect(tmp_path):
    """The dendrogram height follows the canvas, not a fixed inch value.

    A 26 in canvas at the old 4.6 in tree height is ~1:5.4, which squeezes a
    thousand-tip tree into a band. ``tree_aspect`` is height/width, so the panel is
    proportional; the requested ratio must reach the plotting call.
    """
    from genetics.genomics.population import composite as composite_module

    inputs = _inputs(tmp_path)
    captured = {}
    original = composite_module.plot_composite

    def _spy(*args, **kwargs):
        captured.update(kwargs)
        return original(*args, **kwargs)

    composite_module.plot_composite = _spy
    try:
        paths = composite_module.run_composite_figure(
            inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x",
            k=3,
            annotation_fields=("biological_status",),
            tree_aspect=0.5,
        )
    finally:
        composite_module.plot_composite = original
    assert paths["figure"].exists()
    assert captured["tree_aspect"] == 0.5

    # 0.5 (height/width) is the default, so a caller that passes nothing gets 1:2.
    import inspect

    params = inspect.signature(composite_module.plot_composite).parameters
    assert params["tree_aspect"].default == 0.5


def test_tree_aspect_sets_the_panel_height_in_inches(tmp_path):
    """0.5 must make the tree panel half as tall as the panel is wide."""
    import matplotlib
    import matplotlib.pyplot as plt

    from genetics.genomics.population import composite as composite_module

    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3,
        annotation_fields=("biological_status",),
    )

    widths = []
    original_add_axes = matplotlib.figure.Figure.add_axes

    def _spy(self, rect, *args, **kwargs):
        widths.append((rect[2] * self.get_figwidth(), rect[3] * self.get_figheight()))
        return original_add_axes(self, rect, *args, **kwargs)

    matplotlib.figure.Figure.add_axes = _spy
    try:
        out = tmp_path / "aspect.png"
        composite_module.plot_composite(
            frame, inputs["tree"], q_cols, out, k=3,
            annotation_fields=("biological_status",),
            figure_size=(20.0, 10.0), tree_aspect=0.5,
        )
    finally:
        matplotlib.figure.Figure.add_axes = original_add_axes
        plt.close("all")

    assert out.exists()
    # Panel order is bar, tree, then the strips.
    _bar_width, _bar_height = widths[0]
    tree_width, tree_height = widths[1]
    assert tree_width == pytest.approx(_bar_width)
    assert tree_height == pytest.approx(0.5 * tree_width, rel=0.01)


def test_population_strip_uses_its_own_palette():
    """Provenance must not borrow a colour from the biological strips."""
    from genetics.genomics.population.composite import _strip_colors
    from genetics.genomics.population.palettes import (
        EVOLUTION_COLORS,
        POPULATION_COLORS,
        population_color,
    )

    levels = ["WAP", "VMap3", "Watkins", "No data"]
    colors = _strip_colors(levels, POPULATION_COLORS, fallback=("#111111",))
    for level in levels[:-1]:
        assert colors[level] == POPULATION_COLORS[level]
    assert colors["No data"] != POPULATION_COLORS["WAP"]
    # A population label is a provenance, not an evolution class: the two palettes
    # must not collide or the reader would read "IPK" as a landrace group.
    shared = set(POPULATION_COLORS.values()) & set(EVOLUTION_COLORS.values())
    assert not shared, shared
    assert population_color("not a population") is None


def test_run_composite_figure_accepts_explicit_fields(tmp_path):
    inputs = _inputs(tmp_path)
    paths = run_composite_figure(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3,
        annotation_fields=("admix_cluster", "country_name"),
    )
    levels = pd.read_csv(paths["levels"], sep="\t")
    assert set(levels["field"]) == {"admix_cluster", "country_name"}
    # The per-tip table carries the K: it is regenerated per report and the Q
    # columns differ between K values.
    assert paths["tips"].name.endswith(".k3.tips.tsv")


def test_missing_annotation_field_is_skipped(tmp_path):
    """A strip with no column is skipped, not silently resized away."""
    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3,
        annotation_fields=("country_name",),
    )
    out = tmp_path / "skip.png"
    plot_composite(
        frame, inputs["tree"], q_cols, out, k=3,
        annotation_fields=("country_name", "area"), figure_size=(9, 5),
    )
    assert out.exists()


def test_country_level_pies_are_opaque():
    """One pie per country, so the pies can be solid.

    Translucency existed only to make provincial pies readable where they piled up
    inside a country. Aggregating to the country level removes that overlap, and the
    translucent land plus translucent pies together read as washed out.
    """
    import inspect

    from genetics.genomics.population.geo_map import (
        draw_pies_on_axes,
        plot_pie_map,
    )

    for func in (draw_pies_on_axes, plot_pie_map):
        params = inspect.signature(func).parameters
        alpha = params["alpha"].default
        assert alpha == 1.0, f"{func.__name__} alpha default {alpha}"
        # The smallest pies must still be clearly smaller than the largest.
        max_r = params["max_radius"].default
        min_r = params["min_radius"].default
        assert min_r < max_r / 4, f"{func.__name__}: min {min_r} vs max {max_r}"


def test_map_aggregates_to_country_by_default():
    """Province and city origins roll up into their country for the map."""
    import inspect

    from genetics.genomics.population.composite import run_composite_figure
    from genetics.genomics.population.geo_map import run_ancestry_map

    assert inspect.signature(run_ancestry_map).parameters["level"].default == "country"
    assert (
        inspect.signature(run_composite_figure).parameters["map_level"].default
        == "country"
    )


def test_size_scale_is_flattened():
    """A one-sample pie must not approach the largest one in radius.

    Area stays monotone in sample count, but the log-and-exponent mapping keeps a
    lone outlying country from reading as a major centre.
    """
    import math

    def radius(count, n_min=1, n_max=669, max_r=5.5, min_r=0.3, exponent=0.75):
        span = math.log(n_max) - math.log(max(n_min, 1))
        frac = (math.log(max(count, 1)) - math.log(max(n_min, 1))) / span
        return min_r + (max_r - min_r) * (frac ** exponent)

    assert radius(1) == pytest.approx(0.3)
    assert radius(669) == pytest.approx(5.5)
    # Monotone, and a mid-small count stays well below the top of the scale.
    assert radius(2) < radius(5) < radius(50) < radius(200)
    assert radius(5) < 0.5 * (0.3 + 5.5)
    # A one-sample pie is a small marker, not a third of the biggest.
    assert radius(1) < 0.1 * radius(669)
    from genetics.genomics.population.composite import _strip_colors

    colors = _strip_colors(["Other", "No data", "China"], ("#111111",))
    assert colors["Other"] == OTHER_COLOR
    assert colors["No data"] == NA_COLOR
    assert colors["China"] == "#111111"


def test_status_palette_is_a_red_to_blue_gradient():
    """Landrace -> cultivar must read as an ordered axis, not a category set.

    The order is red, grey midpoint, then progressively bluer. Raw blue is the
    wrong metric (a deep blue can have a lower B than a pale one), so this checks
    blueness relative to red: B - R must increase along the axis.
    """
    from genetics.genomics.population.composite import STATUS_COLORS

    def blueness(hex_color: str) -> int:
        return int(hex_color[5:7], 16) - int(hex_color[1:3], 16)

    landrace = blueness(STATUS_COLORS["Traditional cultivar/landrace"])
    midpoint = blueness(STATUS_COLORS["Other"])
    stocks = blueness(STATUS_COLORS["Other genetic stocks"])
    breeding = blueness(STATUS_COLORS["Breeding/research material"])
    cultivar = blueness(STATUS_COLORS["Advanced or improved cultivar"])

    # Red end is negative, grey is neutral, blue end is positive.
    assert landrace < 0
    assert midpoint == 0
    assert stocks > 0
    # Ordered along the axis: each step bluer than the previous one.
    assert landrace < midpoint < stocks < breeding < cultivar
    # Missing is off the axis and must not look like the midpoint.
    assert STATUS_COLORS["No data"] != STATUS_COLORS["Other"]


def test_area_coarse_colours_are_low_saturation():
    """Area hues must stay muted so they cannot pass for a component colour."""
    import colorsys

    from genetics.genomics.population.composite import AREA_COARSE_COLORS

    for area, hex_color in AREA_COARSE_COLORS.items():
        r, g, b = (int(hex_color[i:i + 2], 16) / 255 for i in (1, 3, 5))
        _, _, saturation = colorsys.rgb_to_hls(r, g, b)
        assert saturation < 0.40, f"{area} saturation {saturation:.2f} too high"


def test_map_land_palette_matches_the_strip_palette():
    """Land tint and strip colour must come from one definition."""
    from genetics.genomics.population.composite import AREA_COARSE_COLORS
    from genetics.genomics.population.geo_map import AREA_COARSE_LAND

    assert AREA_COARSE_LAND == AREA_COARSE_COLORS


def test_map_sits_below_the_strips_and_legends_sit_outside_every_axes(
    tmp_path, monkeypatch
):
    """Layer order is bars, tree, strips, map; legends live under the whole figure.

    Both are layout guarantees the panel is read by: a map above the tree broke the
    single shared leaf ordering, and legends in the right margin collided with each
    other once their entry counts grew.
    """
    from matplotlib.figure import Figure

    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )

    captured: dict = {}

    def _capture(self, *args, **kwargs):
        # fig.axes keeps creation order: bars, tree, strips..., map. Width is not a
        # usable discriminator because a fixed-aspect map shrinks inside its box.
        captured["panels"] = [
            (ax.get_position().x0, ax.get_position().y0, ax.get_position().y1)
            for ax in self.axes
        ]
        # bbox_to_anchor is reported in display units, so normalise by the figure
        # height before comparing against axes positions in figure coordinates.
        height_px = self.bbox.height
        captured["legends"] = [
            legend.get_bbox_to_anchor().y0 / height_px for legend in self.legends
        ]

    # plot_composite closes its figure, so the geometry has to be read on save.
    monkeypatch.setattr(Figure, "savefig", _capture)

    # An empty polygon list is enough: only the axes geometry is under test.
    plot_composite(
        frame,
        inputs["tree"],
        q_cols,
        tmp_path / "panel.png",
        k=3,
        annotation_fields=("biological_status", "admix_cluster"),
        map_layer={
            "table": pd.DataFrame(
                {
                    "label": ["China"],
                    "lat": [35.0],
                    "lon": [105.0],
                    "n_samples": [3],
                    **{f"frac_{c}": [1.0 / len(q_cols)] for c in q_cols},
                }
            ),
            "polygons": [],
        },
        figure_size=(12, 9),
    )

    panels = captured["panels"]
    assert len(panels) == 1 + 1 + 2 + 1, "bars, tree, two strips, map"
    # Authored top-down, so the map -- the last height entry -- ends up lowest.
    tops = [y1 for _x0, _y0, y1 in panels]
    assert tops == sorted(tops, reverse=True)
    # The map sits below every other panel, and nothing spills below the figure.
    assert all(y0 >= 0.0 for _x0, y0, _y1 in panels)

    lowest_panel = min(y0 for _x0, y0, _y1 in panels)
    assert captured["legends"], "the bottom band must hold legends"
    for anchor_y0 in captured["legends"]:
        assert anchor_y0 <= lowest_panel


def test_map_panel_fills_the_width_and_the_figure_grows_to_fit(tmp_path, monkeypatch):
    """The map must span the panel width, not shrink to fit a height weight.

    The map keeps ``aspect="equal"``, so weighting it too small made Matplotlib
    shrink the axes in both directions -- the map came out about half the canvas
    width. The panel height is now derived from ``extent`` and the figure grows
    taller instead of squeezing the other panels.
    """
    from matplotlib.figure import Figure

    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )
    captured: dict = {}

    def _capture(self, *args, **kwargs):
        width_in, height_in = self.get_size_inches()
        captured["size"] = (width_in, height_in)
        captured["panels"] = [ax.get_position() for ax in self.axes]

    monkeypatch.setattr(Figure, "savefig", _capture)

    extent = (-170.0, 180.0, -58.0, 78.0)
    plot_composite(
        frame,
        inputs["tree"],
        q_cols,
        tmp_path / "panel.png",
        k=3,
        annotation_fields=("biological_status",),
        map_layer={
            "table": pd.DataFrame(
                {
                    "label": ["China"],
                    "lat": [35.0],
                    "lon": [105.0],
                    "n_samples": [3],
                    **{f"frac_{c}": [1.0 / len(q_cols)] for c in q_cols},
                }
            ),
            "polygons": [],
            "extent": extent,
        },
        figure_size=(12.0, 5.0),
    )

    width_in, height_in = captured["size"]
    map_box = captured["panels"][-1]
    # Height is derived from the extent, so the figure must be taller than asked.
    span_x = extent[1] - extent[0]
    span_y = extent[3] - extent[2]
    # The box aspect matches the data aspect, so aspect="equal" cannot shrink it.
    assert abs((map_box.width * width_in) / (map_box.height * height_in)
               - span_x / span_y) < 0.02
    # Full panel width: the map box spans the same x range as the bars.
    assert abs(map_box.x0 - captured["panels"][0].x0) < 1e-9
    assert abs(map_box.width - captured["panels"][0].width) < 1e-9
    assert height_in > 12.0, "figure should grow, not squeeze the map"


def test_taxonomy_strip_is_not_capped_and_gets_its_own_colours(tmp_path):
    """Taxonomy must keep every level and colour each taxon distinctly.

    The panel is 97.5% Triticum aestivum subsp. aestivum, so the row exists only to
    make the handful of durum / sphaerococcum / fungicidum accessions findable.
    Folding them into "Other" at the default minimum count would delete the entire
    information content of the row.
    """
    from genetics.genomics.population.composite import (
        TAXONOMY_COLORS,
        _strip_colors,
        build_composite_table,
        DEFAULT_ANNOTATION_FIELDS,
    )

    assert "taxonomy" not in DEFAULT_ANNOTATION_FIELDS
    assert "evolution_classified" in DEFAULT_ANNOTATION_FIELDS

    levels = [
        "Triticum aestivum subsp. aestivum",
        "Triticum turgidum subsp. durum",
        "Triticum aestivum subsp. sphaerococcum",
        "Triticum fungicidum",
        "No data",
    ]
    colors = _strip_colors(levels, TAXONOMY_COLORS, fallback=("#111111", "#222222"))
    assert len(set(colors.values())) == len(levels), colors
    for level in levels:
        assert colors[level] == TAXONOMY_COLORS[level]

    # Rare taxa survive the default min_level_count: build the table and read back
    # the level report, which is what the published figure is drawn from.
    inputs = _inputs(tmp_path)
    tree = _write(tmp_path / "t.nwk", TREE)
    meta_path = _write(
        tmp_path / "meta.tax.tsv",
        "sample\tbiological_status\tcountry_name\tlocation_name\ttaxonomy\n"
        "S1\tTraditional cultivar/landrace\tChina\tHenan\tTriticum aestivum subsp. aestivum\n"
        "S2\tAdvanced or improved cultivar\tChina\tHebei\tTriticum turgidum subsp. durum\n"
        "S3\tTraditional cultivar/landrace\tTurkey\tAnkara\tTriticum fungicidum\n"
        "S4\t\tChina\t\t\n"
        "S5\tAdvanced or improved cultivar\tIran\tFars\tTriticum aestivum subsp. aestivum\n",
    )
    _frame, info, _q = build_composite_table(
        inputs["q"], inputs["clusters"], meta_path, tree, "x", k=3,
        annotation_fields=("taxonomy",),
    )
    assert info["taxonomy"]["n_folded"] == 0
    # Three named taxa in the fixture; the blank row is counted as missing, not as
    # a level, which is why the published report shows 4 levels and 44 missing.
    assert info["taxonomy"]["n_levels_kept"] == 3
    assert info["taxonomy"]["n_missing"] == 1


def test_evolution_strip_is_never_folded():
    """Every evolution class survives, however few accessions it holds.

    The strip is the biological content of the panel: folding "Durum" or
    "Domesticated emmer" into Other would remove the comparison the row exists to
    show, so the evolution axis is uncapped (``EVOLUTION_MIN_COUNT == 1`` and a level
    budget wide enough for every named class). A five-tip tree fixture cannot reach a
    count cut, so the capping rule itself is what is checked.
    """
    from genetics.genomics.population.composite import (
        EVOLUTION_COLORS,
        EVOLUTION_MAX_LEVELS,
        EVOLUTION_MIN_COUNT,
        _cap_levels,
        _strip_colors,
    )

    assert EVOLUTION_MIN_COUNT == 1
    series = pd.Series(
        ["Cultivar (CL)"] * 40
        + ["Landrace_EastAsian (LR_EA)"] * 2
        + ["Wild emmer (WE)"] * 1
    )
    capped, info = _cap_levels(
        series, max_levels=EVOLUTION_MAX_LEVELS, min_count=EVOLUTION_MIN_COUNT
    )
    assert set(capped) == {"Cultivar (CL)", "Landrace_EastAsian (LR_EA)", "Wild emmer (WE)"}
    assert info["n_folded"] == 0
    # The level budget has to be at least as wide as the curated palette, or a class
    # would be folded for being late in the count order rather than for being rare.
    assert EVOLUTION_MAX_LEVELS >= len(EVOLUTION_COLORS)

    levels = ["Cultivar (CL)", "Landrace_EastAsian (LR_EA)", "Wild emmer (WE)", "No data"]
    colors = _strip_colors(levels, EVOLUTION_COLORS, fallback=("#111111",))
    assert len(set(colors.values())) == len(levels), colors
    for level in levels[:-1]:
        assert colors[level] == EVOLUTION_COLORS[level]
    assert colors["No data"] != EVOLUTION_COLORS["Cultivar (CL)"]


def test_unnamed_taxonomy_level_takes_a_fallback_colour_not_grey(tmp_path):
    """A newly curated subspecies must not render like missing data."""
    from genetics.genomics.population.composite import TAXONOMY_COLORS, _strip_colors

    colors = _strip_colors(
        ["Triticum monococcum", "No data"],
        TAXONOMY_COLORS,
        fallback=("#8c6d31",),
    )
    assert colors["Triticum monococcum"] == "#8c6d31"
    assert colors["No data"] == TAXONOMY_COLORS["No data"]
    assert colors["Triticum monococcum"] != "#bdbdbd"


def test_highlight_marks_named_leaf_tips(tmp_path, capsys):
    import matplotlib.pyplot as plt

    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )
    out = tmp_path / "fig.png"
    plot_composite(
        frame,
        inputs["tree"],
        q_cols,
        out,
        k=3,
        figure_size=(10, 6),
        highlight={"S1": "#e41a1c", "S3": "#377eb8", "missing": "#000000"},
    )
    message = capsys.readouterr().out
    assert "highlight tips: 2 drawn, missing ['missing']" in message
    rgb = plt.imread(out)[..., :3]
    red = (rgb[..., 0] > 0.7) & (rgb[..., 1] < 0.35) & (rgb[..., 2] < 0.35)
    assert red.sum() > 10, "the highlighted tip marker is missing"


def test_support_class_buckets_the_three_thresholds():
    """Support is binned, not printed: a 5,000-tip panel has no room for labels."""
    from genetics.genomics.population.composite import support_class

    assert support_class("97") == "high"
    assert support_class("95") == "high"
    assert support_class("70") == "mid"
    assert support_class("94.9") == "mid"
    assert support_class("69.9") == "low"
    # An empty internal label is bootstrap_support's way of writing "below cut".
    assert support_class("") == "low"
    assert support_class(None) == "low"
    # A non-numeric label means the tree carries some other annotation.
    assert support_class("abc") == "unknown"


def test_support_class_accepts_fasttree_fraction_scale():
    """FastTree writes 0-1 support; reading that as a percentage inverts the class."""
    from genetics.genomics.population.composite import support_class

    assert support_class("1.000") == "high"
    assert support_class("0.992") == "high"
    assert support_class("0.95") == "high"
    assert support_class("0.80") == "mid"
    assert support_class("0.699") == "low"
    assert support_class("0.10") == "low"


def test_composite_colours_branches_by_support_when_the_tree_has_labels(tmp_path):
    """A support-annotated tree must reach the renderer, not be silently ignored."""
    inputs = _inputs(tmp_path)
    # The fixture tree has no internal labels; add support values to a copy.
    tree_text = Path(inputs["tree"]).read_text()
    labelled = tree_text.replace(")", ")90", 3)
    support_tree = tmp_path / "support.nwk"
    support_tree.write_text(labelled, encoding="utf-8")

    from matplotlib.figure import Figure

    captured = {}
    original_savefig = Figure.savefig

    def fake_savefig(self, filename, *args, **kwargs):
        if str(filename).endswith(".png"):
            captured["collections"] = [
                collection
                for ax in self.axes
                for collection in ax.collections
                if type(collection).__name__ == "LineCollection"
            ]
        return original_savefig(self, filename, *args, **kwargs)

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(Figure, "savefig", fake_savefig)
    try:
        plot_composite(
            build_composite_table(
                inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
            )[0],
            support_tree,
            ["Q1", "Q2", "Q3"],
            tmp_path / "s.png",
            k=3,
            annotation_fields=("biological_status",),
        )
    finally:
        monkeypatch.undo()

    colours = set()
    for collection in captured.get("collections", []):
        for colour in collection.get_colors():
            colours.add(tuple(round(float(c), 3) for c in colour[:3]))
    from genetics.genomics.population.composite import SUPPORT_COLORS

    expected_mid = SUPPORT_COLORS["mid"].lstrip("#")
    mid = tuple(round(int(expected_mid[i:i + 2], 16) / 255, 3) for i in (0, 2, 4))
    assert mid in colours, "the 90% branches should be drawn in the mid colour"


def test_composite_skips_support_colouring_on_a_bare_tree(tmp_path):
    """A raw rapidnj tree must not be painted as if every branch were weak."""
    inputs = _inputs(tmp_path)
    from matplotlib.figure import Figure

    message = []
    captured = {}
    original_savefig = Figure.savefig

    def fake_savefig(self, filename, *args, **kwargs):
        if str(filename).endswith(".png"):
            from genetics.genomics.population.composite import SUPPORT_COLORS

            weak = SUPPORT_COLORS["low"].lstrip("#")
            weak_rgb = tuple(round(int(weak[i:i + 2], 16) / 255, 3) for i in (0, 2, 4))
            captured["weak"] = any(
                tuple(round(float(c), 3) for c in colour[:3]) == weak_rgb
                for ax in self.axes
                for collection in ax.collections
                if type(collection).__name__ == "LineCollection"
                for colour in collection.get_colors()
            )
        return original_savefig(self, filename, *args, **kwargs)

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(Figure, "savefig", fake_savefig)
    monkeypatch.setattr("builtins.print", lambda *a, **k: message.append(" ".join(map(str, a))))
    try:
        plot_composite(
            build_composite_table(
                inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
            )[0],
            inputs["tree"],
            ["Q1", "Q2", "Q3"],
            tmp_path / "bare.png",
            k=3,
            annotation_fields=("biological_status",),
        )
    finally:
        monkeypatch.undo()
    assert captured.get("weak") is False
    assert not any("no internal labels" in text for text in message)


def _tree_segments(tmp_path: Path, newick: str, mode: str) -> list[tuple[float, ...]]:
    """Line segments actually handed to the tree axis, in drawing coordinates."""
    from matplotlib.figure import Figure

    leaves = leaf_names(parse_newick(newick))
    frame = pd.DataFrame({"sample": leaves, "Q1": 1.0, "Q2": 0.0, "Q3": 0.0})
    tree = _write(tmp_path / f"{mode}.nwk", newick)
    captured: dict = {}
    original = Figure.savefig

    def _capture(self, filename, *args, **kwargs):
        if str(filename).endswith(".png"):
            captured["segments"] = [
                tuple(round(float(value), 6) for value in segment.flatten())
                for segment in self.axes[1].collections[0].get_segments()
            ]
        return original(self, filename, *args, **kwargs)

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(Figure, "savefig", _capture)
    try:
        plot_composite(
            frame, tree, ["Q1", "Q2", "Q3"], tmp_path / f"{mode}.png",
            k=3, figure_size=(6, 4), annotation_fields=(), root_connector=mode,
        )
    finally:
        monkeypatch.undo()
    return sorted(captured["segments"])


@pytest.mark.parametrize(
    ("newick", "hides_root_bar"),
    [
        # auto's documented case: binary root, one tip + the rest of the tree.
        ("((S1:1,S2:1)X:1,R:2);", True),
        # Two tips: the bar is their only link.
        ("(S1:1,S2:1);", False),
        # Star root: every child is a tip, so keep the bar.
        ("(S1:1,S2:1,S3:1);", False),
        # One tip but two internal subtrees: the bar still links those subtrees.
        ("((S1:1,S2:1)X:1,(S3:1,S4:1)Y:1,R:2);", False),
        # Two internal subtrees and no tip child: keep the bar.
        ("((S1:1,S2:1)X:1,(S3:1,S4:1)Y:1);", False),
    ],
)
def test_root_connector_auto_drops_only_the_binary_one_tip_bar(
    tmp_path, newick, hides_root_bar
):
    """Auto must drop the root bar only for the documented binary one-tip case.

    The D-tree case is a binary root whose other child is the whole rest of the
    tree. A star or multifurcating root is different: there the bar is the only
    link between the remaining children. These checks compare the segments the
    renderer actually receives, so they do not depend on hard-coded coordinates.
    """
    always = _tree_segments(tmp_path, newick, "always")
    auto = _tree_segments(tmp_path, newick, "auto")

    if not hides_root_bar:
        assert auto == always
        return

    removed = [segment for segment in always if segment not in auto]
    assert len(removed) == 1, "auto must remove exactly the root bar"
    _x0, y0, _x1, y1 = removed[0]
    assert math.isclose(y0, y1), "only a horizontal connector may be removed"
    root_depth = min(min(segment[1], segment[3]) for segment in always)
    assert math.isclose(y0, root_depth), "the removed bar must be at root depth"

    # The lone tip's terminal branch is a real edge, not the root connector.
    always_vertical = {
        segment for segment in always if not math.isclose(segment[1], segment[3])
    }
    auto_vertical = {
        segment for segment in auto if not math.isclose(segment[1], segment[3])
    }
    assert auto_vertical == always_vertical


def test_root_connector_rejects_an_unknown_mode(tmp_path):
    from genetics.genomics.population.composite import plot_composite

    inputs = _inputs(tmp_path)
    frame = pd.read_csv(inputs["q"], sep="\t")
    with pytest.raises(ValueError, match="root_connector"):
        plot_composite(
            frame,
            inputs["tree"],
            ["Q1", "Q2", "Q3"],
            tmp_path / "bad.png",
            k=3,
            figure_size=(6, 4),
            root_connector="sometimes",
        )


def test_support_legend_names_the_actual_statistic():
    """FastTree writes SH-like support; calling it Bootstrap misstates the test."""
    from genetics.genomics.population.composite import support_labels

    assert support_labels("bootstrap")["high"] == "Bootstrap >= 95%"
    assert support_labels("sh-like")["high"] == "SH-like support >= 95%"
    assert support_labels("sh-like")["low"] == "SH-like support < 70%"
    assert support_labels("ufboot")["mid"] == "UFBoot 70-95%"


def test_length_axis_carries_tick_labels_in_tree_units(tmp_path):
    """A branch-length axis must state its scale, not only 'distance from root'."""
    from matplotlib.figure import Figure

    inputs = _inputs(tmp_path)
    frame, _, q_cols = build_composite_table(
        inputs["q"], inputs["clusters"], inputs["meta"], inputs["tree"], "x", k=3
    )
    captured: dict = {}
    original = Figure.savefig

    def fake_savefig(self, filename, *args, **kwargs):
        if str(filename).endswith(".png"):
            tree_ax = self.axes[1]
            captured["ticks"] = [t.get_text() for t in tree_ax.get_yticklabels()]
        return original(self, filename, *args, **kwargs)

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(Figure, "savefig", fake_savefig)
    try:
        plot_composite(
            frame, inputs["tree"], q_cols, tmp_path / "len.png", k=3,
            annotation_fields=("biological_status",), branch_scale="length",
        )
    finally:
        monkeypatch.undo()
    ticks = captured["ticks"]
    assert ticks, "the length axis should print the tree's own units"
    values = [float(t) for t in ticks]
    assert values == sorted(values)
    assert values[-1] > values[0]
