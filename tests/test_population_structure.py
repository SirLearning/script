"""PCA panels built from a cohort metadata table."""

from pathlib import Path

import pandas as pd
import pytest

from genetics.genomics.population.structure import (
    NA_LABEL,
    OTHER_LABEL,
    attach_cohort_meta,
    cap_categories,
    load_cohort_pca,
    plot_cohort_pca,
    run_cohort_pca_panels,
    summarize_cohort_pca,
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


# PLINK2 writes a header with #FID/#IID; load_plink_eigenvec renames to Sample.
EIGENVEC = """#FID\tIID\tPC1\tPC2\tPC3
P0001\tP0001\t-0.10\t0.02\t0.01
P0002\tP0002\t-0.08\t0.03\t0.00
P0003A\tP0003A\t0.20\t-0.05\t-0.01
P0004\tP0004\t0.22\t-0.06\t0.02
"""

EIGENVAL = """4.0
2.0
1.0
"""

META = """sample\tcohort\tploidy\tin_structure\tgermplasm_name_cn\tcombine_final_name\tdup_group_size\tgenome_mean\tcountry_name\tbiological_status
P0001\tWAP\tAABBDD\tTrue\t陕优229\tP0001\t1\t3.2\tChina\tAdvanced or improved cultivar
P0002\tWAP\tAABBDD\tTrue\t豫农982\tP0002\t1\t2.9\tChina\tTraditional cultivar/landrace
P0003A\tWAP\tAABBDD\tTrue\tZ39\tP0003\t2\t2.5\tChina\t
P0004\tWAP\tAABBDD\tFalse\tX\tP0004\t1\t0.4\t\t
"""


def _inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "eigenvec": _write(tmp_path / "cohort.pca.eigenvec", EIGENVEC),
        "eigenval": _write(tmp_path / "cohort.pca.eigenval", EIGENVAL),
        "meta": _write(tmp_path / "wap.sample.popstruct.meta.tsv", META),
    }


def test_load_cohort_pca_normalises_sample_column(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, eigen = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    assert "Sample" in pcs.columns
    assert pcs["Sample"].tolist() == ["P0001", "P0002", "P0003A", "P0004"]
    assert eigen["PC"].tolist()[:3] == ["PC1", "PC2", "PC3"]
    assert eigen["ExplainedVarianceRatio"].tolist() == pytest.approx([4 / 7, 2 / 7, 1 / 7])


def test_attach_cohort_meta_drops_qc_failures(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, _ = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    joined = attach_cohort_meta(pcs, inputs["meta"], in_structure_only=True)
    # P0004 is in_structure=False and must not appear.
    assert joined["Sample"].tolist() == ["P0001", "P0002", "P0003A"]


def test_attach_cohort_meta_marks_missing_labels(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, _ = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    joined = attach_cohort_meta(
        pcs, inputs["meta"], dimensions=("country_name", "biological_status")
    ).set_index("Sample")
    # Empty status in the source table becomes an explicit level, not NaN.
    assert joined.loc["P0003A", "biological_status"] == NA_LABEL
    assert joined.loc["P0001", "country_name"] == "China"


def test_attach_cohort_meta_buckets_duplicates_and_depth(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, _ = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    joined = attach_cohort_meta(
        pcs, inputs["meta"], dimensions=("dup_group_size", "depth_tier")
    ).set_index("Sample")
    assert joined.loc["P0001", "dup_group_size_tier"] == "singleton"
    assert joined.loc["P0003A", "dup_group_size_tier"] == "pair"
    # 3.2x -> 3-5x band, 2.9x -> 2-3x band
    assert joined.loc["P0001", "depth_tier"] == "3-5x"
    assert joined.loc["P0002", "depth_tier"] == "2-3x"


def test_cap_categories_folds_the_tail():
    series = pd.Series(["a"] * 5 + ["b"] * 4 + ["c"] * 3 + ["d"] * 2 + ["e"] * 1)
    capped, levels = cap_categories(series, max_categories=3)
    assert levels[:3] == ["a", "b", "c"]
    assert levels[-1] == OTHER_LABEL
    assert (capped == OTHER_LABEL).sum() == 3
    assert set(capped) == {"a", "b", "c", OTHER_LABEL}


def test_cap_categories_keeps_all_when_under_limit():
    series = pd.Series(["a", "b", "b"])
    capped, levels = cap_categories(series, max_categories=5)
    assert OTHER_LABEL not in set(capped)
    assert set(levels) == {"a", "b"}


def test_plot_cohort_pca_writes_one_panel_per_dimension(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, eigen = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    joined = attach_cohort_meta(
        pcs, inputs["meta"], dimensions=("country_name", "biological_status")
    )
    written = plot_cohort_pca(
        joined,
        eigen,
        str(tmp_path / "wap.wholegenome"),
        dimensions=("country_name", "biological_status"),
    )
    names = sorted(path.name for path in written)
    assert names == [
        "wap.wholegenome.pca.biological_status.png",
        "wap.wholegenome.pca.country_name.png",
        "wap.wholegenome.pca.variance.png",
    ]
    for path in written:
        assert path.exists() and path.stat().st_size > 0


def test_plot_cohort_pca_skips_absent_dimension(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, eigen = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    written = plot_cohort_pca(
        pcs,
        eigen,
        str(tmp_path / "wap.wholegenome"),
        dimensions=("country_name", "not_a_column"),
    )
    assert not any("not_a_column" in path.name for path in written)


def test_summarize_cohort_pca_counts_each_level(tmp_path):
    inputs = _inputs(tmp_path)
    pcs, eigen = load_cohort_pca(inputs["eigenvec"], inputs["eigenval"])
    joined = attach_cohort_meta(
        pcs, inputs["meta"], dimensions=("country_name", "biological_status")
    )
    paths = summarize_cohort_pca(
        joined, eigen, str(tmp_path / "wap.wholegenome"),
        dimensions=("country_name", "biological_status"),
    )
    summary = pd.read_csv(paths["summary"], sep="\t")
    countries = summary.loc[summary["dimension"] == "country_name"].set_index("level")
    assert int(countries.loc["China", "n"]) == 3
    # The variance table keeps all PCs so the scree figure can use it.
    variance = pd.read_csv(paths["variance"], sep="\t")
    assert len(variance) == 3


def test_run_cohort_pca_panels_end_to_end(tmp_path):
    inputs = _inputs(tmp_path)
    paths = run_cohort_pca_panels(
        inputs["eigenvec"],
        inputs["eigenval"],
        inputs["meta"],
        str(tmp_path / "wap.wholegenome"),
        dimensions=("country_name",),
    )
    assert paths["scores"].exists()
    assert paths["summary"].exists()
    scores = pd.read_csv(paths["scores"], sep="\t")
    assert len(scores) == 3  # QC-failing sample dropped


def test_biological_status_panel_reuses_the_composite_gradient():
    """The PCA panel and the composite strip must colour a status identically.

    A reader puts these two figures side by side, so a landrace sample has to be the
    same red in both. The gradient also must not be handed out positionally: the
    ordering encodes domestication intensity, and a rare class must not take the
    deep-blue "improved cultivar" colour.
    """
    from genetics.genomics.population.composite import STATUS_COLORS
    from genetics.genomics.population.structure import _palette

    levels = [
        "Advanced or improved cultivar",
        "Traditional cultivar/landrace",
        "Other genetic stocks",
        "Breeding/research material",
        "Genetic stock",
        NA_LABEL,
    ]
    colors = _palette(levels, "biological_status")
    for level in levels:
        assert colors[level] == STATUS_COLORS[level], level

    # Red end stays red and the blue end stays blue regardless of input order.
    reversed_colors = _palette(list(reversed(levels)), "biological_status")
    assert reversed_colors == colors


def test_status_gradient_single_definition():
    """composite must re-export the shared table, not keep its own copy."""
    from genetics.genomics.population import palettes
    from genetics.genomics.population.composite import STATUS_COLORS

    assert STATUS_COLORS is palettes.STATUS_COLORS


def test_other_dimensions_keep_the_categorical_palette():
    """Only biological_status moves to the gradient; country stays categorical."""
    from genetics.genomics.population.structure import _palette

    colors = _palette(["Advanced or improved cultivar", "China"], "country_name")
    assert colors["China"] != colors["Advanced or improved cultivar"]
    # A status label appearing under another dimension is treated as an ordinary
    # level, not silently coloured by the gradient.
    assert colors["Advanced or improved cultivar"] == _palette(
        ["Advanced or improved cultivar"], "country_name"
    )["Advanced or improved cultivar"]


def test_evolution_palette_matches_the_composite_strip():
    """The same evolution class must be the same colour on the PCA and the strip."""
    from genetics.genomics.population import palettes
    from genetics.genomics.population.composite import EVOLUTION_COLORS as strip_colors
    from genetics.genomics.population.structure import _palette

    # One table, re-exported rather than copied, so the two figures cannot drift.
    assert strip_colors is palettes.EVOLUTION_COLORS

    levels = ["Cultivar (CL)", "Landrace_EastAsian (LR_EA)", "Wild emmer (WE)"]
    colors = _palette(levels, "evolution_classified")
    for level in levels:
        assert colors[level] == strip_colors[level]


def test_evolution_palette_gives_an_unknown_class_a_spare_colour():
    """A class curated after this table was written must not borrow a named colour."""
    from genetics.genomics.population.palettes import EVOLUTION_COLORS
    from genetics.genomics.population.structure import _palette

    levels = ["Cultivar (CL)", "Brand new landrace"]
    colors = _palette(levels, "evolution_classified")
    assert colors["Brand new landrace"] not in set(EVOLUTION_COLORS.values())
    assert colors["Brand new landrace"] != colors["Cultivar (CL)"]


def test_evolution_class_is_a_default_pca_dimension():
    from genetics.genomics.population.structure import DEFAULT_COLOR_DIMENSIONS

    assert "evolution_classified" in DEFAULT_COLOR_DIMENSIONS
    # The MCPD status stays first among the biological axes: it is the label the
    # germplasm export is most complete for.
    assert DEFAULT_COLOR_DIMENSIONS.index("biological_status") < (
        DEFAULT_COLOR_DIMENSIONS.index("evolution_classified")
    )


def test_status_palette_tolerates_spacing_and_case():
    from genetics.genomics.population.palettes import status_color

    canonical = status_color("Traditional cultivar/landrace")
    assert status_color("traditional cultivar / landrace") == canonical
    assert status_color("LANDrace") == canonical
    assert status_color("not a status") is None


def test_unsure_and_natural_status_have_axis_colours():
    """The merged export writes "unsure" and "Natural" as literal status strings.

    Both reach the figure: 1,135 of the 5,475 A-panel samples carry "unsure", and
    161 records are "Natural" (wild emmer, strangulata). Leaving them out of the
    table would hand them the first colours of the categorical ramp, which reads as
    a position on the domestication axis.
    """
    from genetics.genomics.population.palettes import status_color

    # Every "unsure ..." variant shares one neutral colour, distinct from the greys
    # reserved for "Other" (unclassified) and "No data" (no record at all).
    unsure = status_color("unsure")
    assert unsure is not None
    assert status_color("unsure Persian wheat") == unsure
    assert len({unsure, status_color("Other"), status_color("No data")}) == 3
    # Natural is the wild end, so it must be a deeper red than a landrace, not grey.
    def channels(hex_value: str) -> tuple[int, int, int]:
        return tuple(int(hex_value[i : i + 2], 16) for i in (1, 3, 5))

    natural = status_color("Natural")
    landrace = status_color("Traditional cultivar/landrace")
    assert natural is not None and natural != landrace
    natural_rgb, landrace_rgb = channels(natural), channels(landrace)
    # Both read as red rather than neutral: the red channel dominates.
    assert natural_rgb[0] > 2 * max(natural_rgb[1], natural_rgb[2])
    assert landrace_rgb[0] > 2 * max(landrace_rgb[1], landrace_rgb[2])
    # And Natural is the darker, more saturated end of the ramp.
    assert sum(natural_rgb) < sum(landrace_rgb)


def test_pinned_palette_survives_level_order():
    """A pinned level must keep one colour across sub-genomes.

    The default palette is handed out in level order, and level order follows
    counts, so a project ranked third in A and fifth in D would otherwise change
    colour between the two PCA panels. Pinning fixes the colour and leaves every
    unpinned level on the default palette.
    """
    from genetics.genomics.population.structure import _palette

    levels_a = ["Watkins", "VMap3", "IPK"]
    levels_d = ["VMap3", "Watkins", "IPK"]
    pinned = {"Watkins": "#111111", "VMap3": "#222222"}
    colors_a = _palette(levels_a, "population", overrides=pinned)
    colors_d = _palette(levels_d, "population", overrides=pinned)
    assert colors_a["Watkins"] == colors_d["Watkins"] == "#111111"
    assert colors_a["VMap3"] == colors_d["VMap3"] == "#222222"
    # Unpinned levels still come from the categorical palette, not from "No data".
    assert colors_a["IPK"] not in {"#111111", "#222222", "#bdbdbd"}
    # Without overrides the assignment is positional, which is why pinning exists.
    assert (
        _palette(levels_a, "population")["Watkins"]
        != _palette(levels_d, "population")["Watkins"]
    )


def test_max_categories_table_lets_one_dimension_keep_every_level():
    """evolution_classified must not fold its curated classes into Other.

    The panel exists to separate seven landrace regions, the domesticated
    non-bread wheats and the D-donor lineage; a shared 8-level cap hid 29 of the
    37 classes. A per-dimension table lets that one dimension stay complete while
    the noisy dimensions remain legible.
    """
    from genetics.genomics.population.structure import resolve_max_categories

    table = {"evolution_classified": 64}
    assert resolve_max_categories(table, "evolution_classified") == 64
    # Anything not named keeps the default, so the other panels are unchanged.
    assert resolve_max_categories(table, "biological_status") == 8
    assert resolve_max_categories(table, "ploidy", default=10) == 10
    # An int still applies to every dimension.
    assert resolve_max_categories(12, "evolution_classified") == 12


def test_evolution_palette_gives_each_level_its_own_colour():
    """Two classes sharing a colour would merge two taxa in the legend.

    The four `unsure` spellings are the one deliberate exception: they all state the
    same unknown, so they normalise onto one level and one slate. The comparison is
    therefore over canonical levels, not over the raw label strings.
    """
    from genetics.genomics.population.palettes import normalize_evolution_level
    from genetics.genomics.population.structure import _palette

    levels = [
        "Cultivar (CL)",
        "Landrace_European (LR_EU)",
        "Landrace_EastAsian (LR_EA)",
        "Landrace (LR)",
        "Wild emmer (WE)",
        "Domesticated emmer (DE)",
        "strangulata (L2)",
        "Durum",
        "Spelt",
        "unsure",
        "unsure Wild emmer (WE)",
        "unsure Persian wheat",
        "corrected AA",
        "corrected AABB",
    ]
    colors = _palette(levels, "evolution_classified")
    canonical = {normalize_evolution_level(level) for level in levels}
    distinct = {colors[level] for level in levels}
    assert len(distinct) == len(canonical), colors
    # The unsure spellings must resolve to exactly one colour.
    unsure = {colors[level] for level in levels if str(level).lower().startswith("unsure")}
    assert len(unsure) == 1
    # Cultivars stay blue and wild relatives stay off that hue, so the families
    # remain readable next to the status strip.
    assert colors["Cultivar (CL)"] == "#2f6fb5"


def test_unsure_variants_collapse_to_one_level_and_one_colour():
    """"unsure (no study)" and "unsure <type>" all mean the same unknown."""
    from genetics.genomics.population.palettes import (
        evolution_color,
        normalize_evolution_level,
    )

    assert normalize_evolution_level("unsure (no biological status)") == "unsure"
    assert normalize_evolution_level("unsure (no Watkins group)") == "unsure"
    assert normalize_evolution_level("unsure Wild emmer (WE)") == "unsure"
    assert normalize_evolution_level("Durum") == "Durum"
    colours = {
        evolution_color(level)
        for level in (
            "unsure",
            "unsure (no biological status)",
            "unsure Persian wheat",
        )
    }
    assert len(colours) == 1


def test_evolution_legend_follows_the_evolution_axis():
    """Wild relatives must sit above landraces, landraces above cultivars."""
    from genetics.genomics.population.structure import order_evolution_levels

    shuffled = [
        "Cultivar (CL)",
        "Landrace (LR)",
        "Durum",
        "Wild emmer (WE)",
        "unsure",
        "Other",
        "Landrace_EastAsian (LR_EA)",
    ]
    ordered = order_evolution_levels(shuffled)
    assert ordered.index("Wild emmer (WE)") < ordered.index("Durum")
    assert ordered.index("Durum") < ordered.index("Landrace (LR)")
    assert ordered.index("Landrace (LR)") < ordered.index("Cultivar (CL)")
    # Synthetic levels stay at the end so they never interrupt the axis.
    assert ordered[-2:] == ["Other", "unsure"] or ordered[-1] == "Other"


def test_small_root_clade_moves_to_the_right_edge():
    """A single divergent tip hanging off the root must not split the panel."""
    from genetics.genomics.population.tree import (
        leaf_names,
        parse_newick,
        rotate_children_by_label,
    )

    # Root has a lone tip on the left and a big clade on the right.
    text = "((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05,OUT:0.4);"
    root = parse_newick(text)
    labels = {"A": "C1", "B": "C1", "C": "C2", "D": "C2", "OUT": "C0"}
    order = rotate_children_by_label(root, labels, small_clade_to_end=True)
    assert order[-1] == "OUT", order
    assert len(order) == 5
