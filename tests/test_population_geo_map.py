"""Pie map of ancestry by origin: centroid lookup, aggregation and rendering."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")

from genetics.genomics.population.geo_map import (  # noqa: E402
    AREA_COARSE_LAND,
    LAND_COLOR,
    aggregate_ancestry,
    draw_polygons_on_axes,
    load_aliases,
    load_centroids,
    load_country_polygons,
    load_polygon_name_aliases,
    normalize_country,
    normalize_place,
    plot_pie_map,
    resolve_polygon_area,
    run_ancestry_map,
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


CENTROIDS = """level\tcountry\tplace\tlat\tlon
country\tChina\t\t35.0\t103.0
country\tTurkey\t\t39.0\t35.2
country\tUnited States\t\t39.8\t-98.5
place\tChina\tHenan\t33.9\t113.6
place\tChina\tHebei\t38.04\t114.5
place\tTurkey\tAnkara\t39.9\t32.9
"""

ALIASES = """alias_type\traw\tcanonical
country\tUnitedStates\tUnited States
country\tCzechRepoublic\tCzech Republic
place\tAdiyaman\tAdıyaman
cn_province\t河南\tHenan
cn_province\t河北\tHebei
"""

Q = """sample\tQ1\tQ2\tQ3
S1\t0.90\t0.05\t0.05
S2\t0.10\t0.85\t0.05
S3\t0.05\t0.05\t0.90
S4\t0.20\t0.20\t0.60
"""

META = """sample\tcountry_name\tlocation_name
S1\tChina\tHenan
S2\tChina\tHebei
S3\tUnitedStates\t
S4\tChina\t
"""

GEOJSON = """{"type":"FeatureCollection","features":[
 {"type":"Feature","geometry":{"type":"Polygon","coordinates":
  [[[100.0,30.0],[110.0,30.0],[110.0,40.0],[100.0,40.0],[100.0,30.0]]]}},
 {"type":"Feature","geometry":{"type":"MultiPolygon","coordinates":
  [[[[20.0,35.0],[30.0,35.0],[30.0,42.0],[20.0,42.0],[20.0,35.0]]]]}}
]}"""


def _inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "centroids": _write(tmp_path / "geo_centroids.tsv", CENTROIDS),
        "aliases": _write(tmp_path / "geo_aliases.tsv", ALIASES),
        "q": _write(tmp_path / "x.admixture.k3.Q.tsv", Q),
        "meta": _write(tmp_path / "meta.tsv", META),
        "geojson": _write(tmp_path / "map.geojson", GEOJSON),
    }


def test_load_centroids_separates_levels(tmp_path):
    centroids = load_centroids(_inputs(tmp_path)["centroids"])
    assert centroids["country"]["China"] == (35.0, 103.0)
    assert centroids["place"][("China", "Henan")] == (33.9, 113.6)
    # A country entry must not leak into the place table.
    assert ("China", "") not in centroids["place"]


def test_normalize_country_handles_db_spellings(tmp_path):
    aliases = load_aliases(_inputs(tmp_path)["aliases"])
    assert normalize_country("UnitedStates", aliases) == "United States"
    assert normalize_country("United States", aliases) == "United States"
    # Collapsed spelling resolves even without an explicit alias entry.
    assert normalize_country("United  States", aliases) == "United States"
    assert normalize_country("", aliases) == ""


def test_normalize_country_survives_missing_values(tmp_path):
    aliases = load_aliases(_inputs(tmp_path)["aliases"])
    # pandas gives NaN for missing cells; it must not raise.
    assert normalize_country(float("nan"), aliases) == ""


def test_normalize_place_prefixes_chinese_province(tmp_path):
    centroids = load_centroids(_inputs(tmp_path)["centroids"])
    aliases = load_aliases(_inputs(tmp_path)["aliases"])
    # A Chinese university name carries the province as a prefix.
    assert normalize_place("China", "河南农业大学", aliases, centroids["place"]) == "Henan"
    assert normalize_place("China", "Henan", aliases, centroids["place"]) == "Henan"
    # Unknown place falls back to the empty string, not to a wrong province.
    assert normalize_place("China", "Atlantis", aliases, centroids["place"]) == ""


def test_aggregate_ancestry_uses_province_when_known(tmp_path):
    inputs = _inputs(tmp_path)
    centroids = load_centroids(inputs["centroids"])
    aliases = load_aliases(inputs["aliases"])
    table = aggregate_ancestry(
        pd.read_csv(inputs["q"], sep="\t"),
        pd.read_csv(inputs["meta"], sep="\t"),
        centroids,
        aliases,
        level="place",
    )
    labels = dict(zip(table["label"], table["n_samples"]))
    assert labels["Henan, China"] == 1
    assert labels["Hebei, China"] == 1
    # S4 has no province, so it lands on the China country centroid.
    assert labels["China"] == 1
    assert labels["United States"] == 1
    assert len(table) == 4


def test_aggregate_ancestry_country_level_merges_provinces(tmp_path):
    inputs = _inputs(tmp_path)
    centroids = load_centroids(inputs["centroids"])
    aliases = load_aliases(inputs["aliases"])
    table = aggregate_ancestry(
        pd.read_csv(inputs["q"], sep="\t"),
        pd.read_csv(inputs["meta"], sep="\t"),
        centroids,
        aliases,
        level="country",
    ).set_index("label")
    # All three Chinese samples collapse onto one pie at the country centroid.
    assert len(table) == 2
    assert int(table.loc["China", "n_samples"]) == 3
    assert table.loc["China", "lat"] == pytest.approx(35.0)


def test_aggregate_ancestry_sums_ancestry_within_a_location(tmp_path):
    inputs = _inputs(tmp_path)
    centroids = load_centroids(inputs["centroids"])
    aliases = load_aliases(inputs["aliases"])
    table = aggregate_ancestry(
        pd.read_csv(inputs["q"], sep="\t"),
        pd.read_csv(inputs["meta"], sep="\t"),
        centroids, aliases, level="country",
    ).set_index("label")
    row = table.loc["China"]
    # Fractions are renormalised across the summed Q values of the location.
    total = sum(row[f"frac_Q{i}"] for i in (1, 2, 3))
    assert total == pytest.approx(1.0)
    assert row["n_samples"] == 3


def test_aggregate_ancestry_rejects_unknown_level(tmp_path):
    inputs = _inputs(tmp_path)
    with pytest.raises(ValueError, match="level must be"):
        aggregate_ancestry(
            pd.read_csv(inputs["q"], sep="\t"),
            pd.read_csv(inputs["meta"], sep="\t"),
            load_centroids(inputs["centroids"]),
            load_aliases(inputs["aliases"]),
            level="province",
        )


def test_load_country_polygons_reads_named_features(tmp_path):
    """Each feature carries its rings plus the names needed for area lookup."""
    polygons = load_country_polygons(_inputs(tmp_path)["geojson"])
    assert len(polygons) == 2
    for record in polygons:
        assert set(record) >= {"name", "names", "rings"}
        assert record["rings"]
        assert all(ring.shape[1] == 2 for ring in record["rings"])


def test_resolve_polygon_area_uses_every_name(tmp_path):
    """Natural Earth spells some countries differently; both labels are tried."""
    polygons = [
        {"name": "Czechia", "names": ["Czechia", "Czechia"], "rings": [np.zeros((3, 2))]},
        {"name": "Mexico", "names": ["Mexico", "Mexico"], "rings": [np.zeros((3, 2))]},
        {"name": "Atlantis", "names": ["Atlantis"], "rings": [np.zeros((3, 2))]},
    ]
    area_map = {"Czech Republic": "Europe", "Mexico": "Americas"}
    resolved = resolve_polygon_area(
        polygons, area_map, name_aliases={"Czechia": "Czech Republic"}
    )
    assert resolved == {"Czechia": "Europe", "Mexico": "Americas"}
    # A feature outside the cohort is simply absent, so it stays neutral.
    assert "Atlantis" not in resolved


def test_resolve_polygon_area_matches_without_an_alias(tmp_path):
    """Spacing differences resolve without needing an alias row."""
    polygons = [
        {"name": "United Kingdom", "names": ["United Kingdom"], "rings": [np.zeros((3, 2))]}
    ]
    resolved = resolve_polygon_area(
        polygons,
        {"UnitedKingdom": "Europe"},
        {"country": {}, "place": {}, "cn_province": {}},
    )
    assert resolved == {"United Kingdom": "Europe"}


def test_land_is_tinted_by_area_and_ocean_left_transparent(tmp_path):
    """Land fill must take an area colour; the ocean must not be painted at all."""
    from matplotlib.patches import Polygon as MplPolygon

    from genetics.genomics.population.geo_map import _blend_toward_white

    polygons = load_country_polygons(_inputs(tmp_path)["geojson"])
    polygons[0]["name"] = "China"
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    draw_polygons_on_axes(
        ax,
        polygons,
        area_of={"China": "East Asia"},
        area_colors=AREA_COARSE_LAND,
    )
    patches = [p for p in ax.patches if isinstance(p, MplPolygon)]
    assert patches
    expected = _blend_toward_white(AREA_COARSE_LAND["East Asia"], 0.2)
    from matplotlib.colors import to_hex

    # The matched country takes the lightened area colour; the other stays neutral.
    assert to_hex(patches[0].get_facecolor()) == expected
    assert to_hex(patches[-1].get_facecolor()) == LAND_COLOR
    # No axes-level ocean fill: a painted sea competed with the pies.
    assert ax.get_facecolor()[3] in (0.0, 1.0)
    assert to_hex(ax.get_facecolor()) != to_hex("#dfeaf2")
    plt.close(fig)


def test_plot_pie_map_draws_component_colours(tmp_path):
    inputs = _inputs(tmp_path)
    from genetics.genomics.population.tree_plot import COMPONENT_COLORS

    centroids = load_centroids(inputs["centroids"])
    aliases = load_aliases(inputs["aliases"])
    table = aggregate_ancestry(
        pd.read_csv(inputs["q"], sep="\t"),
        pd.read_csv(inputs["meta"], sep="\t"),
        centroids, aliases, level="country",
    )
    out = tmp_path / "map.png"
    plot_pie_map(
        table,
        load_country_polygons(inputs["geojson"]),
        out,
        q_cols=["Q1", "Q2", "Q3"],
        k=3,
        figure_size=(8, 5),
    )
    assert out.exists()

    import matplotlib.pyplot as plt

    rgb = plt.imread(out)[..., :3].reshape(-1, 3)
    painted = [
        int((np.abs(rgb - np.array([int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)])).sum(axis=1) < 0.06).sum())
        for c in COMPONENT_COLORS[:3]
    ]
    # All three components must appear: Q1 in China, Q3 in the US pie.
    assert all(n > 0 for n in painted), painted


def test_pies_are_translucent_by_default(tmp_path):
    """Dense regions force overlap, so pies must be see-through, not opaque.

    A fully opaque default hid whichever pie was drawn underneath, and made an
    outlying one-sample pie look as prominent as the Chinese core.
    """
    inputs = _inputs(tmp_path)
    centroids = load_centroids(inputs["centroids"])
    aliases = load_aliases(inputs["aliases"])
    table = aggregate_ancestry(
        pd.read_csv(inputs["q"], sep="\t"),
        pd.read_csv(inputs["meta"], sep="\t"),
        centroids, aliases, level="country",
    )

    import matplotlib.pyplot as plt
    from matplotlib.patches import Wedge

    from genetics.genomics.population.geo_map import draw_pies_on_axes

    fig, ax = plt.subplots()
    draw_pies_on_axes(ax, table, q_cols=["Q1", "Q2", "Q3"], alpha=0.55)
    wedges = [p for p in ax.patches if isinstance(p, Wedge)]
    assert wedges
    # The alpha must reach the artists, not just the signature.
    assert all(w.get_alpha() == pytest.approx(0.55) for w in wedges)
    plt.close(fig)


def test_default_pie_radii_are_small_and_flat():
    """The smallest pies must be much smaller than the largest."""
    import inspect

    from genetics.genomics.population.geo_map import draw_pies_on_axes, plot_pie_map

    # Opacity is asserted separately; this test is only about the size scale.
    for func in (draw_pies_on_axes, plot_pie_map):
        params = inspect.signature(func).parameters
        max_r = params["max_radius"].default
        min_r = params["min_radius"].default
        assert min_r < max_r / 5, f"{func.__name__}: min {min_r} vs max {max_r}"


def test_run_ancestry_map_end_to_end(tmp_path):
    inputs = _inputs(tmp_path)
    paths = run_ancestry_map(
        inputs["q"], inputs["meta"], inputs["centroids"],
        inputs["aliases"], inputs["geojson"], "x", k=3, level="country",
    )
    assert paths["table"].exists()
    assert paths["figure"].exists()
    table = pd.read_csv(paths["table"], sep="\t")
    assert "n_samples" in table.columns
    assert table["n_samples"].sum() == 4


def test_run_ancestry_map_can_skip_the_table(tmp_path):
    """Extra map frames must not republish a byte-identical aggregation table."""
    inputs = _inputs(tmp_path)
    paths = run_ancestry_map(
        inputs["q"], inputs["meta"], inputs["centroids"],
        inputs["aliases"], inputs["geojson"], "x", k=3, level="country",
        write_table=False,
    )
    assert "table" not in paths
    assert paths["figure"].exists()


def test_world_area_table_covers_all_land_except_the_uninhabited_south():
    """Every basemap country is classified, so no land is left reading "no data".

    Antarctica and the French Southern Territories are the only exceptions: neither
    is a country in the demographic sense and neither grows wheat.
    """
    from pathlib import Path

    resource = Path(__file__).resolve().parents[1] / "src" / "resource" / "popstruct"
    table = resource / "world_area_classification.tsv"
    frame = pd.read_csv(table, sep="\t")
    assert set(frame["area_coarse"]) == {
        "West Asia", "South & Central Asia", "East Asia", "Europe",
        "Africa", "Americas", "Oceania",
    }
    assert frame["country"].is_unique

    polygons = load_country_polygons(resource / "ne_110m_admin_0_countries.geojson")
    area_of = resolve_polygon_area(
        polygons,
        dict(zip(frame["country"], frame["area_coarse"])),
        load_aliases(resource / "geo_aliases.tsv"),
        load_polygon_name_aliases(resource / "ne_polygon_names.tsv"),
    )
    uncovered = {p["name"] for p in polygons} - set(area_of) - {
        "Antarctica", "French Southern and Antarctic Lands",
    }
    assert not uncovered, uncovered


def test_natural_earth_spellings_lose_to_a_direct_table_lookup():
    """``Czechia`` must resolve directly, not via the germplasm alias chain.

    Applying the alias first rewrote it to "Czech Republic" and then missed both
    keys, which left the country uncoloured on the map.
    """
    polygons = [{"name": "Czechia", "names": ["Czechia"], "rings": []}]
    area_of = resolve_polygon_area(
        polygons,
        {"Czechia": "Europe"},
        {},
        {"Czechia": "Czech Republic"},
    )
    assert area_of == {"Czechia": "Europe"}
