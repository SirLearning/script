"""World pie map of ADMIXTURE ancestry by sample origin.

Each pie sits on the origin of its samples — province centroid when the province
is known, country centroid otherwise — and its slices are the summed ancestry of
the samples at that location. A pie is therefore an *aggregate* of the samples
there, not a single individual.

Implementation notes:

* No cartopy/geopandas/shapely on this host, so the basemap is drawn directly
  from Natural Earth country polygons in an equirectangular projection. At
  world scale the projection distortion is acceptable and, unlike a raster
  basemap, it needs no network at run time: the GeoJSON is versioned under
  ``src/resource/popstruct/``.
* Plate Carrée is used rather than Equal Earth because the pies are round symbols
  on a background, so area fidelity matters less than keeping the pie shapes
  circular. A map whose pies are ellipses misrepresents every proportion visually.
* Pies above ``group_threshold`` samples of separation are avoided by jitter only
  as a last resort; the preferred mechanism is aggregation to the coarsest level
  that keeps pies distinguishable (``level`` = country or place).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.io import load_df_from_tsv, save_df_to_tsv
from .tree_plot import COMPONENT_COLORS

NO_DATA_COLOR = "#d9d9d9"

# Basemap colours. The ocean is left unpainted so the figure background shows
# through: a blue sea competed with the ancestry pies, which are the data.
LAND_COLOR = "#f0efec"          # a country the cohort does not cover
BORDER_COLOR = "#b8b3a8"

# Low-saturation palette for the coarse areas. Deliberately muted: land fill and
# the area_coarse strip both use it, and both sit under saturated ancestry pies, so
# a strong hue here would be mistaken for a component colour.
# Land tints for the basemap: the same seven hues as AREA_COARSE_COLORS, so land and
# strip correspond. They are opaque, not translucent, and only lightly softened at
# draw time (``lighten``): a translucent land let the sea show through and made the
# whole map look washed out.
AREA_COARSE_LAND = {
    "West Asia": "#d6c3a5",
    "South & Central Asia": "#c9c99f",
    "East Asia": "#a9c3a5",
    "Europe": "#a7bdd2",
    "Africa": "#d3b1aa",
    "Americas": "#a5c4c0",
    "Oceania": "#c9c3b6",
}


def _blend_toward_white(hex_color: str, fraction: float) -> str:
    """Lighten a hex colour toward white by ``fraction`` (0 = unchanged)."""
    text = hex_color.lstrip("#")
    channels = [int(text[i:i + 2], 16) for i in (0, 2, 4)]
    blended = [round(c + (255 - c) * fraction) for c in channels]
    return "#{:02x}{:02x}{:02x}".format(*blended)


def load_polygon_name_aliases(path: str | Path | None) -> dict[str, str]:
    """Natural Earth polygon label -> the country name used everywhere else."""
    if path is None or not Path(path).exists():
        return {}
    frame = load_df_from_tsv(path)
    required = {"ne_name", "country"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    mapping = {
        str(row.ne_name).strip(): str(row.country).strip()
        for row in frame.itertuples(index=False)
        if str(row.ne_name).strip()
    }
    print(f"polygon name aliases: {len(mapping)}")
    return mapping


def load_centroids(path: str | Path) -> dict[str, dict]:
    """Load the ``country`` and ``place`` centroid tables."""
    frame = load_df_from_tsv(path)
    required = {"level", "country", "place", "lat", "lon"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")

    countries: dict[str, tuple[float, float]] = {}
    places: dict[tuple[str, str], tuple[float, float]] = {}
    for row in frame.itertuples(index=False):
        lat, lon = float(row.lat), float(row.lon)
        if row.level == "country":
            countries[str(row.country)] = (lat, lon)
        elif row.level == "place":
            place = "" if pd.isna(row.place) else str(row.place)
            places[(str(row.country), place)] = (lat, lon)
    print(f"centroids: {len(countries)} countries, {len(places)} places")
    return {"country": countries, "place": places}


def load_aliases(path: str | Path) -> dict[str, dict[str, str]]:
    """Load country / place alias maps and the Chinese province prefix table."""
    frame = load_df_from_tsv(path)
    out: dict[str, dict[str, str]] = {
        "country": {}, "place": {}, "cn_province": {}
    }
    for row in frame.itertuples(index=False):
        key = str(row.alias_type)
        if key in out:
            out[key][str(row.raw)] = str(row.canonical)
    print(
        f"aliases: {len(out['country'])} country, {len(out['place'])} place, "
        f"{len(out['cn_province'])} province prefixes"
    )
    return out


def _as_text(value) -> str:
    """Coerce a possibly-missing cell to a stripped string."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    return str(value).strip()


def normalize_country(raw: str, aliases: dict[str, dict[str, str]]) -> str:
    """Map a database country label onto the centroid table's spelling."""
    text = _as_text(raw)
    if not text:
        return ""
    if text in aliases["country"]:
        return aliases["country"][text]
    # Database exports sometimes drop spaces; try that before giving up.
    collapsed = text.replace(" ", "")
    for candidate, canonical in aliases["country"].items():
        if candidate.replace(" ", "") == collapsed:
            return canonical
    return text


def normalize_place(
    country: str,
    raw: str,
    aliases: dict[str, dict[str, str]],
    places: dict[tuple[str, str], tuple[float, float]],
) -> str:
    """Map a province/location label onto the centroid table, or return ''."""
    text = _as_text(raw)
    if not text:
        return ""
    if country == "China":
        for prefix, english in aliases["cn_province"].items():
            if text.startswith(prefix):
                return english if (country, english) in places else ""
    candidate = aliases["place"].get(text, text)
    if (country, candidate) in places:
        return candidate
    collapsed = candidate.replace(" ", "")
    for (c, place) in places:
        if c == country and place.replace(" ", "") == collapsed:
            return place
    return ""


def aggregate_ancestry(
    q: pd.DataFrame,
    meta: pd.DataFrame,
    centroids: dict[str, dict],
    aliases: dict[str, dict[str, str]],
    *,
    level: str = "place",
    min_samples: int = 1,
) -> pd.DataFrame:
    """Aggregate ancestry proportions per origin location.

    ``level='place'`` uses the province centroid when known and falls back to the
    country centroid, so every sample with a country lands somewhere.
    ``level='country'`` always uses the country centroid, which merges provinces
    and avoids pies sitting on top of each other inside large countries.
    """
    if level not in {"place", "country"}:
        raise ValueError(f"level must be 'place' or 'country', got {level!r}")

    q_cols = [c for c in q.columns if str(c).startswith("Q")]
    if not q_cols:
        raise ValueError("no Q columns in the ancestry table")

    frame = q.merge(meta[["sample", "country_name", "location_name"]], on="sample", how="left")
    frame["country"] = frame["country_name"].map(
        lambda value: normalize_country(value, aliases)
    )
    frame["place"] = [
        normalize_place(country, place, aliases, centroids["place"])
        for country, place in zip(frame["country"], frame["location_name"])
    ]

    # The grouping key must match the chosen level. Grouping by (country, place)
    # while plotting at the country centroid would stack several pies on one
    # point, which is both unreadable and double-counted in the legend.
    if level == "country":
        frame["group_place"] = ""
    else:
        frame["group_place"] = frame["place"]

    rows = []
    unplaced = 0
    for (country, place), sub in frame.groupby(["country", "group_place"], dropna=False):
        country = _as_text(country)
        place = _as_text(place)
        if not country:
            unplaced += len(sub)
            continue
        if level == "country" or not place:
            if country not in centroids["country"]:
                unplaced += len(sub)
                continue
            lat, lon = centroids["country"][country]
            label = country
        else:
            lat, lon = centroids["place"][(country, place)]
            label = f"{place}, {country}"

        values = sub[q_cols].fillna(0.0).to_numpy(dtype=float).sum(axis=0)
        total = values.sum()
        if total <= 0:
            continue
        entry = {
            "label": label,
            "country": country,
            "place": place,
            "lat": lat,
            "lon": lon,
            "n_samples": int(len(sub)),
        }
        for col, value in zip(q_cols, values):
            entry[f"frac_{col}"] = float(value / total)
        rows.append(entry)

    out = pd.DataFrame(rows)
    if out.empty:
        raise ValueError("no location could be placed on the map")
    out = out[out["n_samples"] >= min_samples].reset_index(drop=True)
    print(
        f"map aggregation ({level}): {len(out)} pie(s) covering "
        f"{int(out['n_samples'].sum())} samples"
        + (f"; {unplaced} sample(s) had no usable origin" if unplaced else "")
    )
    return out.sort_values("n_samples", ascending=False).reset_index(drop=True)


def load_country_polygons(path: str | Path, *, include_holes: bool = False) -> list[dict]:
    """Read the basemap as ``{"name": str, "rings": [ndarray, ...]}`` records.

    The name is kept because the land is coloured by geographic area, and that
    requires knowing which country each ring belongs to. Natural Earth's ``ADMIN``
    and ``NAME`` disagree for a handful of countries (Tanzania, Serbia, Czechia,
    the United States), so both are returned: ``names`` holds every label the
    feature carries and the caller resolves whichever one matches. Renderers
    with an even-odd fill rule may request interior rings for enclaves.
    """
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    records: list[dict] = []
    for feature in payload.get("features") or []:
        geometry = feature.get("geometry") or {}
        gtype = geometry.get("type")
        coords = geometry.get("coordinates") or []
        if gtype == "Polygon":
            polys = [coords]
        elif gtype == "MultiPolygon":
            polys = coords
        else:
            continue
        properties = feature.get("properties") or {}
        rings = []
        for poly in polys:
            if not poly:
                continue
            for coords_ring in (poly if include_holes else poly[:1]):
                ring = np.asarray(coords_ring, dtype=float)
                if ring.shape[0] >= 3:
                    rings.append(ring)
        if rings:
            records.append(
                {
                    "name": properties.get("ADMIN") or properties.get("NAME") or "",
                    "names": [
                        str(value)
                        for value in (properties.get("ADMIN"), properties.get("NAME"))
                        if value
                    ],
                    "rings": rings,
                }
            )
    print(f"basemap: {len(records)} country feature(s), "
          f"{sum(len(r['rings']) for r in records)} ring(s)")
    return records


def resolve_polygon_area(
    polygons: list[dict],
    area_map: dict[str, str],
    area_aliases: dict[str, dict[str, str]] | None = None,
    name_aliases: dict[str, str] | None = None,
) -> dict[str, str]:
    """Resolve each basemap feature to its coarse area, by every name it carries.

    Returns ``{feature_name: area}``. Features whose country is not in the cohort
    are simply absent, so the caller paints them neutral and the map then reads as
    "coloured land = represented in this cohort".
    """
    aliases = area_aliases or {"country": {}, "place": {}, "cn_province": {}}
    name_aliases = name_aliases or {}
    collapsed = {key.replace(" ", "").lower(): key for key in area_map}

    def area_for(label: str) -> str | None:
        if not label:
            return None
        # Direct lookup first: a table keyed by Natural Earth names must win over an
        # alias that rewrites the label to the germplasm spelling. Applying the alias
        # first turned "Czechia" into "Czech Republic" and then missed both.
        if label in area_map:
            return area_map[label]
        aliased = name_aliases.get(label)
        if aliased and aliased in area_map:
            return area_map[aliased]
        normalised = normalize_country(label, aliases)
        if normalised in area_map:
            return area_map[normalised]
        canonical = collapsed.get(normalised.replace(" ", "").lower())
        return area_map[canonical] if canonical else None

    resolved: dict[str, str] = {}
    unmatched: list[str] = []
    for record in polygons:
        area = None
        for label in record["names"]:
            area = area_for(label)
            if area:
                break
        if area:
            resolved[record["name"]] = area
        else:
            unmatched.append(record["name"])

    covered = len({area for area in resolved.values()})
    print(
        f"land colouring: {len(resolved)} of {len(polygons)} feature(s) matched to "
        f"{covered} area(s)"
    )
    if unmatched:
        print(f"  {len(unmatched)} feature(s) with no area assigned (left neutral): "
              f"{', '.join(unmatched[:6])}{'...' if len(unmatched) > 6 else ''}")
    return resolved


def _pie_radius(n: int, n_max: int, max_radius: float, min_radius: float) -> float:
    """Radius grows with the square root of the sample count, as area should."""
    if n_max <= 0:
        return min_radius
    scale = math.sqrt(n / n_max)
    return min_radius + (max_radius - min_radius) * scale


def draw_polygons_on_axes(
    ax,
    polygons: list[dict],
    *,
    area_of: dict[str, str] | None = None,
    area_colors: dict[str, str] | None = None,
    lighten: float = 0.2,
) -> None:
    """Paint the basemap, optionally tinting each country by its coarse area.

    The ocean is **not** painted: the axes background stays transparent so the
    figure background shows. A coloured sea competed with the ancestry pies.

    ``lighten`` blends the area colour toward white for the land fill. The strip
    legend uses the unblended colour, so land and strip still correspond. The blend
    is deliberately shallow: at 0.45 the land was so pale next to the translucent
    pies that the whole map read as washed out.
    """
    from matplotlib.patches import Polygon as MplPolygon

    area_of = area_of or {}
    area_colors = area_colors or {}
    for record in polygons:
        area = area_of.get(record["name"])
        base = area_colors.get(area) if area else None
        face = _blend_toward_white(base, lighten) if base else LAND_COLOR
        for ring in record["rings"]:
            ax.add_patch(
                MplPolygon(
                    ring,
                    closed=True,
                    facecolor=face,
                    edgecolor=BORDER_COLOR,
                    linewidth=0.26,
                    joinstyle="round",
                    zorder=1,
                )
            )


def draw_pies_on_axes(
    ax,
    table: pd.DataFrame,
    *,
    q_cols: list[str],
    max_radius: float = 6.0,
    min_radius: float = 0.6,
    label_top: int = 0,
    alpha: float = 1.0,
    size_exponent: float = 0.75,
) -> None:
    """Draw one ancestry pie per row of ``table`` onto an existing axes.

    Pies are opaque by default. They were once translucent because provincial pies
    overlapped inside a country; aggregating to the country level removes that
    overlap, and translucent pies over translucent land read as washed out.

    ``size_exponent`` flattens the size scale. Area is still monotone in sample
    count, but below 1.0 a 5-sample pie stops being nearly as large as a
    1,300-sample one: at exponent 1.0 a lone outlying country looked as prominent
    as the Chinese core, which is what made the map misleading.
    """
    from matplotlib.patches import Wedge

    n_max = int(table["n_samples"].max())
    n_min = int(table["n_samples"].min())
    # Draw large pies first, so small ones remain visible on top of them.
    ordered = table.sort_values("n_samples", ascending=False)

    def radius_for(count: int) -> float:
        if n_max <= 0:
            return min_radius
        if n_max == n_min:
            return max_radius
        # Normalised in log space on the count, then flattened by the exponent.
        span = math.log(n_max) - math.log(max(n_min, 1))
        frac = (math.log(max(count, 1)) - math.log(max(n_min, 1))) / span if span > 0 else 1.0
        return min_radius + (max_radius - min_radius) * (frac ** size_exponent)

    for row in ordered.itertuples(index=False):
        radius = radius_for(int(row.n_samples))
        fractions = [
            (float(getattr(row, f"frac_{col}")), COMPONENT_COLORS[i % len(COMPONENT_COLORS)])
            for i, col in enumerate(q_cols)
        ]
        fractions = [(value, colour) for value, colour in fractions if value > 0]
        total = sum(value for value, _ in fractions)
        if total <= 0:
            ax.add_patch(
                Wedge((row.lon, row.lat), radius, 0, 360,
                      facecolor=NO_DATA_COLOR, alpha=alpha,
                      edgecolor="white", linewidth=0.3, zorder=3)
            )
            continue
        theta = 90.0
        for value, colour in fractions:
            span = 360.0 * value / total
            ax.add_patch(
                Wedge(
                    (row.lon, row.lat),
                    radius,
                    theta - span,
                    theta,
                    facecolor=colour,
                    alpha=alpha,
                    edgecolor="white",
                    linewidth=0.22,
                    zorder=3,
                )
            )
            theta -= span

    if label_top:
        for row in ordered.head(label_top).itertuples(index=False):
            ax.annotate(
                f"{row.label} ({row.n_samples})",
                (row.lon, row.lat),
                xytext=(0, -radius_for(int(row.n_samples)) - 1.2),
                textcoords="offset points",
                ha="center",
                va="top",
                fontsize=6.0,
                color="#333333",
                zorder=4,
            )


def plot_pie_map(
    table: pd.DataFrame,
    polygons: list[np.ndarray],
    filename: str | Path,
    *,
    q_cols: list[str],
    k: int,
    title: str = "Ancestry by origin",
    extent: tuple[float, float, float, float] | None = (-170.0, 180.0, -58.0, 78.0),
    figure_size: tuple[float, float] = (17.0, 9.0),
    max_radius: float = 5.0,
    min_radius: float = 0.5,
    label_top: int = 0,
    alpha: float = 1.0,
    area_of: dict[str, str] | None = None,
    area_colors: dict[str, str] | None = None,
    font_scale: float = 1.5,
) -> Path:
    """Draw the country basemap and one ancestry pie per origin location.

    ``extent`` is ``(lon_min, lon_max, lat_min, lat_max)``. The default trims
    Antarctica and the far north, where the cohort has no samples and the pie
    radii would have to shrink to keep the map readable.

    ``font_scale`` multiplies the title and legend text sizes. The frames are wide
    (17 in) and normally viewed downscaled, so the sizes that read well while
    editing are too small once the figure is fitted to a page.

    ``alpha`` is passed through to the pies; see :func:`draw_pies_on_axes` for why
    the default is translucent. The standalone frames are narrower than the
    composite inset (165 vs 350 degrees across a similar width), so the default
    radii here are smaller to keep the same apparent size.

    ``area_of`` / ``area_colors`` tint the land by coarse area; without them the
    land is painted neutral.
    """
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=figure_size)
    # Reserve a band under the map for the legends; the ocean is transparent, so an
    # in-axes legend would sit on top of the pies. The band, and the gap above the
    # axes for the two-line title, have to grow with the text or a larger legend
    # climbs onto the map.
    fig.subplots_adjust(
        bottom=min(0.34, 0.13 * font_scale),
        left=0.01,
        right=0.99,
        top=1.0 - min(0.18, 0.06 * font_scale),
    )
    # Transparent ocean: the axes face colour is left at "none" so the figure
    # background shows and the sea cannot compete with the pie colours.
    fig.patch.set_facecolor("white")
    draw_polygons_on_axes(ax, polygons, area_of=area_of, area_colors=area_colors)
    draw_pies_on_axes(
        ax,
        table,
        q_cols=q_cols,
        max_radius=max_radius,
        min_radius=min_radius,
        label_top=label_top,
        alpha=alpha,
    )

    if extent is not None:
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    handles = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=8 * font_scale,
                   markerfacecolor=COMPONENT_COLORS[i % len(COMPONENT_COLORS)],
                   markeredgecolor="white", label=f"C{i + 1}")
        for i in range(len(q_cols))
    ]
    # Legends are placed below the map, not over it: the ocean is transparent and
    # an in-axes box hides whichever pies sit under it.
    fig.legend(
        handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.005),
        bbox_transform=fig.transFigure, fontsize=9 * font_scale, frameon=False,
        title=f"Ancestry component (K={k})", title_fontsize=9 * font_scale,
        ncol=len(q_cols),
    )
    if area_of and area_colors:
        present = [area for area in area_colors if area in set(area_of.values())]
        area_handles = [
            plt.Line2D([], [], marker="s", linestyle="", markersize=10 * font_scale,
                       markerfacecolor=area_colors[area], markeredgecolor="none",
                       label=area)
            for area in present
        ]
        fig.legend(
            handles=area_handles, loc="lower right", bbox_to_anchor=(0.99, 0.005),
            bbox_transform=fig.transFigure, fontsize=8.5 * font_scale, frameon=False,
            title="Land: area", title_fontsize=8.5 * font_scale, ncol=2,
        )
    ax.set_title(
        f"{title}\n{len(table)} location(s), {int(table['n_samples'].sum())} accessions; "
        f"pie area proportional to sample count",
        fontsize=13 * font_scale,
    )

    out = Path(filename)
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    print(f"Saved pie map to {out}")
    plt.close(fig)
    return out


def run_ancestry_map(
    q_path: str | Path,
    meta_path: str | Path,
    centroids_path: str | Path,
    aliases_path: str | Path,
    polygons_path: str | Path,
    prefix: str,
    *,
    k: int,
    level: str = "country",
    min_samples: int = 1,
    label_top: int = 0,
    extent: tuple[float, float, float, float] | None = (-170.0, 180.0, -58.0, 78.0),
    figure_size: tuple[float, float] = (17.0, 9.0),
    write_table: bool = True,
    max_radius: float = 5.0,
    min_radius: float = 0.5,
    alpha: float = 1.0,
    area_path: str | Path | None = None,
    polygon_names_path: str | Path | None = None,
    world_areas_path: str | Path | None = None,
) -> dict[str, Path]:
    """Aggregate ancestry to origins and write the table plus the pie map.

    ``write_table=False`` skips the TSV. Use it for the extra map frames of an
    existing cohort: the aggregation is identical, so writing one table per frame
    would publish byte-identical copies under different names.

    ``area_path`` tints the land by coarse area and adds a second legend. Without
    it the land is neutral.

    ``world_areas_path`` colours *every* basemap country, not just the cohort. The
    cohort table covers 94 countries, so tinting from it alone left most of the land
    neutral, which reads as "area unknown" rather than "no cohort sample here".
    """
    q = load_df_from_tsv(q_path)
    meta = load_df_from_tsv(meta_path)
    q_cols = [c for c in q.columns if str(c).startswith("Q")]

    centroids = load_centroids(centroids_path)
    aliases = load_aliases(aliases_path)
    table = aggregate_ancestry(
        q, meta, centroids, aliases, level=level, min_samples=min_samples
    )

    paths: dict[str, Path] = {}
    if write_table:
        table_path = Path(f"{prefix}.map.k{k}.{level}.tsv")
        save_df_to_tsv(table, table_path)
        paths["table"] = table_path

    polygons = load_country_polygons(polygons_path)
    area_of = None
    name_aliases = load_polygon_name_aliases(polygon_names_path)
    # The world table wins: it classifies every country, so no land stays neutral.
    if world_areas_path is not None and Path(world_areas_path).exists():
        from .area import load_area_map

        area_of = resolve_polygon_area(
            polygons,
            load_area_map(world_areas_path, "area_coarse"),
            aliases,
            name_aliases,
        )
    elif area_path is not None and Path(area_path).exists():
        from .area import load_area_map

        area_of = resolve_polygon_area(
            polygons,
            load_area_map(area_path, "area_coarse"),
            aliases,
            name_aliases,
        )

    figure = Path(f"{prefix}.map.k{k}.png")
    plot_pie_map(
        table, polygons, figure, q_cols=q_cols, k=k,
        title=f"WAP ancestry by origin ({level})", label_top=label_top,
        extent=extent, figure_size=figure_size,
        max_radius=max_radius, min_radius=min_radius, alpha=alpha,
        area_of=area_of, area_colors=AREA_COARSE_LAND if area_of else None,
    )
    paths["figure"] = figure
    return paths
