"""Build a standalone local viewer from the v4 FastTree composite tables."""

import json
import logging
from pathlib import Path

import numpy as np

from genetics.genomics.population import area, composite, geo_map, palettes, tree
from infra.utils.io import load_df_from_tsv


def check(ok, problem):
    if not ok:
        raise ValueError(problem)


def table(path):
    frame = load_df_from_tsv(str(path)).set_index("sample")
    check(frame.index.is_unique, path)
    return frame


def geography(resources: Path, *, anchors: bool = False) -> list:
    """Keep the original pie anchors independent of the display boundaries."""
    world = area.load_area_map(resources / "world_area_classification.tsv", column="area_coarse")
    extra = area.load_area_map(resources / "atlas_extra_areas.tsv", column="area_coarse")
    aliases = geo_map.load_polygon_name_aliases(resources / "ne_polygon_names.tsv")
    shapes = []
    path = resources / ("ne_110m_admin_0_countries.geojson" if anchors else
                        "ne_10m_admin_0_countries_chn.atlas.geojson")
    for feature in geo_map.load_country_polygons(path, include_holes=not anchors):
        labels = feature["names"]
        names = list(dict.fromkeys(aliases.get(n, n) for n in labels))
        region = next((world[n] for n in labels if n in world), extra.get(labels[0]))
        if not anchors:
            check(region, f"Missing map area for {labels}")
        shapes.append([names, region, [(ring.round(2) if anchors else ring).tolist()
                                      for ring in feature["rings"]]])
    return shapes


def layout(root: tree.Node) -> tuple[list, list[str]]:
    """Encode a rotated tree in parent-first order for the HTML renderer."""
    nodes, leaves = [], []
    stack = [(root, -1)]
    while stack:
        node, parent = stack.pop()
        i = len(nodes)
        leaf = len(leaves) if node.is_leaf else -1
        support = None if node.is_leaf or not node.name else float(node.name)
        nodes.append([parent, leaf, support, node.length or 0])
        if node.is_leaf:
            leaves.append(node.name)
        else:
            stack.extend((child, i) for child in reversed(node.children))
    return nodes, leaves


# Schematic map anchors for historical labels, never collection locations.
HISTORICAL = {
    "Yugoslavia": ("Europe", "Central Europe", 19.3, 44.1),
    "Czechoslovakia": ("Europe", "Central Europe", 17.9, 49.2),
    "USSR": ("Eurasia", "Eurasia", 70.0, 56.0),
}


def map_country(raw, aliases):
    name = geo_map.normalize_country(raw, aliases)
    return "USSR" if name in {"Former Soviet Union", "SovietUnion"} else name


def map_point(name, world):
    if name in HISTORICAL:
        return HISTORICAL[name][2:]
    # Midpoint of the widest interior interval at the polygon's middle latitude.
    spans = []
    for names, _, rings in world:
        if name not in names:
            continue
        for ring in rings:
            ys = [y for _, y in ring]
            lat = (min(ys) + max(ys)) / 2
            xs = sorted(x + (u-x)*(lat-y)/(v-y)
                        for (x, y), (u, v) in zip(ring, ring[1:] + ring[:1])
                        if (y > lat) != (v > lat))
            spans.extend((b-a, (a+b)/2, lat) for a, b in zip(xs[::2], xs[1::2]))
    check(spans, f"No polygon for {name}")
    return max(spans)[1:]


def pca_coordinates(path: Path, panel_ids: set[str]) -> dict:
    """Read PC1/PC2/PC3 by sample ID and require coverage of one sub-genome's panels."""
    frame = table(path)
    missing = [name for name in ("PC1", "PC2", "PC3") if name not in frame.columns]
    check(not missing, f"Missing PCA columns in {path}: {', '.join(missing)}")
    values = frame[["PC1", "PC2", "PC3"]].to_numpy(dtype=float)
    check(np.isfinite(values).all(), f"Non-finite PCA coordinates in {path}")
    uncovered = sorted(panel_ids - set(frame.index))
    check(not uncovered, f"PCA coverage mismatch in {path}: {len(uncovered)} panel samples missing")
    return {str(name): [float(pc1), float(pc2), float(pc3)]
            for name, (pc1, pc2, pc3) in zip(frame.index, values) if name in panel_ids}


def pca_variance(path: Path) -> list[float]:
    """Read the top-three explained percentages from a 20-PC variance table."""
    frame = load_df_from_tsv(str(path))
    missing = [name for name in ("pc", "variance_pct") if name not in frame.columns]
    check(not missing, f"Missing PCA variance columns in {path}: {', '.join(missing)}")
    pcs = frame["pc"].astype(str)
    check(len(frame) == 20, f"PCA variance must contain 20 PCs in {path}: {len(frame)}")
    check(pcs.is_unique, f"Duplicate PCA names in {path}")
    check(set(pcs) == {f"PC{i}" for i in range(1, 21)}, f"PCA variance must contain PC1..PC20 in {path}")
    values = frame["variance_pct"].to_numpy(dtype=float)
    check(np.isfinite(values).all(), f"Non-finite PCA variance in {path}")
    check(np.isclose(values.sum(), 100, atol=1e-6), f"PCA variance sum mismatch in {path}: {values.sum()}")
    by_pc = dict(zip(pcs, values))
    return [float(by_pc[f"PC{i}"]) for i in (1, 2, 3)]


def build_panel(folder, trees, meta, sg, k, world, aliases):
    stem = folder / "plots" / f"k{k}" / f"v4.4dtv.{sg}_fasttree"
    tips = table(f"{stem}.composite.k{k}.tips.tsv")
    path = trees / sg / "full.nwk"
    root = tree.parse_newick(path.read_text())
    check(tree.leaf_names(root) == list(tips.index), f"Tree order mismatch {sg} K{k}")
    # Use sample IDs to break size ties independently of the selected K.
    tree.rotate_children_by_label(root, {}, size_sort="all")
    nodes, names = layout(root)
    q = table(folder / f"info/{sg}.common.admixture.k{k}.Q.tsv")
    check(set(q.index) == set(names), "Q matrix sample mismatch")
    # Keep country sums in the source order, independent of display rotation.
    q = q.loc[tips.index]
    check(np.allclose(q, tips[q.columns], atol=.000051), "Composite Q mismatch")
    check(np.allclose(q.sum(axis=1), 1, atol=.0001) and (q >= 0).all().all(), "Q values")
    dom = tips.dominant_component.to_numpy(dtype=int) - 1
    check(np.allclose(q.to_numpy()[np.arange(len(q)), dom], q.max(axis=1), atol=1e-6),
          "Dominant component mismatch")
    cluster = tips.admix_cluster.str[1:].astype(int)
    mapping = dict(zip(dom, cluster))
    check(len(set(mapping.values())) == len(mapping) == k and
          all(mapping[j] == c for j, c in zip(dom, cluster)), "Q to cluster mapping")
    country = meta.loc[tips.index, "country_name"].map(lambda n: map_country(n, aliases))
    pies = {}
    for row in load_df_from_tsv(f"{stem}.map.k{k}.country.tsv").itertuples():
        sub = q.loc[country == row.country]
        check(len(sub) == row.n_samples, f"Country count {row.country}")
        frac = sub.sum().to_numpy()
        frac = frac / frac.sum()
        check(np.allclose(frac, [getattr(row, "frac_"+c) for c in q], atol=.000051),
              f"Country fractions {row.country}")
        pies[row.country] = [row.lon, row.lat, row.n_samples, frac.round(8).tolist()]
    for name in sorted(set(country) - set(pies) - {""}):
        lon, lat = map_point(name, world)
        sub = q.loc[country == name]
        frac = sub.sum().to_numpy()
        pies[name] = [lon, lat, len(sub), (frac / frac.sum()).round(8).tolist()]
    check(sum(v[2] for v in pies.values()) == (country != "").sum(), "Map coverage")
    logging.getLogger(__name__).info("%s K%d: %d tips, %d pies", sg, k, len(names), len(pies))
    display = tips.index.get_indexer(names)
    return dict(nodes=nodes, ids=names, q=q.iloc[display].to_numpy().tolist(), dominant=dom[display].tolist(),
                clusters=[mapping[i] for i in range(k)], pies=pies)


def build_wheat_atlas(
    *, metadata: Path, composites: Path, trees: Path, resources: Path,
    template_path: Path, output: Path, pca_dir: Path, expected_samples: int | None = None,
) -> Path:
    """Validate six v4 FastTree panels and create a new offline HTML file.

    Provide the metadata TSV, composite, FastTree and PCA directories, popstruct
    resources and browser template. Refuse mismatched panels or existing output.
    """
    if output.exists():
        raise FileExistsError(output)
    meta = table(metadata)
    aliases = geo_map.load_aliases(resources / "geo_aliases.tsv")
    detail = area.load_area_map(resources / "area_classification.tsv")
    data = dict(world=geography(resources), samples={}, panels={}, pca={}, pcaVariance={},
                historical=list(HISTORICAL),
                colors=dict(q=composite.COMPONENT_COLORS, evo=palettes.EVOLUTION_COLORS,
                            pop=palettes.POPULATION_COLORS,
                            area={**composite.AREA_COARSE_COLORS, "Eurasia": "#ad92be", "No data": "#e8e8e8"},
                            status=palettes.STATUS_COLORS))
    anchors = geography(resources, anchors=True)
    for sg in "ABD":
        for k in [10, 5]:
            data["panels"][sg+str(k)] = build_panel(composites, trees, meta, sg, k, anchors, aliases)
    for sg in "ABD":
        panel_ids = {name for key, panel in data["panels"].items()
                     if key[0] == sg for name in panel["ids"]}
        data["pca"][sg] = pca_coordinates(pca_dir / f"{sg}.pca.scores.tsv", panel_ids)
        data["pcaVariance"][sg] = pca_variance(pca_dir / f"{sg}.pca.variance.tsv")
    selected = sorted({n for panel in data["panels"].values() for n in panel["ids"]})
    for name, row in meta.loc[selected].astype(object).fillna("").iterrows():
        country = map_country(row.country_name, aliases)
        region, fine = (HISTORICAL[country][:2] if country in HISTORICAL
                        else (row.area_coarse, detail.get(country, "")))
        check(region in data["colors"]["area"], f"Unknown area for {country}")
        data["samples"][name] = dict(evo=palettes.normalize_evolution_level(row.evolution_classified),
                                    pop=row.population, area=region, status=row.biological_status,
                                    country=country, raw=row.country_name, detail=fine,
                                    ploidy=row.ploidy_classified, material=row.germplasm_name)
    if expected_samples is not None:
        check(len(data["samples"]) == expected_samples, "Unexpected coverage")
    template = template_path.read_text(encoding="utf8")
    check(template.count("WHEAT_DATA") == 1, "Template binding")
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    with output.open("x", encoding="utf8") as out:
        out.write(template.replace("WHEAT_DATA", payload.replace("<", r"\u003c")))
    return output
