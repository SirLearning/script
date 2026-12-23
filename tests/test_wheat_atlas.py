"""Wheat Atlas checks that run without a local v4 data export."""

from pathlib import Path

import pytest

from genetics.genomics.population import tree, wheat_atlas


def test_display_boundaries_include_taiwan_and_keep_neighbors_separate():
    from matplotlib.path import Path as Polygon

    resources = Path(__file__).resolve().parents[1] / "src/resource/popstruct"
    world = wheat_atlas.geography(resources)
    points = [(121.56, 25.03), (120.30, 22.63), (91.13, 29.65), (88.88, 29.26),
              (102.71, 25.04), (98.58, 24.44), (96.15, 16.86), (85.32, 27.72),
              (89.64, 27.47), (77.21, 28.61)]
    hits = [[] for _ in points]
    for names, region, rings in world:
        assert region
        inside = Polygon(rings[0]).contains_points(points)
        for ring in rings[1:]:
            inside ^= Polygon(ring).contains_points(points)
        for i, match in enumerate(inside):
            if match:
                hits[i].append(names[0])
    assert hits == [["China"]] * 6 + [["Myanmar"], ["Nepal"], ["Bhutan"], ["India"]]


def test_layout_preserves_rotated_order_and_branch_metadata():
    root = tree.parse_newick("(Z:1,(X:2,(B:3,A:4)0.88:5)0.91:6);")
    tree.rotate_children_by_label(root, {}, size_sort="all")
    nodes, ids = wheat_atlas.layout(root)
    assert ids == ["A", "B", "X", "Z"]
    assert nodes[1:3] == [[0, -1, 0.91, 6], [1, -1, 0.88, 5]]
    assert [entry[1] for entry in nodes if entry[1] >= 0] == list(range(4))


def test_historical_groups_and_missing_places():
    aliases = {"country": {}}
    for name in ["USSR", "Former Soviet Union", "SovietUnion"]:
        assert wheat_atlas.map_country(name, aliases) == "USSR"
    assert wheat_atlas.map_country("", aliases) == ""
    assert wheat_atlas.map_point("Yugoslavia", []) == (19.3, 44.1)
    with pytest.raises(ValueError, match="No polygon"):
        wheat_atlas.map_point("Unknown", [])


def test_template_and_output_protection():
    template = Path(__file__).resolve().parents[1] / "scripts/wheat_browser.html"
    assert template.read_text(encoding="utf8").count("WHEAT_DATA") == 1
    with pytest.raises(FileExistsError):
        wheat_atlas.build_wheat_atlas(
            metadata=template, composites=template.parent, trees=template.parent,
            resources=template.parent, template_path=template, output=template,
            pca_dir=template.parent,
        )


def test_pca_coordinates_match_ids_and_keep_pc1_pc2_pc3(tmp_path):
    path = tmp_path / "A.pca.scores.tsv"
    path.write_text(
        "sample\tPC1\tPC2\tPC3\n"
        "s1\t1.5\t-2.5\t9\n"
        "s2\t0.25\t4\t8\n"
        "s3\t7\t8\t9\n",
        encoding="utf8",
    )
    assert wheat_atlas.pca_coordinates(path, {"s1", "s2"}) == {
        "s1": [1.5, -2.5, 9.0], "s2": [0.25, 4.0, 8.0],
    }


def test_pca_coordinates_reject_duplicate_samples(tmp_path):
    path = tmp_path / "A.pca.scores.tsv"
    path.write_text(
        "sample\tPC1\tPC2\tPC3\n"
        "s1\t1\t2\t3\n"
        "s1\t3\t4\t5\n",
        encoding="utf8",
    )
    with pytest.raises(ValueError):
        wheat_atlas.pca_coordinates(path, {"s1"})


def test_pca_coordinates_reject_nonfinite_values(tmp_path):
    path = tmp_path / "A.pca.scores.tsv"
    path.write_text(
        "sample\tPC1\tPC2\tPC3\n"
        "s1\tnan\t2\t3\n",
        encoding="utf8",
    )
    with pytest.raises(ValueError, match="Non-finite"):
        wheat_atlas.pca_coordinates(path, {"s1"})


def test_pca_coordinates_reject_uncovered_panel_samples(tmp_path):
    path = tmp_path / "A.pca.scores.tsv"
    path.write_text(
        "sample\tPC1\tPC2\tPC3\n"
        "s1\t1\t2\t3\n",
        encoding="utf8",
    )
    with pytest.raises(ValueError, match="PCA coverage mismatch"):
        wheat_atlas.pca_coordinates(path, {"s1", "missing"})


def write_variance(path: Path, rows: list[tuple[str, float | str]]) -> None:
    path.write_text(
        "pc\tvariance_pct\n" + "".join(f"{pc}\t{value}\n" for pc, value in rows),
        encoding="utf8",
    )


def test_pca_variance_reads_top_three_by_pc_name(tmp_path):
    path = tmp_path / "A.pca.variance.tsv"
    rows = [("PC3", 6.0), ("PC2", 7.0), ("PC1", 10.0)]
    rows += [(f"PC{i}", 77 / 17) for i in range(4, 21)]
    write_variance(path, rows)
    assert wheat_atlas.pca_variance(path) == [10.0, 7.0, 6.0]


def test_pca_variance_rejects_duplicate_pc_names(tmp_path):
    path = tmp_path / "A.pca.variance.tsv"
    rows = [(f"PC{i}", 5.0) for i in range(1, 20)] + [("PC1", 5.0)]
    write_variance(path, rows)
    with pytest.raises(ValueError, match="Duplicate PCA names"):
        wheat_atlas.pca_variance(path)


def test_pca_variance_rejects_nonfinite_values(tmp_path):
    path = tmp_path / "A.pca.variance.tsv"
    rows = [(f"PC{i}", 5.0) for i in range(1, 21)]
    rows[0] = ("PC1", "nan")
    write_variance(path, rows)
    with pytest.raises(ValueError, match="Non-finite PCA variance"):
        wheat_atlas.pca_variance(path)


def test_pca_variance_rejects_wrong_percentage_sum(tmp_path):
    path = tmp_path / "A.pca.variance.tsv"
    rows = [(f"PC{i}", 5.0) for i in range(1, 21)]
    rows[0] = ("PC1", 6.0)
    write_variance(path, rows)
    with pytest.raises(ValueError, match="sum mismatch"):
        wheat_atlas.pca_variance(path)


def test_pca_variance_rejects_wrong_pc_set(tmp_path):
    path = tmp_path / "A.pca.variance.tsv"
    rows = [(f"PC{i}", 5.0) for i in range(1, 20)] + [("PC21", 5.0)]
    write_variance(path, rows)
    with pytest.raises(ValueError, match="PC1..PC20"):
        wheat_atlas.pca_variance(path)
