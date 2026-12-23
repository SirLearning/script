import json

import pytest

from scripts.assess_4dtv_resolution import (
    SUPPORT_TYPES,
    assess_tree,
    assess_tree_file,
    parse_support_label,
)
from scripts.assess_4dtv_trees import load_engine


@pytest.fixture(scope="module")
def parse_newick():
    return load_engine()._load_parser()[0]


def snapshot(node):
    return (node.name, node.length, tuple(snapshot(child) for child in node.children))


def test_fasttree_thresholds_and_original_stats(parse_newick):
    tree = parse_newick(
        "((a:1,b:1)0.9:1,(c:1,d:1)0.8:1,(e:1,f:1)0.95:1);"
    )
    before = snapshot(tree)
    report = assess_tree(tree, "fasttree_shlike")
    assert snapshot(tree) == before
    assert report["support_type"] == "fasttree_shlike"
    assert report["support_scale"] == 1.0
    assert report["label_shape"] == "single"
    assert report["thresholds"] == [0.8, 0.95]
    assert report["leaves"] == 6
    assert report["expected_nontrivial_splits"] == 3
    assert report["root_degree"] == 3
    assert report["root_degree_two_suppressed"] is False
    original = report["original"]
    assert original["internal_nodes"] == 4
    assert original["nontrivial_splits"] == 3
    assert original["resolution"] == 1.0
    assert original["multifurcation_nodes"] == 0
    assert original["max_degree"] == 3
    assert original["major100_splits"] == 0
    assert original["support"]["total"] == 3
    assert original["support"]["missing"] == 0
    assert original["support"]["components"]["value"] == {
        "present": 3,
        "missing": 0,
        "min": 0.8,
        "max": 0.95,
        "median": 0.9,
    }
    low, high = report["collapsed"]
    assert low["threshold"] == 0.8
    assert low["insufficient_support"] == 0
    assert low["missing_support"] == 0
    assert low["collapsed_edges"] == 0
    assert low["retained_nontrivial_splits"] == 3
    assert low["resolution"] == 1.0
    assert low["multifurcation_nodes"] == 0
    assert low["max_degree"] == 3
    assert high["threshold"] == 0.95
    assert high["insufficient_support"] == 2
    assert high["missing_support"] == 0
    assert high["collapsed_edges"] == 2
    assert high["retained_nontrivial_splits"] == 1
    assert high["resolution"] == pytest.approx(1 / 3)
    assert high["multifurcation_nodes"] == 1
    assert high["max_degree"] == 5
    assert json.dumps(report)


def test_degree_two_root_is_suppressed_once(parse_newick):
    tree = parse_newick("((a:1,b:1)0.9:1,(c:1,d:1)0.8:1);")
    report = assess_tree(tree, "fasttree_shlike")
    assert report["root_degree"] == 2
    assert report["root_degree_two_suppressed"] is True
    assert report["expected_nontrivial_splits"] == 1
    assert report["original"]["internal_nodes"] == 2
    assert report["original"]["nontrivial_splits"] == 1
    assert report["original"]["resolution"] == 1.0
    assert report["original"]["support"]["components"]["value"]["min"] == 0.8
    low, high = report["collapsed"]
    assert low["retained_nontrivial_splits"] == 1
    assert low["resolution"] == 1.0
    assert low["multifurcation_nodes"] == 0
    assert low["max_degree"] == 3
    assert high["retained_nontrivial_splits"] == 0
    assert high["resolution"] == 0.0
    assert high["insufficient_support"] == 1
    assert high["multifurcation_nodes"] == 1
    assert high["max_degree"] == 4

    # One degree-two-root child is a leaf: its trivial root split is not an edge
    # and the child's root-side label is validated but not counted.
    other = parse_newick(
        "(a:1,((b:1,c:1)0.9:1,(d:1,e:1)0.8:1)0.7:1);"
    )
    other_report = assess_tree(other, "fasttree_shlike")
    assert other_report["original"]["internal_nodes"] == 3
    assert other_report["original"]["nontrivial_splits"] == 2
    assert other_report["original"]["support"]["total"] == 2
    assert other_report["original"]["support"]["components"]["value"]["min"] == 0.8
    assert other_report["original"]["support"]["components"]["value"]["max"] == 0.9
    assert other_report["collapsed"][0]["resolution"] == 1.0
    assert other_report["collapsed"][1]["resolution"] == 0.0
    assert other_report["collapsed"][1]["max_degree"] == 5


def test_iq2_threshold_and_scale(parse_newick):
    tree = parse_newick(
        "((a:1,b:1)99:1,(c:1,d:1)80:1,(e:1,f:1)95:1);"
    )
    report = assess_tree(tree, "iq2_ufboot")
    assert report["support_scale"] == 100.0
    assert report["label_shape"] == "single"
    assert report["thresholds"] == [95.0]
    component = report["original"]["support"]["components"]["value"]
    assert component["min"] == 80.0
    assert component["max"] == 99.0
    entry = report["collapsed"][0]
    assert entry["threshold"] == 95.0
    assert entry["retained_nontrivial_splits"] == 2
    assert entry["resolution"] == pytest.approx(2 / 3)
    assert entry["insufficient_support"] == 1
    assert entry["missing_support"] == 0
    assert entry["collapsed_edges"] == 1
    assert entry["multifurcation_nodes"] == 1
    assert entry["max_degree"] == 4


def test_iq3_ordered_joint_labels(parse_newick):
    tree = parse_newick(
        "((a:1,b:1)99.5/100:1,(c:1,d:1)79.9/100:1,(e:1,f:1)90/94:1);"
    )
    report = assess_tree(tree, "iq3_shalrt_ufboot")
    assert report["label_shape"] == "ordered_pair"
    assert report["thresholds"] == [[80.0, 95.0]]
    components = report["original"]["support"]["components"]
    assert components["shalrt"]["min"] == 79.9
    assert components["shalrt"]["max"] == 99.5
    assert components["ufboot"]["min"] == 94.0
    assert components["ufboot"]["max"] == 100.0
    entry = report["collapsed"][0]
    assert entry["threshold"] == [80.0, 95.0]
    assert entry["retained_nontrivial_splits"] == 1
    assert entry["resolution"] == pytest.approx(1 / 3)
    assert entry["insufficient_support"] == 2
    assert entry["missing_support"] == 0
    assert entry["collapsed_edges"] == 2
    assert entry["multifurcation_nodes"] == 1
    assert entry["max_degree"] == 5


def test_iq3_threshold_boundary_is_inclusive(parse_newick):
    tree = parse_newick(
        "((a,b)80/95,(c,d)79/95,(e,f)80/94);"
    )
    report = assess_tree(tree, "iq3_shalrt_ufboot")
    entry = report["collapsed"][0]
    assert entry["retained_nontrivial_splits"] == 1
    assert entry["insufficient_support"] == 2


def test_missing_support_and_branch_lengths(parse_newick):
    tree = parse_newick(
        "((a:0,b:1e-9),(c:-0.1,d:2e-8)0.8:0,(e:1,f)0.9);"
    )
    report = assess_tree(tree, "fasttree_shlike")
    assert report["branch_lengths"] == {
        "edges": 9,
        "missing": 3,
        "negative": 1,
        "zero": 2,
        "near_zero": 1,
        "near_zero_threshold": 1e-8,
        "min": -0.1,
        "max": 1.0,
    }
    original = report["original"]
    assert original["internal_nodes"] == 4
    assert original["nontrivial_splits"] == 3
    assert original["multifurcation_nodes"] == 0
    assert original["max_degree"] == 3
    assert original["support"]["total"] == 3
    assert original["support"]["missing"] == 1
    component = original["support"]["components"]["value"]
    assert component["present"] == 2
    assert component["missing"] == 1
    assert component["min"] == 0.8
    assert component["max"] == 0.9
    assert component["median"] == pytest.approx(0.85)
    low, high = report["collapsed"]
    assert low["insufficient_support"] == 0
    assert low["missing_support"] == 1
    assert low["collapsed_edges"] == 1
    assert low["retained_nontrivial_splits"] == 2
    assert low["resolution"] == pytest.approx(2 / 3)
    assert low["multifurcation_nodes"] == 1
    assert low["max_degree"] == 4
    assert high["insufficient_support"] == 2
    assert high["missing_support"] == 1
    assert high["collapsed_edges"] == 3
    assert high["retained_nontrivial_splits"] == 0
    assert high["resolution"] == 0.0
    assert high["multifurcation_nodes"] == 1
    assert high["max_degree"] == 6


def test_major100_retained_with_default_threshold(parse_newick):
    leaves = [f"L{i:03d}" for i in range(204)]

    def star(names, label):
        return "(" + ",".join(names) + f"){label}"

    text = "(" + ",".join(
        (
            star(leaves[:100], "0.9"),
            star(leaves[100:200], "0.8"),
            star(leaves[200:], "0.9"),
        )
    ) + ");"
    report = assess_tree(parse_newick(text), "fasttree_shlike")
    assert report["leaves"] == 204
    assert report["expected_nontrivial_splits"] == 201
    original = report["original"]
    assert original["internal_nodes"] == 4
    assert original["nontrivial_splits"] == 3
    assert original["resolution"] == pytest.approx(3 / 201)
    assert original["multifurcation_nodes"] == 3
    assert original["max_degree"] == 101
    assert original["major100_splits"] == 2
    low, high = report["collapsed"]
    assert low["major100_total"] == 2
    assert low["major100_retained"] == 2
    assert low["major100_retained_fraction"] == 1.0
    assert low["retained_nontrivial_splits"] == 3
    assert low["resolution"] == pytest.approx(3 / 201)
    assert low["multifurcation_nodes"] == 3
    assert low["max_degree"] == 101
    assert high["major100_total"] == 2
    assert high["major100_retained"] == 0
    assert high["major100_retained_fraction"] == 0.0
    assert high["retained_nontrivial_splits"] == 0
    assert high["resolution"] == 0.0
    assert high["multifurcation_nodes"] == 1
    assert high["max_degree"] == 204


@pytest.mark.parametrize(
    "label", ["95", "0.95/100", "abc", "-0.1"]
)
def test_fasttree_rejects_wrong_scale_or_shape(parse_newick, label):
    text = f"((a,b){label},(c,d)0.9,(e,f)0.9);"
    with pytest.raises(ValueError, match="fasttree_shlike"):
        assess_tree(parse_newick(text), "fasttree_shlike")


@pytest.mark.parametrize(
    "label", ["0.95", "99.5", "101", "abc", "95/100"]
)
def test_iq2_rejects_wrong_scale_or_shape(parse_newick, label):
    text = f"((a,b){label},(c,d)95,(e,f)95);"
    with pytest.raises(ValueError, match="iq2_ufboot"):
        assess_tree(parse_newick(text), "iq2_ufboot")


@pytest.mark.parametrize(
    "label", ["95", "80/95/100", "80/95.0", "80/0.95", "abc", "101/100", "80/101"]
)
def test_iq3_rejects_wrong_scale_or_shape(parse_newick, label):
    text = f"((a,b){label},(c,d)80/95,(e,f)80/95);"
    with pytest.raises(ValueError, match="iq3_shalrt_ufboot"):
        assess_tree(parse_newick(text), "iq3_shalrt_ufboot")


def test_support_type_is_required_and_explicit(parse_newick):
    tree = parse_newick("((a,b)0.9,(c,d)0.8,(e,f)0.95);")
    with pytest.raises(TypeError):
        assess_tree(tree)  # type: ignore[call-arg]
    with pytest.raises(ValueError, match="unknown support type"):
        assess_tree(tree, "fasttree")
    assert set(SUPPORT_TYPES) == {
        "fasttree_shlike",
        "iq2_ufboot",
        "iq3_shalrt_ufboot",
    }
    assert parse_support_label("0.95", "fasttree_shlike") == 0.95
    assert parse_support_label("", "fasttree_shlike") is None
    assert parse_support_label("99.5/100", "iq3_shalrt_ufboot") == (99.5, 100.0)


def test_invalid_tree_structure(parse_newick):
    with pytest.raises(ValueError, match="at least 4"):
        assess_tree(parse_newick("((a,b),c);"), "fasttree_shlike")
    with pytest.raises(ValueError, match="duplicate leaf"):
        assess_tree(parse_newick("((a,b),(a,c));"), "fasttree_shlike")


def test_tree_file_interface_is_read_only(parse_newick, tmp_path):
    path = tmp_path / "tiny.nwk"
    text = "((a:1,b:1)0.9:1,(c:1,d:1)0.8:1,(e:1,f:1)0.95:1);"
    path.write_text(text, encoding="utf-8")
    report = assess_tree_file(path, "fasttree_shlike")
    assert report == assess_tree(parse_newick(text), "fasttree_shlike")
    assert path.read_text(encoding="utf-8") == text
