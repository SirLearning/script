import pytest
import numpy as np
import hashlib
import json

from scripts.assess_4dtv_trees import (coverage, split_distance, support_summary,
                                      load_engine, describe_tree, compare_pair,
                                      validate_specs, alignment_names)


def test_orientation_and_directional_near_coverage():
    full = (1 << 8) - 1
    a, b = 0b00001111, 0b00010111
    assert split_distance(a, full ^ b, full) == 2
    assert coverage({a: (99, 4)}, {b: (99, 4)}, 8, 4)["near"] == 0
    assert coverage({a: (99, 4)}, {a: (99, 4)}, 8, 4)["exact"] == 1
    assert coverage({a: (99, 4)}, {}, 8, 4)["no_target_split"] == 1


def test_support_missing_and_scale():
    result = support_summary({3: (95, 2), 12: (None, 2)}, 4, 2, 100)
    assert result == {"total": 2, "missing": 1, "ge95": 1, "median": 0.95}


def test_validation_and_boundary():
    with pytest.raises(ValueError):
        split_distance(256, 3, 255)
    with pytest.raises(ValueError):
        support_summary({3: (float("nan"), 2)}, 4, 2, 100)
    assert support_summary({3: (94, 2), 5: (95, 2), 6: (99, 2)}, 4, 2, 100)["ge95"] == 2
    # At minor side size 100, one reassignment is permitted, two are not.
    source = (1 << 100) - 1
    one = source ^ 1
    two = source ^ 3
    assert coverage({source: (1, 100)}, {one: (1, 99)}, 202, 100)["near"] == 1
    assert coverage({source: (1, 100)}, {two: (1, 98)}, 202, 100)["near"] == 0


def test_newick_polytomy_and_mismatched_taxa(tmp_path):
    engine = load_engine()
    def parse(name, content):
        path = tmp_path / name
        path.write_text(content)
        return describe_tree(engine, {"path": str(path), "id": name,
                                     "subgenome": "A", "support_scale": 100})
    tree, row = parse("a.nwk", "((a:1,b:1,c:1)95:1,d:1,e:1);")
    assert row["root_children"] == 3
    assert row["root_polytomy"] is False
    assert row["nonroot_polytomies"] == 1
    other, _ = parse("b.nwk", "((a:1,b:1)99:1,d:1,x:1);")
    with pytest.raises(ValueError, match="leaf sets"):
        compare_pair(tree, other, np.array([1]), np.array([1]))
    with pytest.raises(ValueError, match="invalid leaf"):
        parse("duplicate.nwk", "((a:1,a:1)99:1,d:1,e:1);")


def test_alignment_and_marker_provenance(tmp_path):
    tree = tmp_path / "tree.nwk"
    alignment = tmp_path / "input.fa"
    marker = tmp_path / "tree.ok"
    tree.write_text("(a:1,b:1,c:1,d:1);")
    alignment.write_text(">a\nA\n>b\nA\n>c\nA\n>d\nA\n")
    digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    payload = {"label": "A.fixed.r1", "exit_code": 0,
               "input": {"path": str(alignment), "sha256": digest(alignment)},
               "output": {"sha256": digest(tree)}}
    marker.write_text(json.dumps(payload))
    spec = {"subgenome": "A", "id": "ft", "path": str(tree),
            "alignment": str(alignment), "marker": str(marker),
            "marker_label": "A.fixed.r1", "support_scale": 1}
    validate_specs([spec])
    assert alignment_names(alignment) == ["a", "b", "c", "d"]
    payload["exit_code"] = 1
    marker.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="provenance"):
        validate_specs([spec])
    alignment.write_text(">a\nA\n>a\nA\n")
    with pytest.raises(ValueError, match="duplicate"):
        alignment_names(alignment)
