import numpy as np
import pytest
from types import SimpleNamespace

from scripts.assess_4dtv_reference import analyse_tree, neighbour_indices, score, seed_for, read_table


def test_neighbours_include_ties_and_exclude_self():
    assert neighbour_indices([0, 1, 2, 2, 3], 0, 2).tolist() == [1, 2, 3]
    with pytest.raises(ValueError):
        neighbour_indices([0, 1], 0, 2)


def test_score_and_reproducible_seed():
    records = {"a": {"labels": ["x", "x", "x"], "pca": np.array([0.0])},
               "b": {"labels": ["x", "y", "x"], "pca": np.array([1.0])},
               "c": {"labels": ["z", "x", "x"], "pca": np.array([3.0])}}
    result = score("a", ["b"], ["c"], records)
    assert result["k5_neighbors_match"] == 1
    assert result["k5_random_match"] == 0
    assert result["pca_neighbors_distance"] == 1
    assert result["pca_random_distance"] == 3
    assert seed_for(1, "A", "a") == seed_for(1, "A", "a")
    assert seed_for(1, "A", "a") != seed_for(1, "B", "a")


def test_tree_analysis_and_duplicate_input(tmp_path):
    tree = SimpleNamespace(names=["a", "b", "c", "d"], n_nodes=6,
                           parent=np.array([-1, 0, 0, 0, 1, 1]),
                           name_to_node={"a": 2, "b": 3, "c": 4, "d": 5})
    records = {x: {"labels": [x, x, x], "pca": np.array([float(i)])}
               for i, x in enumerate(tree.names)}
    names, first = analyse_tree(tree, "A", records, 42, 2, 4)
    _, second = analyse_tree(tree, "A", records, 42, 2, 4)
    assert names == tree.names
    assert first == second
    assert next(x for x in first if x["sample"] == "a")["neighbor_count"] == 3
    table = tmp_path / "labels.tsv"
    table.write_text("sample\tlabel\na\tx\na\ty\n")
    with pytest.raises(ValueError, match="duplicate key"):
        read_table(table, ("sample",))
