import json
from pathlib import Path

import pytest

from scripts import assess_4dtv_ladder as ladder
from scripts import assess_4dtv_queue as queue
from scripts import assess_4dtv_trees as trees

LEAF_SEQUENCES = ">t1\nA\n>t2\nC\n>t3\nG\n>t4\nT\n"
TOPO_AB = "((t1:1,t2:1)1.0:1,(t3:1,t4:1)1.0:1);\n"
# Same split set as TOPO_AB, but leaves are listed in a different order.  The
# comparison must align by sample ID rather than Newick leaf position.
TOPO_AB_REORDERED = "((t2:1,t1:1)1.0:1,(t4:1,t3:1)1.0:1);\n"
TOPO_AC = "((t1:0,t3:1)0.9:1,(t2:1,t4:1e-9)0.9:1);\n"


def _topology(level, rep, lower):
    if level == lower:
        return TOPO_AB_REORDERED if rep == 2 else TOPO_AB if rep == 1 else TOPO_AC
    return TOPO_AC if rep in (1, 2) else TOPO_AB


def _wall_seconds(level, rep, lower):
    return (1000 if level == lower else 2000) + rep


def make_fixture(tmp_path, levels=(20000, 50000), missing=()):
    """Build a tiny but fully provenance-checked 47run-style input tree."""
    base = tmp_path / "22popstruct.genome"
    root = base / "47run_v4_fasttree_gradient"
    queue_dir = base / "50run_v4_4dtv_assess_queue"
    old_inputs = base / "30run_v4_fasttree_p0/inputs"
    for directory in (
        base / "17run_v4_nj_4dtv_tree/work",
        root / "engine/trees",
        root / "engine/logs",
        root / "engine/state",
        root / "inputs",
        queue_dir,
        old_inputs,
    ):
        directory.mkdir(parents=True, exist_ok=True)
    for sg in "ABD":
        alignment = base / f"17run_v4_nj_4dtv_tree/work/{sg}/{sg}.ml20k.fa"
        alignment.parent.mkdir(parents=True, exist_ok=True)
        alignment.write_text(LEAF_SEQUENCES, encoding="utf-8")

    labels = ladder._expected_labels(levels)
    tasks = {}
    lower = min(levels)
    for label in labels:
        if label in missing:
            continue
        sg, size, rep = ladder._split_label(label)
        expected_input = queue.expected_input(
            "gradient", label, root, old_inputs=old_inputs
        )
        expected_input.write_text(LEAF_SEQUENCES, encoding="utf-8")
        tree = root / "engine/trees" / f"{label}.nwk"
        tree.write_text(_topology(size, rep, lower), encoding="utf-8")
        tree_hash = trees.sha256(tree)
        input_hash = trees.sha256(expected_input)
        task_log = root / "engine/logs" / f"{label}.20261220T000000Z-1-test.log"
        meta = task_log.with_suffix(".meta.json")
        meta.write_text(
            json.dumps(
                {
                    "label": label,
                    "exit_code": 0,
                    "elapsed_seconds": _wall_seconds(size, rep, lower),
                    "output": {"path": str(tree), "sha256": tree_hash},
                }
            ),
            encoding="utf-8",
        )
        marker = Path(f"{tree}.ok")
        marker.write_text(
            json.dumps(
                {
                    "label": label,
                    "exit_code": 0,
                    "phase": "gradient",
                    "sg": sg,
                    "size": str(size),
                    "rep": rep,
                    "seed": 20261213,
                    "output": {
                        "path": str(tree),
                        "sha256": tree_hash,
                        "leaf_count": 4,
                    },
                    "input": {
                        "path": str(expected_input),
                        "sha256": input_hash,
                        "sequences": 4,
                    },
                    "validation": {
                        "errors": [],
                        "exit_zero": True,
                        "input_unchanged": True,
                        "leaf_set_match": True,
                        "log_complete": True,
                    },
                    "task_log": str(task_log),
                }
            ),
            encoding="utf-8",
        )
        tasks[label] = {
            "status": "done",
            "output_sha256": tree_hash,
            "leaf_count": 4,
            "meta": str(meta),
        }
    (root / "engine/state/state.json").write_text(
        json.dumps({"updated_at": "2026-12-20T00:00:00+00:00", "tasks": tasks}),
        encoding="utf-8",
    )
    return base, root, old_inputs, queue_dir


def test_level_selection_and_label_grid():
    assert ladder._normalise_levels((20000, 50000)) == (20000, 50000)
    assert ladder._normalise_levels((50000, 100000)) == (50000, 100000)
    assert len(ladder._expected_labels((20000, 50000))) == 18
    with pytest.raises(ValueError):
        ladder._normalise_levels((20000, 100000))
    with pytest.raises(ValueError):
        ladder._normalise_levels((50000, 20000))
    with pytest.raises(ValueError):
        ladder._normalise_levels((20000,))


def test_cli_hand_calculated_fixture(monkeypatch, tmp_path, capsys):
    base, root, old_inputs, queue_dir = make_fixture(tmp_path)
    monkeypatch.setattr(ladder, "BASE", base)
    monkeypatch.setattr(ladder, "QUEUE_DIR", queue_dir)
    monkeypatch.setattr(ladder, "GRADIENT_DIR", root)
    monkeypatch.setattr(ladder, "OLD_INPUTS", old_inputs)
    monkeypatch.setattr(ladder.os, "nice", lambda increment: None)

    assert ladder._main(["--levels", "20000", "50000"]) == 0
    stdout = capsys.readouterr().out
    assert '"trees":18' in stdout and '"pairs":27' in stdout
    output_dirs = list(queue_dir.glob("ladder-20000-50000-*"))
    assert len(output_dirs) == 1
    result = json.loads((output_dirs[0] / "ladder.json").read_text())
    assert result["status"] == "complete"
    assert result["levels"] == [20000, 50000]
    assert len(result["trees"]) == 18
    assert len(result["pairs"]) == 27
    assert {
        group: sum(pair["group"] == group for pair in result["pairs"])
        for group in (
            "within_20000",
            "within_50000",
            "between_20000_50000_same_rep",
        )
    } == {
        "within_20000": 9,
        "within_50000": 9,
        "between_20000_50000_same_rep": 9,
    }
    assert result["input_checks"]["sample_counts"] == {"A": 4, "B": 4, "D": 4}
    assert result["timing"]["upstream_47run_wall_seconds"]["total"] == 27036
    assert result["timing"]["assessment_wall_seconds"] > 0
    assert result["thresholds"]["project_judge"] == {
        "source": "scripts/assess_4dtv_queue.py:judge_level",
        "direction": "exact >= 0.95 or near >= 0.99 for each direction",
        "direction_exact_min": 0.95,
        "direction_near_min": 0.99,
        "support_major100_rate_min": 0.90,
        "nonroot_polytomies_max": 0,
        "replicate_pairs_per_subgenome_level": 3,
        "support_records_per_subgenome_level": 3,
    }
    assert result["thresholds"]["resolution"] == {
        "support_type": "fasttree_shlike",
        "thresholds": [0.8, 0.95],
    }

    t1 = next(row for row in result["trees"] if row["id"] == "A.20000.r1")
    assert t1["leaves"] == 4
    assert t1["nonroot_polytomies"] == 0
    assert t1["zero_lengths"] == 0
    assert t1["near_zero_lengths"] == 0
    assert t1["support_rates"] == {
        "all": 1.0,
        "major100": None,
        "major1pct": 1.0,
    }
    assert t1["wall_seconds"] == 1001
    assert [entry["resolution"] for entry in t1["collapsed_resolution"]] == [1.0, 1.0]
    assert [
        entry["major100_retained_fraction"]
        for entry in t1["collapsed_resolution"]
    ] == [None, None]
    assert all(
        entry["major100_total"] == 0 for entry in t1["collapsed_resolution"]
    )

    t3 = next(row for row in result["trees"] if row["id"] == "A.20000.r3")
    assert t3["zero_lengths"] == 1
    assert t3["near_zero_lengths"] == 1
    assert t3["support_rates"] == {
        "all": 0.0,
        "major100": None,
        "major1pct": 0.0,
    }
    assert [entry["resolution"] for entry in t3["collapsed_resolution"]] == [
        1.0,
        0.0,
    ]

    pair = next(
        item
        for item in result["pairs"]
        if item["subgenome"] == "A"
        and item["group"] == "within_20000"
        and {item["a_tree_id"], item["b_tree_id"]}
        == {"A.20000.r1", "A.20000.r3"}
    )
    assert pair["rf_normalized"] == 1.0
    assert pair["quartets_resolved_both"] == 20000
    assert pair["quartets_disagree"] == 20000
    assert pair["quartet_disagreement"] == 1.0
    assert pair["major100_a_to_b"]["major"] == 0
    assert pair["major1pct_a_to_b"]["major"] == 1
    assert pair["major1pct_a_to_b"]["exact"] == 0
    assert pair["major1pct_a_to_b"]["near"] == 0

    reordered = next(
        item
        for item in result["pairs"]
        if item["subgenome"] == "A"
        and item["group"] == "within_20000"
        and {item["a_tree_id"], item["b_tree_id"]}
        == {"A.20000.r1", "A.20000.r2"}
    )
    # A.20000.r2 lists the same leaves in a different Newick order.
    assert reordered["rf"] == 0
    assert reordered["quartets_disagree"] == 0

    summary = next(
        item
        for item in result["summaries"]
        if item["subgenome"] == "A" and item["group"] == "within_20000"
    )
    assert summary["pairs"] == 3
    assert summary["rf"] == {"median": 1.0, "worst": 1.0}
    assert summary["quartet_disagreement"] == {"median": 1.0, "worst": 1.0}
    assert summary["major1pct_exact"] == {"median": 0.0, "worst": 0.0}
    assert summary["major1pct_near"] == {"median": 0.0, "worst": 0.0}
    tree_metrics = summary["tree_metrics_by_level"]["20000"]
    assert tree_metrics["support_rates"]["major1pct"] == {
        "median": 1.0,
        "worst": 0.0,
        "n": 3,
    }
    assert tree_metrics["support_rates"]["major100"] == {
        "median": None,
        "worst": None,
        "n": 0,
    }
    assert tree_metrics["nonroot_polytomies"] == {
        "median": 0,
        "worst": 0,
        "n": 3,
    }
    assert tree_metrics["short_branches"]["near_zero_lengths"] == {
        "median": 0,
        "worst": 1,
        "n": 3,
    }
    assert tree_metrics["collapsed_resolution"][0][
        "major100_retained_fraction"
    ] == {"median": None, "worst": None, "n": 0, "missing": 3, "total": 3}
    assert tree_metrics["wall_seconds"]["median"] == 1002
    assert tree_metrics["wall_seconds"]["worst"] == 1003
    assert tree_metrics["wall_seconds"]["total"] == 3006
    high = tree_metrics["collapsed_resolution"][1]
    assert high["threshold"] == 0.95
    assert high["resolution"] == {"median": 1.0, "worst": 0.0, "n": 3}
    assert summary["judgement"]["replicate_pairs"] == 3
    assert not summary["judgement"]["pass"]
    assert not result["level_verdicts"]["20000"]["all_subgenomes_pass"]


def test_second_allowed_level_pair(monkeypatch, tmp_path, capsys):
    base, root, old_inputs, queue_dir = make_fixture(
        tmp_path, levels=(50000, 100000)
    )
    monkeypatch.setattr(ladder, "BASE", base)
    monkeypatch.setattr(ladder, "QUEUE_DIR", queue_dir)
    monkeypatch.setattr(ladder, "GRADIENT_DIR", root)
    monkeypatch.setattr(ladder, "OLD_INPUTS", old_inputs)
    monkeypatch.setattr(ladder.os, "nice", lambda increment: None)

    assert ladder._main(["--levels", "50000", "100000"]) == 0
    capsys.readouterr()
    output_dir = next(queue_dir.glob("ladder-50000-100000-*"))
    result = json.loads((output_dir / "ladder.json").read_text())
    assert result["levels"] == [50000, 100000]
    assert len(result["trees"]) == 18
    assert len(result["pairs"]) == 27
    assert {
        group: sum(pair["group"] == group for pair in result["pairs"])
        for group in (
            "within_50000",
            "within_100000",
            "between_50000_100000_same_rep",
        )
    } == {
        "within_50000": 9,
        "within_100000": 9,
        "between_50000_100000_same_rep": 9,
    }


def test_missing_two_trees_refuses_before_output(monkeypatch, tmp_path, capsys):
    base, root, old_inputs, queue_dir = make_fixture(
        tmp_path, missing=("B.50000.r3", "D.50000.r3")
    )
    monkeypatch.setattr(ladder, "BASE", base)
    monkeypatch.setattr(ladder, "QUEUE_DIR", queue_dir)
    monkeypatch.setattr(ladder, "GRADIENT_DIR", root)
    monkeypatch.setattr(ladder, "OLD_INPUTS", old_inputs)
    monkeypatch.setattr(ladder.os, "nice", lambda increment: None)

    assert ladder._main(["--levels", "20000", "50000"]) == 1
    error = capsys.readouterr().err
    assert "refusing to write" in error
    assert "incomplete 20000/50000 ladder: 2 of 18 trees" in error
    assert "B.50000.r3" in error and "D.50000.r3" in error
    assert not list(queue_dir.glob("ladder-*"))


def test_sample_set_mismatch_refuses_before_output(
    monkeypatch, tmp_path, capsys
):
    base, root, old_inputs, queue_dir = make_fixture(tmp_path)
    alignment = base / "17run_v4_nj_4dtv_tree/work/A/A.ml20k.fa"
    alignment.write_text(LEAF_SEQUENCES + ">t5\nA\n", encoding="utf-8")
    monkeypatch.setattr(ladder, "BASE", base)
    monkeypatch.setattr(ladder, "QUEUE_DIR", queue_dir)
    monkeypatch.setattr(ladder, "GRADIENT_DIR", root)
    monkeypatch.setattr(ladder, "OLD_INPUTS", old_inputs)
    monkeypatch.setattr(ladder.os, "nice", lambda increment: None)

    assert ladder._main(["--levels", "20000", "50000"]) == 1
    error = capsys.readouterr().err
    assert "refusing to write" in error
    assert "A.20000.r1: leaves differ from original alignment" in error
    assert not list(queue_dir.glob("ladder-*"))
