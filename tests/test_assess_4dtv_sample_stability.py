import csv
import json

import pytest

from scripts import assess_4dtv_ladder as ladder
from scripts import assess_4dtv_queue as queue
from scripts import assess_4dtv_reference as refs
from scripts import assess_4dtv_sample_stability as stability
from scripts import assess_4dtv_trees as trees

NAMES = tuple(f"t{index}" for index in range(1, 13))
FASTA = "".join(f">{name}\nA\n" for name in NAMES)
STAR = "(" + ",".join(f"{name}:1" for name in NAMES) + ");\n"
CL = "Cultivar (CL)"
EU = "Landrace_European (LR_EU)"
WE = "Wild emmer (WE)"


def _sample_design(sg):
    if sg == "A":
        k5 = ["C1"] * 8 + ["C2"] * 4
        k10 = ["K1"] * 8 + ["K2"] * 2 + ["K3"] * 2
        evolution = (
            [CL] * 5
            + [EU] * 2
            + [WE]
            + ["unsure", "unsure Persian wheat", "corrected AABB", "Other hexaploids"]
        )
        n_over = [0] * 7 + [1] + [0] * 4
    elif sg == "B":
        k5 = ["C1"] * 8 + ["C2"] * 4
        k10 = ["K1"] * 8 + ["K2"] * 2 + ["K3"] * 2
        evolution = [CL] + ["unsure"] * 11
        n_over = [0] * 12
    else:
        k5 = ["C1"] * 4 + ["C2"] * 4 + ["C3"] * 4
        k10 = ["K1"] * 4 + ["K2"] * 4 + ["K3"] * 4
        evolution = [CL] * 4 + [EU] * 4 + [WE] * 4
        n_over = [0] * 12
    return k5, k10, evolution, n_over


def _normalized_evolution(raw):
    if raw.startswith("unsure"):
        return "unsure"
    return raw


def _evidence_row(sg, index, raw, normalized, k5, k10, n_over):
    top = normalized
    candidate = normalized if raw in (CL, EU, WE) else ""
    sensitivity = "False"
    if sg == "A" and index in (5, 7, 8):
        # t6 (known cross-group), t8 (high-N, excluded), t9 (unknown).
        top = CL
        candidate = CL
        sensitivity = "True"
    if sg == "D":
        top = "tie"
        candidate = ""
    return {
        "subgenome": sg,
        "sample": NAMES[index],
        "evolution_classified": raw,
        "label": normalized,
        "pc10_top": top,
        "pc10_share": "0.8",
        "pc10_own": top,
        "pc10_nearest5": "t1,t2",
        "pc20_top": top,
        "pc20_share": "0.75",
        "pc20_own": top,
        "q10_top": top,
        "q10_share": "0.8",
        "q10_own": top,
        "q10_nearest5": "t1,t2",
        "q5_top": top,
        "q5_share": "0.75",
        "q5_own": top,
        "candidate": candidate,
        "sensitivity": sensitivity,
        "N_over_50pct": str(n_over),
    }


def _write_tsv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row.get(column, "") for column in columns])


def _write_reference_tables(base):
    k5_columns = (
        "sample",
        "dominant_component",
        "max_q",
        "admix_cluster",
        "admix_cluster_confident",
        "confident_threshold",
    )
    k10_columns = k5_columns
    pca_columns = ("sample", *[f"PC{index}" for index in range(1, 11)])
    evidence_columns = (
        "subgenome",
        "sample",
        "evolution_classified",
        "label",
        *stability.TOP_FIELDS,
    )
    evidence_rows = []
    for sg in "ABD":
        k5, k10, evolution, n_over = _sample_design(sg)
        k5_rows = []
        k10_rows = []
        pca_rows = []
        for index, sample in enumerate(NAMES):
            k5_rows.append(
                {
                    "sample": sample,
                    "dominant_component": "1",
                    "max_q": "0.9",
                    "admix_cluster": k5[index],
                    "admix_cluster_confident": k5[index],
                    "confident_threshold": "0.7",
                }
            )
            k10_rows.append(
                {
                    "sample": sample,
                    "dominant_component": "1",
                    "max_q": "0.9",
                    "admix_cluster": k10[index],
                    "admix_cluster_confident": k10[index],
                    "confident_threshold": "0.7",
                }
            )
            pca_rows.append(
                {
                    "sample": sample,
                    **{
                        f"PC{pc}": f"{(index + 1) * pc / 1000:.6f}"
                        for pc in range(1, 11)
                    },
                }
            )
            evidence_rows.append(
                _evidence_row(
                    sg,
                    index,
                    evolution[index],
                    _normalized_evolution(evolution[index]),
                    k5[index],
                    k10[index],
                    n_over[index],
                )
            )
        info20 = base / "20run_v4_composites/info"
        pca_info22 = base / "22run_v4_pca/info"
        info20.mkdir(parents=True, exist_ok=True)
        pca_info22.mkdir(parents=True, exist_ok=True)
        _write_tsv(info20 / f"{sg}.common.clusters.k5.tsv", k5_columns, k5_rows)
        _write_tsv(info20 / f"{sg}.common.clusters.k10.tsv", k10_columns, k10_rows)
        _write_tsv(pca_info22 / f"{sg}.pca.scores.tsv", pca_columns, pca_rows)
    evidence_path = base / "32run_v4_evolution_evidence/FastTree/samples.tsv"
    evidence_path.parent.mkdir(parents=True, exist_ok=True)
    _write_tsv(evidence_path, evidence_columns, evidence_rows)


def _make_fixture(tmp_path, levels=(20000, 50000), missing=()):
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
        alignment.write_text(FASTA, encoding="utf-8")
    _write_reference_tables(base)

    labels = ladder._expected_labels(levels)
    tasks = {}
    for label in labels:
        if label in missing:
            continue
        sg, size, rep = ladder._split_label(label)
        expected_input = queue.expected_input(
            "gradient", label, root, old_inputs=old_inputs
        )
        expected_input.write_text(FASTA, encoding="utf-8")
        tree = root / "engine/trees" / f"{label}.nwk"
        tree.write_text(STAR, encoding="utf-8")
        tree_hash = trees.sha256(tree)
        input_hash = trees.sha256(expected_input)
        task_log = root / "engine/logs" / f"{label}.20261220T000000Z-1-test.log"
        meta = task_log.with_suffix(".meta.json")
        meta.write_text(
            json.dumps(
                {
                    "label": label,
                    "exit_code": 0,
                    "elapsed_seconds": 1000 + rep,
                    "output": {"path": str(tree), "sha256": tree_hash},
                }
            ),
            encoding="utf-8",
        )
        marker = tree.with_suffix(tree.suffix + ".ok")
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
                        "leaf_count": len(NAMES),
                    },
                    "input": {
                        "path": str(expected_input),
                        "sha256": input_hash,
                        "sequences": len(NAMES),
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
            "leaf_count": len(NAMES),
            "meta": str(meta),
        }
    (root / "engine/state/state.json").write_text(
        json.dumps({"updated_at": "2026-12-20T00:00:00+00:00", "tasks": tasks}),
        encoding="utf-8",
    )
    return base, root, old_inputs, queue_dir


def _install(monkeypatch, tmp_path, levels=(20000, 50000), missing=()):
    base, root, old_inputs, queue_dir = _make_fixture(
        tmp_path, levels=levels, missing=missing
    )
    monkeypatch.setattr(stability, "BASE", base)
    monkeypatch.setattr(stability, "QUEUE_DIR", queue_dir)
    monkeypatch.setattr(stability, "GRADIENT_DIR", root)
    monkeypatch.setattr(stability, "OLD_INPUTS", old_inputs)
    monkeypatch.setattr(stability.os, "nice", lambda increment: None)
    monkeypatch.setattr(refs, "BASE", base)
    return base, root, old_inputs, queue_dir


def _read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _row(rows, sg, level, sample):
    return next(
        row
        for row in rows
        if row["subgenome"] == sg
        and int(row["level"]) == level
        and row["sample"] == sample
    )


def test_known_mask_top_ties_and_display_rule():
    assert stability.evolution_label_known(CL, False)
    assert not stability.evolution_label_known(CL, True)
    for label in (
        "unsure",
        "unsure Persian wheat",
        "corrected AABB",
        "Other hexaploids",
    ):
        assert not stability.evolution_label_known(label, False)

    top = stability.summarize_labels(["A", "A", "B"])
    assert top == {
        "label": "A",
        "share": pytest.approx(2 / 3),
        "tie": False,
        "tied_labels": ["A"],
        "denominator": 3,
    }
    tie = stability.summarize_labels(["A", "A", "B", "B"])
    assert tie["label"] is None
    assert tie["tie"] is True
    assert tie["tied_labels"] == ["A", "B"]
    assert tie["share"] == pytest.approx(0.5)
    assert stability.summarize_labels([]) == {
        "label": None,
        "share": None,
        "tie": None,
        "tied_labels": [],
        "denominator": 0,
    }

    tops = [
        {"label": "A", "share": 0.60, "tie": False},
        {"label": "A", "share": 0.75, "tie": False},
        {"label": "A", "share": 0.80, "tie": False},
    ]
    rows = [{"top": {"k5": top}, "evolution_known": {}} for top in tops]
    assert stability.stable_across_replicates(rows, "k5")
    rows[2]["top"]["k5"] = {"label": "B", "share": 0.80, "tie": False}
    assert not stability.stable_across_replicates(rows, "k5")
    rows[1]["top"]["k5"] = {"label": "A", "share": 0.59, "tie": False}
    assert not stability.stable_across_replicates(rows, "k5")
    rows[1]["top"]["k5"] = {"label": None, "share": 0.9, "tie": True}
    assert not stability.stable_across_replicates(rows, "k5")

    known_rows = [
        {
            "evolution_known": {
                "anchor_known": True,
                "top": {"label": "A", "share": 1.0, "tie": False},
            }
        }
        for _ in range(3)
    ]
    assert stability.stable_across_replicates(
        known_rows, "evolution_known", require_anchor_known=True
    )
    known_rows[0]["evolution_known"]["anchor_known"] = False
    assert not stability.stable_across_replicates(
        known_rows, "evolution_known", require_anchor_known=True
    )


def test_cli_hand_calculated_fixture(monkeypatch, tmp_path, capsys):
    base, root, old_inputs, queue_dir = _install(monkeypatch, tmp_path)
    assert stability._main(["--levels", "20000", "50000"]) == 0
    stdout = capsys.readouterr().out
    assert '"trees":18' in stdout
    assert '"levels":[20000,50000]' in stdout

    output_dirs = list(queue_dir.glob("sample-stability-20000-50000-*"))
    assert len(output_dirs) == 1
    output_dir = output_dirs[0]
    assert sorted(path.name for path in output_dir.iterdir()) == [
        "focus.tsv",
        "samples.tsv",
        "stability.json",
    ]
    result = json.loads((output_dir / "stability.json").read_text())
    assert result["schema"] == "4dtv-sample-stability-v1"
    assert result["status"] == "complete"
    assert result["levels"] == [20000, 50000]
    assert result["tree_count"] == 18
    assert result["sample_level_count"] == 72
    assert len(result["trees"]) == 18
    assert len(result["level_summaries"]) == 6
    assert "samples" not in result
    assert result["output"]["json"] == str(output_dir / "stability.json")
    assert result["input_checks"]["missing_labels"] == []
    assert result["input_checks"]["missing_tree_samples"] == []
    assert result["input_checks"]["missing_evolution_evidence"] == []
    assert result["input_checks"]["sample_counts"] == {
        "A": 12,
        "B": 12,
        "D": 12,
    }
    assert result["input_checks"]["known_evolution_counts"] == {
        "A": {"known": 7, "excluded": 5},
        "B": {"known": 1, "excluded": 11},
        "D": {"known": 12, "excluded": 0},
    }
    assert set(result["input_checks"]["original_alignments"]) == {"A", "B", "D"}
    assert result["stability_rule"]["min_share"] == 0.60
    assert result["stability_rule"]["role"].startswith("display rule only")
    assert "not independent" in result["limitations"]
    assert "not recomputed" in result["limitations"]
    assert result["focus"]["n"] > 0
    assert result["focus"]["by_reason"][
        "evolution_known_stable_cross_group"
    ] >= 1
    assert result["focus"]["by_reason"][
        "pcq_candidate_supports_stable_evolution_cross_group"
    ] >= 1

    a_tree = next(
        tree for tree in result["trees"] if tree["id"] == "A.20000.r1"
    )
    assert a_tree["leaves"] == 12
    assert a_tree["eligible"] == a_tree["sampled"] == 12
    assert a_tree["neighbor_count"] == {
        "min": 11,
        "median": 11,
        "max": 11,
    }
    assert a_tree["ties"] == 12
    assert a_tree["max_neighbors"] == 11
    assert a_tree["known_no_neighbor_count"] == 0
    assert a_tree["anchor_known_count"] == 7
    assert a_tree["known_denominator"] == {
        "min": 6,
        "median": 6,
        "max": 7,
    }
    assert a_tree["known_self_match"]["n"] == 7
    assert a_tree["known_self_match"]["mean"] == pytest.approx(11 / 21)
    assert a_tree["means"]["k5_neighbors_match"] == pytest.approx(17 / 33)
    assert a_tree["means"]["k5_random_match"] == pytest.approx(17 / 33)
    assert a_tree["means"]["k10_neighbors_match"] == pytest.approx(5 / 11)
    assert a_tree["means"]["k10_random_match"] == pytest.approx(5 / 11)
    assert a_tree["means"]["evolution_neighbors_match"] == pytest.approx(
        1 / 6
    )
    assert a_tree["means"]["evolution_random_match"] == pytest.approx(1 / 6)
    assert a_tree["top_tie_counts"]["k5"] == 0
    d_tree = next(
        tree for tree in result["trees"] if tree["id"] == "D.20000.r1"
    )
    assert d_tree["top_tie_counts"] == {
        "k5": 12,
        "k10": 12,
        "evolution": 12,
        "evolution_known": 12,
    }

    sample_rows = _read_tsv(output_dir / "samples.tsv")
    assert len(sample_rows) == 72
    t1 = _row(sample_rows, "A", 20000, "t1")
    for rep in (1, 2, 3):
        prefix = f"r{rep}_"
        assert int(t1[prefix + "neighbor_count"]) == 11
        assert t1[prefix + "k5_top_label"] == "C1"
        assert float(t1[prefix + "k5_top_share"]) == pytest.approx(7 / 11)
        assert t1[prefix + "k10_top_label"] == "K1"
        assert float(t1[prefix + "k10_top_share"]) == pytest.approx(7 / 11)
        assert float(t1[prefix + "k5_neighbors_match"]) == pytest.approx(7 / 11)
        assert float(t1[prefix + "k10_neighbors_match"]) == pytest.approx(7 / 11)
        assert float(t1[prefix + "k5_random_match"]) == pytest.approx(7 / 11)
        assert float(t1[prefix + "k10_random_match"]) == pytest.approx(7 / 11)
        assert t1[prefix + "evolution_top_label"] == CL
        assert float(t1[prefix + "evolution_top_share"]) == pytest.approx(4 / 11)
        assert float(t1[prefix + "evolution_neighbors_match"]) == pytest.approx(
            4 / 11
        )
        assert int(t1[prefix + "evolution_known_denominator"]) == 6
        assert t1[prefix + "evolution_known_top_label"] == CL
        assert float(t1[prefix + "evolution_known_top_share"]) == pytest.approx(
            4 / 6
        )
        assert float(t1[prefix + "evolution_known_self_match"]) == pytest.approx(
            4 / 6
        )
        assert t1[prefix + "pca_neighbors_distance"]
        assert t1[prefix + "pca_random_distance"]
    assert t1["stable_k5"] == "true"
    assert t1["stable_k10"] == "true"
    assert t1["stable_evolution_known"] == "true"
    assert t1["stable_evolution"] == "false"
    assert t1["stable_cross_group_k5"] == "false"
    assert t1["stable_cross_group_evolution_known"] == "false"

    t9 = _row(sample_rows, "A", 20000, "t9")
    assert t9["own_evolution"] == "unsure"
    assert t9["anchor_known_evolution"] == "false"
    for rep in (1, 2, 3):
        prefix = f"r{rep}_"
        assert t9[prefix + "k5_top_label"] == "C1"
        assert float(t9[prefix + "k5_top_share"]) == pytest.approx(8 / 11)
        assert t9[prefix + "k10_top_label"] == "K1"
        assert float(t9[prefix + "k10_top_share"]) == pytest.approx(8 / 11)
        assert float(t9[prefix + "evolution_neighbors_match"]) == pytest.approx(0)
        assert int(t9[prefix + "evolution_known_denominator"]) == 7
        assert t9[prefix + "evolution_known_top_label"] == CL
        assert float(t9[prefix + "evolution_known_top_share"]) == pytest.approx(
            5 / 7
        )
        assert t9[prefix + "evolution_known_self_match"] == ""
    assert t9["stable_k5"] == "true"
    assert t9["stable_cross_group_k5"] == "true"
    assert t9["stable_k10"] == "true"
    assert t9["stable_cross_group_k10"] == "true"
    assert t9["stable_evolution"] == "false"
    assert t9["stable_evolution_known"] == "false"
    assert t9["pcq_comparable"] == "false"
    assert t9["candidate"] == CL
    assert t9["pcq_candidate_available"] == "true"
    assert t9["pcq_candidate_matches_evolution_top"] == ""
    assert t9["pcq_candidate_differs_own"] == ""
    assert "k5_stable_cross_group" in t9["focus_reasons"]

    t6 = _row(sample_rows, "A", 20000, "t6")
    assert t6["own_evolution"] == EU
    assert int(t6["r1_evolution_known_denominator"]) == 6
    assert t6["r1_evolution_known_top_label"] == CL
    assert float(t6["r1_evolution_known_top_share"]) == pytest.approx(5 / 6)
    assert float(t6["r1_evolution_known_self_match"]) == pytest.approx(1 / 6)
    assert t6["stable_evolution_known"] == "true"
    assert t6["stable_cross_group_evolution_known"] == "true"
    assert t6["stable_evolution"] == "false"
    assert t6["pcq_comparable"] == "true"
    assert t6["pc10_matches_evolution_top"] == "true"
    assert t6["pc20_matches_evolution_top"] == "true"
    assert t6["q10_matches_evolution_top"] == "true"
    assert t6["q5_matches_evolution_top"] == "true"
    assert t6["pcq_candidate_matches_evolution_top"] == "true"
    assert t6["pcq_candidate_differs_own"] == "true"
    assert t6["pcq_sensitivity_supports"] == "true"
    assert "evolution_known_stable_cross_group" in t6["focus_reasons"]
    assert (
        "pcq_candidate_supports_stable_evolution_cross_group"
        in t6["focus_reasons"]
    )
    assert (
        "pcq_sensitivity_supports_stable_evolution_cross_group"
        in t6["focus_reasons"]
    )

    t8 = _row(sample_rows, "A", 20000, "t8")
    assert t8["own_evolution"] == WE
    assert t8["N_over_50pct"] == "1"
    assert t8["anchor_known_evolution"] == "false"
    assert t8["stable_evolution_known"] == "false"
    assert t8["stable_cross_group_evolution_known"] == "false"
    assert t8["pcq_comparable"] == "false"
    assert t8["candidate"] == CL
    assert "pcq_candidate_supports_stable_evolution_cross_group" not in t8[
        "focus_reasons"
    ]

    b1 = _row(sample_rows, "B", 20000, "t1")
    assert b1["anchor_known_evolution"] == "true"
    assert int(b1["r1_evolution_known_denominator"]) == 0
    assert b1["r1_evolution_known_no_neighbors"] == "true"
    assert b1["r1_evolution_known_top_label"] == ""
    assert b1["r1_evolution_known_top_share"] == ""
    assert b1["r1_evolution_known_self_match"] == ""
    assert b1["stable_evolution_known"] == "false"
    assert b1["pcq_comparable"] == "false"
    assert b1["focus_reasons"] == ""
    b_summary = next(
        entry
        for entry in result["level_summaries"]
        if entry["subgenome"] == "B" and entry["level"] == 20000
    )
    assert b_summary["known_no_neighbor_replicates"] == 3
    assert b_summary["known_no_neighbor_samples"] == 1

    d1 = _row(sample_rows, "D", 20000, "t1")
    assert d1["r1_k5_top_label"] == ""
    assert d1["r1_k5_top_tie"] == "true"
    assert d1["r1_k5_top_tied_labels"] == "C2;C3"
    assert d1["r1_k10_top_tie"] == "true"
    assert d1["r1_evolution_top_tie"] == "true"
    assert d1["r1_evolution_known_top_tie"] == "true"
    assert d1["stable_k5"] == "false"
    assert d1["stable_evolution_known"] == "false"
    assert d1["focus_reasons"] == ""

    t10 = _row(sample_rows, "A", 20000, "t10")
    t11 = _row(sample_rows, "A", 20000, "t11")
    t12 = _row(sample_rows, "A", 20000, "t12")
    assert t10["own_evolution"] == "unsure Persian wheat"
    assert t12["own_evolution"] == "Other hexaploids"
    assert t10["anchor_known_evolution"] == "false"
    assert t11["own_evolution"] == "corrected AABB"
    assert t11["anchor_known_evolution"] == "false"
    assert t12["anchor_known_evolution"] == "false"
    assert t10["r1_evolution_known_self_match"] == ""
    assert t11["r1_evolution_known_self_match"] == ""
    assert t12["r1_evolution_known_self_match"] == ""
    assert t10["pcq_comparable"] == "false"
    assert t11["pcq_comparable"] == "false"
    assert t12["pcq_comparable"] == "false"

    focus_rows = _read_tsv(output_dir / "focus.tsv")
    assert len(focus_rows) == result["focus"]["n"]
    focus_t6 = _row(focus_rows, "A", 20000, "t6")
    assert "evolution_known_stable_cross_group" in focus_t6["focus_reasons"]
    assert "pcq_candidate_supports_stable_evolution_cross_group" in focus_t6[
        "focus_reasons"
    ]


def test_second_allowed_level_pair(monkeypatch, tmp_path):
    base, root, old_inputs, queue_dir = _install(
        monkeypatch, tmp_path, levels=(50000, 100000)
    )
    result = stability.run_stability(
        (50000, 100000),
        queue_dir=queue_dir,
        gradient_dir=root,
        old_inputs=old_inputs,
        now=None,
    )
    assert result["status"] == "complete"
    assert result["levels"] == [50000, 100000]
    assert result["tree_count"] == 18
    assert len(result["samples"]) == 72
    assert result["output"]["name"].startswith(
        "sample-stability-50000-100000-"
    )
    assert result["input_checks"]["missing_labels"] == []


def test_missing_reference_sample_refuses_before_output(
    monkeypatch, tmp_path, capsys
):
    base, root, old_inputs, queue_dir = _install(monkeypatch, tmp_path)
    path = base / "20run_v4_composites/info/D.common.clusters.k10.tsv"
    lines = path.read_text(encoding="utf-8").splitlines()
    path.write_text(
        "\n".join(line for line in lines if not line.startswith("t1\t"))
        + "\n",
        encoding="utf-8",
    )
    assert stability._main(["--levels", "20000", "50000"]) == 1
    assert "missing complete reference samples" in capsys.readouterr().err
    assert not list(queue_dir.glob("sample-stability-*"))


def test_output_directory_is_exclusive(monkeypatch, tmp_path):
    base, root, old_inputs, queue_dir = _install(monkeypatch, tmp_path)
    result = stability.run_stability(
        (20000, 50000),
        queue_dir=queue_dir,
        gradient_dir=root,
        old_inputs=old_inputs,
    )
    stability.write_result(result, queue_dir=queue_dir)
    with pytest.raises(FileExistsError):
        stability.write_result(result, queue_dir=queue_dir)
