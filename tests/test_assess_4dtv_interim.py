import pytest
import json
from scripts import assess_4dtv_interim as interim
from scripts.assess_4dtv_interim import summarize


def test_summary_uses_both_directions_and_worst():
    pair = {"rf_normalized": .3, "quartets_disagree": 2, "quartets_resolved_both": 10}
    for level in ("major100", "major1pct"):
        pair[level + "_a_to_b"] = {"major": 10, "exact": 8, "near": 9}
        pair[level + "_b_to_a"] = {"major": 10, "exact": 6, "near": 8}
    result = summarize([pair])
    assert result["major100_exact"] == {"median": .7, "worst": .6}
    assert result["major100_near"]["median"] == pytest.approx(.85)
    assert result["major100_near"]["worst"] == .8
    assert result["quartet_disagreement"]["worst"] == .2
    with pytest.raises(ValueError, match="empty"):
        summarize([])


def test_completed_inputs_require_exact_hashes_and_labels(tmp_path, monkeypatch):
    root = tmp_path / "run"
    for directory in ("engine/state", "engine/trees", "engine/logs", "inputs"):
        (root / directory).mkdir(parents=True)
    monkeypatch.setattr(interim.queue, "expected_input", lambda stage, label, run: run / "inputs" / (label + ".fa"))
    state = {"tasks": {}}
    for sg in "ABD":
        for rep in (1, 2, 3):
            label = f"{sg}.20000.r{rep}"
            source = root / "inputs" / (label + ".fa")
            tree = root / "engine/trees" / (label + ".nwk")
            log = root / "engine/logs" / (label + ".attempt.log")
            source.write_text("input")
            tree.write_text("tree")
            digest = interim.trees.sha256(tree)
            meta = {"label": label, "exit_code": 0, "elapsed_seconds": 1.0,
                    "output": {"path": str(tree), "sha256": digest}}
            log.with_suffix(".meta.json").write_text(json.dumps(meta))
            marker = {"label": label, "exit_code": 0, "task_log": str(log),
                      "input": {"path": str(source), "sha256": interim.trees.sha256(source)},
                      "output": {"path": str(tree), "sha256": digest}}
            tree.with_suffix(".nwk.ok").write_text(json.dumps(marker))
            state["tasks"][label] = {"status": "done", "output_sha256": digest}
    (root / "engine/state/state.json").write_text(json.dumps(state))
    assert len(interim.gradient_inputs(root)) == 9
    (root / "inputs/A.20000.r1.fa").write_text("changed")
    with pytest.raises(ValueError, match="provenance"):
        interim.gradient_inputs(root)
