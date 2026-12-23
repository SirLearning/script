import fcntl
import os

import pytest
from scripts import assess_4dtv_queue as queue

from scripts.assess_4dtv_queue import (acquire_lock, expected_input, expected_labels,
                                      judge_level, read_ready, save_once, select_pairs,
                                      timing_metadata, validate_input_path)


def test_pending_and_expected_grid(tmp_path):
    assert read_ready("gradient", tmp_path) is None
    assert len(expected_labels("gradient")) == 27
    assert len(expected_labels("full")) == 3
    with pytest.raises(ValueError):
        expected_labels("unknown")


def test_exclusive_lock(tmp_path):
    fd = acquire_lock(tmp_path)
    try:
        with pytest.raises(BlockingIOError):
            acquire_lock(tmp_path)
    finally:
        fcntl.flock(fd, fcntl.LOCK_UN)
        os.close(fd)
    fd = acquire_lock(tmp_path)
    os.close(fd)


def test_expected_gradient_and_full_inputs(tmp_path):
    old = tmp_path / "old"
    root = tmp_path / "run"
    assert expected_input("gradient", "A.20000.r1", root, old) == old / "A.20000.r1.fa"
    assert expected_input("gradient", "B.50000.r2", root, old) == root / "inputs/B.50000.r2.fa"
    assert expected_input("gradient", "D.100000.r3", root, old) == root / "inputs/D.100000.r3.fa"
    assert expected_input("full", "A.full.r1", root, old) == root / "inputs/A.full.fa"
    with pytest.raises(ValueError):
        expected_input("gradient", "A.999.r1", root, old)


def test_reject_wrong_and_symlinked_input(tmp_path):
    expected = tmp_path / "A.fa"
    wrong = tmp_path / "B.fa"
    expected.write_text("A")
    wrong.write_text("A")
    validate_input_path(expected, expected)
    with pytest.raises(ValueError, match="differs"):
        validate_input_path(wrong, expected)
    alias = tmp_path / "alias.fa"
    alias.symlink_to(wrong)
    with pytest.raises(ValueError, match="differs"):
        validate_input_path(alias, expected)
    escaped = tmp_path / "expected_link.fa"
    escaped.symlink_to(wrong)
    with pytest.raises(ValueError, match="differs"):
        validate_input_path(escaped, escaped)


def test_pair_grid_is_unique_and_targets_iq():
    ids = {"baseline:iq2_ml", "baseline:iq2_ufboot", "baseline:fasttree_r1",
           "gradient:A.20000.r1", "gradient:A.20000.r2", "gradient:A.50000.r1"}
    pairs = select_pairs(ids, "gradient")
    assert len(pairs) == len(set(pairs))
    assert ("baseline:iq2_ml", "gradient:A.20000.r1") in pairs
    assert ("gradient:A.20000.r1", "gradient:A.20000.r2") in pairs
    assert ("gradient:A.20000.r1", "gradient:A.50000.r1") in pairs
    assert len(select_pairs({f"baseline:{i}" for i in range(5)}, "baseline")) == 10


def test_thresholds_and_atomic_no_clobber(tmp_path):
    coverage = {"major": 100, "exact": 95, "near": 95}
    pairs = [{"subgenome": "A", "a": f"gradient:A.20000.r{i}", "b": f"gradient:A.20000.r{j}",
              "major100_a_to_b": coverage, "major100_b_to_a": coverage} for i, j in ((1, 2), (1, 3), (2, 3))]
    records = [{"subgenome": "A", "id": f"A.20000.r{i}", "nonroot_polytomies": 0,
                "support_major100": {"total": 100, "ge95": 90}} for i in range(1, 4)]
    assert judge_level(pairs, records, "A", 20000)["pass"]
    records[0]["nonroot_polytomies"] = 1
    assert not judge_level(pairs, records, "A", 20000)["pass"]
    target = tmp_path / "result.json"
    save_once(target, {"status": "complete"})
    with pytest.raises(FileExistsError):
        save_once(target, {"status": "replacement"})


def test_completion_between_read_and_service_check(monkeypatch, tmp_path):
    calls = iter([None, {"complete": True}])
    monkeypatch.setattr(queue, "read_ready", lambda stage, root: next(calls))
    def stopped(stage):
        raise RuntimeError("inactive")
    monkeypatch.setattr(queue, "require_running", stopped)
    assert queue.check_ready_or_running("gradient", tmp_path) == {"complete": True}


def test_timing_metadata_matches_tree(tmp_path):
    import json
    meta = tmp_path / "a.meta.json"
    tree = tmp_path / "a.nwk"
    meta.write_text(json.dumps({"label": "A.20000.r1", "exit_code": 0, "elapsed_seconds": 12.5,
                                "output": {"path": str(tree), "sha256": "abc"}}))
    assert timing_metadata(meta, "A.20000.r1", tree, "abc")["wall_seconds"] == 12.5
    with pytest.raises(ValueError, match="timing metadata"):
        timing_metadata(meta, "A.20000.r1", tree, "wrong")
