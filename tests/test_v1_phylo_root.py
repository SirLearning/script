"""Isolated synthetic tests for scripts/v1_phylo_root.py."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "scripts" / "v1_phylo_root.py"
SRC_PYTHON = REPO_ROOT / "src" / "python"
if str(SRC_PYTHON) not in sys.path:
    sys.path.insert(0, str(SRC_PYTHON))


def _load_tree_module():
    tree_source = SRC_PYTHON / "genetics" / "genomics" / "population" / "tree.py"
    spec = importlib.util.spec_from_file_location("_test_v1_phylo_tree", tree_source)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


_TREE = _load_tree_module()
leaf_names = _TREE.leaf_names
parse_newick = _TREE.parse_newick


def _load_script_module():
    spec = importlib.util.spec_from_file_location("v1_phylo_root_under_test", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _write_inputs(
    tmp_path: Path,
    name: str,
    tree: str,
    core: list[str],
    outgroup: list[str],
) -> tuple[Path, Path, Path, Path, Path]:
    base = tmp_path / name
    base.mkdir()
    tree_path = base / "tree.nwk"
    core_path = base / "core.txt"
    outgroup_path = base / "outgroup.txt"
    tree_path.write_text(tree, encoding="utf-8")
    core_path.write_text("\n".join(core) + "\n", encoding="utf-8")
    outgroup_path.write_text("\n".join(outgroup) + "\n", encoding="utf-8")
    outdir = base / "rooted_out"
    return base, tree_path, core_path, outgroup_path, outdir


def _run_cli(
    tmp_path: Path,
    tree: str,
    core: list[str],
    outgroup: list[str],
    name: str = "case",
) -> tuple[subprocess.CompletedProcess[str], Path, tuple[bytes, bytes, bytes]]:
    _, tree_path, core_path, outgroup_path, outdir = _write_inputs(
        tmp_path, name, tree, core, outgroup
    )
    originals = (
        tree_path.read_bytes(),
        core_path.read_bytes(),
        outgroup_path.read_bytes(),
    )
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    completed = subprocess.run(
        [
            sys.executable,
            "-B",
            str(SCRIPT),
            "--tree",
            str(tree_path),
            "--core",
            str(core_path),
            "--outgroup",
            str(outgroup_path),
            "--outdir",
            str(outdir),
        ],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        timeout=120,
        check=False,
    )
    assert originals == (
        tree_path.read_bytes(),
        core_path.read_bytes(),
        outgroup_path.read_bytes(),
    )
    return completed, outdir, originals


def _canonical(key_leaves: frozenset[str], all_leaves: frozenset[str]) -> frozenset[str]:
    other = all_leaves - key_leaves
    if (len(key_leaves), tuple(sorted(key_leaves))) <= (
        len(other),
        tuple(sorted(other)),
    ):
        return key_leaves
    return other


def _split_maps(root) -> tuple[dict[frozenset[str], float], dict[frozenset[str], frozenset[str]]]:
    all_leaves = frozenset(leaf_names(root))
    lengths: dict[frozenset[str], list[float]] = {}
    supports: dict[frozenset[str], set[str]] = {}

    def visit(node) -> frozenset[str]:
        if node.is_leaf:
            leaves = frozenset({node.name})
        else:
            collected: set[str] = set()
            for child in node.children:
                collected.update(visit(child))
            leaves = frozenset(collected)
        if node is not root:
            key = _canonical(leaves, all_leaves)
            lengths.setdefault(key, []).append(float(node.length))
            if not node.is_leaf and node.name:
                supports.setdefault(key, set()).add(node.name)
        return leaves

    visit(root)
    return (
        {key: sum(values) for key, values in lengths.items()},
        {key: frozenset(values) for key, values in supports.items()},
    )


def _assert_rerooted(
    rooted_text: str,
    input_text: str,
    core: list[str],
    outgroup: list[str],
    target_length: float,
    parser=parse_newick,
) -> None:
    before = parser(input_text)
    after = parser(rooted_text)
    assert len(after.children) == 2
    assert after.name == ""
    assert {
        frozenset(leaf_names(child)) for child in after.children
    } == {frozenset(core), frozenset(outgroup)}
    for child in after.children:
        assert child.length == pytest.approx(target_length / 2.0)

    input_lengths, input_supports = _split_maps(before)
    output_lengths, output_supports = _split_maps(after)
    assert set(output_lengths) == set(input_lengths)
    for split, length in input_lengths.items():
        assert output_lengths[split] == pytest.approx(
            length, rel=1e-12, abs=1e-15
        )
    assert output_supports == input_supports
    assert frozenset(leaf_names(after)) == frozenset(core) | frozenset(outgroup)


def test_child_side_outgroup_roots_at_midpoint_and_preserves_support(tmp_path):
    tree = "((O1:1,O2:1)0.95:3,C1:1,C2:1);\n"
    core = ["C1", "C2"]
    outgroup = ["O1", "O2"]
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, "standard")
    assert completed.returncode == 0, completed.stderr
    assert sorted(path.name for path in outdir.iterdir()) == ["qc.json", "rooted.nwk"]

    rooted_text = (outdir / "rooted.nwk").read_text(encoding="utf-8")
    _assert_rerooted(rooted_text, tree, core, outgroup, target_length=3.0)
    qc = json.loads((outdir / "qc.json").read_text(encoding="utf-8"))
    assert qc["tips"] == {"total": 4, "core": 2, "outgroup": 2}
    assert qc["root_edge"]["length"] == pytest.approx(3.0)
    assert qc["root_edge"]["support"] == "0.95"
    assert qc["root_edge"]["half_lengths"] == pytest.approx([1.5, 1.5])
    assert qc["support"]["internal_edges"] == 2
    assert qc["support"]["labelled"] == 1
    assert qc["support"]["missing"] == 1
    assert qc["support"]["min"] == pytest.approx(0.95)
    assert qc["verification"] == {
        "reread": True,
        "partitions": True,
        "branch_lengths": True,
        "support": True,
    }


def test_complement_side_outgroup_is_accepted_without_losing_support(tmp_path):
    tree = "(((C1:1,C2:1)0.80:1,C3:1)0.90:2,O1:1,O2:1);\n"
    core = ["C1", "C2", "C3"]
    outgroup = ["O1", "O2"]
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, "complement")
    assert completed.returncode == 0, completed.stderr

    rooted_text = (outdir / "rooted.nwk").read_text(encoding="utf-8")
    _assert_rerooted(rooted_text, tree, core, outgroup, target_length=2.0)
    qc = json.loads((outdir / "qc.json").read_text(encoding="utf-8"))
    assert qc["root_edge"]["support"] == "0.90"
    assert qc["support"]["labelled"] == 2
    assert qc["support"]["missing"] == 1
    assert qc["support"]["max"] == pytest.approx(0.90)
    assert qc["support"]["min"] == pytest.approx(0.80)


def test_singleton_outgroup_can_use_a_terminal_edge(tmp_path):
    tree = "((C1:1,C2:1)0.80:1,C3:1,O1:2);\n"
    core = ["C1", "C2", "C3"]
    outgroup = ["O1"]
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, "singleton")
    assert completed.returncode == 0, completed.stderr

    rooted_text = (outdir / "rooted.nwk").read_text(encoding="utf-8")
    _assert_rerooted(rooted_text, tree, core, outgroup, target_length=2.0)
    qc = json.loads((outdir / "qc.json").read_text(encoding="utf-8"))
    assert qc["root_edge"]["support"] is None
    assert qc["tips"] == {"total": 4, "core": 3, "outgroup": 1}


def test_zero_branches_duplicate_sequences_and_polytomies_are_kept(tmp_path):
    tree = (
        "((O1:1,O2:1)0.80:1,"
        "((DUP1:0,DUP2:0)0.90:0,C1:1,C2:1)0.70:1,C3:1);\n"
    )
    core = ["DUP1", "DUP2", "C1", "C2", "C3"]
    outgroup = ["O1", "O2"]
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, "degenerate")
    assert completed.returncode == 0, completed.stderr

    rooted_text = (outdir / "rooted.nwk").read_text(encoding="utf-8")
    _assert_rerooted(rooted_text, tree, core, outgroup, target_length=1.0)
    qc = json.loads((outdir / "qc.json").read_text(encoding="utf-8"))
    assert qc["zero_branches"] == {"input": 3, "rooted": 3}
    assert qc["multifurcations"] == {
        "input_unrooted_nodes": 1,
        "rooted_nodes": 1,
    }
    assert qc["support"]["labelled"] == 3
    assert qc["support"]["missing"] == 1
    assert qc["support"]["median"] == pytest.approx(0.80)
    assert "DUP1" in leaf_names(parse_newick(rooted_text))
    assert "DUP2" in leaf_names(parse_newick(rooted_text))


def test_nonmonophyletic_outgroup_writes_only_diagnostic_and_exits_nonzero(tmp_path):
    tree = (
        "((O1:1,O2:1)0.93:1,"
        "(O3:1,C1:1,C2:1)0.50:1,"
        "(C3:1,C4:1,C5:1)0.60:1);\n"
    )
    core = ["C1", "C2", "C3", "C4", "C5"]
    outgroup = ["O1", "O2", "O3"]
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, "nonmono")
    assert completed.returncode != 0
    assert sorted(path.name for path in outdir.iterdir()) == ["diagnostic.json"]

    diagnostic = json.loads(
        (outdir / "diagnostic.json").read_text(encoding="utf-8")
    )
    assert diagnostic["status"] == "outgroup_not_monophyletic"
    assert diagnostic["outgroup_tips"] == 3
    assert diagnostic["core_tips"] == 5
    assert diagnostic["closest_split"] == {
        "side_ids": ["O1", "O2"],
        "side_size": 2,
        "orientation": "subtree",
        "support": "0.93",
        "length": 1.0,
        "symmetric_difference": 1,
    }
    assert diagnostic["misclassified_ids"] == ["O3"]
    assert diagnostic["misclassified_count"] == 1
    assert diagnostic["outgroup_missing_from_split"] == ["O3"]
    assert diagnostic["outgroup_missing_count"] == 1
    assert diagnostic["non_outgroup_in_split"] == []
    assert diagnostic["non_outgroup_count"] == 0
    assert "not monophyletic" in completed.stderr


@pytest.mark.parametrize(
    "name,tree,core,outgroup,message",
    [
        (
            "missing_leaf",
            "((C1:1,C2:1):1,O1:1,O2:1);\n",
            ["C1", "C2", "C_MISSING"],
            ["O1", "O2"],
            "missing from tree",
        ),
        (
            "extra_leaf",
            "((C1:1,C2:1):1,O1:1,O2:1,C_EXTRA:1);\n",
            ["C1", "C2"],
            ["O1", "O2"],
            "not requested",
        ),
        (
            "duplicate_core",
            "((C1:1,C2:1):1,O1:1,O2:1);\n",
            ["C1", "C1", "C2"],
            ["O1", "O2"],
            "duplicate core IDs",
        ),
        (
            "duplicate_outgroup",
            "((C1:1,C2:1):1,O1:1,O2:1);\n",
            ["C1", "C2"],
            ["O1", "O1", "O2"],
            "duplicate outgroup IDs",
        ),
        (
            "overlap",
            "((C1:1,C2:1):1,O1:1,O2:1);\n",
            ["C1", "C2", "O1"],
            ["O1", "O2"],
            "core and outgroup overlap",
        ),
        (
            "duplicate_tree_leaf",
            "((C1:1,C1:1):1,O1:1,O2:1);\n",
            ["C1", "C2"],
            ["O1", "O2"],
            "duplicate leaf IDs in tree",
        ),
    ],
)
def test_id_and_leaf_set_errors_do_not_write_output(
    tmp_path, name, tree, core, outgroup, message
):
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, name)
    assert completed.returncode != 0
    assert message in completed.stderr
    assert not outdir.exists()


def test_existing_output_directory_is_never_overwritten(tmp_path):
    tree = "((O1:1,O2:1)0.95:3,C1:1,C2:1);\n"
    core = ["C1", "C2"]
    outgroup = ["O1", "O2"]
    base, _, _, _, outdir = _write_inputs(
        tmp_path, "existing", tree, core, outgroup
    )
    outdir.mkdir()
    sentinel = outdir / "existing.txt"
    sentinel.write_text("keep me\n", encoding="utf-8")
    completed = subprocess.run(
        [
            sys.executable,
            "-B",
            str(SCRIPT),
            "--tree",
            str(base / "tree.nwk"),
            "--core",
            str(base / "core.txt"),
            "--outgroup",
            str(base / "outgroup.txt"),
            "--outdir",
            str(outdir),
        ],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        timeout=120,
        check=False,
    )
    assert completed.returncode != 0
    assert "already exists" in completed.stderr
    assert sentinel.read_text(encoding="utf-8") == "keep me\n"
    assert sorted(path.name for path in outdir.iterdir()) == ["existing.txt"]


def test_quoted_labels_with_spaces_and_colons_round_trip(tmp_path):
    tree = (
        "(('A:einkorn':1,'B:speltoides S_':1,'D:L2':1)0.90:2,"
        "'CORE 1':1,'CORE:2':1,CORE3:1);\n"
    )
    core = ["CORE 1", "CORE:2", "CORE3"]
    outgroup = ["A:einkorn", "B:speltoides S_", "D:L2"]
    completed, outdir, _ = _run_cli(tmp_path, tree, core, outgroup, "quoted")
    assert completed.returncode == 0, completed.stderr

    rooted_text = (outdir / "rooted.nwk").read_text(encoding="utf-8")
    module = _load_script_module()
    rooted = module.parse_newick_strict(rooted_text)
    assert frozenset(leaf_names(rooted)) == frozenset(core) | frozenset(outgroup)
    assert "'A:einkorn'" in rooted_text
    assert "'B:speltoides S_'" in rooted_text
    assert "'CORE 1'" in rooted_text
    assert "'CORE:2'" in rooted_text
    _assert_rerooted(
        rooted_text,
        tree,
        core,
        outgroup,
        target_length=2.0,
        parser=module.parse_newick_strict,
    )
    qc = json.loads((outdir / "qc.json").read_text(encoding="utf-8"))
    assert qc["tips"] == {"total": 6, "core": 3, "outgroup": 3}
    assert qc["root_edge"]["support"] == "0.90"
