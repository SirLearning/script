#!/usr/bin/env python3
"""Collapse weakly supported internal edges of an unrooted tree and measure resolution.

The input Newick tree is never modified.  A fresh unrooted internal-node graph is
built: a degree-three root is a normal internal node, while a degree-two root is
removed so that its two child edges become one edge and one split, never two.
Internal edges whose support is below the declared support-type threshold, or
whose support label is missing, are contracted.  Connected components of
contracted internal nodes are the post-collapse internal nodes.

Support types are explicit because their scales and label shapes differ:

``fasttree_shlike``
    Single FastTree SH-like value in [0, 1]; collapsed at 0.8 and at 0.95.
``iq2_ufboot``
    Single IQ-TREE 2 UFBoot integer percentage in [0, 100]; collapsed at 95.
``iq3_shalrt_ufboot``
    Ordered ``SH-aLRT/UFBoot`` percentage pair (UFBoot is an integer); an edge
    is retained only when both members meet 80 and 95 respectively.

Root labels are not edge supports and are ignored.  Negative, zero and very
short branch lengths are reported separately from topology and are not used
for edge collapse.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from statistics import median

for _key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.assess_4dtv_trees import load_engine  # noqa: E402

NEAR_ZERO = 1e-8
_NUMBER_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
_INTEGER_RE = re.compile(r"^\d{1,3}$")

SUPPORT_TYPES = {
    "fasttree_shlike": {
        "label_shape": "single",
        "scale": 1.0,
        "thresholds": (0.8, 0.95),
    },
    "iq2_ufboot": {
        "label_shape": "single",
        "scale": 100.0,
        "thresholds": (95.0,),
    },
    "iq3_shalrt_ufboot": {
        "label_shape": "ordered_pair",
        "scale": 100.0,
        "thresholds": ((80.0, 95.0),),
    },
}


def _support_spec(support_type: str) -> dict:
    try:
        return SUPPORT_TYPES[support_type]
    except KeyError:
        choices = ", ".join(sorted(SUPPORT_TYPES))
        raise ValueError(
            f"unknown support type {support_type!r}; choose one of: {choices}"
        ) from None


def parse_support_label(label: str, support_type: str) -> float | tuple[float, float] | None:
    """Parse one support label; empty labels are missing, malformed labels raise."""
    spec = _support_spec(support_type)
    text = label.strip()
    if not text:
        return None
    if spec["label_shape"] == "single":
        if not _NUMBER_RE.match(text):
            raise ValueError(f"{support_type}: malformed support label {label!r}")
        value = float(text)
        if not math.isfinite(value):
            raise ValueError(f"{support_type}: non-finite support label {label!r}")
        if support_type == "fasttree_shlike":
            if value < 0 or value > 1:
                raise ValueError(
                    f"fasttree_shlike: support {label!r} is outside [0, 1]; wrong scale"
                )
            return value
        if not _INTEGER_RE.match(text):
            raise ValueError(
                f"iq2_ufboot: support {label!r} is not an integer percentage; "
                "wrong scale or label shape"
            )
        if value < 0 or value > 100:
            raise ValueError(f"iq2_ufboot: support {label!r} is outside [0, 100]")
        return value
    if text.count("/") != 1:
        raise ValueError(
            f"{support_type}: support {label!r} must be an ordered SH-aLRT/UFBoot pair"
        )
    left, right = (part.strip() for part in text.split("/", 1))
    if not _NUMBER_RE.match(left) or not _INTEGER_RE.match(right):
        raise ValueError(
            f"{support_type}: support {label!r} must be SH-aLRT/UFBoot percentages "
            "(UFBoot integer); wrong scale or label shape"
        )
    sh_alrt = float(left)
    ufboot = float(int(right))
    if not math.isfinite(sh_alrt) or sh_alrt < 0 or sh_alrt > 100:
        raise ValueError(f"{support_type}: SH-aLRT {label!r} is outside [0, 100]")
    if ufboot < 0 or ufboot > 100:
        raise ValueError(f"{support_type}: UFBoot {label!r} is outside [0, 100]")
    return (sh_alrt, ufboot)


def _merge_root_support(
    left: float | tuple[float, float] | None,
    right: float | tuple[float, float] | None,
    spec: dict,
) -> float | tuple[float, float] | None:
    """Conservatively merge the two labels that describe one degree-two-root edge."""
    if left is None or right is None:
        return None
    if spec["label_shape"] == "single":
        return min(left, right)  # type: ignore[type-var]
    return (min(left[0], right[0]), min(left[1], right[1]))  # type: ignore[index]


def _index_tree(root):
    """Return nodes in preorder and their children index lists."""
    order = []
    parent = []
    stack = [(root, -1)]
    while stack:
        node, par = stack.pop()
        index = len(order)
        order.append(node)
        parent.append(par)
        if not node.is_leaf:
            for child in reversed(node.children):
                stack.append((child, index))
    children = [[] for _ in order]
    for index in range(1, len(order)):
        children[parent[index]].append(index)
    return order, children


def _branch_lengths(order) -> dict:
    missing = negative = zero = near_zero = 0
    observed = []
    for node in order[1:]:
        length = node.length
        if length is None:
            missing += 1
            continue
        if not math.isfinite(length):
            raise ValueError("non-finite branch length")
        observed.append(length)
        if length < 0:
            negative += 1
        elif length == 0:
            zero += 1
        elif length <= NEAR_ZERO:
            near_zero += 1
    return {
        "edges": len(order) - 1,
        "missing": missing,
        "negative": negative,
        "zero": zero,
        "near_zero": near_zero,
        "near_zero_threshold": NEAR_ZERO,
        "min": min(observed) if observed else None,
        "max": max(observed) if observed else None,
    }


def _minor_sizes(n_leaves: int, leaf_weight: list[int], edges: list) -> list[int]:
    """Minor leaf-side size for every internal edge of the unrooted graph."""
    m = len(leaf_weight)
    adjacency = [[] for _ in range(m)]
    for edge_id, (u, v, _support) in enumerate(edges):
        adjacency[u].append((v, edge_id))
        adjacency[v].append((u, edge_id))
    parent = [-2] * m
    parent_edge = [-1] * m
    order = []
    stack = [0]
    parent[0] = -1
    while stack:
        u = stack.pop()
        order.append(u)
        for v, edge_id in adjacency[u]:
            if v == parent[u]:
                continue
            if parent[v] != -2:
                raise ValueError("internal graph contains a cycle")
            parent[v] = u
            parent_edge[v] = edge_id
            stack.append(v)
    if len(order) != m:
        raise ValueError("internal graph is disconnected")
    weights = list(leaf_weight)
    minor = [0] * len(edges)
    for u in reversed(order):
        if parent[u] >= 0:
            minor[parent_edge[u]] = min(weights[u], n_leaves - weights[u])
            weights[parent[u]] += weights[u]
    if not weights[0] == n_leaves:
        raise ValueError("internal graph does not account for all leaves")
    return minor


def _graph(root, support_type: str) -> dict:
    spec = _support_spec(support_type)
    order, children = _index_tree(root)
    if not children or not children[0]:
        raise ValueError("tree root has no children")
    root_degree = len(children[0])
    if root_degree < 2:
        raise ValueError(f"root degree {root_degree} is not a valid unrooted tree")
    leaf_names = [node.name for node in order if not node.children]
    if len(leaf_names) < 4:
        raise ValueError("at least 4 leaves are required")
    if any(not name for name in leaf_names):
        raise ValueError("empty leaf name")
    if len(set(leaf_names)) != len(leaf_names):
        raise ValueError("duplicate leaf name")
    for index in range(1, len(order)):
        if children[index] and len(children[index]) < 2:
            raise ValueError("non-root internal node has a single child (degree 2)")

    parsed = {}
    for index in range(1, len(order)):
        if children[index]:
            parsed[index] = parse_support_label(order[index].name, support_type)

    suppress_root = root_degree == 2
    internal_indices = [
        index
        for index in range(len(order))
        if children[index] and not (index == 0 and suppress_root)
    ]
    if not internal_indices:
        raise ValueError("unrooted tree has no internal node")
    node_to_internal = {index: pos for pos, index in enumerate(internal_indices)}
    m = len(internal_indices)
    leaf_weight = [0] * m
    for index in range(len(order)):
        if not children[index] or (index == 0 and suppress_root):
            continue
        target = node_to_internal[index]
        for child in children[index]:
            if not children[child]:
                leaf_weight[target] += 1

    edges = []
    if suppress_root:
        first, second = children[0]
        first_internal = bool(children[first])
        second_internal = bool(children[second])
        if first_internal and second_internal:
            support = _merge_root_support(parsed[first], parsed[second], spec)
            edges.append(
                (node_to_internal[first], node_to_internal[second], support)
            )
        elif first_internal:
            leaf_weight[node_to_internal[first]] += 1
        elif second_internal:
            leaf_weight[node_to_internal[second]] += 1
        else:
            raise ValueError("root degree 2 has two leaf children")
    for index in range(len(order)):
        if not children[index] or (index == 0 and suppress_root):
            continue
        for child in children[index]:
            if children[child]:
                edges.append(
                    (node_to_internal[index], node_to_internal[child], parsed[child])
                )

    if len(edges) != m - 1:
        raise ValueError("internal graph is not a tree after root handling")
    degrees = list(leaf_weight)
    for u, v, _support in edges:
        degrees[u] += 1
        degrees[v] += 1
    if any(degree < 3 for degree in degrees):
        raise ValueError("unrooted internal node has degree below 3")
    minor = _minor_sizes(len(leaf_names), leaf_weight, edges)
    return {
        "n_leaves": len(leaf_names),
        "root_degree": root_degree,
        "root_degree_two_suppressed": suppress_root,
        "leaf_weight": leaf_weight,
        "edges": edges,
        "degrees": degrees,
        "minor": minor,
        "branch_lengths": _branch_lengths(order),
    }


def _component_summary(values: list[float], total: int) -> dict:
    present = [value for value in values if value is not None]
    return {
        "present": len(present),
        "missing": total - len(present),
        "min": min(present) if present else None,
        "max": max(present) if present else None,
        "median": median(present) if present else None,
    }


def _support_summary(supports: list, total: int, spec: dict) -> dict:
    missing = sum(support is None for support in supports)
    if spec["label_shape"] == "single":
        components = {
            "value": _component_summary(
                [support for support in supports if support is not None], total
            )
        }
    else:
        components = {
            "shalrt": _component_summary(
                [support[0] for support in supports if support is not None], total
            ),
            "ufboot": _component_summary(
                [support[1] for support in supports if support is not None], total
            ),
        }
    return {"total": total, "missing": missing, "components": components}


def _original_stats(graph: dict, spec: dict, major_minor: int) -> dict:
    n_leaves = graph["n_leaves"]
    edges = graph["edges"]
    degrees = graph["degrees"]
    minor = graph["minor"]
    return {
        "internal_nodes": len(graph["leaf_weight"]),
        "nontrivial_splits": len(edges),
        "resolution": len(edges) / (n_leaves - 3),
        "multifurcation_nodes": sum(degree > 3 for degree in degrees),
        "max_degree": max(degrees),
        "major100_splits": sum(size >= major_minor for size in minor),
        "support": _support_summary(
            [support for _u, _v, support in edges], len(edges), spec
        ),
    }


def _collapse_entry(
    graph: dict,
    threshold,
    spec: dict,
    major_minor: int,
    major_total: int,
) -> dict:
    edges = graph["edges"]
    m = len(graph["leaf_weight"])
    passed = []
    insufficient = 0
    missing = 0
    for _u, _v, support in edges:
        if support is None:
            missing += 1
            passed.append(False)
        elif spec["label_shape"] == "single":
            ok = support >= threshold
            passed.append(ok)
            insufficient += int(not ok)
        else:
            ok = support[0] >= threshold[0] and support[1] >= threshold[1]
            passed.append(ok)
            insufficient += int(not ok)

    parent = list(range(m))

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    for edge_id, ok in enumerate(passed):
        if not ok:
            u, v, _support = edges[edge_id]
            union(u, v)
    component = [find(index) for index in range(m)]
    leaf_sum = {}
    for index, weight in enumerate(graph["leaf_weight"]):
        root_id = component[index]
        leaf_sum[root_id] = leaf_sum.get(root_id, 0) + weight
    retained_per_component = {}
    retained_edges = 0
    major_retained = 0
    for edge_id, ok in enumerate(passed):
        if not ok:
            continue
        retained_edges += 1
        u, v, _support = edges[edge_id]
        left_root = component[u]
        right_root = component[v]
        if left_root == right_root:
            raise ValueError("retained edge fell inside a collapsed component")
        if graph["minor"][edge_id] >= major_minor:
            major_retained += 1
        retained_per_component[left_root] = retained_per_component.get(left_root, 0) + 1
        retained_per_component[right_root] = retained_per_component.get(right_root, 0) + 1
    degrees = [
        leaf_sum[root_id] + retained_per_component.get(root_id, 0)
        for root_id in leaf_sum
    ]
    return {
        "threshold": list(threshold) if isinstance(threshold, tuple) else float(threshold),
        "insufficient_support": insufficient,
        "missing_support": missing,
        "collapsed_edges": insufficient + missing,
        "retained_nontrivial_splits": retained_edges,
        "resolution": retained_edges / (graph["n_leaves"] - 3),
        "multifurcation_nodes": sum(degree > 3 for degree in degrees),
        "max_degree": max(degrees),
        "major100_total": major_total,
        "major100_retained": major_retained,
        "major100_retained_fraction": (
            major_retained / major_total if major_total else None
        ),
    }


def assess_tree(root, support_type: str, *, major_minor: int = 100) -> dict:
    """Assess an unrooted tree without modifying it.

    ``support_type`` is required and chooses the only accepted label scale/shape.
    The returned dictionary keeps pre-collapse (``original``) statistics and one
    ``collapsed`` entry for each canonical threshold of the support type.
    """
    spec = _support_spec(support_type)
    if major_minor < 2:
        raise ValueError("major_minor must be at least 2")
    graph = _graph(root, support_type)
    original = _original_stats(graph, spec, major_minor)
    major_total = original["major100_splits"]
    collapsed = [
        _collapse_entry(graph, threshold, spec, major_minor, major_total)
        for threshold in spec["thresholds"]
    ]
    thresholds = [
        list(threshold) if isinstance(threshold, tuple) else float(threshold)
        for threshold in spec["thresholds"]
    ]
    return {
        "support_type": support_type,
        "support_scale": spec["scale"],
        "label_shape": spec["label_shape"],
        "thresholds": thresholds,
        "leaves": graph["n_leaves"],
        "expected_nontrivial_splits": graph["n_leaves"] - 3,
        "root_degree": graph["root_degree"],
        "root_degree_two_suppressed": graph["root_degree_two_suppressed"],
        "branch_lengths": graph["branch_lengths"],
        "original": original,
        "collapsed": collapsed,
    }


def parse_tree_file(path):
    """Parse a Newick file with the established repository parser."""
    engine = load_engine()
    parser, _digest = engine._load_parser()
    return parser(Path(path).read_text(encoding="utf-8"))


def assess_tree_file(path, support_type: str, *, major_minor: int = 100) -> dict:
    """Read and assess one Newick file; the source file is only read."""
    return assess_tree(
        parse_tree_file(path), support_type, major_minor=major_minor
    )


def _main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True, help="Newick file (read-only)")
    parser.add_argument(
        "--support-type", required=True, choices=sorted(SUPPORT_TYPES)
    )
    parser.add_argument("--major-minor", type=int, default=100)
    args = parser.parse_args(argv)
    if args.major_minor < 2:
        parser.error("--major-minor must be at least 2")
    os.nice(19)
    result = {
        "path": str(args.tree.resolve()),
        **assess_tree_file(
            args.tree, args.support_type, major_minor=args.major_minor
        ),
    }
    json.dump(result, sys.stdout, indent=2, allow_nan=False)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(_main())
