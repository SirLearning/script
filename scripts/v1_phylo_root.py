#!/usr/bin/env python3
"""Root a FastTree Newick tree at the midpoint of the complete outgroup split.

The input tree is treated as unrooted.  Its leaves must be exactly the disjoint
union of the headerless one-column ``--core`` and ``--outgroup`` ID files.  A
unique edge whose two sides are the complete outgroup and the complete core is
located, and a new root is inserted at the midpoint of that edge.  Branch
lengths, split-associated support labels and every leaf name are preserved.

If the outgroup is not monophyletic, no rooted tree is written.  A diagnostic
JSON file records the closest edge split, the misclassified IDs and counts, and
the process exits nonzero.  Samples are never forced onto a side or dropped.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import re
import sys
from dataclasses import dataclass, field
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
_SRC_PYTHON = _REPO_ROOT / "src" / "python"
if str(_SRC_PYTHON) not in sys.path:
    sys.path.insert(0, str(_SRC_PYTHON))

_TREE_SOURCE = _SRC_PYTHON / "genetics" / "genomics" / "population" / "tree.py"
_spec = importlib.util.spec_from_file_location("_v1_phylo_tree_node", _TREE_SOURCE)
if _spec is None or _spec.loader is None:
    raise RuntimeError(f"cannot load shared tree module: {_TREE_SOURCE}")
_tree_module = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _tree_module
_spec.loader.exec_module(_tree_module)
Node = _tree_module.Node

_NUMBER_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
_SAFE_LABEL_RE = re.compile(r"^[A-Za-z0-9_.+%|/@=\-]+$")


@dataclass
class Vertex:
    is_leaf: bool
    label: str = ""


@dataclass
class Edge:
    u: int
    v: int
    length: float
    support: str | None = None
    support_owner: int | None = None
    split_mask: int = 0
    child: int = -1
    child_size: int = 0
    child_out: int = 0


@dataclass
class Graph:
    vertices: list[Vertex]
    edges: list[Edge]
    adjacency: list[list[tuple[int, int]]]
    leaf_ids: list[str] = field(default_factory=list)
    leaf_index: dict[str, int] = field(default_factory=dict)
    full_mask: int = 0
    outgroup_mask: int = 0
    outgroup_ids: frozenset[str] = field(default_factory=frozenset)


def _strip_comments(text: str) -> str:
    """Remove Newick ``[...]`` comments while leaving quoted labels intact."""
    out: list[str] = []
    index = 0
    quote: str | None = None
    while index < len(text):
        char = text[index]
        if quote is not None:
            out.append(char)
            index += 1
            if char == quote:
                if index < len(text) and text[index] == quote:
                    out.append(text[index])
                    index += 1
                else:
                    quote = None
            continue
        if char in {"'", '"'}:
            quote = char
            out.append(char)
            index += 1
            continue
        if char == "[":
            depth = 1
            index += 1
            while index < len(text) and depth:
                if text[index] == "[":
                    depth += 1
                elif text[index] == "]":
                    depth -= 1
                index += 1
            if depth:
                raise ValueError("unterminated Newick comment")
            out.append(" ")
            continue
        out.append(char)
        index += 1
    if quote is not None:
        raise ValueError("unterminated quoted Newick label")
    return "".join(out)


def parse_newick_strict(text: str) -> Node:
    """Iteratively parse one complete Newick tree, preserving quoted labels.

    The repository parser is recursive and does not handle quoted labels that
    contain a colon.  FastTree trees can be deep and outgroup IDs can contain
    spaces or colons, so this parser handles both without recursion.
    """
    source = _strip_comments(text)
    index = 0
    size = len(source)
    root: Node | None = None
    stack: list[Node] = []
    expecting_node = True

    def skip_space() -> None:
        nonlocal index
        while index < size and source[index].isspace():
            index += 1

    def read_label() -> str:
        nonlocal index
        if index < size and source[index] in {"'", '"'}:
            quote = source[index]
            index += 1
            chars: list[str] = []
            while index < size:
                char = source[index]
                if char == quote:
                    if index + 1 < size and source[index + 1] == quote:
                        chars.append(quote)
                        index += 2
                        continue
                    index += 1
                    return "".join(chars)
                chars.append(char)
                index += 1
            raise ValueError("unterminated quoted Newick label")
        start = index
        while index < size and source[index] not in "(),:;":
            index += 1
        return source[start:index].strip()

    def read_length() -> float | None:
        nonlocal index
        skip_space()
        if index >= size or source[index] != ":":
            return None
        index += 1
        skip_space()
        start = index
        while (
            index < size
            and source[index] not in ",);"
            and not source[index].isspace()
        ):
            index += 1
        token = source[start:index]
        if not token or not _NUMBER_RE.fullmatch(token):
            raise ValueError(f"invalid branch length {token!r}")
        value = float(token)
        if not math.isfinite(value):
            raise ValueError(f"non-finite branch length {token!r}")
        return value

    def attach(node: Node) -> None:
        nonlocal root
        if stack:
            stack[-1].children.append(node)
            return
        if root is not None:
            raise ValueError("Newick contains more than one tree")
        root = node

    while True:
        skip_space()
        if index >= size:
            raise ValueError("Newick is missing the trailing ';'")
        char = source[index]
        if expecting_node:
            if char == "(":
                node = Node(children=[])
                attach(node)
                stack.append(node)
                index += 1
                continue
            if char in "),;:":
                raise ValueError(f"expected a node at position {index}")
            label = read_label()
            if not label:
                raise ValueError(f"empty leaf label at position {index}")
            node = Node(name=label)
            attach(node)
            length = read_length()
            if length is not None:
                node.length = length
            expecting_node = False
            continue

        if char == ",":
            if not stack:
                raise ValueError("comma outside an internal node")
            index += 1
            expecting_node = True
            continue
        if char == ")":
            if not stack:
                raise ValueError("unbalanced ')' in Newick")
            index += 1
            node = stack.pop()
            skip_space()
            if index < size and source[index] not in ",);:(":
                node.name = read_label()
            length = read_length()
            if length is not None:
                node.length = length
            expecting_node = False
            continue
        if char == ";":
            if stack:
                raise ValueError("unbalanced '(' in Newick")
            if root is None:
                raise ValueError("empty Newick tree")
            index += 1
            skip_space()
            if index != size:
                raise ValueError("text after the Newick tree terminator")
            return root
        raise ValueError(f"unexpected Newick character {char!r} at position {index}")


def _validate_support_label(node: Node) -> None:
    if node.is_leaf:
        return
    label = node.name.strip()
    if label and not _NUMBER_RE.fullmatch(label):
        raise ValueError(f"internal support label is not numeric: {node.name!r}")
    if label and not math.isfinite(float(label)):
        raise ValueError(f"internal support label is not finite: {node.name!r}")


def validate_tree(root: Node) -> list[str]:
    """Validate rooted Newick structure; return leaf names in traversal order."""
    if root is None:
        raise ValueError("empty tree")
    if root.is_leaf:
        raise ValueError("tree root must be internal")
    if len(root.children) < 2:
        raise ValueError("tree root must have at least two children")

    leaves: list[str] = []
    counts: dict[str, int] = {}
    stack: list[tuple[Node, bool]] = [(root, True)]
    while stack:
        node, is_root = stack.pop()
        if node.is_leaf:
            if is_root:
                raise ValueError("tree root must be internal")
            if not node.name:
                raise ValueError("leaf without an ID")
            if node.length is None:
                raise ValueError(f"leaf {node.name!r} lacks a branch length")
            if not math.isfinite(node.length):
                raise ValueError(f"leaf {node.name!r} has a non-finite branch length")
            leaves.append(node.name)
            counts[node.name] = counts.get(node.name, 0) + 1
            continue
        if len(node.children) < 2:
            raise ValueError("internal node with fewer than two children")
        if not is_root:
            if node.length is None:
                raise ValueError(
                    f"internal node {node.name!r} lacks a branch length"
                )
            if not math.isfinite(node.length):
                raise ValueError(
                    f"internal node {node.name!r} has a non-finite branch length"
                )
            _validate_support_label(node)
        for child in node.children:
            stack.append((child, False))

    duplicates = sorted(name for name, count in counts.items() if count > 1)
    if duplicates:
        raise ValueError(f"duplicate leaf IDs in tree: {', '.join(duplicates)}")
    if len(leaves) < 3:
        raise ValueError("an unrooted phylogenetic tree needs at least three leaves")
    for name in leaves:
        if any(ord(char) < 32 for char in name):
            raise ValueError(f"leaf ID contains a control character: {name!r}")
    return leaves


def _support_label(node: Node) -> str | None:
    if node.is_leaf:
        return None
    label = node.name.strip()
    return label or None


def build_unrooted_graph(root: Node) -> Graph:
    """Build an undirected graph, suppressing a degree-two input root."""
    vertices: list[Vertex] = []
    edges: list[Edge] = []

    def add_vertex(node: Node) -> int:
        vertex_id = len(vertices)
        if node.is_leaf:
            vertices.append(Vertex(True, label=node.name))
        else:
            vertices.append(Vertex(False))
        return vertex_id

    def add_edge(
        u: int,
        v: int,
        length: float,
        support: str | None,
        owner: int | None,
    ) -> None:
        if not math.isfinite(length):
            raise ValueError("non-finite branch length")
        edges.append(Edge(u, v, length, support, owner))

    def add_children(parent_node: Node, parent_id: int) -> None:
        stack: list[tuple[Node, int]] = []
        for child in reversed(parent_node.children):
            stack.append((child, parent_id))
        while stack:
            node, parent = stack.pop()
            vertex_id = add_vertex(node)
            support = _support_label(node)
            add_edge(
                parent,
                vertex_id,
                node.length,
                support,
                vertex_id if support is not None else None,
            )
            for child in reversed(node.children):
                stack.append((child, vertex_id))

    if len(root.children) == 2:
        first, second = root.children
        first_id = add_vertex(first)
        second_id = add_vertex(second)
        add_children(first, first_id)
        add_children(second, second_id)
        first_support = _support_label(first)
        second_support = _support_label(second)
        support: str | None = None
        owner: int | None = None
        if first_support is not None and second_support is not None:
            if float(first_support) != float(second_support):
                raise ValueError(
                    "degree-two root has conflicting support labels for one split"
                )
            support, owner = first_support, first_id
        elif first_support is not None:
            support, owner = first_support, first_id
        elif second_support is not None:
            support, owner = second_support, second_id
        length = first.length + second.length
        if not math.isfinite(length):
            raise ValueError("non-finite merged root branch length")
        add_edge(first_id, second_id, length, support, owner)
    else:
        root_id = add_vertex(root)
        add_children(root, root_id)

    if len(vertices) < 2 or len(edges) != len(vertices) - 1:
        raise ValueError("Newick does not form a connected tree")
    adjacency: list[list[tuple[int, int]]] = [[] for _ in vertices]
    for edge_id, edge in enumerate(edges):
        adjacency[edge.u].append((edge.v, edge_id))
        adjacency[edge.v].append((edge.u, edge_id))

    visited = {0}
    stack = [0]
    while stack:
        current = stack.pop()
        for neighbor, _ in adjacency[current]:
            if neighbor not in visited:
                visited.add(neighbor)
                stack.append(neighbor)
    if len(visited) != len(vertices):
        raise ValueError("Newick graph is disconnected")

    for vertex_id, vertex in enumerate(vertices):
        degree = len(adjacency[vertex_id])
        if vertex.is_leaf and degree != 1:
            raise ValueError(f"leaf {vertex.label!r} does not have degree one")
        if not vertex.is_leaf and degree < 3:
            raise ValueError(
                f"internal node has unrooted degree {degree}; expected at least three"
            )

    for edge in edges:
        if edge.support is not None and (
            vertices[edge.u].is_leaf or vertices[edge.v].is_leaf
        ):
            raise ValueError(
                "a support label on an edge incident to a leaf cannot be preserved "
                "when rerooting"
            )

    leaf_ids = sorted(vertex.label for vertex in vertices if vertex.is_leaf)
    if len(set(leaf_ids)) != len(leaf_ids):
        raise ValueError("duplicate leaf IDs in tree")
    return Graph(vertices, edges, adjacency, leaf_ids=leaf_ids)


def index_splits(graph: Graph, outgroup_ids: frozenset[str]) -> None:
    """Attach both-side split metadata to every unrooted edge."""
    leaf_count = len(graph.leaf_ids)
    leaf_index = {name: bit for bit, name in enumerate(graph.leaf_ids)}
    full_mask = (1 << leaf_count) - 1
    vertex_count = len(graph.vertices)
    edge_count = len(graph.edges)

    parent = [-2] * vertex_count
    parent[0] = -1
    edge_child = [-1] * edge_count
    order: list[int] = []
    stack = [0]
    while stack:
        current = stack.pop()
        order.append(current)
        for neighbor, edge_id in graph.adjacency[current]:
            if neighbor == parent[current]:
                continue
            if parent[neighbor] != -2:
                raise ValueError("cycle in Newick graph")
            parent[neighbor] = current
            edge_child[edge_id] = neighbor
            stack.append(neighbor)
    if len(order) != vertex_count:
        raise ValueError("Newick graph is disconnected")

    submask = [0] * vertex_count
    subsize = [0] * vertex_count
    subout = [0] * vertex_count
    for vertex_id, vertex in enumerate(graph.vertices):
        if vertex.is_leaf:
            submask[vertex_id] = 1 << leaf_index[vertex.label]
            subsize[vertex_id] = 1
            subout[vertex_id] = 1 if vertex.label in outgroup_ids else 0

    for vertex_id in reversed(order):
        parent_id = parent[vertex_id]
        if parent_id >= 0:
            submask[parent_id] |= submask[vertex_id]
            subsize[parent_id] += subsize[vertex_id]
            subout[parent_id] += subout[vertex_id]
    if submask[0] != full_mask or subsize[0] != leaf_count:
        raise ValueError("split indexing did not cover every leaf")
    if subout[0] != len(outgroup_ids):
        raise ValueError("outgroup IDs are not all tree leaves")

    seen_masks: set[int] = set()
    for edge_id, edge in enumerate(graph.edges):
        child = edge_child[edge_id]
        if child < 0:
            raise ValueError("edge has no indexed child")
        edge.child = child
        edge.child_size = subsize[child]
        edge.child_out = subout[child]
        edge.split_mask = min(submask[child], full_mask ^ submask[child])
        if edge.split_mask in seen_masks:
            raise ValueError("duplicate unrooted split; internal degree-two node")
        seen_masks.add(edge.split_mask)

    outgroup_mask = 0
    for name in outgroup_ids:
        outgroup_mask |= 1 << leaf_index[name]
    graph.leaf_index = leaf_index
    graph.full_mask = full_mask
    graph.outgroup_mask = outgroup_mask
    graph.outgroup_ids = outgroup_ids


def _split_distances(
    edge: Edge, leaf_count: int, outgroup_size: int
) -> tuple[int, int]:
    child_side = (
        outgroup_size + edge.child_size - 2 * edge.child_out
    )
    other_side = (
        outgroup_size
        + (leaf_count - edge.child_size)
        - 2 * (outgroup_size - edge.child_out)
    )
    return child_side, other_side


def _other_endpoint(edge: Edge, vertex: int) -> int:
    return edge.v if edge.u == vertex else edge.u


def find_matching_edge(
    graph: Graph, outgroup_ids: frozenset[str]
) -> tuple[Edge, int, int] | None:
    """Return the unique edge matching the complete outgroup, or None."""
    leaf_count = len(graph.leaf_ids)
    outgroup_size = len(outgroup_ids)
    matches: list[tuple[Edge, int, int]] = []
    for edge in graph.edges:
        child_distance, other_distance = _split_distances(
            edge, leaf_count, outgroup_size
        )
        if child_distance == 0:
            matches.append((edge, edge.child, _other_endpoint(edge, edge.child)))
        elif other_distance == 0:
            other = _other_endpoint(edge, edge.child)
            matches.append((edge, other, edge.child))
    if not matches:
        return None
    if len(matches) > 1:
        raise ValueError(
            "more than one edge matches the complete outgroup split; "
            "cannot choose a root without forcing a sample assignment"
        )
    edge, outgroup_endpoint, core_endpoint = matches[0]
    return edge, outgroup_endpoint, core_endpoint


def closest_split(
    graph: Graph, outgroup_ids: frozenset[str]
) -> tuple[Edge, bool, int, int, int]:
    """Return closest edge/orientation metadata for a non-monophyletic outgroup.

    The boolean is True when the comparison side is the child subtree, and False
    for its complement.  The final three integers are the symmetric difference,
    matching overlap and side size.
    """
    leaf_count = len(graph.leaf_ids)
    outgroup_size = len(outgroup_ids)
    best: tuple[tuple[int, int, int, int, int], Edge, bool, int, int, int] | None = None
    for edge_id, edge in enumerate(graph.edges):
        child_distance, other_distance = _split_distances(
            edge, leaf_count, outgroup_size
        )
        child_overlap = edge.child_out
        other_overlap = outgroup_size - edge.child_out
        child_size = edge.child_size
        other_size = leaf_count - child_size
        if child_distance < other_distance:
            use_child, distance, overlap, side_size = True, child_distance, child_overlap, child_size
        elif other_distance < child_distance:
            use_child, distance, overlap, side_size = False, other_distance, other_overlap, other_size
        elif child_overlap > other_overlap:
            use_child, distance, overlap, side_size = True, child_distance, child_overlap, child_size
        elif other_overlap > child_overlap:
            use_child, distance, overlap, side_size = False, other_distance, other_overlap, other_size
        elif child_size <= other_size:
            use_child, distance, overlap, side_size = True, child_distance, child_overlap, child_size
        else:
            use_child, distance, overlap, side_size = False, other_distance, other_overlap, other_size
        score = (distance, -overlap, side_size, edge_id, 0 if use_child else 1)
        if best is None or score < best[0]:
            best = (score, edge, use_child, distance, overlap, side_size)
    assert best is not None
    _, edge, use_child, distance, overlap, side_size = best
    return edge, use_child, distance, overlap, side_size


def _collect_subtree_ids(graph: Graph, start: int, blocked: int) -> list[str]:
    names: list[str] = []
    stack = [(start, blocked)]
    while stack:
        vertex, parent = stack.pop()
        current = graph.vertices[vertex]
        if current.is_leaf:
            names.append(current.label)
            continue
        for neighbor, _ in graph.adjacency[vertex]:
            if neighbor != parent:
                stack.append((neighbor, vertex))
    return names


def _diagnostic(
    graph: Graph,
    outgroup_ids: frozenset[str],
    core_ids: frozenset[str],
    selected: tuple[Edge, bool, int, int, int],
) -> dict:
    edge, use_child, distance, _, _ = selected
    child_ids = set(_collect_subtree_ids(graph, edge.child, _other_endpoint(edge, edge.child)))
    all_ids = set(graph.leaf_ids)
    side_ids = child_ids if use_child else all_ids - child_ids
    missing = sorted(outgroup_ids - side_ids)
    extra = sorted(side_ids - outgroup_ids)
    misclassified = sorted(missing + extra)
    return {
        "status": "outgroup_not_monophyletic",
        "outgroup_tips": len(outgroup_ids),
        "core_tips": len(core_ids),
        "closest_split": {
            "side_ids": sorted(side_ids),
            "side_size": len(side_ids),
            "orientation": "subtree" if use_child else "complement",
            "support": edge.support,
            "length": edge.length,
            "symmetric_difference": distance,
        },
        "misclassified_ids": misclassified,
        "misclassified_count": len(misclassified),
        "outgroup_missing_from_split": missing,
        "outgroup_missing_count": len(missing),
        "non_outgroup_in_split": extra,
        "non_outgroup_count": len(extra),
    }


def _rooted_node(
    graph: Graph,
    target: Edge,
    outgroup_endpoint: int,
    core_endpoint: int,
) -> Node:
    half = target.length / 2.0
    if not math.isfinite(half):
        raise ValueError("non-finite root half length")
    support_outgroup: str | None = None
    support_core: str | None = None
    if target.support is not None:
        if target.support_owner == outgroup_endpoint:
            support_outgroup = target.support
        elif target.support_owner == core_endpoint:
            support_core = target.support
        else:
            raise ValueError("target support owner is not an edge endpoint")

    vertex_count = len(graph.vertices)
    new_root = vertex_count
    neighbors: list[list[tuple[int, float, str | None]]] = [
        [] for _ in range(vertex_count + 1)
    ]

    def connect(u: int, v: int, length: float, support: str | None) -> None:
        neighbors[u].append((v, length, support))
        neighbors[v].append((u, length, support))

    for edge_id, edge in enumerate(graph.edges):
        if edge is target:
            continue
        connect(edge.u, edge.v, edge.length, edge.support)
    connect(new_root, outgroup_endpoint, half, support_outgroup)
    connect(new_root, core_endpoint, half, support_core)

    nodes = [Node() for _ in range(vertex_count + 1)]
    parent = [-2] * (vertex_count + 1)
    parent[new_root] = -1
    stack = [new_root]
    while stack:
        current = stack.pop()
        for neighbor, length, support in neighbors[current]:
            if neighbor == parent[current]:
                continue
            if parent[neighbor] != -2:
                raise ValueError("cycle while rerooting graph")
            parent[neighbor] = current
            child_node = nodes[neighbor]
            if neighbor < vertex_count and graph.vertices[neighbor].is_leaf:
                child_node.name = graph.vertices[neighbor].label
            else:
                child_node.name = support or ""
            child_node.length = length
            nodes[current].children.append(child_node)
            stack.append(neighbor)

    if any(value == -2 for value in parent):
        raise ValueError("rerooted graph is disconnected")
    root_node = nodes[new_root]
    root_node.name = ""
    root_node.length = None
    return root_node


def _format_label(label: str) -> str:
    if _SAFE_LABEL_RE.fullmatch(label):
        return label
    return "'" + label.replace("'", "''") + "'"


def _format_length(length: float) -> str:
    return repr(float(length))


def serialize_tree(root: Node) -> str:
    """Serialize without rounding branch lengths; quote labels only when needed."""
    pieces: list[str] = []
    stack: list[tuple[str, Node | str]] = [("node", root)]
    while stack:
        kind, payload = stack.pop()
        if kind == "text":
            pieces.append(payload)  # type: ignore[arg-type]
            continue
        node = payload
        assert isinstance(node, Node)
        if node.is_leaf:
            pieces.append(_format_label(node.name))
            if node.length is not None:
                pieces.append(":" + _format_length(node.length))
            continue
        pieces.append("(")
        label = "" if node is root else node.name.strip()
        close = ")"
        if label:
            close += _format_label(label)
        if node.length is not None:
            close += ":" + _format_length(node.length)
        stack.append(("text", close))
        for child_index in range(len(node.children) - 1, -1, -1):
            stack.append(("node", node.children[child_index]))
            if child_index > 0:
                stack.append(("text", ","))
    pieces.append(";\n")
    return "".join(pieces)


def _root_child_leaf_ids(child: Node) -> set[str]:
    names: set[str] = set()
    stack = [child]
    while stack:
        node = stack.pop()
        if node.is_leaf:
            names.add(node.name)
        else:
            stack.extend(node.children)
    return names


def _length_close(left: float, right: float) -> bool:
    return math.isclose(left, right, rel_tol=1e-12, abs_tol=1e-15)


def _compare_unrooted(
    input_graph: Graph, output_graph: Graph
) -> None:
    if input_graph.leaf_ids != output_graph.leaf_ids:
        raise ValueError("re-read tree has a different leaf set")
    input_edges = {edge.split_mask: edge for edge in input_graph.edges}
    output_edges = {edge.split_mask: edge for edge in output_graph.edges}
    if set(input_edges) != set(output_edges):
        raise ValueError("re-read tree changed unrooted partitions")
    for mask in input_edges:
        before = input_edges[mask]
        after = output_edges[mask]
        if not _length_close(before.length, after.length):
            raise ValueError(f"re-read tree changed branch length for split {mask}")
        if before.support != after.support:
            raise ValueError(f"re-read tree changed support label for split {mask}")


def verify_rooted_text(
    text: str,
    input_graph: Graph,
    outgroup_ids: frozenset[str],
    core_ids: frozenset[str],
    target: Edge,
) -> Node:
    root = parse_newick_strict(text)
    validate_tree(root)
    if len(root.children) != 2:
        raise ValueError("rooted tree must have exactly two root children")
    if root.name.strip():
        raise ValueError("root label must be empty")
    if root.length is not None:
        raise ValueError("root must not have an artificial branch length")

    for child in root.children:
        if child.length is None or not _length_close(
            child.length, target.length / 2.0
        ):
            raise ValueError("root child is not at the target-edge midpoint")
    sides = [frozenset(_root_child_leaf_ids(child)) for child in root.children]
    if set(sides) != {frozenset(outgroup_ids), frozenset(core_ids)}:
        raise ValueError("root children do not partition the requested outgroup/core")

    output_graph = build_unrooted_graph(root)
    index_splits(output_graph, outgroup_ids)
    _compare_unrooted(input_graph, output_graph)
    return root


def _count_input_edges(graph: Graph) -> tuple[int, int, int]:
    zero = sum(edge.length == 0 for edge in graph.edges)
    negative = sum(edge.length < 0 for edge in graph.edges)
    multifurcations = sum(
        (not vertex.is_leaf) and len(graph.adjacency[vertex_id]) > 3
        for vertex_id, vertex in enumerate(graph.vertices)
    )
    return zero, negative, multifurcations


def _summarize_rooted(
    root: Node,
) -> tuple[dict, int, int, int]:
    zero = 0
    negative = 0
    internal_edges = 0
    labelled = 0
    values: list[float] = []
    multifurcations = 0
    stack = [(root, True)]
    while stack:
        node, is_root = stack.pop()
        if not node.is_leaf and len(node.children) > 2:
            multifurcations += 1
        if not is_root:
            if node.length is None:
                raise ValueError("rooted tree has a missing branch length")
            if node.length == 0:
                zero += 1
            if node.length < 0:
                negative += 1
            if not node.is_leaf:
                internal_edges += 1
                label = node.name.strip()
                if label:
                    labelled += 1
                    values.append(float(label))
        for child in node.children:
            stack.append((child, False))
    support = {
        "internal_edges": internal_edges,
        "labelled": labelled,
        "missing": internal_edges - labelled,
        "min": min(values) if values else None,
        "median": median(values) if values else None,
        "max": max(values) if values else None,
    }
    return support, zero, negative, multifurcations


def _read_ids(path: Path, label: str) -> list[str]:
    if not path.is_file():
        raise FileNotFoundError(f"{label} ID file does not exist: {path}")
    values: list[str] = []
    counts: dict[str, int] = {}
    for raw in path.read_text(encoding="utf-8").splitlines():
        value = raw.strip()
        if value:
            values.append(value)
            counts[value] = counts.get(value, 0) + 1
    if not values:
        raise ValueError(f"{label} ID file is empty: {path}")
    duplicates = sorted(name for name, count in counts.items() if count > 1)
    if duplicates:
        raise ValueError(f"duplicate {label} IDs: {', '.join(duplicates)}")
    return values


def _preview(ids: list[str] | set[str], limit: int = 20) -> str:
    ordered = sorted(ids)
    shown = ", ".join(ordered[:limit])
    if len(ordered) > limit:
        shown += f", ... (+{len(ordered) - limit} more)"
    return shown


def _write_json(path: Path, payload: dict) -> None:
    with path.open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")


def run(
    tree_path: Path,
    core_path: Path,
    outgroup_path: Path,
    outdir: Path,
) -> int:
    if outdir.exists() or outdir.is_symlink():
        raise ValueError(f"output directory already exists: {outdir}")
    core_ids = _read_ids(core_path, "core")
    outgroup_ids = _read_ids(outgroup_path, "outgroup")
    core_set = set(core_ids)
    outgroup_set = set(outgroup_ids)
    overlap = sorted(core_set & outgroup_set)
    if overlap:
        raise ValueError(
            f"core and outgroup overlap ({len(overlap)}): {_preview(overlap)}"
        )

    if not tree_path.is_file():
        raise FileNotFoundError(f"tree file does not exist: {tree_path}")
    root = parse_newick_strict(tree_path.read_text(encoding="utf-8"))
    leaves = validate_tree(root)
    leaf_set = set(leaves)
    expected = core_set | outgroup_set
    missing = sorted(expected - leaf_set)
    extra = sorted(leaf_set - expected)
    if missing or extra:
        message = "tree leaves do not exactly match the core/outgroup ID sets"
        if missing:
            message += f"; missing from tree ({len(missing)}): {_preview(missing)}"
        if extra:
            message += f"; not requested ({len(extra)}): {_preview(extra)}"
        raise ValueError(message)

    graph = build_unrooted_graph(root)
    index_splits(graph, frozenset(outgroup_ids))
    target = find_matching_edge(graph, frozenset(outgroup_ids))
    if target is None:
        selected = closest_split(graph, frozenset(outgroup_ids))
        diagnostic = _diagnostic(
            graph,
            frozenset(outgroup_ids),
            frozenset(core_ids),
            selected,
        )
        outdir.mkdir(parents=True, exist_ok=False)
        _write_json(outdir / "diagnostic.json", diagnostic)
        print(
            f"outgroup is not monophyletic; closest split has "
            f"{diagnostic['misclassified_count']} misclassified ID(s). "
            f"Diagnostic: {outdir / 'diagnostic.json'}",
            file=sys.stderr,
        )
        return 1

    target_edge, outgroup_endpoint, core_endpoint = target
    rooted = _rooted_node(graph, target_edge, outgroup_endpoint, core_endpoint)
    rooted_text = serialize_tree(rooted)
    # Fail before creating output if serialization cannot be parsed/verified.
    verify_rooted_text(
        rooted_text,
        graph,
        frozenset(outgroup_ids),
        frozenset(core_ids),
        target_edge,
    )

    outdir.mkdir(parents=True, exist_ok=False)
    tree_out = outdir / "rooted.nwk"
    with tree_out.open("x", encoding="utf-8") as handle:
        handle.write(rooted_text)
    # Required re-read from disk, then compare splits, topology, lengths, support.
    verify_rooted_text(
        tree_out.read_text(encoding="utf-8"),
        graph,
        frozenset(outgroup_ids),
        frozenset(core_ids),
        target_edge,
    )

    support, zero, negative, multifurcations = _summarize_rooted(rooted)
    input_zero, input_negative, input_multifurcations = _count_input_edges(graph)
    qc = {
        "status": "ok",
        "tips": {
            "total": len(leaves),
            "core": len(core_ids),
            "outgroup": len(outgroup_ids),
        },
        "root_edge": {
            "length": target_edge.length,
            "support": target_edge.support,
            "half_lengths": [
                target_edge.length / 2.0,
                target_edge.length / 2.0,
            ],
            "outgroup_tips": len(outgroup_ids),
            "core_tips": len(core_ids),
        },
        "support": support,
        "zero_branches": {"input": input_zero, "rooted": zero},
        "negative_branches": {"input": input_negative, "rooted": negative},
        "multifurcations": {
            "input_unrooted_nodes": input_multifurcations,
            "rooted_nodes": multifurcations,
        },
        "verification": {
            "reread": True,
            "partitions": True,
            "branch_lengths": True,
            "support": True,
        },
    }
    _write_json(outdir / "qc.json", qc)
    return 0


def _main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True, help="FastTree unrooted Newick")
    parser.add_argument(
        "--core", type=Path, required=True, help="headerless one-column core IDs"
    )
    parser.add_argument(
        "--outgroup",
        type=Path,
        required=True,
        help="headerless one-column outgroup IDs",
    )
    parser.add_argument(
        "--outdir", type=Path, required=True, help="new output directory"
    )
    args = parser.parse_args(argv)
    os.nice(19)
    try:
        return run(args.tree, args.core, args.outgroup, args.outdir)
    except Exception as exc:  # noqa: BLE001 - CLI boundary reports the reason
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(_main())
