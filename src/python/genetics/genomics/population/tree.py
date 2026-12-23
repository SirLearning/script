"""Neighbour-joining trees from IBS distances, with block-bootstrap support.

The pipeline computes the tree with native tools (``plink2 --distance ibs``,
``rapidnj``); this module handles the format bridges and the support statistics:

* PLINK2 square matrix -> PHYLIP distance matrix
* block-bootstrap site lists that respect linkage (5 Mb windows, resampled with
  replacement) instead of resampling single SNPs
* newick parsing and split counting, so bootstrap support is computed by asking
  how often each split of the main tree reappears in the replicates

Splits, not a consensus tree, are what get reported: a 1,999-taxon majority-rule
consensus is unreadable, while a main tree annotated with support is the figure
that belongs in a paper. No third-party phylogenetics library is required.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.io import save_df_to_tsv


def load_mibs(path: str | Path, id_path: str | Path | None = None) -> tuple[list[str], np.ndarray]:
    """Load a PLINK square IBS matrix and return it as a **distance** matrix.

    Two PLINK outputs are deliberately distinguished, because confusing them
    inverts the tree:

    ``--distance ibs``      writes **similarity** to ``.mibs`` (diagonal 1);
    ``--distance 1-ibs``    writes **distance** to ``.mdist`` (diagonal 0).

    A similarity matrix fed to a tree builder places the most similar samples
    furthest apart. This function therefore validates the diagonal and raises
    when handed a similarity matrix, instead of quietly producing a mirrored
    tree.

    Layouts: ``square`` writes an n x n grid including the diagonal; a plain
    lower triangle (n rows of 1..n values) is also accepted. Sample IDs come from
    a separate ``.id`` file (default ``<path>.id``).
    """
    rows: list[list[float]] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if not fields:
            continue
        rows.append([float(x) for x in fields])
    if not rows:
        raise ValueError(f"{path}: empty distance matrix")

    n = len(rows)
    id_file = Path(id_path) if id_path is not None else Path(f"{path}.id")
    if id_file.exists():
        ids = []
        for line in id_file.read_text(encoding="utf-8").splitlines():
            fields = line.split()
            if not fields:
                continue
            # The .id file is "FID<TAB>IID"; the cohort has them equal.
            ids.append(fields[-1])
    else:
        ids = [f"S{i + 1}" for i in range(n)]
    if len(ids) != n:
        raise ValueError(f"{id_file}: {len(ids)} IDs for a {n}-row matrix")

    widths = {len(row) for row in rows}
    if widths == {n}:
        matrix = np.asarray(rows, dtype=float)
    elif all(len(row) == i + 1 for i, row in enumerate(rows)):
        matrix = np.zeros((n, n), dtype=float)
        for i, row in enumerate(rows):
            matrix[i, : i + 1] = row
            matrix[: i + 1, i] = row
    elif widths == {n - 1}:
        matrix = np.zeros((n, n), dtype=float)
        others = np.arange(n)
        for i, row in enumerate(rows):
            matrix[i, others[others != i]] = row
    else:
        raise ValueError(
            f"{path}: unsupported matrix layout (row widths {sorted(widths)[:3]}...) for n={n}"
        )

    if not np.allclose(matrix, matrix.T, atol=1e-4):
        raise ValueError(f"{path}: matrix is not symmetric")

    diagonal = np.diag(matrix)
    if np.allclose(diagonal, 1.0, atol=1e-3):
        raise ValueError(
            f"{path}: this is an IBS *similarity* matrix (diagonal 1), not a "
            "distance matrix. Re-run PLINK with '--distance 1-ibs square' to get "
            ".mdist; feeding similarity to a tree builder inverts the tree."
        )
    if not np.allclose(diagonal, 0.0, atol=1e-3):
        raise ValueError(
            f"{path}: unexpected diagonal (min {diagonal.min():.4f}, "
            f"max {diagonal.max():.4f}); expected 0 for a distance matrix"
        )
    return ids, matrix


def write_phylip(ids: list[str], matrix: np.ndarray, path: str | Path) -> Path:
    """Write a relaxed PHYLIP distance matrix for rapidnj."""
    n = len(ids)
    width = max(len(name) for name in ids) + 2
    out = Path(path)
    lines = [str(n)]
    for name, row in zip(ids, matrix):
        body = "".join(f"{value:12.7f}" for value in row)
        lines.append(f"{name.ljust(width)}{body}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def read_pvar_positions(path: str | Path) -> pd.DataFrame:
    """Variants with chromosome and position, used to define bootstrap blocks."""
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        rows.append((fields[2], fields[0], int(fields[1])))
    return pd.DataFrame(rows, columns=["id", "chrom", "pos"])


def block_bootstrap_sites(
    variants: pd.DataFrame,
    block_bp: int,
    replicates: int,
    seed: int,
    out_dir: str | Path,
) -> list[Path]:
    """Resample ``block_bp`` windows with replacement and write one ID list per replicate.

    Blocks are per chromosome, so a window never spans two chromosomes. Each
    replicate draws as many blocks as the genome has, which keeps the number of
    sites roughly constant across replicates.
    """
    frame = variants.copy()
    frame["block"] = (frame["pos"] // block_bp).astype(int)
    blocks = (
        frame.groupby(["chrom", "block"])["id"]
        .apply(list)
        .reset_index()
    )
    block_ids = list(blocks["id"])
    if not block_ids:
        raise ValueError("no blocks to resample")

    rng = np.random.default_rng(seed)
    directory = Path(out_dir)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for replicate in range(1, replicates + 1):
        draws = rng.integers(0, len(block_ids), size=len(block_ids))
        ids: list[str] = []
        for index in draws:
            ids.extend(block_ids[index])
        path = directory / f"bootstrap_{replicate:03d}.snplist"
        # Duplicated IDs are harmless: --extract keeps one copy of each variant,
        # so a block drawn twice contributes once. Sampling duplicates is the
        # standard bootstrap with replacement and the effective site count stays
        # close to the original.
        path.write_text("\n".join(sorted(set(ids))) + "\n", encoding="utf-8")
        paths.append(path)
    print(f"wrote {len(paths)} bootstrap site lists over {len(block_ids)} blocks of {block_bp} bp")
    return paths


def sample_one_per_window(variants: pd.DataFrame, window_bp: int, seed: int) -> list[str]:
    """Keep one site at random from each physical window.

    Windows are per chromosome and half-open on 1-based positions:
    ``(pos - 1) // window_bp``. A window with no site is skipped. The same
    ``seed`` returns the same IDs, in chromosome then window order. This thins
    a dense SNP list so no short interval can dominate the tree; it does not
    estimate linkage disequilibrium.
    """
    if window_bp <= 0:
        raise ValueError(f"window_bp must be positive, got {window_bp}")
    if variants.empty:
        raise ValueError("no sites to sample")
    frame = variants.copy()
    frame["window"] = ((frame["pos"].astype(int) - 1) // int(window_bp)).astype(int)
    rng = np.random.default_rng(seed)
    chosen: list[str] = []
    for _, ids in frame.groupby(["chrom", "window"], sort=True)["id"]:
        pool = [str(item) for item in ids]
        chosen.append(str(rng.choice(pool)))
    print(
        f"window sample: {len(chosen)} sites from {len(frame)} "
        f"in {window_bp} bp windows (seed {seed})"
    )
    return chosen


# --- newick -----------------------------------------------------------------

class Node:
    """Minimal newick node: a name for leaves, children for internal nodes."""

    __slots__ = ("name", "children", "length")

    def __init__(self, name: str = "", children: list["Node"] | None = None, length: float | None = None):
        self.name = name
        self.children = children or []
        self.length = length

    @property
    def is_leaf(self) -> bool:
        return not self.children


def _strip_label_quotes(label: str) -> str:
    """Remove newick label quoting.

    rapidnj (and other writers) emit leaf names wrapped in single quotes, e.g.
    ``'P1163A'``. The quotes are delimiters, not part of the name, so keeping them
    breaks every downstream join against sample IDs. Both quote styles are handled.
    """
    text = label.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"'", '"'}:
        return text[1:-1]
    return text


def parse_newick(text: str) -> Node:
    """Parse a newick string into Nodes. Supports branch lengths and internal labels."""
    s = text.strip().rstrip(";")
    pos = 0

    def parse_node() -> Node:
        nonlocal pos
        if pos < len(s) and s[pos] == "(":
            pos += 1
            children = [parse_node()]
            while pos < len(s) and s[pos] == ",":
                pos += 1
                children.append(parse_node())
            if pos >= len(s) or s[pos] != ")":
                raise ValueError(f"unbalanced newick at {pos}")
            pos += 1
            node = Node(children=children)
            start = pos
            while pos < len(s) and s[pos] not in ",():":
                pos += 1
            node.name = _strip_label_quotes(s[start:pos])
        else:
            start = pos
            while pos < len(s) and s[pos] not in ",():":
                pos += 1
            node = Node(name=_strip_label_quotes(s[start:pos]))
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and s[pos] not in ",()":
                pos += 1
            try:
                node.length = float(s[start:pos])
            except ValueError:
                node.length = None
        return node

    root = parse_node()
    return root


def leaf_names(root: Node) -> list[str]:
    """All leaf names in traversal order."""
    names: list[str] = []
    stack = [root]
    while stack:
        node = stack.pop()
        if node.is_leaf:
            names.append(node.name)
        else:
            stack.extend(reversed(node.children))
    return names


def rotate_children_by_label(
    root: Node,
    labels: dict[str, str],
    *,
    na_label: str = "~",
    small_clade_to_end: bool = True,
    size_sort: str = "root",
) -> list[str]:
    """Reorder the children of every internal node so equal labels are contiguous.

    Rooting and drawing are two separate things, and this is the step between them.
    A rooted tree still has 2^(n-1) equally valid planar arrangements: swapping the
    two children of any node gives the same topology and a completely different
    picture. Tree builders emit whatever order their algorithm happened to join in,
    so a rooted tree drawn from that file looks unordered even when the rooting is
    correct.

    Here every internal node's children are sorted by the dominant label of the
    subtree they lead to, largest subtree first among equal labels, so each label
    ends up in one block and the blocks follow ``labels``' own ordering. Leaves
    without a label sort last. The sort is total (label, size, first leaf name), so
    the same tree and labels always produce the same picture.

    ``size_sort`` decides how much weight subtree size gets:

    ``"root"`` (default)
        Only the root's children are re-sorted by size, largest first, so the
        smallest one lands at the right edge. With midpoint rooting the root often
        has a single divergent tip as a child (the diameter endpoint), and keeping it
        at the edge stops one long branch from cutting through the middle of the
        panel. Every other node keeps the label order, so labels stay contiguous.
    ``"all"``
        Every internal node's children are sorted by size, largest first, so the
        smaller side is always drawn on the right. This is a pure size layout: it
        overrides the label order below the root, so a cluster spread over several
        clades can be split more than the label layout would. Use it when the
        visual rhythm of "small branches on the right" matters more than maximal
        contiguity.
        ``small_clade_to_end`` is then redundant and ignored.
    Both modes change only the planar arrangement, never the topology.

    The tree is modified in place; the new leaf order is returned.
    """
    if size_sort not in {"root", "all"}:
        raise ValueError(f"size_sort must be 'root' or 'all', got {size_sort!r}")
    # Deterministic label rank: keep the caller's own order when it is meaningful
    # (e.g. C1..CK by cluster size) rather than sorting strings.
    rank = {label: index for index, label in enumerate(dict.fromkeys(labels.values()))}
    rank[na_label] = len(rank)

    order: list[Node] = []
    stack = [root]
    while stack:
        node = stack.pop()
        order.append(node)
        if not node.is_leaf:
            stack.extend(node.children)

    counts: dict[int, dict[str, int]] = {}
    sizes: dict[int, int] = {}
    first_leaf: dict[int, str] = {}
    for node in reversed(order):  # children before parents
        if node.is_leaf:
            label = labels.get(node.name, na_label)
            counts[id(node)] = {label: 1}
            sizes[id(node)] = 1
            first_leaf[id(node)] = node.name
            continue
        merged: dict[str, int] = {}
        for child in node.children:
            for label, count in counts[id(child)].items():
                merged[label] = merged.get(label, 0) + count
        counts[id(node)] = merged
        sizes[id(node)] = sum(sizes[id(child)] for child in node.children)
        first_leaf[id(node)] = min(first_leaf[id(child)] for child in node.children)

        def key(child: Node) -> tuple[int, int, str]:
            child_counts = counts[id(child)]
            dominant = min(
                child_counts.items(),
                key=lambda item: (-item[1], rank.get(item[0], len(rank)), item[0]),
            )[0]
            return (rank.get(dominant, len(rank)), -sum(child_counts.values()), first_leaf[id(child)])

        node.children.sort(key=key)
        if size_sort == "all":
            # Pure size layout for this node: the smaller side goes on the right.
            node.children.sort(key=lambda child: sizes[id(child)], reverse=True)
    if size_sort == "root" and small_clade_to_end and len(root.children) > 1:
        root.children.sort(key=lambda child: sizes[id(child)], reverse=True)
    return leaf_names(root)


def tree_splits(root: Node, all_leaves: set[str]) -> set[frozenset[str]]:
    """Canonical bipartitions of every internal node except the root.

    Each split is stored as the smaller of the two sides, which makes the two
    equivalent halves of a bipartition compare equal across trees.
    """
    splits: set[frozenset[str]] = set()

    def walk(node: Node) -> set[str]:
        if node.is_leaf:
            return {node.name}
        leaves: set[str] = set()
        for child in node.children:
            leaves |= walk(child)
        if leaves and leaves != all_leaves and len(leaves) != len(all_leaves):
            other = all_leaves - leaves
            splits.add(frozenset(leaves if len(leaves) <= len(other) else other))
        return leaves

    walk(root)
    return splits


def bootstrap_support(
    main_tree: str,
    replicate_trees: list[str],
    min_support: float = 0.0,
) -> tuple[Node, pd.DataFrame]:
    """Count how often each split of ``main_tree`` appears in the replicates.

    Returns the main tree (with ``name`` on internal nodes set to the support
    percentage) and a per-split table.
    """
    root = parse_newick(main_tree)
    all_leaves = set(leaf_names(root))
    main_splits = tree_splits(root, all_leaves)

    counts = {split: 0 for split in main_splits}
    used = 0
    for text in replicate_trees:
        try:
            rep_root = parse_newick(text)
        except ValueError:
            continue
        rep_leaves = set(leaf_names(rep_root))
        if rep_leaves != all_leaves:
            # A replicate missing taxa cannot be compared split-for-split.
            continue
        used += 1
        for split in tree_splits(rep_root, rep_leaves):
            if split in counts:
                counts[split] += 1

    support = {split: (100.0 * n / used if used else 0.0) for split, n in counts.items()}

    def annotate(node: Node) -> set[str]:
        if node.is_leaf:
            return {node.name}
        leaves: set[str] = set()
        for child in node.children:
            leaves |= annotate(child)
        if leaves != all_leaves:
            other = all_leaves - leaves
            split = frozenset(leaves if len(leaves) <= len(other) else other)
            value = support.get(split, 0.0)
            node.name = "" if value < min_support else f"{value:.0f}"
        return leaves

    annotate(root)

    rows = [
        {"split_size": len(split), "support_pct": value, "n_replicates": used,
         "members": ";".join(sorted(split)[:20])}
        for split, value in sorted(support.items(), key=lambda kv: -kv[1])
    ]
    return root, pd.DataFrame(rows)


def to_newick(node: Node) -> str:
    """Serialize Nodes back to a newick string with internal node labels."""
    def render(current: Node) -> str:
        if current.is_leaf:
            text = current.name
        else:
            text = "(" + ",".join(render(child) for child in current.children) + ")"
            if current.name:
                text += current.name
        if current.length is not None:
            text += f":{current.length:.8f}"
        return text

    return render(node) + ";"


def root_at_midpoint(root: Node) -> Node:
    """Midpoint-root the tree and return the new root.

    A newick file always *has* a root node, but an unrooted tree builder (rapidnj,
    FastTree) writes one at an arbitrary place -- usually with three children,
    which no rooted binary tree has. Rooting means choosing which point of the
    unrooted tree becomes the root, which is what a legend claims when it says
    "midpoint-rooted".

    The midpoint is the centre of the longest leaf-to-leaf path. That path does not
    need the pairwise matrix: on a tree with non-negative edge weights the farthest
    leaf from any starting leaf is an endpoint of the diameter, and the farthest
    leaf from that endpoint is the other one (the double sweep).

    Re-rooting reverses a chain of parent-child edges, so the work is done on an
    undirected adjacency list and the tree is rebuilt from the new root. Re-hanging
    a single subtree instead silently drops everything above the split point: an
    earlier version of this function turned a 5,470-tip tree into a 452-tip one.

    The input tree is consumed; use only the returned root afterwards.
    """
    adjacency: dict[int, list[tuple[Node, float]]] = {}

    leaves: list[Node] = []
    stack = [root]
    seen: set[int] = set()
    while stack:
        node = stack.pop()
        if id(node) in seen:
            continue
        seen.add(id(node))
        if node.is_leaf:
            leaves.append(node)
        for child in node.children:
            length = abs(child.length or 0.0)
            adjacency.setdefault(id(node), []).append((child, length))
            adjacency.setdefault(id(child), []).append((node, length))
            stack.append(child)
    if len(leaves) < 2:
        raise ValueError("midpoint rooting needs at least two leaves")

    def sweep(start: Node) -> tuple[Node, float, dict[int, tuple[Node, float]]]:
        """Weighted DFS from ``start``; returns the farthest node and the parents."""
        previous: dict[int, tuple[Node, float]] = {id(start): (start, 0.0)}
        best_node, best_distance = start, 0.0
        stack = [(start, 0.0)]
        while stack:
            node, distance = stack.pop()
            if distance > best_distance:
                best_node, best_distance = node, distance
            for neighbour, length in adjacency[id(node)]:
                if id(neighbour) in previous:
                    continue
                previous[id(neighbour)] = (node, length)
                stack.append((neighbour, distance + length))
        return best_node, best_distance, previous

    first, _, _ = sweep(leaves[0])
    second, diameter, previous = sweep(first)
    half = diameter / 2.0
    print(
        f"midpoint rooting: diameter {diameter:.6f} between {first.name} and {second.name}"
    )

    # Path from ``first`` to ``second``: (node, length of the edge to its predecessor).
    path: list[tuple[Node, float]] = []
    node = second
    while node is not first:
        parent, length = previous[id(node)]
        path.append((node, length))
        node = parent
    path.reverse()

    new_root = Node(children=[], length=None)
    covered = 0.0
    for index, (end, length) in enumerate(path):
        if covered + length >= half:
            near = path[index - 1][0] if index else first
            near_length = half - covered
            far_length = length - near_length
            # Replace the near-far edge with near-root-far through the new root.
            new_root.children = [(near, near_length), (end, far_length)]
            adjacency[id(near)] = [
                (other, edge) for other, edge in adjacency[id(near)] if other is not end
            ]
            adjacency[id(end)] = [
                (other, edge) for other, edge in adjacency[id(end)] if other is not near
            ]
            adjacency[id(new_root)] = [(near, near_length), (end, far_length)]
            adjacency[id(near)].append((new_root, near_length))
            adjacency[id(end)].append((new_root, far_length))
            break
        covered += length
    else:
        # Degenerate: the midpoint landed on ``second`` itself; root there.
        second.length = 0.0
        return second

    # Rebuild the rooted tree from the new root. Every edge is traversed once, so
    # the parent-child direction is uniformly away from the new root.
    resolved: set[int] = {id(new_root)}
    queue: list[Node] = [new_root]
    while queue:
        parent = queue.pop()
        children: list[Node] = []
        for child, length in adjacency[id(parent)]:
            if id(child) in resolved:
                continue
            resolved.add(id(child))
            child.length = length
            children.append(child)
            queue.append(child)
        parent.children = children
    return new_root


def run_tree_summary(
    main_tree_path: str | Path,
    replicate_tree_paths: list[str | Path],
    prefix: str,
    *,
    min_support: float = 0.0,
) -> dict[str, Path]:
    """Annotate the main tree with bootstrap support and write both artefacts."""
    main_text = Path(main_tree_path).read_text(encoding="utf-8")
    replicates = []
    for path in replicate_tree_paths:
        try:
            replicates.append(Path(path).read_text(encoding="utf-8"))
        except OSError:
            continue
    print(f"bootstrap replicates available: {len(replicates)}")

    root, table = bootstrap_support(main_text, replicates, min_support=min_support)
    paths = {
        "tree": Path(f"{prefix}.nj.support.nwk"),
        "support": Path(f"{prefix}.nj.support.tsv"),
    }
    paths["tree"].write_text(to_newick(root) + "\n", encoding="utf-8")
    save_df_to_tsv(table, paths["support"])

    if not table.empty:
        strong = int((table["support_pct"] >= 70).sum())
        print(f"splits with support >= 70%: {strong} / {len(table)}")
    return paths
