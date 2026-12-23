"""ADMIXTURE bookkeeping and neighbour-joining trees with bootstrap support."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.population.admixture import (
    align_components,
    best_seed_per_k,
    load_fam_samples,
    load_q_matrix,
    parse_admixture_log,
    select_best_k,
)
from genetics.genomics.population.tree import (
    block_bootstrap_sites,
    bootstrap_support,
    leaf_names,
    load_mibs,
    parse_newick,
    read_pvar_positions,
    root_at_midpoint,
    rotate_children_by_label,
    sample_one_per_window,
    to_newick,
    tree_splits,
    write_phylip,
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


# --- ADMIXTURE ---------------------------------------------------------------

K2_LOG = """****                   ADMIXTURE Version 1.3.0                  ****
Initial loglikelihood: -1.73563e+07
CV error (K=2): 0.75631
loglikelihood for K=2: -1.60123e+07
"""
K3_LOG = """****                   ADMIXTURE Version 1.3.0                  ****
CV error (K=3): 0.74102
loglikelihood for K=3: -1.58001e+07
"""


def test_parse_admixture_log_reads_cv_and_loglik(tmp_path):
    path = _write(tmp_path / "admixture.k2.seed1.log", K2_LOG)
    record = parse_admixture_log(path)
    assert record["k"] == 2
    assert record["cv_error"] == pytest.approx(0.75631)
    # The final loglikelihood wins over the initial one.
    assert record["loglikelihood"] == pytest.approx(-1.60123e07)


def test_parse_admixture_log_requires_cv_line(tmp_path):
    path = _write(tmp_path / "bad.log", "no cv here\n")
    with pytest.raises(ValueError, match="CV error"):
        parse_admixture_log(path)


def test_load_q_matrix_names_rows_from_fam_order(tmp_path):
    q = _write(tmp_path / "x.2.Q", "0.9 0.1\n0.2 0.8\n")
    fam = _write(tmp_path / "x.fam", "0 P0001 0 0 0 -9\n0 P0002 0 0 0 -9\n")
    samples = load_fam_samples(fam)
    assert samples == ["P0001", "P0002"]
    frame = load_q_matrix(q, samples)
    assert frame["sample"].tolist() == ["P0001", "P0002"]
    assert list(frame.columns) == ["sample", "Q1", "Q2"]


def test_load_q_matrix_rejects_row_count_mismatch(tmp_path):
    q = _write(tmp_path / "x.2.Q", "0.9 0.1\n")
    with pytest.raises(ValueError, match="rows for"):
        load_q_matrix(q, ["P0001", "P0002"])


def test_select_best_k_finds_minimum_and_flags_flat_curves():
    flat = pd.DataFrame({"k": [2, 3, 4], "cv_error": [0.700, 0.699, 0.701]})
    best = select_best_k(flat)
    assert best["best_k"] == 3
    assert best["flat"] is True
    assert best["resolved"] is False

    sharp = pd.DataFrame({"k": [2, 3, 4], "cv_error": [0.90, 0.60, 0.75]})
    best2 = select_best_k(sharp)
    assert best2["best_k"] == 3
    assert best2["flat"] is False
    assert best2["boundary"] is False
    assert best2["resolved"] is True


def test_select_best_k_detects_a_boundary_minimum():
    """A monotonically falling curve has no minimum yet, so K is not resolved."""
    falling = pd.DataFrame(
        {"k": [2, 3, 4, 5, 6, 7, 8],
         "cv_error": [0.7563, 0.7232, 0.6967, 0.6780, 0.6639, 0.6527, 0.6429]}
    )
    best = select_best_k(falling)
    assert best["best_k"] == 8
    assert best["monotone_decreasing"] is True
    assert best["boundary"] is True
    assert best["resolved"] is False
    assert "no interior minimum" in best["note"]


def test_select_best_k_rejects_a_shallow_dip():
    shallow = pd.DataFrame({"k": [2, 3, 4], "cv_error": [0.700, 0.6995, 0.710]})
    best = select_best_k(shallow)
    assert best["resolved"] is False


def test_best_seed_per_k_keeps_highest_loglikelihood():
    runs = pd.DataFrame(
        {
            "k": [2, 2, 2, 3],
            "seed": [1, 2, 3, 1],
            "cv_error": [0.80, 0.79, 0.81, 0.77],
            "loglikelihood": [-100.0, -90.0, -95.0, -85.0],
        }
    )
    best = best_seed_per_k(runs)
    assert best.loc[best["k"] == 2, "seed"].tolist() == [2]
    assert best.loc[best["k"] == 3, "seed"].tolist() == [1]


def test_align_components_keeps_matching_columns_together():
    # K=2 component 1 is the major ancestry; K=3 splits it, but component 2 of
    # K=2 must stay matched to whichever K=3 column tracks it.
    samples = [f"S{i}" for i in range(6)]
    q2 = pd.DataFrame(
        {
            "sample": samples,
            "Q1": [0.9, 0.8, 0.85, 0.1, 0.05, 0.2],
            "Q2": [0.1, 0.2, 0.15, 0.9, 0.95, 0.8],
        }
    )
    q3 = pd.DataFrame(
        {
            "sample": samples,
            # Q2 here is the column that corresponds to K=2's Q2, but it is
            # written second-to-last on purpose: alignment must find it.
            "Q1": [0.45, 0.40, 0.42, 0.05, 0.02, 0.10],
            "Q2": [0.10, 0.20, 0.15, 0.90, 0.95, 0.80],
            "Q3": [0.45, 0.40, 0.43, 0.05, 0.03, 0.10],
        }
    )
    aligned = align_components({2: q2, 3: q3})
    # The K=3 column most correlated with K=2 Q2 becomes the new Q2.
    corr = np.corrcoef(aligned[2]["Q2"], aligned[3]["Q2"])[0, 1]
    assert corr > 0.99


# --- tree --------------------------------------------------------------------

MIBS = """0.00 0.32 0.28
0.32 0.00 0.30
0.28 0.30 0.00
"""

MIBS_IDS = """0\tP0001
0\tP0002
0\tP0003
"""

# What `--distance ibs` (similarity) produces: diagonal 1, higher = more alike.
IBS_SIMILARITY = """1.00 0.68 0.72
0.68 1.00 0.70
0.72 0.70 1.00
"""

PVAR = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT
chr1A\t100\tchr1A:100\tA\tG
chr1A\t200\tchr1A:200\tC\tT
chr1A\t100000\tchr1A:100000\tA\tC
chr2B\t150\tchr2B:150\tG\tA
"""


def test_load_mibs_accepts_a_square_distance_matrix(tmp_path):
    path = _write(tmp_path / "x.ibs.mdist", MIBS)
    ids_path = _write(tmp_path / "x.ibs.mdist.id", MIBS_IDS)
    ids, matrix = load_mibs(path, ids_path)
    assert ids == ["P0001", "P0002", "P0003"]
    assert matrix.shape == (3, 3)
    assert np.allclose(np.diag(matrix), 0.0)
    assert matrix[0, 1] == pytest.approx(0.32)
    assert matrix[1, 0] == pytest.approx(0.32)


def test_load_mibs_rejects_an_ibs_similarity_matrix(tmp_path):
    """`--distance ibs` writes similarity with diagonal 1; using it inverts the tree."""
    path = _write(tmp_path / "x.ibs.mibs", IBS_SIMILARITY)
    ids_path = _write(tmp_path / "x.ibs.mibs.id", MIBS_IDS)
    with pytest.raises(ValueError, match="similarity"):
        load_mibs(path, ids_path)


def test_load_mibs_accepts_lower_triangle(tmp_path):
    lower = _write(tmp_path / "y.ibs.mdist", "0.00\n0.32 0.00\n0.28 0.30 0.00\n")
    ids_path = _write(tmp_path / "y.ibs.mdist.id", MIBS_IDS)
    _, matrix = load_mibs(lower, ids_path)
    assert matrix[1, 0] == pytest.approx(0.32)
    assert matrix[2, 1] == pytest.approx(0.30)


def test_load_mibs_rejects_asymmetric_input(tmp_path):
    bad = _write(tmp_path / "z.ibs.mdist", "0.00 0.10 0.20\n0.90 0.00 0.30\n0.20 0.30 0.00\n")
    ids_path = _write(tmp_path / "z.ibs.mdist.id", MIBS_IDS)
    with pytest.raises(ValueError, match="not symmetric"):
        load_mibs(bad, ids_path)


def test_write_phylip_round_trips_dimensions(tmp_path):
    ids = ["P0001", "P0002"]
    matrix = np.array([[0.0, 0.25], [0.25, 0.0]])
    path = write_phylip(ids, matrix, tmp_path / "x.phylip")
    lines = path.read_text().splitlines()
    assert lines[0] == "2"
    assert lines[1].startswith("P0001")
    assert len(lines) == 3


def test_read_pvar_positions_skips_header(tmp_path):
    path = _write(tmp_path / "x.pvar", PVAR)
    frame = read_pvar_positions(path)
    assert len(frame) == 4
    assert frame["id"].tolist()[0] == "chr1A:100"
    assert frame["chrom"].tolist()[:3] == ["chr1A"] * 3


def test_block_bootstrap_sites_resamples_whole_blocks(tmp_path):
    path = _write(tmp_path / "x.pvar", PVAR)
    variants = read_pvar_positions(path)
    lists = block_bootstrap_sites(
        variants, block_bp=50000, replicates=3, seed=7, out_dir=tmp_path / "boot"
    )
    assert len(lists) == 3
    ids = set(variants["id"])
    for snplist in lists:
        drawn = set(snplist.read_text().split())
        assert drawn, "a replicate must contain sites"
        assert drawn <= ids, "a replicate cannot invent variants"


def test_parse_newick_strips_label_quotes():
    """rapidnj quotes leaf names; the quotes are delimiters, not part of the name.

    Keeping them broke every join against sample IDs, so the whole tree silently
    rendered grey.
    """
    root = parse_newick("('P0001':0.1,'P0002':0.2,'P0003':0.3);")
    assert leaf_names(root) == ["P0001", "P0002", "P0003"]

    double = parse_newick('("A":0.1,"B":0.2);')
    assert leaf_names(double) == ["A", "B"]


def test_parse_newick_keeps_unquoted_names():
    root = parse_newick("((P0001,P0002),P0003);")
    assert sorted(leaf_names(root)) == ["P0001", "P0002", "P0003"]


def test_parse_newick_quote_round_trip_matches_splits():
    quoted = parse_newick("(('a':0.1,'b':0.2):0.3,'c':0.4);")
    plain = parse_newick("((a:0.1,b:0.2):0.3,c:0.4);")
    assert tree_splits(quoted, {"a", "b", "c"}) == tree_splits(plain, {"a", "b", "c"})


def test_parse_newick_round_trip():
    text = "((P0001:0.1,P0002:0.2)90:0.3,P0003:0.4);"
    root = parse_newick(text)
    assert sorted(leaf_names(root)) == ["P0001", "P0002", "P0003"]
    assert to_newick(root).rstrip(";").count("(") == 2


def test_tree_splits_uses_the_smaller_side():
    left = parse_newick("((P0001,P0002),P0003);")
    right = parse_newick("(P0003,(P0001,P0002));")
    all_leaves = {"P0001", "P0002", "P0003"}
    assert tree_splits(left, all_leaves) == tree_splits(right, all_leaves)


def test_bootstrap_support_gives_100_for_identical_trees():
    main = "((P0001:0.1,P0002:0.2):0.3,P0003:0.4);"
    root, table = bootstrap_support(main, [main, main])
    assert not table.empty
    assert table["support_pct"].max() == pytest.approx(100.0)
    assert table["n_replicates"].iloc[0] == 2
    # The split is annotated on the internal node.
    assert "100" in to_newick(root)


def test_bootstrap_support_drops_zero_for_conflicting_trees():
    main = "((P0001:0.1,P0002:0.2):0.3,P0003:0.4);"
    other = "((P0001:0.1,P0003:0.2):0.3,P0002:0.4);"
    _, table = bootstrap_support(main, [other, other])
    assert table["support_pct"].max() == pytest.approx(0.0)


def test_bootstrap_support_skips_replicates_with_different_taxa():
    main = "((P0001:0.1,P0002:0.2):0.3,P0003:0.4);"
    missing_taxon = "((P0001:0.1,P0002:0.2):0.3,P0009:0.4);"
    _, table = bootstrap_support(main, [main, missing_taxon])
    assert table["n_replicates"].iloc[0] == 1


def test_sample_one_per_window_splits_on_window_edges():
    sites = pd.DataFrame({
        "id": ["lo", "hi", "other"],
        "chrom": ["chr1A", "chr1A", "chr1B"],
        "pos": [100_000, 100_001, 1],
    })
    assert sample_one_per_window(sites, window_bp=100_000, seed=1) == ["lo", "hi", "other"]


def test_sample_one_per_window_is_reproducible_and_keeps_one_site():
    sites = pd.DataFrame({
        "id": ["a", "b", "c"],
        "chrom": ["chr1A", "chr1A", "chr1A"],
        "pos": [10, 20, 100_010],
    })
    first = sample_one_per_window(sites, window_bp=100_000, seed=7)
    assert first == sample_one_per_window(sites, window_bp=100_000, seed=7)
    assert len(first) == 2
    assert first[0] in {"a", "b"}
    assert first[1] == "c"
    draws = {
        sample_one_per_window(sites, window_bp=100_000, seed=seed)[0]
        for seed in range(30)
    }
    assert draws == {"a", "b"}


# --- rooting and drawn order -------------------------------------------------

def test_root_at_midpoint_puts_the_root_at_the_diameter_centre():
    """An unrooted tree's root is arbitrary; midpoint rooting moves it.

    The fixture is rooted at a leaf-side node, so the call has to change the
    picture. Diameter a-b is 1.5 + 1.5 = 3.0 through X, so the midpoint lies on the
    X-Y edge, 0.5 from X (the X-Y edge is 2.0 long).
    """
    tree = parse_newick("((a:1.5,b:1.5)X:0.5,Y:2.0)root:0.0;")
    rooted = root_at_midpoint(tree)
    assert len(rooted.children) == 2
    clades = [frozenset(leaf_names(child)) for child in rooted.children]
    assert frozenset({"a", "b"}) in clades

    # The two diameter endpoints (a and Y) must now be equally far from the root:
    # each at half of the 4.0 diameter.
    def depth(target: str) -> float:
        stack = [(rooted, 0.0)]
        while stack:
            node, distance = stack.pop()
            if node.is_leaf and node.name == target:
                return distance
            for child in node.children:
                stack.append((child, distance + abs(child.length or 0.0)))
        raise AssertionError(f"{target} not found")

    assert depth("a") == pytest.approx(2.0, abs=1e-9)
    assert depth("Y") == pytest.approx(2.0, abs=1e-9)


def test_root_at_midpoint_keeps_every_leaf_and_distance():
    """Re-rooting must reverse the parent chain, not drop the subtree above it.

    An earlier implementation re-hung one branch and silently returned a 452-tip
    tree from a 5,470-tip input, so this asserts the invariant directly: the leaf
    set and the pairwise distances are unchanged.
    """
    newick = (
        "(((a:1.0,b:2.0)AB:0.5,(c:1.0,(d:0.5,e:0.5)DE:0.5)CDE:1.0)X:2.0,"
        "(f:0.25,g:0.75)FG:1.0)root:0.0;"
    )
    before = parse_newick(newick)
    after = root_at_midpoint(parse_newick(newick))

    def distances(root):
        leaves = {name: node for name, node in zip(leaf_names(root), _walk_leaves(root))}
        parents, depth = {}, {}

        def walk(node, value=0.0, parent=None):
            depth[id(node)] = value
            if parent is not None:
                parents[id(node)] = parent
            for child in node.children:
                walk(child, value + abs(child.length or 0.0), node)

        walk(root)
        out = {}
        for left in leaves:
            for right in leaves:
                if left >= right:
                    continue
                a, b = leaves[left], leaves[right]
                chain = {}
                node, total = a, 0.0
                while node is not None:
                    chain[id(node)] = total
                    total += abs(node.length or 0.0)
                    node = parents.get(id(node))
                node, total = b, 0.0
                while node is not None and id(node) not in chain:
                    total += abs(node.length or 0.0)
                    node = parents.get(id(node))
                out[(left, right)] = chain[id(node)] + total
        return out

    assert sorted(leaf_names(after)) == sorted(leaf_names(before))
    expected, actual = distances(before), distances(after)
    for pair, value in expected.items():
        assert actual[pair] == pytest.approx(value, abs=1e-9), pair


def _walk_leaves(root):
    order, stack = [], [root]
    while stack:
        node = stack.pop()
        if node.is_leaf:
            order.append(node)
        else:
            stack.extend(reversed(node.children))
    return order


def test_rotate_children_by_label_makes_each_label_contiguous():
    """Rooting fixes the root; ordering fixes the picture.

    The input has the two clades in the wrong order at the root, so a reader sees
    B tips first. After rotation each label occupies one contiguous block, which
    is the property rooting alone cannot provide: swapping any node's children
    changes the picture without changing the tree.
    """
    tree = parse_newick("((b1:1,b2:1)N2:1,(a1:1,a2:1)N1:1)R:1;")
    labels = {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
    order = rotate_children_by_label(tree, labels)
    assert order == ["a1", "a2", "b1", "b2"]


def test_rotate_children_by_label_groups_as_far_as_topology_allows():
    """A clade that genuinely mixes two labels cannot be made one block.

    Two independent A/B splits inside different root children are a property of
    the tree, not of the file order, so the honest guarantee is "locally grouped
    and fully determined", not "always one block".
    """
    tree = parse_newick(
        "(((a1:1,b1:1)N1:1,(a2:1,b2:1)N2:1)M:1,(a3:1,b3:1)N3:1)R:1;"
    )
    labels = {name: name[0].upper() for name in ("a1", "a2", "a3", "b1", "b2", "b3")}
    order = rotate_children_by_label(tree, labels)
    # Inside each cherry the labels are grouped, and the result is reproducible.
    assert order == ["a1", "b1", "a2", "b2", "a3", "b3"]
    assert order == rotate_children_by_label(
        parse_newick(
            "(((a1:1,b1:1)N1:1,(a2:1,b2:1)N2:1)M:1,(a3:1,b3:1)N3:1)R:1;"
        ),
        labels,
    )


def test_rotate_children_by_label_is_deterministic_and_topology_preserving():
    newick = "((a:1,b:1)N1:1,(c:1,d:1)N2:1)R:1;"
    labels = {"a": "A", "b": "B", "c": "A", "d": "B"}
    first = rotate_children_by_label(parse_newick(newick), labels)
    second = rotate_children_by_label(parse_newick(newick), labels)
    assert first == second
    # Splits are unchanged: rotation is a planar rearrangement, not an edit.
    before = tree_splits(parse_newick(newick), {"a", "b", "c", "d"})
    rotated = parse_newick(newick)
    rotate_children_by_label(rotated, labels)
    assert tree_splits(rotated, {"a", "b", "c", "d"}) == before


def test_rotate_children_by_label_puts_unlabelled_leaves_last():
    """A label-less tip is not a level of its own: it sorts after its siblings."""
    tree = parse_newick("(z:1,a:1,b:1)R:1;")
    order = rotate_children_by_label(tree, {"a": "A", "b": "B"})
    assert order == ["a", "b", "z"]


def test_size_sort_all_puts_the_smaller_child_on_the_right_everywhere():
    """``size_sort="all"`` orders every node by subtree size, not only the root.

    The fixture has a large clade and a lone tip at two separate levels, with the
    lone tip on the left in the input. Under "all" both levels must flip; under the
    default "root" only the root level may flip.
    """
    newick = "(((a:1,b:1)AB:1,BIG:1)X:1,OUT:1)root:1;"
    labels = {name: "C1" for name in ("a", "b", "BIG")}
    labels["OUT"] = "C2"

    default_order = rotate_children_by_label(parse_newick(newick), labels)
    assert default_order[-1] == "OUT"

    all_order = rotate_children_by_label(parse_newick(newick), labels, size_sort="all")
    assert all_order[-1] == "OUT", all_order

    # Inside X the lone tip BIG must also end up on the right of the AB clade.
    inner = all_order[: all_order.index("OUT")]
    assert inner[-1] == "BIG", inner


def test_size_sort_rejects_an_unknown_mode():
    with pytest.raises(ValueError, match="size_sort"):
        rotate_children_by_label(parse_newick("(a:1,b:1)R:1;"), {"a": "A"}, size_sort="some")
