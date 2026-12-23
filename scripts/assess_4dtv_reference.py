#!/usr/bin/env python3
"""Describe tree-neighbour agreement with existing labels and PCA scores."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from scripts.assess_4dtv_trees import (BASE, RUN_DIR, alignment_names, default_manifest,
                                      describe_tree, load_engine, sha256, validate_specs)


def read_table(path, key_columns):
    rows = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = tuple(row[column] for column in key_columns)
            if key in rows:
                raise ValueError(f"duplicate key {key} in {path}")
            rows[key] = row
    return rows


def input_paths(sg):
    return {
        "k5": BASE / f"20run_v4_composites/info/{sg}.common.clusters.k5.tsv",
        "k10": BASE / f"20run_v4_composites/info/{sg}.common.clusters.k10.tsv",
        "pca": BASE / f"22run_v4_pca/info/{sg}.pca.scores.tsv",
        "evolution": BASE / "32run_v4_evolution_evidence/FastTree/samples.tsv",
    }


def load_reference(sg, paths):
    k5 = read_table(paths["k5"], ("sample",))
    k10 = read_table(paths["k10"], ("sample",))
    pca = read_table(paths["pca"], ("sample",))
    evolution = read_table(paths["evolution"], ("subgenome", "sample"))
    records = {}
    for (sample,) in sorted(set(k5) & set(k10) & set(pca)):
        row = evolution.get((sg, sample))
        if row is None:
            continue
        labels = [k5[(sample,)]["admix_cluster"], k10[(sample,)]["admix_cluster"],
                  row["evolution_classified"]]
        try:
            pcs = np.array([float(pca[(sample,)][f"PC{i}"]) for i in range(1, 11)])
        except (ValueError, KeyError):
            continue
        if any(not x or x.lower() in ("na", "nan", "none") for x in labels) or not np.isfinite(pcs).all():
            continue
        records[sample] = {"labels": labels, "pca": pcs}
    return records


def tree_graph(tree):
    children = np.arange(1, tree.n_nodes, dtype=np.int64)
    parents = tree.parent[1:]
    rows = np.concatenate((parents, children))
    cols = np.concatenate((children, parents))
    return csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)),
                      shape=(tree.n_nodes, tree.n_nodes))


def neighbour_indices(distances, anchor, k):
    """All eligible tips at or below the kth edge distance, excluding self."""
    distances = np.asarray(distances, dtype=float).copy()
    distances[anchor] = np.inf
    if len(distances) <= k or not np.isfinite(distances).sum() >= k:
        raise ValueError("insufficient eligible tips")
    boundary = np.partition(distances, k - 1)[k - 1]
    return np.flatnonzero(distances <= boundary)


def seed_for(seed, sg, sample):
    data = f"{seed}|{sg}|{sample}".encode()
    return int.from_bytes(hashlib.sha256(data).digest()[:8], "big")


def score(anchor, neighbors, controls, records):
    source = records[anchor]
    result = {}
    for idx, label in enumerate(("k5", "k10", "evolution")):
        for kind, group in (("neighbors", neighbors), ("random", controls)):
            result[f"{label}_{kind}_match"] = sum(records[x]["labels"][idx] == source["labels"][idx] for x in group) / len(group)
    for kind, group in (("neighbors", neighbors), ("random", controls)):
        result[f"pca_{kind}_distance"] = float(np.mean([np.linalg.norm(source["pca"] - records[x]["pca"]) for x in group]))
    return result


def analyse_tree(tree, sg, records, seed, k, max_tips):
    names = sorted(set(tree.names) & set(records))
    if len(names) <= k:
        raise ValueError(f"{sg}: insufficient complete reference records")
    nodes = np.asarray([tree.name_to_node[name] for name in names])
    rng = np.random.default_rng(seed_for(seed, sg, "tip_selection"))
    anchors = np.sort(rng.choice(len(names), size=min(max_tips, len(names)), replace=False))
    graph = tree_graph(tree)
    rows = []
    for start in range(0, len(anchors), 32):
        batch = anchors[start:start + 32]
        distances = np.atleast_2d(dijkstra(graph, directed=False, indices=nodes[batch], unweighted=True))[:, nodes]
        for idx, values in zip(batch, distances):
            neighbors = neighbour_indices(values, idx, k)
            pool = np.delete(np.arange(len(names)), idx)
            control_rng = np.random.default_rng(seed_for(seed, sg, names[idx]))
            controls = control_rng.choice(pool, size=len(neighbors), replace=False)
            rows.append({"sample": names[idx], "neighbor_count": len(neighbors),
                         **score(names[idx], [names[i] for i in neighbors],
                                 [names[i] for i in controls], records)})
    return names, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-tips", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261219)
    args = parser.parse_args()
    if args.max_tips < 1:
        parser.error("--max-tips must be positive")
    if args.output.parent.resolve(strict=True) != RUN_DIR.resolve(strict=True):
        parser.error("output must be directly inside the assessment run")
    os.nice(19)
    specs = default_manifest()
    validate_specs(specs)
    engine = load_engine()
    all_rows, coverage, provenance, summaries = [], [], {}, []
    for sg in ("A", "B", "D"):
        paths = input_paths(sg)
        records = load_reference(sg, paths)
        provenance[sg] = {key: {"path": str(path), "sha256": sha256(path)} for key, path in paths.items()}
        for item in (x for x in specs if x["subgenome"] == sg):
            tree, _ = describe_tree(engine, item)
            expected = alignment_names(item["alignment"])
            if tree.names != expected:
                raise ValueError(f"{sg}: tree taxon set differs from alignment")
            eligible, rows = analyse_tree(tree, sg, records, args.seed, 10, args.max_tips)
            coverage.append({"subgenome": sg, "tree": item["id"], "tree_sha256": sha256(Path(item["path"])),
                             "tree_tips": len(tree.names), "eligible_tips": len(eligible),
                             "sampled_tips": len(rows), "max_neighbor_count": max(x["neighbor_count"] for x in rows),
                             "tied_over_k": sum(x["neighbor_count"] > 10 for x in rows),
                             "class_counts": {label: dict(Counter(records[name]["labels"][i] for name in eligible))
                                              for i, label in enumerate(("k5", "k10", "evolution"))}})
            summaries.append({"subgenome": sg, "tree": item["id"],
                              **{key: float(np.mean([row[key] for row in rows])) for key in rows[0]
                                 if key not in ("sample", "neighbor_count")}})
            all_rows.extend({"subgenome": sg, "tree": item["id"], **row} for row in rows)
    output = {"seed": args.seed, "k": 10, "max_tips_per_tree": args.max_tips,
              "method": "unit-edge nearest eligible tips including all kth-distance ties; paired uniform controls without replacement excluding anchor",
              "limitations": "Descriptive agreement, not ground truth; PCA, ancestry labels, evolution labels and trees share data or prior evidence and may not be independent.",
              "inputs": provenance, "coverage": coverage, "summaries": summaries, "tips": all_rows}
    directory = os.open(RUN_DIR, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        fd = os.open(args.output.name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600, dir_fd=directory)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(output, stream, indent=2, allow_nan=False)
            stream.write("\n")
    finally:
        os.close(directory)


if __name__ == "__main__":
    main()
