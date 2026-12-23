#!/usr/bin/env python3
"""Primitives for comparing 4DTv tree splits without changing source trees."""

from __future__ import annotations

import math
import argparse
import hashlib
import importlib.util
import itertools
import json
import os
from pathlib import Path
from statistics import median
import sys

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True

import numpy as np


def split_distance(left: int, right: int, full: int) -> int:
    """Smallest leaf reassignment distance, accounting for both orientations."""
    if left < 0 or right < 0 or left & ~full or right & ~full:
        raise ValueError("split mask outside leaf universe")
    distance = (left ^ right).bit_count()
    return min(distance, (left ^ (full ^ right)).bit_count())


def coverage(source: dict[int, tuple], target: dict[int, tuple], n: int,
             min_minor: int) -> dict:
    """Directional coverage of major source splits by all target splits."""
    full = (1 << n) - 1
    major = [mask for mask in source if min(mask.bit_count(), n - mask.bit_count()) >= min_minor]
    exact = near = 0
    distances = []
    for mask in major:
        minor = min(mask.bit_count(), n - mask.bit_count())
        threshold = max(1, math.floor(0.01 * minor))
        if mask in target:
            distance = 0
        elif target:
            distance = n
            for other in target:
                other_minor = min(other.bit_count(), n - other.bit_count())
                if abs(minor - other_minor) >= distance:
                    continue
                distance = min(distance, split_distance(mask, other, full))
        else:
            distance = None
        if distance is not None:
            distances.append(distance)
            exact += distance == 0
            near += distance <= threshold
    return {"major": len(major), "exact": exact, "near": near,
            "no_target_split": len(major) - len(distances),
            "median_distance": median(distances) if distances else None,
            "worst_distance": max(distances) if distances else None}


def support_summary(splits: dict[int, tuple], n: int, min_minor: int,
                    scale: float) -> dict:
    """Count qualifying support values; missing values remain missing."""
    values = [support for mask, (support, _) in splits.items()
              if min(mask.bit_count(), n - mask.bit_count()) >= min_minor]
    if scale not in (1, 100):
        raise ValueError("invalid support scale")
    if any(x is not None and not math.isfinite(x) for x in values):
        raise ValueError("non-finite support")
    valid = [x / scale for x in values if x is not None]
    if any(x < 0 or x > 1 for x in valid):
        raise ValueError("support outside declared scale")
    return {"total": len(values), "missing": len(values) - len(valid),
            "ge95": sum(x >= 0.95 for x in valid),
            "median": median(valid) if valid else None}


BASE = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
ENGINE = BASE / "30run_v4_fasttree_p0/evaluation/assess.py"
RUN_DIR = BASE / "46run_v4_4dtv_assessment"


def load_engine(path=ENGINE):
    """Reuse the established parser and topological quartet implementation."""
    spec = importlib.util.spec_from_file_location("assessment_30run", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load evaluator {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def default_manifest():
    specs = []
    for sg in ("A", "B", "D"):
        alignment = str(BASE / f"17run_v4_nj_4dtv_tree/work/{sg}/{sg}.ml20k.fa")
        iq = BASE / f"24run_v4_iqtree/trees/v4.4dtv.{sg}.iqtree"
        for kind, suffix in (("iq2_ml", "treefile"), ("iq2_ufboot", "contree")):
            specs.append({"subgenome": sg, "id": kind, "path": f"{iq}.{suffix}",
                          "support_scale": 100, "support_kind": "UFBoot",
                          "alignment": alignment})
        for rep in (1, 2, 3):
            path = BASE / f"30run_v4_fasttree_p0/engine/trees/{sg}.fixed.r{rep}.nwk"
            specs.append({"subgenome": sg, "id": f"fasttree_r{rep}",
                          "path": str(path), "marker": str(path) + ".ok",
                          "support_scale": 1, "support_kind": "SH",
                          "marker_label": f"{sg}.fixed.r{rep}", "alignment": alignment})
    return specs


def validate_specs(specs):
    keys = [(x["subgenome"], x["id"]) for x in specs]
    if not specs or len(set(keys)) != len(keys):
        raise ValueError("manifest is empty or has duplicate tree IDs")
    alignment_hashes = {}
    for item in specs:
        if item.get("support_scale") not in (None, 1, 100):
            raise ValueError("support_scale must be null, 1 or 100")
        path = Path(item["path"])
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"missing or empty tree: {path}")
        if item.get("marker") and not Path(item["marker"]).is_file():
            raise ValueError(f"missing completion marker: {item['marker']}")
        alignment = Path(item["alignment"]).resolve(strict=True)
        if alignment not in alignment_hashes:
            alignment_hashes[alignment] = sha256(alignment)
        if item.get("marker"):
            marker = json.loads(Path(item["marker"]).read_text())
            if (marker.get("label") != item.get("marker_label") or marker.get("exit_code") != 0
                    or marker.get("output", {}).get("sha256") != sha256(path)
                    or Path(marker.get("input", {}).get("path", "")).resolve() != alignment
                    or marker.get("input", {}).get("sha256") != alignment_hashes[alignment]):
                raise ValueError(f"completion marker provenance mismatch: {item['marker']}")


def alignment_names(path):
    names = []
    with Path(path).open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith(">"):
                name = line[1:].strip().split()
                if len(name) != 1:
                    raise ValueError(f"ambiguous FASTA header: {path}")
                names.append(name[0])
    if not names or len(set(names)) != len(names):
        raise ValueError(f"empty or duplicate FASTA identities: {path}")
    return sorted(names)


def describe_tree(engine, item):
    path = Path(item["path"])
    parser, _ = engine._load_parser()
    payload = engine._parse_tree_payload(path, sha256(path), parser)
    tree = engine.TreeData(payload)
    if tree.duplicate_names or not tree.names or tree.n_support_non_numeric:
        raise ValueError(f"invalid leaf names or support labels: {path}")
    n = len(tree.names)
    if n < 4 or tree.n_single_child:
        raise ValueError(f"invalid tree structure: {path}")
    lengths = tree.edge_len[1:]
    missing = tree.edge_missing[1:]
    observed = lengths[~missing]
    if not np.isfinite(observed).all():
        raise ValueError(f"non-finite branch length: {path}")
    row = {"subgenome": item["subgenome"], "id": item["id"],
           "path": str(path.resolve()), "sha256": sha256(path), "leaves": n,
           "splits": len(tree.splits), "root_children": tree.root_children,
           "nonroot_polytomies": tree.n_polytomy, "root_polytomy": tree.root_children > 3,
           "missing_lengths": int(missing.sum()), "negative_lengths": int((observed < 0).sum()),
           "zero_lengths": int((observed == 0).sum()),
           "near_zero_lengths": int(((observed > 0) & (observed <= 1e-8)).sum()),
           "length_quantiles": np.quantile(observed, [0, .25, .5, .75, 1]).tolist() if len(observed) else [],
           "support_type": item.get("support_kind", "unspecified")}
    scale = item.get("support_scale")
    for label, cutoff in (("all", 2), ("major100", 100), ("major1pct", math.ceil(n * .01))):
        row[f"support_{label}"] = (support_summary(tree.splits, n, cutoff, scale)
                                   if scale is not None else None)
    return tree, row


def compare_pair(a, b, codes_a, codes_b):
    if a.names != b.names:
        raise ValueError("leaf sets differ; no tree comparison is valid")
    n = len(a.names)
    left, right = set(a.splits), set(b.splits)
    shared = len(left & right)
    resolved = (codes_a != 0) & (codes_b != 0)
    count = int(resolved.sum())
    row = {"rf": len(left ^ right), "rf_normalized": len(left ^ right) / (len(left) + len(right)) if left or right else None,
           "shared_splits": shared, "quartets_resolved_both": count,
           "quartets_unresolved": int(len(codes_a) - count),
           "quartets_disagree": int((codes_a[resolved] != codes_b[resolved]).sum())}
    for label, cutoff in (("major100", 100), ("major1pct", math.ceil(n * .01))):
        row[f"{label}_a_to_b"] = coverage(a.splits, b.splits, n, cutoff)
        row[f"{label}_b_to_a"] = coverage(b.splits, a.splits, n, cutoff)
    return row


def run(specs, quartet_count=20000, seed=20261214):
    validate_specs(specs)
    engine = load_engine()
    trees, rows, pairs = {}, [], []
    for item in specs:
        tree, row = describe_tree(engine, item)
        trees[(item["subgenome"], item["id"])] = tree
        rows.append(row)
    for sg in sorted({item["subgenome"] for item in specs}):
        group = [(key[1], tree) for key, tree in trees.items() if key[0] == sg]
        alignments = {str(Path(item["alignment"]).resolve()) for item in specs if item["subgenome"] == sg}
        if len(alignments) != 1:
            raise ValueError(f"{sg}: conflicting expected alignments")
        names = alignment_names(next(iter(alignments)))
        if any(tree.names != names for _, tree in group):
            raise ValueError(f"{sg}: tree leaf sets differ")
        quartets = engine._distinct_quartets(np.random.default_rng(seed), len(names), quartet_count)
        codes = {}
        for name, tree in group:
            mapping = np.array([tree.name_to_node[x] for x in names], dtype=np.int64)
            codes[name] = tree.quartet_codes(mapping[quartets])
        for (a_id, a), (b_id, b) in itertools.combinations(group, 2):
            pairs.append({"subgenome": sg, "a": a_id, "b": b_id,
                          **compare_pair(a, b, codes[a_id], codes[b_id])})
    summaries = []
    for sg in sorted({row["subgenome"] for row in pairs}):
        ft = [row for row in pairs if row["subgenome"] == sg and row["a"].startswith("fasttree_") and row["b"].startswith("fasttree_")]
        if ft:
            summaries.append({"subgenome": sg, "comparison": "fasttree_replicates",
                              "pairs": len(ft), "rf_median": median(x["rf"] for x in ft),
                              "rf_worst": max(x["rf"] for x in ft),
                              "quartet_disagree_median": median(x["quartets_disagree"] for x in ft),
                              "quartet_disagree_worst": max(x["quartets_disagree"] for x in ft)})
    return {"seed": seed, "sampled_quartets": quartet_count,
            "quartet_sampling": "independent draws with replacement; distinct leaves within each draw",
            "near_zero_threshold": 1e-8, "evaluator_sha256": sha256(ENGINE),
            "parser_sha256": sha256(engine.TREE_UTIL),
            "trees": rows, "pairs": pairs, "summaries": summaries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, help="JSON array of tree specifications; defaults to fixed comparison")
    parser.add_argument("--output", type=Path, required=True, help="new JSON file; never overwritten")
    parser.add_argument("--quartets", type=int, default=20000)
    args = parser.parse_args()
    if args.quartets < 1:
        parser.error("--quartets must be positive")
    if args.output.parent.resolve(strict=True) != RUN_DIR.resolve(strict=True) or args.output.name in ("", ".", ".."):
        parser.error("output must be a new file directly inside the assessment run directory")
    os.nice(15)
    specs = json.loads(args.manifest.read_text()) if args.manifest else default_manifest()
    result = run(specs, args.quartets)
    directory = os.open(RUN_DIR, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        fd = os.open(args.output.name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600, dir_fd=directory)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
    finally:
        os.close(directory)


if __name__ == "__main__":
    main()
