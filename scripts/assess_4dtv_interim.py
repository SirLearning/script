#!/usr/bin/env python3
"""Compare completed 20k gradient trees with fixed-alignment replicates."""
from __future__ import annotations

import argparse
import itertools
import json
import os
from pathlib import Path
import resource
import statistics
import sys
import time

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from scripts import assess_4dtv_queue as queue, assess_4dtv_trees as trees

OUT = trees.BASE / "55run_v4_4dtv_interim"
BASELINE = trees.BASE / "50run_v4_4dtv_assess_queue/baseline.json"


def gradient_inputs(root=queue.GRADIENT):
    state_path = root / "engine/state/state.json"
    state = json.loads(state_path.read_text())
    entries = []
    for sg in "ABD":
        for rep in (1, 2, 3):
            label = f"{sg}.20000.r{rep}"
            tree = root / "engine/trees" / f"{label}.nwk"
            marker = Path(f"{tree}.ok")
            task = state["tasks"][label]
            if task.get("status") != "done" or not tree.is_file() or not marker.is_file():
                raise ValueError(f"missing completed tree or marker: {label}")
            record = json.loads(marker.read_text())
            expected = queue.expected_input("gradient", label, root)
            queue.validate_input_path(Path(record.get("input", {}).get("path", "")), expected)
            tree_hash = trees.sha256(tree)
            if (record.get("label") != label or record.get("exit_code") != 0
                    or record.get("output", {}).get("path") != str(tree)
                    or record.get("output", {}).get("sha256") != tree_hash
                    or record.get("input", {}).get("sha256") != trees.sha256(expected)
                    or task.get("output_sha256") != tree_hash):
                raise ValueError(f"completed tree provenance mismatch: {label}")
            log = Path(record.get("task_log", ""))
            meta = log.with_suffix(".meta.json")
            if (log.parent != root / "engine/logs" or not log.name.startswith(label + ".")
                    or not meta.is_file() or meta.is_symlink()):
                raise ValueError(f"missing task metadata: {label}")
            timing = queue.timing_metadata(meta, label, tree, tree_hash)
            entries.append({"subgenome": sg, "id": label, "path": str(tree),
                            "alignment": str(expected), "support_scale": 1, "support_kind": "SH",
                            "tree_sha256": tree_hash, "marker_sha256": trees.sha256(marker),
                            "input_sha256": record["input"]["sha256"], "timing": timing})
    return entries


def summarize(pairs):
    if not pairs:
        raise ValueError("empty pair set")
    result = {"pairs": len(pairs)}
    for name, values in (("rf", [p["rf_normalized"] for p in pairs]),
                         ("quartet_disagreement", [p["quartets_disagree"] / p["quartets_resolved_both"]
                                                   for p in pairs if p["quartets_resolved_both"]])):
        result[name] = {"median": statistics.median(values), "worst": max(values)} if values else None
    for level in ("major100", "major1pct"):
        coverage = [p[f"{level}_{d}"] for p in pairs for d in ("a_to_b", "b_to_a")]
        for method in ("exact", "near"):
            values = [row[method] / row["major"] for row in coverage if row["major"]]
            result[f"{level}_{method}"] = {"median": statistics.median(values), "worst": min(values)} if values else None
    return result


def evaluate():
    wall, cpu = time.monotonic(), time.process_time()
    sources = queue.source_fingerprint()
    baseline_inputs = queue.baseline_fingerprint()
    baseline = queue.validate_previous(BASELINE, sources, baseline_inputs)
    baseline_hash = trees.sha256(BASELINE)
    gradient = gradient_inputs()
    engine = trees.load_engine()
    fixed = trees.default_manifest()
    trees.validate_specs(fixed)
    all_trees, comparisons, summaries, tree_summaries = [], [], [], []
    for sg in "ABD":
        original = trees.alignment_names(trees.BASE / f"17run_v4_nj_4dtv_tree/work/{sg}/{sg}.ml20k.fa")
        specs = [x for x in fixed if x["subgenome"] == sg and x["id"].startswith("fasttree_")]
        specs += [x for x in gradient if x["subgenome"] == sg]
        quartet = engine._distinct_quartets(np.random.default_rng(20261214), len(original), 20000)
        parsed = {}
        for spec in specs:
            data, row = trees.describe_tree(engine, spec)
            if data.names != original:
                raise ValueError(f"{spec['id']}: tree leaves differ from original alignment")
            mapping = np.array([data.name_to_node[name] for name in original], dtype=np.int64)
            parsed[spec["id"]] = (data, data.quartet_codes(mapping[quartet]))
            row["nodes"] = data.n_nodes
            all_trees.append(row)
        fixed_ids = sorted(x for x in parsed if x.startswith("fasttree_"))
        grad_ids = sorted(x for x in parsed if x.startswith(sg + ".20000."))
        for label, ids in (("fixed", fixed_ids), ("gradient", grad_ids)):
            rows = [row for row in all_trees if row["subgenome"] == sg and row["id"] in ids]
            summary = {"subgenome": sg, "group": label,
                       "zero_max": max(x["zero_lengths"] for x in rows),
                       "near_zero_median": statistics.median(x["near_zero_lengths"] for x in rows),
                       "near_zero_max": max(x["near_zero_lengths"] for x in rows),
                       "nonroot_polytomy_max": max(x["nonroot_polytomies"] for x in rows)}
            for key in ("support_all", "support_major100", "support_major1pct"):
                fractions = [x[key]["ge95"] / x[key]["total"] for x in rows if x[key]["total"]]
                summary[key] = {"median": statistics.median(fractions), "worst": min(fractions)} if fractions else None
            tree_summaries.append(summary)
        fixed_pairs = [p for p in baseline["pairs"] if p["subgenome"] == sg
                       and p["a"].startswith("baseline:fasttree_") and p["b"].startswith("baseline:fasttree_")]
        if len(fixed_pairs) != 3 or len(fixed_ids) != 3 or len(grad_ids) != 3:
            raise ValueError(f"{sg}: expected three replicates per set")
        groups = {"fixed_within": fixed_pairs,
                  "gradient_within": list(itertools.combinations(grad_ids, 2)),
                  "fixed_vs_gradient": list(itertools.product(fixed_ids, grad_ids))}
        for group, items in groups.items():
            if group == "fixed_within":
                pairs = items
            else:
                pairs = [{"subgenome": sg, "a": a, "b": b,
                          **trees.compare_pair(parsed[a][0], parsed[b][0], parsed[a][1], parsed[b][1])}
                         for a, b in items]
            comparisons.extend({"group": group, **p} for p in pairs)
            summaries.append({"subgenome": sg, "group": group, **summarize(pairs)})
    if (queue.source_fingerprint() != sources or queue.baseline_fingerprint() != baseline_inputs
            or trees.sha256(BASELINE) != baseline_hash or gradient_inputs() != gradient):
        raise ValueError("inputs changed during assessment")
    return {"status": "complete", "seed": 20261214, "quartets": 20000,
            "quartet_sampling": "independent draws with replacement; four distinct leaves per draw",
            "baseline_sha256": baseline_hash, "sources": sources, "gradient_provenance": gradient,
            "trees": all_trees, "tree_summaries": tree_summaries, "comparisons": comparisons, "summaries": summaries,
            "compute_cost": {"gradient_wall_seconds": sum(x["timing"]["wall_seconds"] for x in gradient),
                             "gradient_wall_seconds_by_subgenome": {sg: sum(x["timing"]["wall_seconds"] for x in gradient if x["subgenome"] == sg) for sg in "ABD"},
                             "assessment_wall_seconds": time.monotonic() - wall,
                             "assessment_cpu_seconds": time.process_time() - cpu,
                             "assessment_peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
            "thresholds": "descriptive results only; no threshold decision is asserted"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.parent.resolve(strict=True) != OUT.resolve(strict=True):
        parser.error("output must be directly inside the interim run")
    os.nice(19)
    result = evaluate()
    directory = os.open(OUT, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        fd = os.open(args.output.name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600, dir_fd=directory)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
    finally:
        os.close(directory)


if __name__ == "__main__":
    main()
