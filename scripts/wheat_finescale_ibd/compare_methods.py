#!/usr/bin/env python3
"""Descriptive concordance for the selected 32 training samples only."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

from scipy.stats import spearmanr


def matrix(path, labels, comma=False):
    with path.open(newline="") as f:
        if comma:
            rows = [[x.strip() for x in r] for r in csv.reader(f, skipinitialspace=True)]
        else:
            rows = [line.split() for line in f]
    cols = rows[0][1:]
    if len(cols) != 32 or set(cols) != set(labels) or len(rows) != 33:
        raise ValueError(f"Matrix shape or IDs invalid: {path}")
    data = {}
    for row in rows[1:]:
        if len(row) != 33 or row[0] not in labels or row[0] in data:
            raise ValueError(f"Matrix row invalid: {path}")
        vals = [float(x) for x in row[1:]]
        if any(not math.isfinite(x) or x < 0 for x in vals):
            raise ValueError(f"Invalid matrix value: {path}")
        data[row[0]] = dict(zip(cols, vals))
    return data


def correlation(x, y):
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    return float(spearmanr(x, y).statistic)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pairwise", type=Path)
    p.add_argument("panel", type=Path)
    p.add_argument("cpdir", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    with args.panel.open(newline="") as f:
        panel = list(csv.DictReader(f, delimiter="\t"))
    labels = {r["sample"]: r["type"] for r in panel}
    if len(labels) != 32 or len(panel) != 32:
        raise ValueError("Expected 32 unique sample IDs")
    with args.pairwise.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    data = {(r["chromosome"], r["method"], r["IID1"], r["IID2"]): r for r in rows}
    if len(data) != 2976 or len(rows) != 2976:
        raise ValueError("Invalid pairwise inventory")
    result = []
    for sg in "ABD":
        chrom = "chr1" + sg
        cp = matrix(args.cpdir / f"all_{chrom}_linked.chunkcounts.out", labels)
        fs = {seed: matrix(args.cpdir / "fs_chains" / f"{chrom}_{seed}.coassign.tsv", labels, comma=True) for seed in (4101, 4102)}
        for scope in ("all", "exclude_pairs_touching_gt2cm_step"):
            per_pair = []
            for a, b in itertools.combinations(sorted(labels), 2):
                h, i = data[(chrom, "hapibd", a, b)], data[(chrom, "ibdseq", a, b)]
                if scope != "all" and (h["touches_step_gt_2cm"] == "True" or i["touches_step_gt_2cm"] == "True"):
                    continue
                if any(abs(fs[s][a][b] - fs[s][b][a]) > 1e-5 or fs[s][a][b] > 1 for s in fs):
                    raise ValueError("Invalid coassignment matrix")
                per_pair.append({"type": "-".join(sorted((labels[a], labels[b]))), "hapibd_bp": int(h["union_bp"]), "ibdseq_bp": int(i["union_bp"]),
                                 "cp_sym": (cp[a][b] + cp[b][a]) / 2, "fs4101": fs[4101][a][b], "fs4102": fs[4102][a][b]})
            hset = {i for i, r in enumerate(per_pair) if r["hapibd_bp"] > 0}
            iset = {i for i, r in enumerate(per_pair) if r["ibdseq_bp"] > 0}
            group_summary = []
            for group in ("LR-LR", "CL-LR", "CL-CL"):
                z = [r for r in per_pair if r["type"] == group]
                group_summary.append({"pair_type": group, "pairs": len(z),
                                      "hapibd_called": sum(r["hapibd_bp"] > 0 for r in z),
                                      "ibdseq_called": sum(r["ibdseq_bp"] > 0 for r in z),
                                      "hapibd_mean_union_bp": sum(r["hapibd_bp"] for r in z) / len(z) if z else None,
                                      "ibdseq_mean_union_bp": sum(r["ibdseq_bp"] for r in z) / len(z) if z else None})
            correlations = {}
            for method in ("hapibd_bp", "ibdseq_bp"):
                for target in ("cp_sym", "fs4101", "fs4102"):
                    correlations[method + "_vs_" + target] = correlation([r[method] for r in per_pair], [r[target] for r in per_pair])
            result.append({"chromosome": chrom, "scope": scope, "eligible_pairs": len(per_pair), "hapibd_called": len(hset), "ibdseq_called": len(iset),
                           "intersection": len(hset & iset), "union": len(hset | iset), "jaccard": len(hset & iset) / len(hset | iset) if hset | iset else None,
                           "groups": group_summary, "spearman": correlations})
    with args.output.open("x") as f:
        json.dump({"purpose": "descriptive method diagnostic; not ancestry or population inference", "limitations": "32 selected training lines; CP directional counts symmetrized; fineSTRUCTURE coassignment uses short chains with unestimated c=1; no multiple-testing or independence claim", "results": result}, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
