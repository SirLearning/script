#!/usr/bin/env python3
"""Exploratory LR regional proxy fit against fixed LR-only CP donors."""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from inventory import table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("directory", type=Path)
a = p.parse_args()
out = a.directory / "heldout_proxy.tsv"
if out.exists() or out.is_symlink():
    raise FileExistsError("Fresh output required")
results = []
for sg in "ABD":
    manifest = table(a.directory / f"chr1{sg}.manifest.tsv")
    info = {r["sample"]: r for r in manifest}
    donors = {r["sample"] for r in manifest if r["role"] == "backbone"}
    surrogates = {r["sample"] for r in manifest if r["role"] == "surrogate"}
    if len(donors) != 8 or len(surrogates) != 8 or donors & surrogates or any(info[x]["type"] != "LR" for x in donors | surrogates):
        raise ValueError("Invalid LR training backbone/surrogates")
    path = a.directory / f"chr1{sg}_cp.chunkcounts.out"
    with path.open() as f:
        header = f.readline().split()
        donor_order = header[1:]
        if header[0] != "Recipient" or set(donor_order) != donors or len(donor_order) != 8:
            raise ValueError("Invalid CP donors")
        vectors = {}
        for line in f:
            row = line.split()
            if len(row) != 9 or row[0] in vectors or row[0] not in info or row[0] in donors:
                raise ValueError("Invalid recipient")
            vector = np.array([float(x) for x in row[1:]])
            if not np.isfinite(vector).all() or (vector < 0).any() or vector.sum() <= 0:
                raise ValueError("Invalid CP values")
            vectors[row[0]] = vector / vector.sum()
    expected = {r["sample"] for r in manifest if r["role"] != "backbone" and r["included"] == "true"}
    if set(vectors) != expected:
        raise ValueError("Recipient set mismatch")
    groups = {area: sorted(i for i in surrogates if info[i]["area"] == area) for area in ("Europe", "East Asia")}
    if any(len(v) != 4 for v in groups.values()):
        raise ValueError("Expected four surrogates per region")
    def design(omit=None):
        return np.column_stack([np.mean([vectors[i] for i in groups[area] if i != omit], axis=0) for area in ("Europe", "East Asia")])
    base = design()
    rank = int(np.linalg.matrix_rank(base))
    condition = float(np.linalg.cond(base))
    if rank != 2 or not math.isfinite(condition):
        raise ValueError("Regional design is rank deficient")
    for r in manifest:
        if r["role"] != "holdout":
            continue
        iid = r["sample"]
        if r["included"] != "true":
            results.append([sg, iid, r["type"], r["area"], r["fraction"], "low_callability", "", "", "", "", "", rank, condition])
            continue
        weights, residual = nnls(base, vectors[iid])
        if weights.sum() == 0:
            results.append([sg, iid, r["type"], r["area"], r["fraction"], "zero_fit", "", "", "", "", "", rank, condition])
            continue
        fraction = weights[0] / weights.sum()
        sensitivity = []
        for leaveout in sorted(surrogates):
            coeff, _ = nnls(design(leaveout), vectors[iid])
            if coeff.sum() > 0:
                sensitivity.append(coeff[0] / coeff.sum())
        results.append([sg, iid, r["type"], r["area"], r["fraction"], "scored", fraction, 1-fraction, residual, min(sensitivity) if sensitivity else "", max(sensitivity) if sensitivity else "", rank, condition])
with out.open("x", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["subgenome", "sample", "type", "observed_area", "homozygous_callable_fraction", "status", "europe_proxy_weight", "east_asia_proxy_weight", "residual_l2", "leave_one_surrogate_min_europe", "leave_one_surrogate_max_europe", "training_design_rank", "training_design_condition"])
    w.writerows(results)
print(f"wrote {len(results)} heldout-by-subgenome rows")
