#!/usr/bin/env python3
"""Compare two post-burn-in fineSTRUCTURE coassignment matrices per SG."""
import argparse
import csv
from pathlib import Path
import numpy as np

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("directory", type=Path)
a = p.parse_args()
rows = []
for sg in "ABD":
    matrices, names = [], []
    for seed in (4101, 4102):
        with (a.directory / f"chr1{sg}_{seed}.coassign.tsv").open(newline="") as f:
            data = list(csv.reader(f, skipinitialspace=True))
        columns = [s.strip() for s in data[0][1:]]
        samples = [r[0].strip() for r in data[1:]]
        matrix = np.array([[float(x) for x in r[1:]] for r in data[1:]])
        if len(columns) != 32 or samples != columns or matrix.shape != (32, 32) or not np.isfinite(matrix).all() or (matrix < 0).any() or (matrix > 1).any() or not np.allclose(matrix, matrix.T) or not np.allclose(np.diag(matrix), 1):
            raise ValueError("Invalid coassignment matrix")
        names.append(columns)
        matrices.append(matrix)
    if names[0] != names[1]:
        raise ValueError("Chain sample orders differ")
    tri = np.triu_indices(32, 1)
    x, y = matrices[0][tri], matrices[1][tri]
    rows.append([sg, len(x), float(np.mean(np.abs(x-y))), float(np.max(np.abs(x-y))), float(np.corrcoef(x,y)[0,1]), float(np.mean((x >= .5) == (y >= .5)))])
with (a.directory / "chain_agreement.tsv").open("x", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["subgenome", "pair_count", "mean_absolute_difference", "max_absolute_difference", "pearson_r", "agreement_at_0.5"])
    w.writerows(rows)
print(rows)
