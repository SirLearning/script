#!/usr/bin/env python3
"""Verify each directional matrix contains only LR donors and CL recipients."""
import argparse
import csv
import math
from pathlib import Path
from inventory import sha256, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("work", type=Path)
a = p.parse_args()
meta = {r["sample"]: r["type"] for r in table(a.work / "train32.tsv")}
results = []
for sg in "ABD":
    path = a.work / f"lr_to_cl_chr1{sg}.chunkcounts.out"
    with path.open() as f:
        header = f.readline().split()
        donors = header[1:]
        if header[0] != "Recipient" or len(donors) != 16 or len(set(donors)) != 16 or any(meta.get(i) != "LR" for i in donors):
            raise ValueError("Invalid LR donor set")
        seen = set()
        for line in f:
            row = line.split()
            if len(row) != 17 or row[0] in seen or meta.get(row[0]) != "CL" or row[0] in donors:
                raise ValueError("Invalid CL recipient set")
            values = [float(x) for x in row[1:]]
            if any(not math.isfinite(x) or x < 0 for x in values) or sum(values) <= 0:
                raise ValueError("Invalid copy counts")
            seen.add(row[0])
        if len(seen) != 16:
            raise ValueError("Incomplete recipient set")
    results.append([sg, len(donors), len(seen), sha256(path)])
with (a.work / "directional_check.tsv").open("x", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["subgenome", "LR_donors", "CL_recipients", "matrix_sha256"])
    w.writerows(results)
print("verified three 16 LR donor by 16 CL recipient matrices")
