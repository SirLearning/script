#!/usr/bin/env python3
"""Score untouched LR holdout with frozen training-only LR CP references."""
import argparse
import collections
import csv
import math
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from inventory import table


def matrix(path):
    with path.open() as f:
        head = f.readline().split()
        if head[0] != "Recipient" or len(head) != 9 or len(set(head[1:])) != 8:
            raise ValueError("Expected eight distinct donors")
        result = {}
        for line in f:
            row = line.split()
            if len(row) != 9 or row[0] in result:
                raise ValueError("Bad recipient row")
            v = np.asarray([float(x) for x in row[1:]])
            if not np.isfinite(v).all() or np.any(v < 0) or v.sum() <= 0:
                raise ValueError("Bad copy vector")
            result[row[0]] = v / v.sum()
    return head[1:], result


def wilson(success, n):
    if not n: return ("", "")
    z = 1.95996398454; q = success/n; d = 1+z*z/n
    mid = (q+z*z/(2*n))/d; radius = z*math.sqrt(q*(1-q)/n+z*z/(4*n*n))/d
    return mid-radius, mid+radius


p = argparse.ArgumentParser(description=__doc__)
p.add_argument("run", type=Path)
p.add_argument("directory", type=Path)
a = p.parse_args()
outputs = [a.directory / n for n in ("predictions.tsv", "confusion.tsv", "study_coverage.tsv")]
if any(x.exists() or x.is_symlink() for x in outputs):
    raise FileExistsError("Fresh outputs required")
predictions = []
for sg in "ABD":
    old = a.run / "panel/regional_lr_v1" / f"chr1{sg}"
    new = a.directory / f"chr1{sg}"
    old_manifest = {r["sample"]:r for r in table(Path(str(old)+".manifest.tsv"))}
    new_manifest = table(Path(str(new)+"_new.manifest.tsv"))
    old_donors, ref = matrix(Path(str(old)+"_cp.chunkcounts.out"))
    new_donors, target = matrix(Path(str(new)+"_new_cp.chunkcounts.out"))
    if new_donors != old_donors or set(target) != {r["sample"] for r in new_manifest if r["status"] == "scored"}:
        raise ValueError("Donor ordering or new target set differs")
    groups = {area: sorted(i for i,r in old_manifest.items() if r["role"] == "surrogate" and r["area"] == area) for area in ("Europe", "East Asia")}
    if any(len(g) != 4 for g in groups.values()) or any(i not in ref for g in groups.values() for i in g):
        raise ValueError("Frozen reference surrogates missing")
    def design(skip=None):
        return np.column_stack([np.mean([ref[i] for i in groups[area] if i != skip],axis=0) for area in ("Europe", "East Asia")])
    base = design(); rank = int(np.linalg.matrix_rank(base)); cond = float(np.linalg.cond(base))
    if rank != 2 or not math.isfinite(cond): raise ValueError("Rank-deficient frozen design")
    for r in new_manifest:
        if r["status"] != "scored":
            predictions.append([sg,r["sample"],r["area"],r["study"],r["component"],r["scope"],r["callable_fraction"],r["status"],"","","","","",rank,cond]); continue
        coeff, residual = nnls(base,target[r["sample"]])
        if coeff.sum() == 0:
            predictions.append([sg,r["sample"],r["area"],r["study"],r["component"],r["scope"],r["callable_fraction"],"zero_fit","","","","","",rank,cond]); continue
        w = coeff[0]/coeff.sum(); sens=[]
        for iid in groups["Europe"]+groups["East Asia"]:
            c,_ = nnls(design(iid),target[r["sample"]])
            if c.sum() > 0: sens.append(c[0]/c.sum())
        predictions.append([sg,r["sample"],r["area"],r["study"],r["component"],r["scope"],r["callable_fraction"],"scored",w,1-w,residual,min(sens) if sens else "",max(sens) if sens else "",rank,cond])
with outputs[0].open("x", newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["subgenome","sample","area","study","component","scope","callable_fraction","status","europe_weight","east_asia_weight","residual_l2","leave_one_min_europe","leave_one_max_europe","rank","condition"]); w.writerows(predictions)
with outputs[1].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["subgenome","area","selected","scored","abstained","pred_europe","pred_east_asia","correct","accuracy","wilson_low","wilson_high","always_europe_correct"])
    for sg in "ABD":
        for area in ("Europe","East Asia","outside_or_unknown"):
            rows=[r for r in predictions if r[0]==sg and (r[2]==area if area != "outside_or_unknown" else r[5]==area)]
            scored=[r for r in rows if r[7]=="scored"]; pe=sum(r[8]>=.5 for r in scored); pa=len(scored)-pe
            correct=(pe if area=="Europe" else pa) if area!="outside_or_unknown" else ""
            low,high=wilson(correct,len(scored)) if correct!="" else ("","")
            baseline = len(scored) if area == "Europe" else 0 if area == "East Asia" else ""
            w.writerow([sg,area,len(rows),len(scored),len(rows)-len(scored),pe,pa,correct,correct/len(scored) if correct!="" and scored else "",low,high,baseline])
with outputs[2].open("x",newline="") as f:
    counts=collections.Counter((r[0],r[2],r[3],r[7]) for r in predictions); w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["subgenome","area","study","status","n"]); w.writerows([*k,v] for k,v in sorted(counts.items()))
print(f"scored manifests: {len(predictions)} target-by-subgenome rows")
