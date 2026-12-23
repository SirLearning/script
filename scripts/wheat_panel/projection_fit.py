#!/usr/bin/env python3
"""Fit exploratory train-only LR regional profiles to benchmark recipients."""
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from inventory import sha256, table

p=argparse.ArgumentParser(description=__doc__); p.add_argument("bench",type=Path); p.add_argument("prefix",type=Path); a=p.parse_args()
outputs=[Path(str(a.prefix)+x) for x in (".predictions.tsv",".summary.tsv",".fit.json")]
if any(x.exists() or x.is_symlink() for x in outputs): raise FileExistsError("Fresh prefix required")
meta={r["sample"]:r for r in table(a.bench/"benchmark.manifest.tsv")}; provenance=json.loads((a.bench/"benchmark.json").read_text())
for name,digest in provenance["outputs_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError("Changed CP input")
donors={x for x,r in meta.items() if r["role"]=="backbone"}; groups={area:sorted(x for x,r in meta.items() if r["role"]=="surrogate" and r["area"]==area) for area in ("Europe","East Asia")}
if len(donors)!=8 or any(len(v)!=4 for v in groups.values()): raise ValueError("Unexpected training reference")
matrix=a.bench/"benchmark_cp.chunkcounts.out"; vectors={}
with matrix.open() as f:
    header=f.readline().split(); cols=header[1:]
    if header[0]!="Recipient" or len(cols)!=8 or set(cols)!=donors: raise ValueError("Unexpected donor IDs")
    for line in f:
        row=line.split(); iid=row[0]
        if len(row)!=9 or iid not in meta or iid in donors or iid in vectors: raise ValueError("Invalid recipient")
        values=np.array([float(v) for v in row[1:]])
        if not np.isfinite(values).all() or (values<0).any() or values.sum()<=0: raise ValueError("Invalid counts")
        vectors[iid]=values/values.sum()
if set(vectors)!={i for i,r in meta.items() if r["role"]!="backbone" and r["included"]=="true"}: raise ValueError("Recipient set mismatch")
def design(skip=None): return np.column_stack([np.mean([vectors[i] for i in groups[area] if i!=skip],axis=0) for area in ("Europe","East Asia")])
reference=design(); rank=int(np.linalg.matrix_rank(reference)); condition=float(np.linalg.cond(reference))
if rank!=2 or not math.isfinite(condition): raise ValueError("Rank-deficient reference")
rows=[]
for iid,r in meta.items():
    if r["role"]!="holdout": continue
    if iid not in vectors: rows.append([iid,r["area"],r["scope"],r["study"],r["callable_fraction"],"low_callability","","","","",""]); continue
    coef,res=nnls(reference,vectors[iid]); sens=[]
    if coef.sum()==0: rows.append([iid,r["area"],r["scope"],r["study"],r["callable_fraction"],"zero_fit","","","","",""]); continue
    for omit in groups["Europe"]+groups["East Asia"]:
        x,_=nnls(design(omit),vectors[iid])
        if x.sum()>0: sens.append(x[0]/x.sum())
    val=coef[0]/coef.sum(); rows.append([iid,r["area"],r["scope"],r["study"],r["callable_fraction"],"scored",val,1-val,res,min(sens) if sens else "",max(sens) if sens else ""])
with outputs[0].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","area","scope","study","callability","status","europe_proxy","east_asia_proxy","residual_l2","leave_one_min_europe","leave_one_max_europe"]); w.writerows(rows)
with outputs[1].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["area","total","scored","correct_region_proxy","always_europe_correct"])
    for area in ("Europe","East Asia","outside_or_unknown"):
        subset=[r for r in rows if r[2]==area] if area=="outside_or_unknown" else [r for r in rows if r[1]==area]
        scored=[r for r in subset if r[5]=="scored"]
        correct=sum((r[6]>=.5)==(area=="Europe") for r in scored) if area!="outside_or_unknown" else ""
        w.writerow([area,len(subset),len(scored),correct,len(scored) if area=="Europe" else 0 if area=="East Asia" else ""])
with outputs[2].open("x") as f:
    json.dump({"rank":rank,"condition":condition,"cp_matrix_sha256":sha256(matrix),"limits":"Regional proxy, not ancestry; fixed LR training references, target labels used only for descriptive reporting. Previously evaluated targets, no independent validation; surrogate leave-one-out range is not a confidence interval."},f,indent=2); f.write("\n")
print(f"scored {sum(r[5]=='scored' for r in rows)} of {len(rows)} benchmark targets")
