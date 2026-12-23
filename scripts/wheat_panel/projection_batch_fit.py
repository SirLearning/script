#!/usr/bin/env python3
"""Fit a blind batch with the identical fixed 1A LR reference profiles."""
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from inventory import sha256,table
from projection_guard import check as projection_space, batch_dir

run=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom")
bench=run/"painting/projection_bench_1A"
p=argparse.ArgumentParser(description=__doc__); p.add_argument("--batch",type=Path,default=run/"painting/projection_batch_128"); a=p.parse_args(); batch=a.batch
full=batch != run/"painting/projection_batch_128"
if full: batch_dir(batch); projection_space()
prepared=json.loads((batch/"batch_cp.json").read_text()); reference_fit=json.loads((bench/"benchmark_fit.fit.json").read_text())
for path,digest in (prepared["output_sha256"] | prepared["reference_sha256"]).items():
    if sha256(Path(path))!=digest: raise ValueError("Prepared/reference file changed")
if sha256(bench/"benchmark_cp.chunkcounts.out")!=reference_fit["cp_matrix_sha256"]: raise ValueError("Reference profiles changed")
status=json.loads((batch/"batch_cp_run.status.json").read_text()); cmd=status["command"]
if status["exit"]!=0 or status.get("stopped_by_space_gate") or "-n" not in cmd or "-M" not in cmd or float(cmd[cmd.index("-n")+1])!=100 or float(cmd[cmd.index("-M")+1])!=.01 or "-r" not in cmd or Path(cmd[cmd.index("-r")+1])!=bench/"benchmark.rec" or sha256(batch/"batch_cp_run.stdout")!=status["log_sha256"]: raise ValueError("Target CP parameters/status differ")
meta={r["sample"]:r for r in table(bench/"benchmark.manifest.tsv")}; target={r["sample"]:r for r in table(batch/"batch_cp.manifest.tsv")}
donors={iid for iid,r in meta.items() if r["role"]=="backbone"}; groups={area:sorted(i for i,r in meta.items() if r["role"]=="surrogate" and r["area"]==area) for area in ("Europe","East Asia")}
if len(donors)!=8 or any(len(g)!=4 for g in groups.values()) or donors & set(target): raise ValueError("Reference composition/target overlap")
def load(path):
    with path.open() as f:
        head=f.readline().split(); cols=head[1:]; rows={}
        if head[0]!="Recipient" or len(cols)!=8 or set(cols)!=donors: raise ValueError("Donor column mismatch")
        for line in f:
            r=line.split()
            if len(r)!=9 or r[0] in rows or r[0] in donors: raise ValueError("Invalid recipient")
            v=np.array([float(x) for x in r[1:]])
            if not np.isfinite(v).all() or (v<0).any() or v.sum()<=0: raise ValueError("Invalid copy values")
            rows[r[0]]=v/v.sum()
    return cols,rows
cols,ref=load(bench/"benchmark_cp.chunkcounts.out"); target_cols,vectors=load(batch/"batch_cp_run.chunkcounts.out")
if cols!=target_cols or set(vectors)!={i for i,r in target.items() if r["included"]=="true"}: raise ValueError("Target or donor order mismatch")
def design(omit=None): return np.column_stack([np.mean([ref[i] for i in groups[area] if i!=omit],axis=0) for area in ("Europe","East Asia")])
base=design(); rank=int(np.linalg.matrix_rank(base)); cond=float(np.linalg.cond(base))
if rank!=2 or not math.isfinite(cond): raise ValueError("Reference design rank deficient")
output=batch/"batch_fit.blind.tsv"; info=batch/"batch_fit.json"
if any(x.exists() or x.is_symlink() for x in (output,info)): raise FileExistsError("Fresh outputs required")
if full: projection_space()
with output.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","component","split","prior_component","diagnostic_eligible","diagnostic_component_representative","status","europe_proxy","east_asia_proxy","residual_l2","leave_one_min_europe","leave_one_max_europe"])
    for iid,r in target.items():
        if iid not in vectors: w.writerow([iid,r["component"],r["split"],r["prior_component"],r["diagnostic_eligible"],r.get("diagnostic_component_representative","false"),"low_callability","","","","",""]); continue
        coef,res=nnls(base,vectors[iid]); sensitivity=[]
        if coef.sum()==0: w.writerow([iid,r["component"],r["split"],r["prior_component"],r["diagnostic_eligible"],r.get("diagnostic_component_representative","false"),"zero_fit","","","","",""]); continue
        for omit in groups["Europe"]+groups["East Asia"]:
            x,_=nnls(design(omit),vectors[iid])
            if x.sum()>0: sensitivity.append(x[0]/x.sum())
        val=coef[0]/coef.sum(); w.writerow([iid,r["component"],r["split"],r["prior_component"],r["diagnostic_eligible"],r.get("diagnostic_component_representative","false"),"scored",val,1-val,res,min(sensitivity) if sensitivity else "",max(sensitivity) if sensitivity else ""])
if full: projection_space()
with info.open("x") as f:
    json.dump({"rank":rank,"condition":cond,"targets":len(target),"CP_matrix_sha256":sha256(batch/"batch_cp_run.chunkcounts.out"),"blind_output_sha256":sha256(output),"limits":"Reference is fixed training-only; no target labels were read. Leave-one-surrogate range is sensitivity, not confidence. Previously used components are flagged; proxy weights are not ancestry."},f,indent=2); f.write("\n")
print(f"fitted {len(vectors)} blind target profiles")
