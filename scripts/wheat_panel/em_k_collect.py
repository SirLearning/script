#!/usr/bin/env python3
"""Collect preregistered EM/k completeness, block counts and c diagnostics."""
import csv
import json
import math
import re
import statistics
from pathlib import Path
from multichrom_batch import RUN,CP,run_checked,space_check
from multichrom_cp_prepare import FROZEN_IDS

out=RUN/"painting/em_k_v1"; plan=json.loads((out/"preregister.json").read_text()); candidates={}
for chrom in plan["window_order"]:
    path=out/f"{chrom}_em_diagnostics.json"
    if not path.exists(): candidates[chrom]="failed_or_incomplete"; continue
    d=json.loads(path.read_text())
    if not d["all_valid"]: candidates[chrom]="invalid_estimate"; continue
    if not d["all_stable"]: candidates[chrom]="unstable_last_step"; continue
    if any(not (out/f"{chrom}_k{k}.regionchunkcounts.out").exists() for k in (5,10,20)): candidates[chrom]="missing_k"; continue
    candidates[chrom]="complete"
records=[]
for sg in "ABD":
    expected=[x for x in plan["window_order"] if x.endswith(sg)]; included=[x for x in expected if candidates[x]=="complete"]; missing=[x for x in expected if x not in included]
    if not included: raise ValueError(f"No valid windows for {sg}")
    cvals=[]; staged=[]
    for k in (5,10,20):
        blocks={iid:0 for iid in FROZEN_IDS}
        for chrom in included:
            path=out/f"{chrom}_k{k}.regionchunkcounts.out"
            with path.open() as f:
                header=f.readline().split()
                if header[:2]!=["Recipient","num.regions"] or len(header)!=34 or set(header[2:])!=set(FROZEN_IDS): raise ValueError("Invalid regional header")
                seen=set()
                for line in f:
                    r=line.split()
                    if len(r)!=34 or r[0] not in blocks or r[0] in seen: raise ValueError("Invalid regional row")
                    n=int(r[1]);
                    if n<0: raise ValueError("Negative block count")
                    blocks[r[0]]+=n; seen.add(r[0])
                if seen!=set(FROZEN_IDS): raise ValueError("Incomplete regional rows")
        space_check(RUN/"painting"); prefix=out/f"sg{sg}_k{k}_combine"; log=Path(str(prefix)+".stdout"); status=Path(str(prefix)+".status.json")
        cmd=[CP,"combine","-o",prefix]+[out/f"{chrom}_k{k}" for chrom in included]
        if run_checked(cmd,log,status)!=0: raise RuntimeError("ChromoCombine failed")
        text=log.read_text(); matches=re.findall(r"with c value\s+([0-9.eE+-]+)",text)
        c=float(matches[-1]) if matches else float("nan"); good=math.isfinite(c) and c>0 and '"c" has not been correctly estimated' not in text
        cvals.append(c); staged.append({"sg":sg,"k":k,"expected":len(expected),"included":len(included),"missing":",".join(missing),"blocks_min":min(blocks.values()),"blocks_median":statistics.median(blocks.values()),"blocks_max":max(blocks.values()),"recipients_ge20":sum(x>=20 for x in blocks.values()),"c":c if math.isfinite(c) else None,"c_estimator_valid":good,"log":str(log)})
    cv=statistics.pstdev(cvals)/statistics.mean(cvals) if all(math.isfinite(x) and x>0 for x in cvals) else None
    eligible=not missing and all(r["recipients_ge20"]==32 and r["c_estimator_valid"] for r in staged) and cv is not None and cv<=.25
    for row in staged: row["c_cv"]=cv; row["preregistered_gate_pass"]=eligible; records.append(row)
summary=out/"sg_k_diagnostics.tsv"; detail=out/"window_status.json"
if any(x.exists() or x.is_symlink() for x in (summary,detail)): raise FileExistsError("Summary already exists")
with summary.open("x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(records)
with detail.open("x") as f:
    json.dump({"window_status":candidates,"criteria":"all expected windows complete/stable, each recipient >=20 regional blocks at each k, finite positive valid c, cross-k CV<=0.25", "limits":"Passing engineering criteria is not validation of c or clustering; compare independent chains and scientific assumptions before use."},f,indent=2); f.write("\n")
print("summarized 20-window EM/k and SG c diagnostics")
