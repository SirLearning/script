#!/usr/bin/env python3
"""Check preregistered EM identities, final validity and last-step stability."""
import argparse
import json
import math
import statistics
from pathlib import Path
from inventory import sha256

p=argparse.ArgumentParser(description=__doc__); p.add_argument("directory",type=Path); p.add_argument("chrom"); a=p.parse_args()
plan=json.loads((a.directory/"preregister.json").read_text())
if a.chrom not in plan["window_order"]: raise ValueError("Window excluded from preregistration")
for name,digest in plan["input_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError("Frozen input changed")
results=[]
for group in ("LR","CL"):
    path=a.directory/f"{a.chrom}_em_{group}.EMprobs.out"; log=a.directory/f"{a.chrom}_em_{group}.stdout"
    if "ChromoPainter completed successfully." not in log.read_text() or "Exit status: 0" not in log.read_text(): raise ValueError("Missing successful CP exit")
    seen={}; iid=None
    for line in path.read_text().splitlines():
        if line.startswith("EMPAR for "):
            iid=line[len("EMPAR for "):]
            if iid in seen: raise ValueError("Duplicate EM recipient")
            seen[iid]=[]
        else:
            row=line.split()
            if iid is None or len(row)!=4: raise ValueError("Invalid EM row")
            seen[iid].append((int(row[0]),float(row[2]),float(row[3])))
    expected=plan["em_recipient_ids"][:4] if group=="LR" else plan["em_recipient_ids"][4:]
    if set(seen)!=set(expected): raise ValueError("EM recipient identities differ")
    for iid in expected:
        traj=seen[iid]
        if [x[0] for x in traj]!=list(range(11)): raise ValueError("Unexpected EM trajectory length")
        _,n0,m0=traj[-2]; _,n1,m1=traj[-1]
        valid=all(math.isfinite(x) for x in (n0,m0,n1,m1)) and n1>0 and 0<m1<.5 and n0>0 and m0>0
        dn=abs(n1-n0)/n0 if valid else None; dm=abs(m1-m0)/m0 if valid else None
        results.append({"id":iid,"group":group,"final_Ne":n1,"final_mu":m1,"valid":valid,"last_relative_Ne":dn,"last_relative_mu":dm,"stable":valid and dn<=.10 and dm<=.10})
out=a.directory/f"{a.chrom}_em_diagnostics.json"
with out.open("x") as f:
    json.dump({"recipients":results,"all_valid":all(r["valid"] for r in results),"all_stable":all(r["stable"] for r in results),"median_Ne":statistics.median(r["final_Ne"] for r in results),"median_mu":statistics.median(r["final_mu"] for r in results),"limits":"Last-step convergence gate is necessary, not sufficient; no c or population inference."},f,indent=2); f.write("\n")
print(json.dumps({"valid":sum(r["valid"] for r in results),"stable":sum(r["stable"] for r in results),"median_Ne":statistics.median(r["final_Ne"] for r in results),"median_mu":statistics.median(r["final_mu"] for r in results)}))
