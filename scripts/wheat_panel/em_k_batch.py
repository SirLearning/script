#!/usr/bin/env python3
"""Run preregistered EM and k sensitivity serially, with durable exit logs."""
import argparse
import json
from pathlib import Path
from multichrom_batch import RUN, OLD, SCRIPTS, PYTHON, CP, run_checked, space_check
from inventory import sha256

out=RUN/"painting/em_k_v1"; plan=json.loads((out/"preregister.json").read_text())
for name,digest in plan["input_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError(f"Frozen input changed: {name}")
if len(plan["window_order"])!=20 or "chr7B" in plan["window_order"]: raise ValueError("Unexpected preregistered windows")
p=argparse.ArgumentParser(description=__doc__); p.add_argument("chromosomes",nargs="*"); args=p.parse_args()
selected=args.chromosomes or plan["window_order"]
if len(set(selected))!=len(selected) or any(x not in plan["window_order"] for x in selected): raise ValueError("Selected window not uniquely preregistered")
for chrom in selected:
    if chrom=="chr1A":
        if not (out/"chr1A_em_diagnostics.json").exists() or any(not (out/f"chr1A_k{k}.chunkcounts.out").exists() for k in (5,10,20)):
            raise ValueError("1A pilot is incomplete")
        print("chr1A: existing pilot retained",flush=True); continue
    print(f"{chrom}: start",flush=True)
    prefix=RUN/"painting"/chrom
    for group,start,end in (("LR",1,4),("CL",17,20)):
        space_check(RUN/"painting"); stage=out/f"{chrom}_em_{group}"
        command=["/usr/bin/time","-v",CP,"cp","-j","-a",str(start),str(end),"-i","10","-in","-iM","-n","100","-M","0.01","-s","0","-S","20261219","-g",Path(str(prefix)+".phase"),"-t",Path(str(prefix)+".ids"),"-r",Path(str(prefix)+".rec"),"-o",stage]
        if run_checked(command,Path(str(stage)+".stdout"),Path(str(stage)+".status.json"))!=0: raise RuntimeError(f"EM failed: {chrom}/{group}")
    stage=out/f"{chrom}_em_check"
    if run_checked([PYTHON,"-B",SCRIPTS/"em_pilot_check.py",out,chrom],Path(str(stage)+".stdout"),Path(str(stage)+".status.json"))!=0: raise RuntimeError(f"EM diagnostic failed: {chrom}")
    diagnosis=json.loads((out/f"{chrom}_em_diagnostics.json").read_text())
    if not diagnosis["all_valid"]:
        print(f"{chrom}: invalid EM estimate; no k runs",flush=True); continue
    for k in (5,10,20):
        space_check(RUN/"painting"); stage=out/f"{chrom}_k{k}"
        command=["/usr/bin/time","-v",CP,"cp","-j","-a","0","0","-k",str(k),"-n",str(diagnosis["median_Ne"]),"-M",str(diagnosis["median_mu"]),"-s","0","-S","20261219","-g",Path(str(prefix)+".phase"),"-t",Path(str(prefix)+".ids"),"-r",Path(str(prefix)+".rec"),"-o",stage]
        if run_checked(command,Path(str(stage)+".stdout"),Path(str(stage)+".status.json"))!=0: raise RuntimeError(f"k run failed: {chrom}/{k}")
    print(f"{chrom}: completed; EM last-step stable={diagnosis['all_stable']}",flush=True)
