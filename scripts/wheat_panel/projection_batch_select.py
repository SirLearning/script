#!/usr/bin/env python3
"""Freeze a label-blind deterministic first projection throughput batch."""
import argparse
import csv
import json
from pathlib import Path
from inventory import sha256,table

p=argparse.ArgumentParser(description=__doc__); p.add_argument("roster",type=Path); p.add_argument("output",type=Path); p.add_argument("--count",type=int,default=128); a=p.parse_args()
manifest=json.loads((a.roster/"roster.json").read_text())
for name,digest in (manifest["input_sha256"] | manifest["output_sha256"]).items():
    if sha256(Path(name))!=digest: raise ValueError("Frozen roster source changed")
rows=sorted((r for r in table(a.roster/"targets_blind.tsv") if r["eligible_projection"]=="true"),key=lambda r:r["sample"])
if a.count<=0 or len(rows)<a.count: raise ValueError("Insufficient eligible targets")
selected=rows[:a.count]
files=[a.output/x for x in ("batch.tsv","batch.keep","batch.json")]
if any(x.exists() or x.is_symlink() for x in files): raise FileExistsError("Fresh output required")
with files[0].open("x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(selected[0]),delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(selected)
with files[1].open("x") as f:
    f.write("#IID\n")
    for r in selected: f.write(r["sample"]+"\n")
with files[2].open("x") as f:
    json.dump({"selection":"first lexicographically sorted eligible IIDs; no genotype, region or type ranking", "count":len(selected),"prior_component_count":sum(r["prior_component"]=="true" for r in selected),"diagnostic_count":sum(r["diagnostic_eligible"]=="true" for r in selected),"roster_sha256":sha256(a.roster/"roster.json"),"batch_tsv_sha256":sha256(files[0]),"batch_keep_sha256":sha256(files[1]),"limits":"Throughput subset, not representative or valid independent accuracy evaluation."},f,indent=2); f.write("\n")
print(f"frozen {len(selected)} label-blind throughput targets")
