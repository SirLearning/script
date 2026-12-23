#!/usr/bin/env python3
"""Freeze previously chosen LR donors, surrogates and untouched LR targets."""
import argparse
import csv
import json
from pathlib import Path
from inventory import sha256, table

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("previous_run",type=Path)
p.add_argument("plan",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
ref=a.previous_run/"panel/regional_lr_v1/chr1A.manifest.tsv"
held=a.previous_run/"panel/regional_lr_v2/new_holdout.tsv"
inventory=a.previous_run/"panel/inventory_v2/inventory.tsv"
splits=a.previous_run/"panel/relationship_v3/splits.tsv"
prior=table(ref); targets=table(held); inv={r["sample"]:r for r in table(inventory)}
training=[r for r in prior if r["role"] in ("backbone","surrogate")]
if len(training)!=16 or sum(r["role"]=="backbone" for r in training)!=8 or any(r["type"]!="LR" for r in training) or len(targets)!=69 or any(r["type"]!="LR" for r in targets): raise ValueError("Unexpected frozen panel")
ids=[r["sample"] for r in training]+[r["sample"] for r in targets]
if len(set(ids))!=85: raise ValueError("Overlapping training and targets")
components=[r["component"] for r in training+targets]
if len(set(components))!=85: raise ValueError("Detected component overlap")
out=[a.output/x for x in ("samples.tsv","samples.keep","freeze.json")]
if any(x.exists() or x.is_symlink() for x in out): raise FileExistsError("Use fresh output")
with out[0].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","role","type","area","study","component","scope"])
    for r in training:
        m=inv[r["sample"]]; w.writerow([r["sample"],r["role"],"LR",r["area"],m["study"],r["component"],"training"])
    for r in targets: w.writerow([r["sample"],"holdout","LR",r["area"],r["study"],r["component"],r["reference_scope"]])
with out[1].open("x") as f:
    f.write("#IID\n"); [f.write(i+"\n") for i in ids]
with out[2].open("x") as f:
    json.dump({"sample_count":len(ids),"donors":8,"surrogates":8,"holdout":69,"source_sha256":{str(x.resolve()):sha256(x) for x in (ref,held,inventory,splits,a.plan)},"samples_sha256":sha256(out[0]),"marker_rule":"only homozygous complete observed eight LR backbone and eight LR surrogate training genotypes, polymorphic in eight backbone; no holdout GT influences basis","limitations":"Previously evaluated LR holdouts are benchmark samples, not an untouched new validation; components do not prove unrelatedness. CL/full cohort not included."},f,indent=2); f.write("\n")
print("frozen 8 LR donors, 8 LR surrogates and 69 prior-evaluated LR benchmark samples")
