#!/usr/bin/env python3
"""Freeze projection targets and quarantine previously used components."""
import argparse
import collections
import csv
import json
from pathlib import Path
from inventory import sha256,table

p=argparse.ArgumentParser(description=__doc__); p.add_argument("old",type=Path); p.add_argument("bench",type=Path); p.add_argument("out",type=Path); a=p.parse_args()
files=[a.old/"panel/inventory_v2/inventory.tsv",a.old/"panel/relationship_v3/splits.tsv",a.old/"compare_17_33/panel.tsv",a.old/"panel/regional_lr_v2/new_holdout.tsv",a.bench/"samples.tsv",a.bench/"training_basis_v2.extract.json",a.bench/"training_basis_v2.markers.tsv",a.bench/"training_basis_v2.extract.txt"]
inv={r["sample"]:r for r in table(files[0])}; split=[r for r in table(files[1]) if r["threshold"]=="0.05" and r["seed"]=="20261219"]
by_id={r["sample"]:r for r in split}
if len(by_id)!=len(split): raise ValueError("Duplicate split IDs")
prior_128={r["sample"] for r in table(files[2])}; prior_69={r["sample"] for r in table(files[3])}; prior_ids=prior_128|prior_69
reference=[r for r in table(files[4]) if r["role"] in ("backbone","surrogate")]; ref_ids={r["sample"] for r in reference}
if len(ref_ids)!=16 or sum(r["role"]=="backbone" for r in reference)!=8 or any(r["type"]!="LR" for r in reference): raise ValueError("Unexpected reference")
if not (prior_ids | ref_ids)<=set(by_id): raise ValueError("Previously used ID missing from split")
reference_components={by_id[i]["component"] for i in ref_ids}; prior_components={by_id[i]["component"] for i in prior_ids}; prior_128_components={by_id[i]["component"] for i in prior_128}; prior_69_components={by_id[i]["component"] for i in prior_69}
if len(reference_components)!=16: raise ValueError("Reference component collision")
extract=json.loads(files[5].read_text())
if extract["marker_count"]!=38227 or sha256(files[6])!=extract["allele_table_sha256"] or sha256(files[7])!=extract["extract_sha256"]: raise ValueError("Frozen marker list changed")
reps=[r for r in split if r["representative"]=="true"]
if len(reps)!=2800 or not ref_ids<={r["sample"] for r in reps}: raise ValueError("Unexpected 2800 representative panel")
rows=[]
for s in reps:
    iid=s["sample"]
    if iid in ref_ids: continue
    m=inv[iid]; comp=s["component"]; reference_link=comp in reference_components; prior=comp in prior_components
    area=m["area_coarse"] or "UNKNOWN"
    diag=s["split"]=="holdout" and not prior and not reference_link and s["type"]=="LR" and area in ("Europe","East Asia")
    rows.append({"sample":iid,"component":comp,"split":s["split"],"prior_id":str(iid in prior_ids).lower(),"prior_128_id":str(iid in prior_128).lower(),"prior_69_id":str(iid in prior_69).lower(),"prior_128_component":str(comp in prior_128_components).lower(),"prior_69_component":str(comp in prior_69_components).lower(),"prior_component":str(prior).lower(),"reference_component":str(reference_link).lower(),"eligible_projection":str(not reference_link).lower(),"diagnostic_eligible":str(diag).lower(),"type":s["type"],"area":area,"study":m["study"] or "UNKNOWN","scope":"represented" if area in ("Europe","East Asia") else "outside_or_unknown"})
diagnostic_representative={}
for r in sorted(rows,key=lambda x:x["sample"]):
    if r["diagnostic_eligible"]=="true": diagnostic_representative.setdefault(r["component"],r["sample"])
for r in rows:
    r["diagnostic_component_representative"]=str(diagnostic_representative.get(r["component"])==r["sample"]).lower()
paths=[a.out/x for x in ("targets_blind.tsv","targets_audit.tsv","targets.keep","roster.json")]
if any(x.exists() or x.is_symlink() for x in paths): raise FileExistsError("Use fresh output directory")
blind=["sample","component","split","prior_id","prior_128_id","prior_69_id","prior_128_component","prior_69_component","prior_component","reference_component","eligible_projection","diagnostic_eligible","diagnostic_component_representative"]
with paths[0].open("x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=blind,delimiter="\t",lineterminator="\n",extrasaction="ignore"); w.writeheader(); w.writerows(rows)
with paths[1].open("x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(rows)
with paths[2].open("x") as f:
    f.write("#IID\n")
    for r in rows:
        if r["eligible_projection"]=="true": f.write(r["sample"]+"\n")
counts=collections.Counter((r["eligible_projection"],r["prior_component"],r["diagnostic_eligible"],r["type"],r["area"]) for r in rows)
with paths[3].open("x") as f:
    json.dump({"representatives":len(reps),"reference_excluded":len(ref_ids),"candidate_targets":len(rows),"eligible_projection":sum(r["eligible_projection"]=="true" for r in rows),"reference_component_excluded":sum(r["reference_component"]=="true" for r in rows),"prior_components":sum(r["prior_component"]=="true" for r in rows),"diagnostic_eligible":sum(r["diagnostic_eligible"]=="true" for r in rows),"diagnostic_component_representatives":len(diagnostic_representative),"strata":[{"eligible_projection":k[0],"prior_component":k[1],"diagnostic_eligible":k[2],"type":k[3],"area":k[4],"n":n} for k,n in sorted(counts.items())],"input_sha256":{str(x.resolve()):sha256(x) for x in files},"output_sha256":{str(x.resolve()):sha256(x) for x in paths[:3]},"limits":"No genotypes have been extracted. Holdout diagnostics exclude all prior 128/69 IDs and their detected components and all reference components. Components and near-copy screen do not prove unrelatedness; unassessed pairs remain possible. Diagnostic representative is lexicographically first within each eligible component. Target region/type labels exist only in separate audit table and are not for fitting."},f,indent=2); f.write("\n")
print("representatives",len(reps),"targets",len(rows),"projectable",sum(r["eligible_projection"]=="true" for r in rows),"unused_represented_LR_holdout",sum(r["diagnostic_eligible"]=="true" for r in rows))
