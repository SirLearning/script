#!/usr/bin/env python3
"""Verify and report all frozen 1A projection batches with blind diagnostics."""
import argparse
import collections
import csv
import json
import math
from pathlib import Path
from inventory import sha256,table
from projection_driver import ROOT,ROSTER,BENCH,FIRST,classify,preflight
from projection_guard import check
from projection_metrics import wilson,training_mapping,pca_centroids,pca_label


p=argparse.ArgumentParser(description=__doc__); p.add_argument("--plan-sha256",required=True); a=p.parse_args()
plan_path=ROOT/"plan.json"
if sha256(plan_path)!=a.plan_sha256: raise ValueError("Reviewed plan hash mismatch")
plan=json.loads(plan_path.read_text()); eligible,first,blocks=preflight()
if plan["batches"]!=blocks or plan["reused_first_ids"]!=first: raise ValueError("Frozen target order changed")
for name,digest in plan["static_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError(f"Frozen file changed: {name}")
for name,record in plan["source"].items():
    from projection_driver import fingerprint
    if fingerprint(Path(name))!=record["stat"]: raise ValueError("Source metadata changed")
audits={r["sample"]:r for r in table(ROSTER/"targets_audit.tsv")}
old=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot")
inv={r["sample"]:r for r in table(old/"panel/inventory_v2/inventory.tsv")}
if set(r["sample"] for r in eligible)-set(audits) or set(audits)-set(inv): raise ValueError("Missing target audit metadata")
predictions={}; callability={}
sources=[(FIRST,None)]+[(ROOT/f"batch_{i:02d}",b) for i,b in enumerate(blocks,1)]
for directory,block in sources:
    if block is not None and classify(directory,block)!="complete": raise ValueError("Partial batch: "+str(directory))
    expected=first if block is None else block["ids"]
    fit=table(directory/"batch_fit.blind.tsv")
    if [r["sample"] for r in fit]!=expected: raise ValueError("Predictions differ from frozen batch order")
    calls=table(directory/"batch_cp.manifest.tsv")
    if [r["sample"] for r in calls]!=expected: raise ValueError("Callability manifest differs from frozen batch order")
    for r in calls:
        obs=int(r["observed_homozygous"]); sites=int(r["basis_sites"])
        if sites!=38227 or not 0<=obs<=sites or r["included"]!=str(obs/sites>=.5).lower(): raise ValueError("Invalid callability or floor")
        callability[r["sample"]]=obs/sites
    for r in fit:
        iid=r["sample"]
        if iid in predictions or iid not in audits: raise ValueError("Duplicate/unknown target")
        if r["status"] not in ("scored","low_callability","zero_fit"): raise ValueError("Unknown prediction state")
        if r["status"]=="scored":
            e=float(r["europe_proxy"]); z=float(r["east_asia_proxy"]); residual=float(r["residual_l2"])
            if not all(math.isfinite(x) for x in (e,z,residual)) or not 0<=e<=1 or not 0<=z<=1 or abs(e+z-1)>1e-7 or residual<0: raise ValueError("Invalid proxy values")
        predictions[iid]=r
ids=[r["sample"] for r in eligible]
if set(predictions)!=set(ids) or len(ids)!=2555: raise ValueError("Incomplete projection coverage")
surrogates=[r for r in table(BENCH/"samples.tsv") if r["role"]=="surrogate"]
if len(surrogates)!=8 or collections.Counter(r["area"] for r in surrogates)!={"Europe":4,"East Asia":4}: raise ValueError("Unexpected surrogate labels")
train=[{"area":r["area"],"study":r["study"] or "UNKNOWN","K10_A":inv[r["sample"]]["A"] or "UNKNOWN"} for r in surrogates]
maps={field:training_mapping(train,field) for field in ("study","K10_A")}
pca_path=old.parent/"22run_v4_pca/info/A.pca.scores.tsv"
pca_rows=table(pca_path); pca={}
for r in pca_rows:
    if r["sample"] in pca: raise ValueError("Duplicate PCA ID")
    try: pca[r["sample"]]=(float(r["PC1"]),float(r["PC2"]))
    except ValueError: raise ValueError("Invalid PCA value")
pca_model=pca_centroids(surrogates,pca)
summary=ROOT/"projection_summary.tsv"; diagnostics=ROOT/"diagnostic_baselines.tsv"; coverage=ROOT/"coverage.tsv"; metadata=ROOT/"summary.json"
if any(x.exists() or x.is_symlink() for x in (summary,diagnostics,coverage,metadata)): raise FileExistsError("Summary outputs already exist")
check()
with summary.open("x",newline="") as f:
    fields=["sample","component","split","type","area","study","K10_A","scope","prior_128_id","prior_69_id","prior_128_component","prior_69_component","diagnostic_component_representative","callable_fraction","status","europe_proxy","east_asia_proxy","residual_l2","leave_one_min_europe","leave_one_max_europe"]
    w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n"); w.writeheader()
    for iid in ids:
        r=audits[iid]; pred=predictions[iid]; record={k:r.get(k,"") for k in fields}; record["K10_A"]=inv[iid]["A"] or "UNKNOWN"; record["callable_fraction"]=callability[iid]
        for k in ("status","europe_proxy","east_asia_proxy","residual_l2","leave_one_min_europe","leave_one_max_europe"): record[k]=pred[k]
        w.writerow(record)
diagnostic=[iid for iid in ids if audits[iid]["diagnostic_component_representative"]=="true"]
if len(diagnostic)!=23 or len({audits[i]["component"] for i in diagnostic})!=23: raise ValueError("Unexpected independent-component diagnostic roster")
results=[]
for model in ("NNLS_proxy","frozen_Europe_majority","training_study_majority","training_K10_A_majority","transductive_PC1_PC2_nearest_centroid"):
    for area in ("Europe","East Asia","ALL"):
        subset=[i for i in diagnostic if area=="ALL" or audits[i]["area"]==area]
        scored=correct=0
        for iid in subset:
            r=audits[iid]; pred=predictions[iid]
            if pred["status"]!="scored": continue
            if model=="NNLS_proxy": label="Europe" if float(pred["europe_proxy"])>=.5 else "East Asia"
            elif model=="frozen_Europe_majority": label="Europe"
            elif model=="transductive_PC1_PC2_nearest_centroid": label=pca_label(pca.get(iid),pca_model)
            else:
                field="study" if model=="training_study_majority" else "K10_A"
                value=r["study"] if field=="study" else inv[iid]["A"] or "UNKNOWN"
                label=maps[field].get(value)
            if label is None: continue
            scored+=1; correct+=label==r["area"]
        lo,hi=wilson(correct,scored)
        results.append([model,area,len(subset),scored,len(subset)-scored,correct,correct/scored if scored else "",lo,hi])
check()
with diagnostics.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["model","area","component_representatives","scorable","abstain_or_baseline_unknown","correct","accuracy","nominal_wilson_low","nominal_wilson_high"]); w.writerows(results)
counts=collections.Counter((audits[i]["type"],audits[i]["scope"],predictions[i]["status"],audits[i]["prior_component"]) for i in ids)
coverage_counts=collections.Counter((audits[i]["type"],audits[i]["area"],audits[i]["study"],audits[i]["scope"],predictions[i]["status"],audits[i]["prior_component"]) for i in ids)
check()
with coverage.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["type","area","study","scope","status","prior_component","n"])
    w.writerows([*k,n] for k,n in sorted(coverage_counts.items()))
roster=json.loads((ROSTER/"roster.json").read_text())
check()
with metadata.open("x") as f:
    json.dump({"plan_sha256":a.plan_sha256,"projected_targets":len(ids),"roster_counts":{k:roster[k] for k in ("representatives","reference_excluded","candidate_targets","eligible_projection","reference_component_excluded","prior_components")},"diagnostic_component_representatives":len(diagnostic),"coverage":[{"type":k[0],"scope":k[1],"status":k[2],"prior_component":k[3],"n":v} for k,v in sorted(counts.items())],"training_majority_mappings":maps,"PCA_baseline":{"source":str(pca_path),"sha256":sha256(pca_path),"method":"pre-existing cohort-wide PC1/PC2 scores; scale and region centroids estimated using eight fixed surrogates only; nearest Euclidean centroid","limitation":"transductive PCs, not a training-only PCA"}, "summary_sha256":sha256(summary),"coverage_sha256":sha256(coverage),"diagnostics_sha256":sha256(diagnostics),"limits":"Single 1A selected window; fixed uncalibrated CP parameters. K10 and PCA scores were derived from broader cohort and are transductive; study and K10 baselines abstain when unseen in training surrogates. Nominal Wilson intervals assume independent components, not guaranteed by screen; two East Asia diagnostic components cannot support generalization. Prior-used, CL and out-of-reference projections are descriptive only. No ancestry inference or IBD validation; LOCO unavailable."},f,indent=2); f.write("\n")
print(f"verified {len(ids)} projections and {len(diagnostic)} unique unused diagnostic components")
