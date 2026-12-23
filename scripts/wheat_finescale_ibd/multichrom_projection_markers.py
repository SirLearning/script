#!/usr/bin/env python3
"""Build per-chromosome training-only SNP basis; adapted from wheat_panel."""
import argparse
import bisect
import csv
import gzip
import json
import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'wheat_panel'))
from inventory import sha256,table
from multichrom_cp_prepare import validate_map

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("vcf",type=Path); p.add_argument("map",type=Path); p.add_argument("anchors",type=Path); p.add_argument("plan",type=Path); p.add_argument("freeze",type=Path); p.add_argument("samples",type=Path); p.add_argument("out",type=Path)
p.add_argument('--chrom', required=True)
a=p.parse_args()
outs=[Path(str(a.out)+x) for x in (".markers.tsv",".callability.tsv",".summary.json")]
if any(x.exists() or x.is_symlink() for x in outs): raise FileExistsError("Fresh output required")
freeze=json.loads(a.freeze.read_text())
for path,h in freeze["source_sha256"].items():
    if sha256(Path(path))!=h: raise ValueError(f"Frozen source changed: {path}")
if sha256(a.samples)!=freeze["samples_sha256"]: raise ValueError("Sample manifest changed")
plan=json.loads(a.plan.read_text()); pos,cm,win=validate_map(plan,a.chrom,a.anchors,a.map)
samples=table(a.samples); ids=[r["sample"] for r in samples]
if len(ids)!=85 or len(set(ids))!=85 or sum(r["role"]=="backbone" for r in samples)!=8 or sum(r["role"]=="surrogate" for r in samples)!=8: raise ValueError("Sample count/roles mismatch")
donors=[r["sample"] for r in samples if r["role"]=="backbone"]; training=[r["sample"] for r in samples if r["role"] in ("backbone","surrogate")]
counts={"raw":0,"training_incomplete":0,"training_heterozygous":0,"donor_monomorphic":0,"retained":0}; call={iid:0 for iid in ids}; coords=[]; previous=None; names=None
with gzip.open(a.vcf,"rt") as f, outs[0].open("x",newline="") as marker_file:
    writer=csv.writer(marker_file,delimiter="\t",lineterminator="\n"); writer.writerow(["chrom","pos","id","ref","alt"])
    for line in f:
        if line.startswith("#CHROM"):
            if names is not None or counts["raw"]: raise ValueError("Repeated/misplaced header")
            names=line.rstrip().split("\t")[9:]
            if len(names)!=85 or len(set(names))!=85 or set(names)!=set(ids): raise ValueError("VCF sample inventory mismatch")
            ix={iid:i for i,iid in enumerate(names)}
        elif line.startswith("#"):
            if counts["raw"]: raise ValueError("Header after data")
        else:
            r=line.rstrip().split("\t")
            if names is None or len(r)!=94 or r[0]!=a.chrom or r[8]!="GT" or len(r[3])!=1 or len(r[4])!=1 or r[3] not in "ACGT" or r[4] not in "ACGT" or r[3]==r[4]: raise ValueError("Invalid VCF variant")
            bp=int(r[1])
            if not pos[0]<=bp<=pos[-1] or (previous is not None and bp<=previous): raise ValueError("Unbracketed/duplicate/unsorted VCF position")
            previous=bp; counts["raw"]+=1
            gt={iid:r[9+ix[iid]] for iid in ids}
            if any(x not in ("0/0","0/1","1/0","1/1","./.") for x in gt.values()): raise ValueError("Unexpected or phased GT")
            if any(gt[i]=="./." for i in training): counts["training_incomplete"]+=1; continue
            if any(gt[i] in ("0/1","1/0") for i in training): counts["training_heterozygous"]+=1; continue
            if len({gt[i] for i in donors})!=2: counts["donor_monomorphic"]+=1; continue
            writer.writerow(r[:5]); coords.append(bp); counts["retained"]+=1
            for iid in ids:
                if gt[iid] in ("0/0","1/1"): call[iid]+=1
if names is None: raise ValueError("Missing header")
assert counts["raw"]==sum(counts[k] for k in ("training_incomplete","training_heterozygous","donor_monomorphic","retained"))
interpolated=[]
for bp in coords:
    i=min(bisect.bisect_right(pos,bp)-1,len(pos)-2)
    interpolated.append(cm[i]+(cm[i+1]-cm[i])*(bp-pos[i])/(pos[i+1]-pos[i]))
span=interpolated[-1]-interpolated[0] if len(coords)>1 else 0
gaps=[b-a for a,b in zip(coords,coords[1:])]; steps=[b-a for a,b in zip(interpolated,interpolated[1:])]
with outs[1].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","role","area","study","scope","sites","homozygous_observed","fraction","eligible_ge_0.5"])
    for r in samples:
        fraction=call[r["sample"]]/len(coords) if coords else 0
        w.writerow([r["sample"],r["role"],r["area"],r["study"],r["scope"],len(coords),call[r["sample"]],fraction,str(fraction>=.5).lower()])
summary={"counts":counts,"first_bp":coords[0] if coords else None,"last_bp":coords[-1] if coords else None,"retained_cm":span,"max_gap_bp":max(gaps,default=None),"max_step_cm":max(steps,default=None),"training_site_gate_pass":len(coords)>=100 and span>=2,"spacing_le_2mb_2cm":bool(gaps) and max(gaps)<=2e6 and max(steps)<=2,"input_sha256":{str(x.resolve()):sha256(x) for x in (a.vcf,a.map,a.anchors,a.plan,a.freeze,a.samples)},"outputs_sha256":{str(x.resolve()):sha256(x) for x in outs[:2]},"limitations":"Training-only SNP basis given all-sample source site ascertainment. 69 holdouts were previously evaluated and here only benchmark throughput, not an independent performance test. No inference or target-based site selection."}
with outs[2].open("x") as f: json.dump(summary,f,indent=2,allow_nan=False); f.write("\n")
print(json.dumps({"counts":counts,"retained_cm":span,"spacing_pass":summary["spacing_le_2mb_2cm"]}))
