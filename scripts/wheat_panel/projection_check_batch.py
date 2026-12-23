#!/usr/bin/env python3
"""Validate marker-only target VCF and count unphased homozygous calls."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from inventory import sha256,table
from projection_guard import check as projection_space, batch_dir

run=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom")
bench=run/"painting/projection_bench_1A"
p=argparse.ArgumentParser(description=__doc__); p.add_argument("--batch",type=Path,default=run/"painting/projection_batch_128"); a=p.parse_args(); batch=a.batch
full=batch != run/"painting/projection_batch_128"
if full: batch_dir(batch); projection_space()
status=json.loads((batch/"extract_1A.status.json").read_text())
if status["exit"]!=0 or status.get("stopped_by_space_gate") or sha256(batch/"extract_1A.stdout")!=status["log_sha256"]: raise ValueError("Extraction incomplete, stopped by space gate, or changed")
marker_file=bench/"training_basis_v2.markers.tsv"; frozen=json.loads((bench/"training_basis_v2.extract.json").read_text())
if sha256(marker_file)!=frozen["allele_table_sha256"]: raise ValueError("Marker basis changed")
rows=table(marker_file); keys=[(r["chrom"],r["pos"],r["id"],r["ref"],r["alt"]) for r in rows]
if len(keys)!=38227 or len(set(keys))!=len(keys) or len({(k[0],k[1]) for k in keys})!=len(keys): raise ValueError("Ambiguous frozen marker table")
lookup={k:i for i,k in enumerate(keys)}; coords={(k[0],k[1]):k for k in keys}; batch_ids={r["sample"] for r in table(batch/"batch.tsv")}
if not 1<=len(batch_ids)<=128: raise ValueError("Unexpected target count")
names=None; calls={}; seen=set(); previous=-1
with gzip.open(batch/"extract_1A.vcf.gz","rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            if names is not None: raise ValueError("Duplicate header")
            names=line.rstrip().split("\t")[9:]
            if len(names)!=len(batch_ids) or len(set(names))!=len(names) or set(names)!=batch_ids: raise ValueError("VCF sample mismatch")
            calls={iid:0 for iid in names}
        elif not line.startswith("#"):
            r=line.rstrip().split("\t")
            if names is None or len(r)!=9+len(names) or r[8]!="GT": raise ValueError("Unexpected VCF format")
            key=tuple(r[:5]); coord=(r[0],r[1])
            if coord not in coords or coords[coord]!=key or key in seen or lookup[key]<=previous: raise ValueError("Unexpected/duplicate/reordered/flipped marker")
            seen.add(key); previous=lookup[key]
            for iid,gt in zip(names,r[9:]):
                if gt not in ("0/0","1/1","0/1","1/0","./."): raise ValueError("Unexpected genotype")
                if gt in ("0/0","1/1"): calls[iid]+=1
if names is None: raise ValueError("Missing header")
callfile=batch/"extract_1A.callability.tsv"; summary=batch/"extract_1A.check.json"
if any(x.exists() or x.is_symlink() for x in (callfile,summary)): raise FileExistsError("Fresh output required")
if full: projection_space()
with callfile.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","basis_sites","matched_sites","observed_homozygous","fraction","eligible_ge_0.5"])
    for iid in names: w.writerow([iid,len(keys),len(seen),calls[iid],calls[iid]/len(keys),str(calls[iid]/len(keys)>=.5).lower()])
if full: projection_space()
with summary.open("x") as f:
    json.dump({"sample_count":len(names),"basis_sites":len(keys),"matched_sites":len(seen),"absent_sites":len(keys)-len(seen),"eligible":sum(calls[i]/len(keys)>=.5 for i in names),"vcf_sha256":sha256(batch/"extract_1A.vcf.gz"),"callability_sha256":sha256(callfile),"limits":"Missing/heterozygous target calls count as unavailable, no imputation or phase inference. Any absent basis sites count unavailable. Throughput sample selected without labels."},f,indent=2); f.write("\n")
print(f"matched {len(seen)}/{len(keys)} sites, {len(names)} targets, {sum(calls[i]/len(keys)>=.5 for i in names)} eligible")
