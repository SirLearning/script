#!/usr/bin/env python3
"""Prepare a marker-joined target batch against the fixed observed LR donors."""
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
frozen=json.loads((bench/"benchmark.json").read_text()); checked=json.loads((batch/"extract_1A.check.json").read_text())
fit=json.loads((bench/"benchmark_fit.fit.json").read_text())
if sha256(bench/"benchmark_cp.chunkcounts.out")!=fit["cp_matrix_sha256"] or "ChromoPainter completed successfully." not in (bench/"benchmark_cp.stdout").read_text(): raise ValueError("Reference CP output changed or incomplete")
for name,digest in frozen["outputs_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError("Changed reference input")
if sha256(batch/"extract_1A.vcf.gz")!=checked["vcf_sha256"] or sha256(batch/"extract_1A.callability.tsv")!=checked["callability_sha256"]: raise ValueError("Changed target input")
rows=table(batch/"batch.tsv"); call={r["sample"]:r for r in table(batch/"extract_1A.callability.tsv")}
manifest=table(bench/"benchmark.manifest.tsv"); reference={r["sample"] for r in manifest if r["role"] in ("backbone","surrogate")}
if not 1<=len(rows)<=128 or len(reference)!=16 or len({r["sample"] for r in rows})!=len(rows) or reference & {r["sample"] for r in rows}: raise ValueError("Unexpected batch or target/reference overlap")
if any(r["reference_component"]!="false" or r["eligible_projection"]!="true" for r in rows): raise ValueError("Target linked to reference component")
names=[r["sample"] for r in rows if call[r["sample"]]["eligible_ge_0.5"]=="true"]
if not names: raise ValueError("No targets pass the callability floor")
markers=table(bench/"training_basis_v2.markers.tsv"); keys=[(r["chrom"],r["pos"],r["id"],r["ref"],r["alt"]) for r in markers]; lookup={k:i for i,k in enumerate(keys)}
if len(keys)!=38227 or len(lookup)!=len(keys): raise ValueError("Unexpected training basis")
with (bench/"benchmark.phase").open() as f:
    n=int(f.readline()); sites=int(f.readline()); pos=f.readline().split(); refseq=[f.readline().strip() for _ in range(8)]
refids=[line.split()[0] for line in (bench/"benchmark.ids").read_text().splitlines()[:8]]
if n<16 or sites!=len(keys) or pos!=["P"]+[k[1] for k in keys] or len(refids)!=8 or set(refids)!={r["sample"] for r in manifest if r["role"]=="backbone"} or any(len(s)!=sites or set(s)-{"0","1"} for s in refseq): raise ValueError("Donor phase mismatch")
seq={iid:["9"]*sites for iid in names}; seen=set(); previous=-1; header=None
with gzip.open(batch/"extract_1A.vcf.gz","rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            if header is not None: raise ValueError("Duplicate VCF header")
            header=line.rstrip().split("\t")[9:]; idx={iid:i for i,iid in enumerate(header)}
            if len(header)!=len(rows) or len(idx)!=len(header) or set(header)!={r["sample"] for r in rows}: raise ValueError("Target header mismatch")
        elif not line.startswith("#"):
            r=line.rstrip().split("\t"); key=tuple(r[:5])
            if header is None or len(r)!=9+len(header) or r[8]!="GT" or key not in lookup or key in seen or lookup[key]<=previous: raise ValueError("Marker or VCF format mismatch")
            seen.add(key); previous=lookup[key]; j=lookup[key]
            for iid in names:
                gt=r[9+idx[iid]]
                if gt not in ("0/0","1/1","0/1","1/0","./."): raise ValueError("Unexpected genotype")
                if gt in ("0/0","1/1"): seq[iid][j]=gt[0]
if header is None: raise ValueError("Missing VCF header")
for iid in names:
    if sites-seq[iid].count("9")!=int(call[iid]["observed_homozygous"]): raise ValueError("Target callability mismatch")
out=batch/"batch_cp"; paths=[Path(str(out)+x) for x in (".phase",".ids",".donors",".manifest.tsv",".json")]
if any(x.exists() or x.is_symlink() for x in paths): raise FileExistsError("Fresh output required")
if full: projection_space()
with paths[0].open("x") as f:
    f.write(f"{8+len(names)}\n{sites}\n"+" ".join(pos)+"\n")
    for s in refseq: f.write(s+"\n")
    for iid in names: f.write("".join(seq[iid])+"\n")
if full: projection_space()
with paths[1].open("x") as f:
    for iid in refids+names: f.write(f"{iid}\t{iid}\t1\n")
if full: projection_space()
with paths[2].open("x") as f:
    for iid in refids: f.write(f"{iid}\tD\n")
    for iid in names: f.write(f"{iid}\tR\n")
if full: projection_space()
with paths[3].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","component","split","prior_component","diagnostic_eligible","diagnostic_component_representative","observed_homozygous","basis_sites","included"])
    for r in rows: w.writerow([r["sample"],r["component"],r["split"],r["prior_component"],r["diagnostic_eligible"],r.get("diagnostic_component_representative","false"),call[r["sample"]]["observed_homozygous"],sites,str(r["sample"] in seq).lower()])
if full: projection_space()
with paths[4].open("x") as f:
    json.dump({"samples":len(names),"donors":8,"basis_sites":sites,"matched_sites":len(seen),"reference_sha256":{str(p.resolve()):sha256(p) for p in (bench/"benchmark.phase",bench/"benchmark.ids",bench/"benchmark.rec",bench/"benchmark_cp.chunkcounts.out")},"output_sha256":{str(p.resolve()):sha256(p) for p in paths[:4]},"limits":"Recipient heterozygous and missing calls are 9, not imputed. Training donor and surrogate profiles only comparable if CP fixed Ne/mu/map/marker basis unchanged; label-blind throughput batch, not independent accuracy evaluation."},f,indent=2); f.write("\n")
print(f"prepared {len(names)} targets, 8 observed donors, {len(seen)}/{sites} exact sites")
