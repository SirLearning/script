#!/usr/bin/env python3
"""Prepare a fixed 32-line haploid CP window with independently gated map."""
import argparse
import bisect
import csv
import gzip
import json
import math
import shutil
from pathlib import Path
from inventory import sha256, table

FROZEN_SAMPLES_SHA256 = "f003db7d71d42d354a2bda4a2d0e58760687027b7753214f4ecc8b7875f4fbf1"
FROZEN_IDS = ("ABD_0137", "SAMC3060748", "SAMC3060958", "SAMC3060722", "ABD_0629_P1193A", "SAMC3060412", "ABD_0712", "SAMC3060432", "ABD_0662", "ABD_0264", "SAMC3060967", "P1489A", "SAMC3060483", "SAMC3060239", "SAMC3060395", "P1699A", "SAMC3060164", "ABD_0949_1042", "ABD_1033", "SAMC3060131", "ABD_1077_P1445A", "SAMC3061104", "P1177A", "ABD_0392", "SAMEA10944333", "SAMEA10944320", "SAMC3060113", "P1912A", "SAMEA10944221", "SAMEA10944292", "P0877", "P1308A")

def validate_map(plan, chrom, anchors_path, map_path):
    selected = [x for x in plan["windows"] if x["chromosome"] == chrom]
    if len(selected) != 1 or selected[0]["status"] != "selected":
        raise ValueError("Chromosome has no unique selected window")
    win = selected[0]["window"]
    if sha256(anchors_path) != plan["source_anchor_sha256"][chrom]:
        raise ValueError("Source anchor hash mismatch")
    anchors = [r for r in table(anchors_path) if win["start_bp"] <= int(r["bp"]) <= win["end_bp"]]
    if not anchors or len({r["block"] for r in anchors}) != 1 or any(r["chromosome"] != chrom for r in anchors):
        raise ValueError("Invalid source anchor block")
    records = [line.split() for line in map_path.read_text().splitlines() if line.strip()]
    if len(records) != len(anchors) or any(len(r) != 4 for r in records):
        raise ValueError("Map and selected source anchors differ in length")
    for r, source in zip(records, anchors):
        if r[0] != chrom or r[1] != source["marker"] or int(r[3]) != int(source["bp"]) or not math.isclose(float(r[2]), float(source["relative_cm"]), rel_tol=0, abs_tol=1e-8):
            raise ValueError("Map does not match frozen source anchors")
    pos = [int(r[3]) for r in records]
    cm = [float(r[2]) for r in records]
    if not all(math.isfinite(x) for x in cm) or pos[0] != win["start_bp"] or pos[-1] != win["end_bp"] or len(pos) < 20:
        raise ValueError("Invalid map endpoints or anchor count")
    gaps = [y-x for x,y in zip(pos,pos[1:])]
    steps = [y-x for x,y in zip(cm,cm[1:])]
    span = cm[-1]-cm[0]
    if pos[-1]-pos[0] > 16000000 or span < 2 or min(gaps) <= 0 or min(steps) < 0 or max(gaps) > 2000000 or max(steps) > 2 or max(steps)/span > .5:
        raise ValueError("Map fails window gating")
    return pos, cm, win


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("vcf", type=Path)
    p.add_argument("map", type=Path)
    p.add_argument("anchors", type=Path)
    p.add_argument("plan", type=Path)
    p.add_argument("plan_sha256")
    p.add_argument("samples", type=Path)
    p.add_argument("chrom")
    p.add_argument("out", type=Path)
    a = p.parse_args()
    outputs = [Path(str(a.out)+x) for x in (".phase", ".ids", ".rec", ".report.json", ".markers.tsv")]
    if any(x.exists() or x.is_symlink() for x in outputs):
        raise FileExistsError("Use a fresh output prefix")
    if shutil.disk_usage(a.out.parent).free < 512 * 1024**2:
        raise OSError("Insufficient free space: need at least 512 MiB")
    if sha256(a.plan) != a.plan_sha256:
        raise ValueError("Plan hash mismatch")
    plan = json.loads(a.plan.read_text())
    positions, cms, win = validate_map(plan,a.chrom,a.anchors,a.map)
    if sha256(a.samples) != FROZEN_SAMPLES_SHA256:
        raise ValueError("Frozen sample manifest hash mismatch")
    samples = table(a.samples)
    ids = [r["sample"] for r in samples]
    if tuple(ids) != FROZEN_IDS or len(set(ids)) != 32 or sum(r["type"]=="LR" for r in samples) != 16 or sum(r["type"]=="CL" for r in samples) != 16 or len({r["component"] for r in samples}) != 32:
        raise ValueError("Frozen sample inventory not 16 LR, 16 CL and 32 distinct components")
    counts = {"raw_records":0, "incomplete":0, "complete_heterozygous":0, "complete_homozygous_monomorphic":0, "retained":0}
    sequences = [[] for _ in ids]; sites = []; marker_rows = []; prev = None; header = None
    with gzip.open(a.vcf,"rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                if header is not None or counts["raw_records"]: raise ValueError("Repeated VCF header")
                header=line.rstrip().split("\t")[9:]
                if len(header)!=32 or len(set(header))!=32 or set(header)!=set(ids): raise ValueError("VCF sample mismatch")
                order=[header.index(i) for i in ids]
            elif line.startswith("#"):
                if counts["raw_records"]: raise ValueError("Misplaced VCF header")
            else:
                r=line.rstrip().split("\t")
                if header is None or len(r)!=41 or r[0]!=a.chrom or r[8]!="GT" or len(r[3])!=1 or len(r[4])!=1 or r[3] not in "ACGT" or r[4] not in "ACGT" or r[3]==r[4]: raise ValueError("Invalid VCF record")
                pos=int(r[1])
                if not positions[0]<=pos<=positions[-1] or (prev is not None and pos<=prev): raise ValueError("Unsorted, duplicate or unbracketed SNP")
                prev=pos; counts["raw_records"]+=1
                gt=[r[9+i] for i in order]
                if any(x not in ("0/0","0/1","1/0","1/1","./.") for x in gt): raise ValueError("Unexpected or phased GT")
                if any(x=="./." for x in gt): counts["incomplete"]+=1; continue
                if any(x in ("0/1","1/0") for x in gt): counts["complete_heterozygous"]+=1; continue
                if len(set(gt))!=2: counts["complete_homozygous_monomorphic"]+=1; continue
                counts["retained"]+=1; sites.append(pos); marker_rows.append((r[0],r[1],r[2],r[3],r[4]))
                for seq,x in zip(sequences,gt): seq.append(x[0])
    if header is None: raise ValueError("Missing VCF header")
    assert counts["raw_records"]==sum(counts[k] for k in ("incomplete","complete_heterozygous","complete_homozygous_monomorphic","retained"))
    interp=[]
    for pos in sites:
        i=min(bisect.bisect_right(positions,pos)-1,len(positions)-2)
        interp.append(cms[i]+(cms[i+1]-cms[i])*(pos-positions[i])/(positions[i+1]-positions[i]))
    span=interp[-1]-interp[0] if len(interp)>1 else 0
    passed=len(sites)>=100 and span>=2
    effective_gaps=[b-a for a,b in zip(sites,sites[1:])]
    rates=[(interp[i+1]-interp[i])/(100*(sites[i+1]-sites[i])) for i in range(len(sites)-1)]
    added_cm=sum(max(0,1e-15-rate)*gap*100 for rate,gap in zip(rates,effective_gaps))
    report={"chromosome":a.chrom,"sample_count":len(ids),"sample_ids_ordered":ids,"window":win,"counts":counts,"retained_first_bp":sites[0] if sites else None,"retained_last_bp":sites[-1] if sites else None,"retained_span_cm":span,"max_retained_marker_gap_bp":max(effective_gaps,default=None),"max_retained_marker_step_cm":max((b-a for a,b in zip(interp,interp[1:])),default=None),"cp_floored_intervals":sum(rate<=1e-15 for rate in rates),"cp_rate_floor_morgans_per_bp":1e-15,"cp_floor_added_cm":added_cm,"passed":passed,"limits":"map and marker gates are engineering checks, not biological validation; 32 IDs fixed before window selection", "input_sha256":{str(x.resolve()):sha256(x) for x in (a.vcf,a.map,a.anchors,a.plan,a.samples)}}
    if passed:
        used = sum(x.stat().st_size for x in a.out.parent.rglob("*") if x.is_file() and not x.is_symlink())
        predicted = len(sites) * 120 + 1024**2
        if used + predicted > 2 * 1024**3 or shutil.disk_usage(a.out.parent).free < predicted + 512 * 1024**2:
            raise OSError("Painting disk budget or free-space gate failed")
        with outputs[0].open("x") as f:
            f.write(f"32\n{len(sites)}\nP "+" ".join(map(str,sites))+"\n")
            for s in sequences: f.write("".join(s)+"\n")
        with outputs[1].open("x") as f:
            for iid in ids: f.write(f"{iid}\tALL\t1\n")
        with outputs[2].open("x") as f:
            f.write("start.pos recom.rate.perbp\n")
            for i,pos in enumerate(sites):
                rate=(interp[i+1]-interp[i])/(100*(sites[i+1]-pos)) if i+1<len(sites) else 0
                f.write(f"{pos}\t{rate:.12g}\n")
        with outputs[4].open("x", newline="") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["chrom","pos","id","ref","alt"]); w.writerows(marker_rows)
        report["output_sha256"] = {str(x.resolve()):sha256(x) for x in (outputs[0],outputs[1],outputs[2],outputs[4])}
    with outputs[3].open("x") as f: json.dump(report,f,indent=2,allow_nan=False); f.write("\n")
    print(json.dumps(report["counts"] | {"retained_span_cm":span,"passed":passed}))
    if not passed: raise SystemExit(2)


if __name__=="__main__": main()
