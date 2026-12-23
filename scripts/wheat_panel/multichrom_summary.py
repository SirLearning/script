#!/usr/bin/env python3
"""Summarize verified per-window CP matrices and additive subgenome totals."""
import argparse
import csv
import json
import math
from pathlib import Path
from inventory import sha256, table
from multichrom_cp_prepare import FROZEN_IDS


def read_matrix(path):
    with path.open() as f:
        h=f.readline().split(); cols=h[1:]
        if h[0]!="Recipient" or set(cols)!=set(FROZEN_IDS) or len(cols)!=32: raise ValueError("Invalid columns")
        data={}
        for line in f:
            row=line.split()
            if len(row)!=33 or row[0] in data or row[0] not in cols: raise ValueError("Invalid row")
            values=[float(x) for x in row[1:]]
            if any(not math.isfinite(x) or x<0 for x in values) or values[cols.index(row[0])]!=0 or sum(values)<=0: raise ValueError("Invalid matrix values")
            data[row[0]]=dict(zip(cols,values))
        if set(data)!=set(cols): raise ValueError("Incomplete rows")
    return data


def grouped(matrix,types):
    result=[]
    for recipient_type in ("LR","CL"):
        for donor_type in ("LR","CL"):
            vals=[]
            for iid in FROZEN_IDS:
                if types[iid]!=recipient_type: continue
                row=matrix[iid]; vals.append(sum(row[d] for d in FROZEN_IDS if types[d]==donor_type)/sum(row.values()))
            result.append((recipient_type,donor_type,len(vals),sum(vals)/len(vals)))
    return result


p=argparse.ArgumentParser(description=__doc__)
p.add_argument("run",type=Path)
a=p.parse_args()
out=a.run/"painting"; manifest=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/panel/cp_train32/train32.tsv")
types={r["sample"]:r["type"] for r in table(manifest)}
if set(types)!=set(FROZEN_IDS): raise ValueError("Sample inventory differs")
outputs=[out/"multichrom_window_summary_v2.tsv",out/"multichrom_sg_summary_v2.tsv",out/"multichrom_summary_v2.json"]
if any(x.exists() or x.is_symlink() for x in outputs): raise FileExistsError("Fresh summary outputs required")
window_rows=[]; sums={}; inputs={}; window_counts={}
for num in range(1,8):
    for sg in "ABD":
        chrom=f"chr{num}{sg}"; prefix=out/chrom
        report_prefix=out/"chr1A_mask_v2" if chrom=="chr1A" else prefix
        report_path=Path(str(report_prefix)+".report.json"); verified_path=Path(str(report_prefix)+".verified.json")
        if not report_path.exists() or not verified_path.exists(): raise ValueError(f"Missing verified result: {chrom}")
        report=json.loads(report_path.read_text()); verified=json.loads(verified_path.read_text())
        if not report["passed"]: raise ValueError(f"Window did not pass: {chrom}")
        marker_quality=report["max_retained_marker_gap_bp"]<=2000000 and report["max_retained_marker_step_cm"]<=2
        for name,digest in (report["input_sha256"] | report["output_sha256"]).items():
            if sha256(Path(name))!=digest: raise ValueError(f"Changed artifact: {name}")
        for mode in ("linked","unlinked"):
            path=Path(str(prefix)+f"_{mode}.chunkcounts.out")
            if sha256(path)!=verified[mode]["matrix_sha256"]: raise ValueError("Changed CP matrix")
            m=read_matrix(path); inputs[str(path.resolve())]=sha256(path)
            for subset in (["all", "retained_spacing_pass"] if marker_quality else ["all"]):
                key=(sg,mode,subset)
                if key not in sums: sums[key]={i:{j:0. for j in FROZEN_IDS} for i in FROZEN_IDS}; window_counts[key]=0
                window_counts[key]+=1
                for i in FROZEN_IDS:
                    for j in FROZEN_IDS: sums[key][i][j]+=m[i][j]
            for rt,dt,n,mean in grouped(m,types):
                window_rows.append([chrom,mode,rt,dt,n,mean,15/31 if rt==dt else 16/31,report["counts"]["retained"],report["retained_span_cm"],report["max_retained_marker_gap_bp"],report["max_retained_marker_step_cm"],marker_quality,report["cp_floored_intervals"]])
with outputs[0].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["chromosome","mode","recipient_type","donor_type","n","mean_copy_fraction","equal_donor_reference","retained_sites","span_cm","max_marker_gap_bp","max_marker_step_cm","retained_spacing_pass","floored_intervals"]); w.writerows(window_rows)
with outputs[1].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["subgenome","mode","subset","recipient_type","donor_type","n","mean_copy_fraction","equal_donor_reference","windows"])
    for (sg,mode,subset),matrix in sorted(sums.items()):
        for rt,dt,n,mean in grouped(matrix,types): w.writerow([sg,mode,subset,rt,dt,n,mean,15/31 if rt==dt else 16/31,window_counts[(sg,mode,subset)]])
with outputs[2].open("x") as f:
    json.dump({"matrix_sha256":inputs,"limitations":"Exploratory fixed-sample raw chunk count sums across windows, not calibrated coancestry or ancestry. Marker density, genetic length and map quality differ; c not estimated. Windows are not genome-wide coverage. Retained spacing pass (<=2 Mb and <=2 cM) is a post-filter sensitivity gate; 7B fails it. Introgression-context regions require separate assessment."},f,indent=2); f.write("\n")
print("verified and summarized 21 windows, six subgenome/mode totals")
