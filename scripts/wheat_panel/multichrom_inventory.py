#!/usr/bin/env python3
"""Collect terminal per-window evidence and timing without inventing durations."""
import argparse
import csv
import json
from pathlib import Path
from inventory import sha256

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("run",type=Path)
a=p.parse_args()
out=a.run/"painting"; rows=[]
for number in range(1,8):
    for sg in "ABD":
        chrom=f"chr{number}{sg}"; prefix=out/chrom
        report_prefix=out/"chr1A_mask_v2" if chrom=="chr1A" else prefix
        report_path=Path(str(report_prefix)+".report.json"); verify_path=Path(str(report_prefix)+".verified.json")
        if not report_path.exists() or not verify_path.exists(): raise ValueError(f"Missing terminal evidence: {chrom}")
        r=json.loads(report_path.read_text()); v=json.loads(verify_path.read_text())
        if not r["passed"]: raise ValueError(f"Failed gate: {chrom}")
        for name,digest in (r["input_sha256"] | r["output_sha256"]).items():
            if sha256(Path(name))!=digest: raise ValueError(f"Changed artifact: {name}")
        elapsed=[]
        for mode in ("linked","unlinked"):
            root=Path(str(prefix)+"_"+mode); matrix=Path(str(root)+".chunkcounts.out"); log=Path(str(root)+".stdout")
            if sha256(matrix)!=v[mode]["matrix_sha256"] or sha256(log)!=v[mode]["log_sha256"]: raise ValueError("Changed CP output")
            status=Path(str(root)+".status.json")
            if status.exists():
                st=json.loads(status.read_text())
                if st["exit"]!=0: raise ValueError("Nonzero CP exit")
                elapsed.append(st.get("elapsed_seconds","NOT_RECORDED"))
            else:
                if chrom!="chr1A": raise ValueError("Missing CP exit status")
                elapsed.append("NOT_RECORDED_DIRECT_EXIT_0")
        counts=r["counts"]; physical=r["retained_last_bp"]-r["retained_first_bp"]
        marker_quality=r["max_retained_marker_gap_bp"]<=2000000 and r["max_retained_marker_step_cm"]<=2
        rows.append([chrom,counts["raw_records"],counts["incomplete"],counts["complete_heterozygous"],counts["complete_homozygous_monomorphic"],counts["retained"],r["retained_first_bp"],r["retained_last_bp"],r["retained_span_cm"],counts["retained"]/(physical/1e6) if physical else "",r["max_retained_marker_gap_bp"],r["max_retained_marker_step_cm"],r["cp_floored_intervals"],r["cp_floor_added_cm"],r["passed"],marker_quality,*elapsed])
path=out/"multichrom_inventory_v2.tsv"
with path.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["chromosome","raw","incomplete","heterozygous","monomorphic","retained","first_bp","last_bp","retained_cm","retained_per_mb_of_observed_span","max_gap_bp","max_step_cm","floored_intervals","floor_added_cm","source_and_count_gate_pass","retained_marker_spacing_le_2mb_and_2cm","linked_seconds","unlinked_seconds"]); w.writerows(rows)
print(f"verified terminal evidence for {len(rows)} windows")
