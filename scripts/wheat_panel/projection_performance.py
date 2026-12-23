#!/usr/bin/env python3
"""Audit completed batch statuses and summarize measured time and memory."""
import argparse
import csv
import json
import re
from pathlib import Path
from inventory import sha256
from projection_driver import ROOT,FIRST,classify,preflight
from projection_guard import check


def timed(path):
    text=path.read_text()
    rss=re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",text)
    if not rss or "Exit status: 0" not in text: raise ValueError(f"Missing successful measured run: {path}")
    return int(rss.group(1))


p=argparse.ArgumentParser(description=__doc__); p.add_argument("--plan-sha256",required=True); a=p.parse_args()
if sha256(ROOT/"plan.json")!=a.plan_sha256: raise ValueError("Plan hash mismatch")
_,first,blocks=preflight(); rows=[]
for i,(path,block) in enumerate([(FIRST,None)]+[(ROOT/f"batch_{n:02d}",b) for n,b in enumerate(blocks,1)]):
    if block is not None and classify(path,block)!="complete": raise ValueError("Incomplete batch")
    extract=json.loads((path/"extract_1A.status.json").read_text()); cp=json.loads((path/"batch_cp_run.status.json").read_text()); checked=json.loads((path/"extract_1A.check.json").read_text())
    if extract["exit"]!=0 or cp["exit"]!=0 or extract.get("stopped_by_space_gate") or cp.get("stopped_by_space_gate"): raise ValueError("Non-successful child stage")
    if sha256(path/"extract_1A.stdout")!=extract["log_sha256"] or sha256(path/"batch_cp_run.stdout")!=cp["log_sha256"]: raise ValueError("Changed stage log")
    expected=first if block is None else block["ids"]
    if checked["sample_count"]!=len(expected): raise ValueError("Target count mismatch")
    rows.append(["reused_128" if block is None else path.name,len(expected),checked["matched_sites"],checked["absent_sites"],checked["eligible"],extract.get("elapsed_seconds",""),timed(path/"extract_1A.stdout"),cp.get("elapsed_seconds",""),timed(path/"batch_cp_run.stdout"),sum(x.stat().st_size for x in path.iterdir() if x.is_file() and not x.is_symlink())])
out=ROOT/"batch_performance.tsv"
if out.exists() or out.is_symlink(): raise FileExistsError("Fresh output required")
check()
with out.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["batch","targets","matched_markers","absent_markers","callable_targets","extract_wall_seconds","extract_max_rss_kib","cp_wall_seconds","cp_max_rss_kib","batch_bytes"]); w.writerows(rows)
print(f"verified measured performance for {len(rows)} batches")
