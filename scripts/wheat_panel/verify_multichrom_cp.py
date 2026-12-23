#!/usr/bin/env python3
"""Verify CP smoke completion, frozen inputs, recipient and donor matrix."""
import argparse
import json
import math
from pathlib import Path
from inventory import sha256
from multichrom_cp_prepare import FROZEN_IDS, FROZEN_SAMPLES_SHA256

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("prefix",type=Path)
p.add_argument("--cp-prefix",type=Path,help="Existing CP prefix if inputs were independently regenerated")
a=p.parse_args()
report=json.loads(Path(str(a.prefix)+".report.json").read_text())
if not report["passed"] or tuple(report["sample_ids_ordered"])!=FROZEN_IDS or FROZEN_SAMPLES_SHA256 not in report["input_sha256"].values():
    raise ValueError("Preflight failed or fixed IDs/hash differ")
for name,digest in report["input_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError(f"Changed input: {name}")
for name,digest in report["output_sha256"].items():
    if sha256(Path(name))!=digest: raise ValueError(f"Changed prepared input: {name}")
cp_prefix=a.cp_prefix or a.prefix
if cp_prefix != a.prefix:
    for ext in (".phase", ".ids", ".rec"):
        if sha256(Path(str(cp_prefix)+ext)) != sha256(Path(str(a.prefix)+ext)):
            raise ValueError("Regenerated CP input differs")
summary={}
for mode in ("linked","unlinked"):
    prefix=Path(str(cp_prefix)+"_"+mode)
    log=Path(str(prefix)+".stdout")
    if "ChromoPainter completed successfully." not in log.read_text(): raise ValueError("CP completion missing")
    path=Path(str(prefix)+".chunkcounts.out")
    with path.open() as f:
        h=f.readline().split(); donors=h[1:]; rows={}
        if h[0]!="Recipient" or len(donors)!=32 or set(donors)!=set(FROZEN_IDS): raise ValueError("Bad donor inventory")
        for line in f:
            r=line.split()
            if len(r)!=33 or r[0] in rows or r[0] not in donors: raise ValueError("Bad recipient")
            values=[float(x) for x in r[1:]]
            if any(not math.isfinite(x) or x<0 for x in values) or values[donors.index(r[0])]!=0 or sum(values)<=0: raise ValueError("Bad or self-copy count")
            rows[r[0]]=values
        if set(rows)!=set(donors): raise ValueError("Incomplete recipients")
    summary[mode]={"recipient_count":len(rows),"donor_count":len(donors),"self_copy_all_zero":True,"matrix_sha256":sha256(path),"log_sha256":sha256(log)}
out=Path(str(a.prefix)+".verified.json")
with out.open("x") as f: json.dump(summary,f,indent=2); f.write("\n")
print(json.dumps(summary))
