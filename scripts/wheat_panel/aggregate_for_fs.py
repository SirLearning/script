#!/usr/bin/env python3
"""Sum spacing-passing fixed-sample linked CP counts for engineering FS."""
import argparse
import json
import math
from pathlib import Path
from inventory import sha256, table
from multichrom_cp_prepare import FROZEN_IDS

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("painting",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
inventory=table(a.painting/"multichrom_inventory_v2.tsv")
if len(inventory)!=21 or len({r["chromosome"] for r in inventory})!=21: raise ValueError("Invalid inventory")
for sg in "ABD":
    target=a.output/f"{sg}.chunkcounts.out"; meta=a.output/f"{sg}.inputs.json"
    if any(x.exists() or x.is_symlink() for x in (target,meta)): raise FileExistsError("Fresh output required")
    total={i:{j:0.0 for j in FROZEN_IDS} for i in FROZEN_IDS}; used=[]; excluded=[]; hashes={}
    for r in inventory:
        chrom=r["chromosome"]
        if not chrom.endswith(sg): continue
        if r["source_and_count_gate_pass"]!="True" or r["retained_marker_spacing_le_2mb_and_2cm"]!="True": excluded.append(chrom); continue
        prefix=a.painting/chrom; verify=a.painting/("chr1A_mask_v2.verified.json" if chrom=="chr1A" else chrom+".verified.json")
        verified=json.loads(verify.read_text()); path=Path(str(prefix)+"_linked.chunkcounts.out")
        if sha256(path)!=verified["linked"]["matrix_sha256"]: raise ValueError("Input hash changed")
        hashes[str(path.resolve())]=sha256(path); used.append(chrom)
        with path.open() as f:
            h=f.readline().split(); cols=h[1:]; seen=set()
            if h[0]!="Recipient" or len(cols)!=32 or set(cols)!=set(FROZEN_IDS): raise ValueError("Invalid donor inventory")
            for line in f:
                r2=line.split()
                if len(r2)!=33 or r2[0] not in FROZEN_IDS or r2[0] in seen: raise ValueError("Invalid recipient")
                seen.add(r2[0]); vals=[float(x) for x in r2[1:]]
                if any(not math.isfinite(x) or x<0 for x in vals) or vals[cols.index(r2[0])]!=0: raise ValueError("Invalid counts")
                for col,val in zip(cols,vals): total[r2[0]][col]+=val
            if seen!=set(FROZEN_IDS): raise ValueError("Incomplete recipients")
    if not used: raise ValueError("No passing windows")
    with target.open("x") as f:
        f.write("Recipient " + " ".join(FROZEN_IDS)+"\n")
        for iid in FROZEN_IDS: f.write(iid+" "+" ".join(f"{total[iid][j]:.9f}" for j in FROZEN_IDS)+"\n")
    with meta.open("x") as f:
        json.dump({"used":used,"excluded":excluded,"input_sha256":hashes,"output_sha256":sha256(target),"limitations":"Uncalibrated sum of linked chunk counts from selected windows; 7B excluded by retained-spacing gate; no genome-wide or ancestry interpretation."},f,indent=2); f.write("\n")
    print(sg,"used",used,"excluded",excluded)
