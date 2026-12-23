#!/usr/bin/env python3
"""Preregister the fixed-sample 20-window EM and k engineering sensitivity."""
import json
from pathlib import Path
from inventory import sha256,table
from multichrom_cp_prepare import FROZEN_IDS,FROZEN_SAMPLES_SHA256

run=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom")
old=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot")
out=run/"painting/em_k_v1/preregister.json"
manifest=old/"panel/cp_train32/train32.tsv"
rows=table(manifest)
if sha256(manifest)!=FROZEN_SAMPLES_SHA256 or tuple(r["sample"] for r in rows)!=FROZEN_IDS: raise ValueError("Frozen training sample manifest mismatch")
selected=rows[:4]+rows[16:20]
if sum(r["type"]=="LR" for r in selected)!=4 or sum(r["type"]=="CL" for r in selected)!=4: raise ValueError("EM recipient strata mismatch")
inventory=table(run/"painting/multichrom_inventory_v2.tsv")
passing=[r["chromosome"] for r in inventory if r["source_and_count_gate_pass"]=="True" and r["retained_marker_spacing_le_2mb_and_2cm"]=="True"]
if len(passing)!=20 or "chr7B" in passing: raise ValueError("Unexpected spacing-passing inventory")
hashes={str(manifest.resolve()):sha256(manifest)}
for chrom in passing:
    prefix=run/"painting"/chrom
    for ext in (".phase",".ids",".rec"):
        path=Path(str(prefix)+ext); hashes[str(path.resolve())]=sha256(path)
doc={"window_order":passing,"excluded":"chr7B retained-marker spacing fails 2Mb/2cM", "em_recipient_ranges":[[1,4],[17,20]],"em_recipient_ids":[r["sample"] for r in selected],"em_recipient_types":[r["type"] for r in selected],"em_args":"-j -i 10 -in -iM -n 100 -M 0.01 -s 0 -S 20261219; all 32 training donors except self", "final_parameter_rule":"median finite final Ne/mu across 8 recipients; all eight required", "regional_sensitivity":"all 32 recipients, k=5,10,20 independently; k is expected chunks per region; default k=100", "predeclared_diagnostics":{"per_recipient_validity":"finite final Ne>0, 0<mu<0.5", "last_iteration_stability":"absolute last-two relative change <=0.10 in both Ne and mutation for every recipient", "block_adequacy":"at least 20 completed regional blocks per recipient summed within each SG, separately for each k", "c_sensitivity":"all three finite positive SG c values, coefficient of variation <=0.25; otherwise explicitly unstable/insufficient, no calibrated c accepted"},"status":"engineering sensitivity only; no K optimization or held-out labels; no production inference", "input_sha256":hashes}
with out.open("x") as f: json.dump(doc,f,indent=2); f.write("\n")
print("frozen 20 windows; EM training recipients",doc["em_recipient_ids"],"types",doc["em_recipient_types"])
