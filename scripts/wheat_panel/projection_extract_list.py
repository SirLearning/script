#!/usr/bin/env python3
"""Create a frozen PLINK extraction list for training-selected marker IDs."""
import argparse
import json
from pathlib import Path
from inventory import sha256, table

p=argparse.ArgumentParser(description=__doc__); p.add_argument("bench",type=Path); a=p.parse_args()
summary=json.loads((a.bench/"training_basis_v2.summary.json").read_text())
if not summary["training_site_gate_pass"] or not summary["spacing_le_2mb_2cm"]: raise ValueError("Training basis gate failed")
for name,digest in (summary["input_sha256"] | summary["outputs_sha256"]).items():
    if sha256(Path(name))!=digest: raise ValueError("Changed frozen basis source")
markers=table(a.bench/"training_basis_v2.markers.tsv")
ids=[r["id"] for r in markers]
if len(ids)!=summary["counts"]["retained"] or len(ids)!=len(set(ids)) or any(x in ("", ".") for x in ids): raise ValueError("Duplicate or missing PLINK marker IDs")
out=a.bench/"training_basis_v2.extract.txt"; provenance=a.bench/"training_basis_v2.extract.json"
if any(x.exists() or x.is_symlink() for x in (out,provenance)): raise FileExistsError("Fresh output required")
with out.open("x") as f:
    for iid in ids: f.write(iid+"\n")
with provenance.open("x") as f:
    json.dump({"marker_count":len(ids),"extract_sha256":sha256(out),"allele_table_sha256":sha256(a.bench/"training_basis_v2.markers.tsv"),"requirements":"Use PLINK --extract on source PGEN to avoid all-site target export; after export join exact chr,pos,ID,REF,ALT in frozen order and report absent/ambiguous variants; no flips without audit."},f,indent=2); f.write("\n")
print(f"wrote {len(ids)} unique frozen marker IDs")
