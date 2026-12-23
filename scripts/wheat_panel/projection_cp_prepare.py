#!/usr/bin/env python3
"""Build fixed-reference 1A CP phase and map without imputing targets."""
import argparse
import bisect
import csv
import gzip
import json
from pathlib import Path
from inventory import sha256,table

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("bench",type=Path); p.add_argument("map",type=Path); p.add_argument("out",type=Path)
a=p.parse_args(); paths=[Path(str(a.out)+s) for s in (".phase",".ids",".donors",".rec",".manifest.tsv",".json")]
if any(x.exists() or x.is_symlink() for x in paths): raise FileExistsError("Fresh prefix required")
summary=json.loads((a.bench/"training_basis_v2.summary.json").read_text())
for file,h in (summary["input_sha256"] | summary["outputs_sha256"]).items():
    if sha256(Path(file))!=h: raise ValueError(f"Changed basis input: {file}")
if not summary["training_site_gate_pass"] or not summary["spacing_le_2mb_2cm"]: raise ValueError("Training markers fail gate")
samples=table(a.bench/"samples.tsv"); markers=table(a.bench/"training_basis_v2.markers.tsv"); callability={r["sample"]:r for r in table(a.bench/"training_basis_v2.callability.tsv")}
if len(samples)!=85 or len({r["sample"] for r in samples})!=85 or len(markers)!=summary["counts"]["retained"]: raise ValueError("Sample/marker count mismatch")
by_role={role:[r for r in samples if r["role"]==role] for role in ("backbone","surrogate","holdout")}
if len(by_role["backbone"])!=8 or len(by_role["surrogate"])!=8: raise ValueError("Wrong training roles")
included=by_role["backbone"]+by_role["surrogate"]+[r for r in by_role["holdout"] if callability[r["sample"]]["eligible_ge_0.5"]=="true"]
names=[r["sample"] for r in included]; donors={r["sample"] for r in by_role["backbone"]}
if len(names)!=len(set(names)) or donors & {r["sample"] for r in by_role["surrogate"]+by_role["holdout"]}: raise ValueError("Donor/recipient overlap")
keys=[(r["chrom"],r["pos"],r["id"],r["ref"],r["alt"]) for r in markers]
if len(set(keys))!=len(keys): raise ValueError("Duplicate basis marker")
expected=set(keys); seq={iid:[] for iid in names}; observed=[]; header=None
with gzip.open(a.bench/"raw.vcf.gz","rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            if header is not None: raise ValueError("Repeated VCF header")
            header=line.rstrip().split("\t")[9:]; idx={x:i for i,x in enumerate(header)}
            if len(header)!=85 or len(idx)!=85 or set(header)!={r["sample"] for r in samples}: raise ValueError("Raw sample mismatch")
        elif not line.startswith("#"):
            r=line.rstrip().split("\t"); key=tuple(r[:5])
            if key not in expected: continue
            if len(r)!=94 or r[8]!="GT": raise ValueError("Unexpected VCF row")
            observed.append(key)
            for iid in names:
                gt=r[9+idx[iid]]
                if gt not in ("0/0","1/1","0/1","1/0","./."): raise ValueError("Unexpected GT")
                seq[iid].append(gt[0] if gt in ("0/0","1/1") else "9")
if observed!=keys: raise ValueError("Training marker identity/order mismatch")
for r in by_role["backbone"]+by_role["surrogate"]:
    if "9" in seq[r["sample"]]: raise ValueError("Training donor/surrogate call missing")
anchors=[r.split() for r in a.map.read_text().splitlines() if r.strip()]; positions=[int(r[3]) for r in anchors]; cms=[float(r[2]) for r in anchors]; sites=[int(k[1]) for k in keys]
if len(anchors)<2 or any(r[0]!="chr1A" for r in anchors) or sites[0]<positions[0] or sites[-1]>positions[-1]: raise ValueError("Map mismatch")
interp=[]
for bp in sites:
    i=min(bisect.bisect_right(positions,bp)-1,len(positions)-2); interp.append(cms[i]+(cms[i+1]-cms[i])*(bp-positions[i])/(positions[i+1]-positions[i]))
with paths[0].open("x") as f:
    f.write(f"{len(names)}\n{len(sites)}\nP "+" ".join(map(str,sites))+"\n")
    for iid in names: f.write("".join(seq[iid])+"\n")
with paths[1].open("x") as f:
    for iid in names: f.write(f"{iid}\t{iid}\t1\n")
with paths[2].open("x") as f:
    for iid in names: f.write(f"{iid}\t{'D' if iid in donors else 'R'}\n")
with paths[3].open("x") as f:
    f.write("start.pos recom.rate.perbp\n")
    for i,bp in enumerate(sites): f.write(f"{bp}\t{(interp[i+1]-interp[i])/(100*(sites[i+1]-bp)) if i+1<len(sites) else 0:.12g}\n")
with paths[4].open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","role","area","scope","study","callable_fraction","included"])
    for r in samples: w.writerow([r["sample"],r["role"],r["area"],r["scope"],r["study"],callability[r["sample"]]["fraction"],str(r["sample"] in seq).lower()])
with paths[5].open("x") as f:
    json.dump({"samples_included":len(names),"donors":len(donors),"surrogates":8,"holdout_included":len(names)-16,"sites":len(sites),"outputs_sha256":{str(x.resolve()):sha256(x) for x in paths[:5]},"limitations":"Targets with missing or heterozygous GT encoded 9, not imputed; fixed training-only marker basis; holdouts previously evaluated, not independent validation."},f,indent=2); f.write("\n")
print(f"prepared {len(names)} samples, {len(sites)} sites, {len(donors)} distinct donors")
