#!/usr/bin/env python3
"""Compare short-chain coassignment and correction-factor sensitivity."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from inventory import sha256
from multichrom_cp_prepare import FROZEN_IDS


def load(path):
    with path.open(newline="") as f: data=list(csv.reader(f,skipinitialspace=True))
    names=[x.strip() for x in data[0][1:]]; rows=[r[0].strip() for r in data[1:]]
    m=np.array([[float(x) for x in r[1:]] for r in data[1:]])
    if names!=rows or set(names)!=set(FROZEN_IDS) or m.shape!=(32,32) or not np.isfinite(m).all() or (m<0).any() or (m>1).any() or not np.allclose(m,m.T) or not np.allclose(np.diag(m),1): raise ValueError("Invalid coassignment matrix")
    return names,m


p=argparse.ArgumentParser(description=__doc__); p.add_argument("directory",type=Path); a=p.parse_args()
output=a.directory/"sensitivity.tsv"; provenance=a.directory/"sensitivity.json"
if any(x.exists() or x.is_symlink() for x in (output,provenance)): raise FileExistsError("Fresh outputs required")
results=[]; hashes={}
for sg in "ABD":
    matrices={}; names=[]
    for c in (1,10):
        for seed in (4101,4102):
            prefix=a.directory/f"{sg}_c{c}_{seed}"; log=Path(str(prefix)+".stdout"); path=Path(str(prefix)+".coassign.tsv")
            if "FineStructure completed successfully." not in log.read_text(): raise ValueError("Chain did not complete")
            order,m=load(path); names.append(order); matrices[c,seed]=m; hashes[str(path.resolve())]=sha256(path)
    if any(n!=names[0] for n in names): raise ValueError("Sample orders differ")
    tri=np.triu_indices(32,1)
    comparisons=[("chain_c1",matrices[1,4101],matrices[1,4102]),("chain_c10",matrices[10,4101],matrices[10,4102]),("c1_vs_c10_chain_mean",(matrices[1,4101]+matrices[1,4102])/2,(matrices[10,4101]+matrices[10,4102])/2)]
    for name,x,y in comparisons:
        x=x[tri]; y=y[tri]; corr=float(np.corrcoef(x,y)[0,1]) if np.std(x)>0 and np.std(y)>0 else "NA"
        results.append([sg,name,len(x),float(np.mean(abs(x-y))),float(np.max(abs(x-y))),corr,float(np.mean((x>=.5)==(y>=.5)))])
with output.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["subgenome","comparison","pairs","mean_absolute_difference","max_absolute_difference","pearson_r","agreement_at_half"]); w.writerows(results)
with provenance.open("x") as f: json.dump({"coassignment_sha256":hashes,"c":"1 and 10 are unestimated sensitivity settings; not inferred correction factors","limits":"short chains are engineering checks, no convergence or biological cluster claim; unequal windows and 7B excluded"},f,indent=2); f.write("\n")
print("compared 12 chains and c sensitivity")
