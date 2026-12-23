#!/usr/bin/env python3
"""Freeze heldout leave-one-surrogate sensitivity without reading labels."""
import argparse
import csv
import json
import math
import numpy as np
from scipy.optimize import nnls
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_pilot_freeze import REGIONS
from multiregion_lr24_cp import space

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1B','chr1D','chr3A','chr3B','chr3D'));ch=p.parse_args().chrom
    if sha256(PLAN)!=PLAN_HASH: raise ValueError('Freeze changed')
    freeze=json.loads(PLAN.read_text()); info=PAINT/f'{ch}_lr24_fit.json'; infoj=json.loads(info.read_text())
    blind=PAINT/f'{ch}_lr24_fit.blind.tsv'; cp=PAINT/f'{ch}_lr24_fixed.chunkcounts.out'; status=PAINT/f'{ch}_lr24_fixed.status.json'
    for path,h in infoj['input_sha256'].items():
        from pathlib import Path
        if sha256(Path(path))!=h: raise ValueError('Fit source changed')
    if sha256(blind)!=infoj['blind_output_sha256']: raise ValueError('Blind fit changed')
    donor=freeze['bases']['lr24']; meta=freeze['reference_metadata']; groups={a:sorted(i for i,m in meta.items() if m['role']=='LR_surrogate' and m['area']==a) for a in REGIONS}
    profiles={}
    with cp.open() as f:
        if f.readline().split()!=['Recipient']+donor: raise ValueError('Wrong donors')
        for line in f:
            r=line.split(); x=np.array([float(y) for y in r[1:]])
            if len(x)!=24 or r[0] in profiles or not np.isfinite(x).all() or np.any(x<0) or x.sum()<=0: raise ValueError('Invalid CP')
            profiles[r[0]]=x/x.sum()
    with blind.open() as f: fitted={r['sample']:r for r in csv.DictReader(f,delimiter='\t')}
    rows=[]
    for iid in freeze['blind_holdout_ids']:
        if iid not in fitted or iid not in profiles:
            rows.append({'sample':iid,'status':'missing_or_low_callability','valid_loo':0,**{f'{a}_{s}':'' for a in REGIONS for s in ('min','max')}});continue
        if fitted[iid]['status']!='scored':
            rows.append({'sample':iid,'status':fitted[iid]['status'],'valid_loo':0,**{f'{a}_{s}':'' for a in REGIONS for s in ('min','max')}});continue
        solutions=[]
        for group in groups.values():
            for omit in group:
                mat=np.column_stack([np.mean([profiles[x] for x in groups[a] if x!=omit],axis=0) for a in REGIONS])
                if np.linalg.matrix_rank(mat)!=6 or not math.isfinite(np.linalg.cond(mat)): continue
                try: x,_=nnls(mat,profiles[iid])
                except RuntimeError: continue
                if np.isfinite(x).all() and x.sum()>0: solutions.append(x/x.sum())
        row={'sample':iid,'status':'complete' if len(solutions)==22 else 'incomplete_loo','valid_loo':len(solutions)}
        for i,a in enumerate(REGIONS):
            row[f'{a}_min']=min((x[i] for x in solutions),default='');row[f'{a}_max']=max((x[i] for x in solutions),default='')
        rows.append(row)
    out=PAINT/f'{ch}_lr24_sensitivity.blind.tsv'; report=PAINT/f'{ch}_lr24_sensitivity.json'
    if out.exists() or report.exists():raise FileExistsError('Fresh output required')
    space(32*1024**2)
    with out.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    with report.open('x') as f:
        json.dump({'case_count':len(rows),'complete':sum(r['status']=='complete' for r in rows),'input_sha256':{str(x):sha256(x) for x in (PLAN,info,blind,cp,status)},'output_sha256':sha256(out),'limits':'Leave-one-surrogate ranges are sensitivity, not confidence or a calibrated OOD test; no case labels were read.'},f,indent=2);f.write('\n')
    print(json.dumps({'case_count':len(rows),'complete':sum(r['status']=='complete' for r in rows)}))

if __name__=='__main__':main()

