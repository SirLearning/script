#!/usr/bin/env python3
"""Fit fixed 1A LR regional profiles without reading heldout labels."""
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_pilot_freeze import REGIONS
from multiregion_lr24_cp import space

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1B','chr1D','chr3A','chr3B','chr3D'));ch=p.parse_args().chrom
    if sha256(PLAN)!=PLAN_HASH: raise ValueError('Freeze changed')
    freeze=json.loads(PLAN.read_text()); status_path=PAINT/f'{ch}_lr24_fixed.status.json'; status=json.loads(status_path.read_text())
    if not status['validated'] or status['exit']!=0 or status['space_stop'] or status['saturated_recipient_ids']: raise ValueError('CP not valid or saturated')
    for path,h in status['output_sha256'].items():
        if sha256(Path(path))!=h: raise ValueError('Changed CP output')
    cp=PAINT/f'{ch}_lr24_fixed.chunkcounts.out'; donors=freeze['bases']['lr24']; meta=freeze['reference_metadata']
    if status['donors']!=donors: raise ValueError('Frozen donor order mismatch')
    profiles={}
    with cp.open() as f:
        if f.readline().split()!=['Recipient']+donors: raise ValueError('Donor columns mismatch')
        for line in f:
            fields=line.split()
            if len(fields)!=25 or fields[0] in profiles or fields[0] in donors: raise ValueError('Invalid recipient')
            vector=np.array([float(x) for x in fields[1:]])
            if not np.isfinite(vector).all() or np.any(vector<0) or vector.sum()<=0: raise ValueError('Invalid CP profile')
            profiles[fields[0]]=vector/vector.sum()
    if len(profiles)!=status['recipient_count']: raise ValueError('Missing recipient')
    groups={area:sorted(i for i,m in meta.items() if m['role']=='LR_surrogate' and m['area']==area) for area in REGIONS}
    if any(not v or any(i not in profiles for i in v) for v in groups.values()): raise ValueError('Missing surrogate region/profile')
    def design(omit=None):
        cols=[]
        for area in REGIONS:
            keep=[i for i in groups[area] if i!=omit]
            if not keep: raise ValueError('Missing leave-one-out region')
            cols.append(np.mean([profiles[i] for i in keep],axis=0))
        return np.column_stack(cols)
    A=design(); rank=int(np.linalg.matrix_rank(A)); cond=float(np.linalg.cond(A))
    if rank!=len(REGIONS) or not math.isfinite(cond): raise ValueError('Reference rank/condition gate failed')
    result=[]
    for iid,y in profiles.items():
        surrogate=any(iid in values for values in groups.values())
        mat=design(iid) if surrogate else A
        if np.linalg.matrix_rank(mat)!=len(REGIONS) or not np.isfinite(np.linalg.cond(mat)):
            result.append({'sample':iid,'status':'loo_rank_fail','residual_l2':'',**{x:'' for x in REGIONS}}); continue
        try: x,res=nnls(mat,y)
        except RuntimeError:
            result.append({'sample':iid,'status':'nnls_failure','residual_l2':'',**{x:'' for x in REGIONS}});continue
        if not np.isfinite(x).all() or not math.isfinite(res) or x.sum()<=0:
            result.append({'sample':iid,'status':'zero_or_invalid_fit','residual_l2':'',**{x:'' for x in REGIONS}}); continue
        w=x/x.sum(); result.append({'sample':iid,'status':'scored','residual_l2':res,**{area:float(w[i]) for i,area in enumerate(REGIONS)}})
    paths=[PAINT/f'{ch}_lr24_fit.blind.tsv',PAINT/f'{ch}_lr24_fit.json']
    if any(x.exists() or x.is_symlink() for x in paths): raise FileExistsError('Fresh fit outputs required')
    space(32*1024**2)
    with paths[0].open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['sample','status','residual_l2',*REGIONS],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(result)
    with paths[1].open('x') as f:
        json.dump({'rank':rank,'condition':cond,'reference_counts':{k:len(v) for k,v in groups.items()},'recipients':len(result),'scored':sum(x['status']=='scored' for x in result),'surrogate_leave_one_out':True,'input_sha256':{str(x):sha256(x) for x in (PLAN,status_path,cp)},'blind_output_sha256':sha256(paths[0]),'limits':'Training surrogates only; targets have no class/region/study labels read. Relative weights are not ancestry, residual is uncalibrated and prior cases are not pristine validation.'},f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'rank':rank,'condition':cond,'reference_counts':{k:len(v) for k,v in groups.items()},'scored':sum(x['status']=='scored' for x in result),'recipients':len(result)}))

if __name__=='__main__':main()

