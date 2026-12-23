#!/usr/bin/env python3
"""Freeze one-recipient LR24 directional EM configurations without execution."""
import json
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_lr24_cp import CP, space

def main():
    if sha256(PLAN)!=PLAN_HASH: raise ValueError('Changed freeze')
    freeze=json.loads(PLAN.read_text()); donors=freeze['bases']['lr24']; recipients=freeze['em_recipients']['lr24']
    if len(donors)!=24 or len(set(donors))!=24 or len(recipients)!=6 or len(set(recipients))!=6 or set(donors)&set(recipients): raise ValueError('Unexpected LR training membership')
    prep_path=PAINT/'chr1A_lr24.cp_input.json'; prep=json.loads(prep_path.read_text())
    for p,h in (prep['input_sha256']|prep['output_sha256']).items():
        if sha256(Path(p))!=h: raise ValueError('Changed input '+p)
    present={line.split()[0] for line in (PAINT/'chr1A_lr24.ids').read_text().splitlines()}
    if not set(donors+recipients)<=present: raise ValueError('EM individual not in phase')
    plan=PAINT/'chr1A_lr24_directional_em_plan.json'; configs=[PAINT/f'chr1A_lr24_em_{i:02d}.donors' for i in range(1,7)]
    if any(x.exists() or x.is_symlink() for x in [plan,*configs]): raise FileExistsError('Fresh output required')
    space(32*1024**2); jobs=[]
    for i,(recipient,config) in enumerate(zip(recipients,configs),1):
        with config.open('x') as f:
            for iid in donors: f.write(f'{iid}\tD\n')
            f.write(f'{recipient}\tR\n')
        for tag,start in (('low',10.0),('high',100000.0),('default',400000/len(donors))):
            prefix=PAINT/f'chr1A_lr24_directional_em_{i:02d}_{tag}'
            argv=[str(CP),'cp','-j','-f',str(config),'-i','10','-in','-iM','-n',str(start),'-M','0.01','-s','0','-S','20261219','-g',str(PAINT/'chr1A_lr24.phase'),'-t',str(PAINT/'chr1A_lr24.ids'),'-r',str(PAINT/'chr1A_lr24.rec'),'-o',str(prefix)]
            jobs.append({'recipient':recipient,'config_sha256':sha256(config),'eligible_donor_haplotypes':len(donors),'tag':tag,'initial_Ne':start,'argv':argv})
    with plan.open('x') as f:
        json.dump({'donors':donors,'recipients':recipients,'jobs':jobs,'prep_sha256':sha256(prep_path),'CP_sha256':sha256(CP),'status':'prepared only; NO EM EXECUTED','limits':'Directional -f mode, one surrogate recipient and 24 disjoint LR donors per config. All unlisted individuals excluded; verify actual log and expected row before trusting execution.'},f,indent=2); f.write('\n')
    print(json.dumps({'recipients':len(recipients),'jobs':len(jobs),'default_Ne':400000/len(donors),'sha256':sha256(plan)}))

if __name__=='__main__': main()
