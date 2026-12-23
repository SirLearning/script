#!/usr/bin/env python3
"""Audit all 108 frozen LR24 starts; never declare c valid without k evidence."""
import csv
import json
import math
from pathlib import Path
from inventory import sha256
from multiregion_lr24_cp import space

ROOT=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion/painting/em50_lr24_expansion_v2')
PLAN=ROOT/'dry_plan.json'
EXPECTED='e6ad0fa434c9f865855573ddf907d86a87eb2ffb80d122dbef47445552500bec'

def group_gate(rows):
    if len(rows)!=3 or {x['tag'] for x in rows}!={'low','high','default'} or any(not x.get('verified') or not x.get('stable') for x in rows):return {'pass':False,'reason':'missing_invalid_or_unstable','Ne_ratio':None,'mutation_ratio':None}
    values=[[x['Ne'],x['mu']] for x in rows]
    if any(not all(math.isfinite(y) and y>0 for y in x) for x in values):return {'pass':False,'reason':'invalid_endpoint','Ne_ratio':None,'mutation_ratio':None}
    nr=max(x[0] for x in values)/min(x[0] for x in values);mr=max(x[1] for x in values)/min(x[1] for x in values)
    return {'pass':nr<=2 and mr<=2,'reason':'pass' if nr<=2 and mr<=2 else 'cross_start_ratio','Ne_ratio':nr,'mutation_ratio':mr}

def main():
    if sha256(PLAN)!=EXPECTED:raise ValueError('Changed dry plan')
    plan=json.loads(PLAN.read_text());tasks=[]
    for x in plan['tasks']:
        prefix=Path(x['argv'][x['argv'].index('-o')+1]);tasks.append({'window':x['window'],'recipient':x['recipient'],'tag':x['tag'],'status':Path(str(prefix)+'.status.json'),'argv':x['argv'],'status_hash':None})
    for x in plan['reuse']:
        path=Path(x['status']);r=json.loads(path.read_text());tasks.append({'window':'chr1A','recipient':r['recipient'],'tag':r['tag'],'status':path,'argv':r['argv'],'status_hash':x['status_sha256']})
    keys={(x['window'],x['recipient'],x['tag']) for x in tasks}
    if len(tasks)!=108 or len(keys)!=108 or len(plan['reuse'])!=3:raise ValueError('Unexpected task grid')
    rows=[]
    for t in tasks:
        path=t['status'];row={'window':t['window'],'recipient':t['recipient'],'tag':t['tag'],'status_path':str(path),'verified':False,'stable':False,'Ne':None,'mu':None,'reason':'missing'}
        if path.is_file():
            try:
                if t['status_hash'] and sha256(path)!=t['status_hash']:raise ValueError('reused status hash changed')
                r=json.loads(path.read_text());prefix=Path(t['argv'][t['argv'].index('-o')+1])
                if r['argv']!=t['argv'] or r['recipient']!=t['recipient'] or r['tag']!=t['tag'] or r['exit']!=0 or r['space_stop'] or not r['validated']:raise ValueError('failed process or mismatched identity')
                for f,key in ((Path(str(prefix)+'.stdout'),'stdout_sha256'),(Path(str(prefix)+'.chunkcounts.out'),'matrix_sha256'),(Path(str(prefix)+'.EMprobs.out'),'EM_sha256')):
                    if sha256(f)!=r[key]:raise ValueError('changed output')
                row.update(verified=True,stable=bool(r.get('stable',r.get('last_step_stable',False))),Ne=r['final_Ne'],mu=r['final_mutation'],reason='valid')
            except Exception as e:row['reason']=str(e)
        rows.append(row)
    groups=[]
    for window,recipient in sorted({(x['window'],x['recipient']) for x in rows}):
        group=[x for x in rows if (x['window'],x['recipient'])==(window,recipient)]
        groups.append({'window':window,'recipient':recipient,**group_gate(group)})
    base=ROOT/'completion';paths=[Path(str(base)+x) for x in ('.jobs.tsv','.groups.tsv','.json')]
    if any(x.exists() or x.is_symlink() for x in paths):raise FileExistsError('Fresh completion output required')
    space(32*1024**2)
    for path,data in zip(paths[:2],(rows,groups)):
        with path.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
    with paths[2].open('x') as f:
        json.dump({'expected_jobs':108,'verified_jobs':sum(x['verified'] for x in rows),'expected_groups':36,'passing_groups':sum(x['pass'] for x in groups),'all_em_pass':all(x['pass'] for x in groups),'c_accepted':False,'c_reason':'k=5/10/20 block counts and SG c checks are separately required; never infer c from EM alone','jobs_sha256':sha256(paths[0]),'groups_sha256':sha256(paths[1]),'plan_sha256':EXPECTED},f,indent=2);f.write('\n')
    print(json.dumps({'verified_jobs':sum(x['verified'] for x in rows),'passing_groups':sum(x['pass'] for x in groups),'c_accepted':False}))

if __name__=='__main__':main()
