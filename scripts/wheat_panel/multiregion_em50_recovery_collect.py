#!/usr/bin/env python3
"""Collect all 108 recovery and reused LR24 EM identities without c claims."""
import csv
import json
from pathlib import Path
from inventory import sha256
from multiregion_lr24_cp import space
from multiregion_lr24_em50_collect import group_gate

ROOT=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion/painting/em50_lr24_recovery_v3')
PLAN=ROOT/'dry_plan.json'
EXPECTED='b5cd2143e4045a587e2f8f6213dba684c6d0c1a00aff522b744219537dd1de4d'
WINDOWS=('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D')

def main():
    if sha256(PLAN)!=EXPECTED:raise ValueError('Recovery plan changed')
    plan=json.loads(PLAN.read_text());tasks=[]
    for t in plan['tasks']:
        p=Path(t['argv'][t['argv'].index('-o')+1]);tasks.append({'window':t['window'],'recipient':t['recipient'],'tag':t['tag'],'argv':t['argv'],'status':Path(str(p)+'.status.json'),'status_hash':None,'origin':'recovery_correct_cwd'})
    for item in plan['reused']:
        status=Path(item['status']);r=json.loads(status.read_text());origin='v2_wrong_cwd' if 'em50_lr24_expansion_v2' in str(status) else 'historical_1A_pilot'
        tasks.append({'window':'chr1A','recipient':item['recipient'],'tag':item['tag'],'argv':r['argv'],'status':status,'status_hash':item['status_sha256'],'origin':origin})
    expected={(ch,iid,tag) for ch in WINDOWS for iid in plan['recipients'] for tag in ('low','high','default')};keys={(x['window'],x['recipient'],x['tag']) for x in tasks}
    if len(tasks)!=108 or len(keys)!=108 or keys!=expected or len(plan['reused'])!=9:raise ValueError('Recovery grid mismatch')
    rows=[]
    for t in tasks:
        path=t['status'];row={'window':t['window'],'recipient':t['recipient'],'tag':t['tag'],'origin':t['origin'],'status_path':str(path),'verified':False,'stable':False,'Ne':None,'mu':None,'reason':'missing'}
        if path.is_file():
            try:
                if t['status_hash'] and sha256(path)!=t['status_hash']:raise ValueError('reused status hash changed')
                r=json.loads(path.read_text());prefix=Path(t['argv'][t['argv'].index('-o')+1])
                if r['argv']!=t['argv'] or r['recipient']!=t['recipient'] or r['tag']!=t['tag'] or r['exit']!=0 or r['space_stop'] or not r['validated']:raise ValueError('failed process or identity mismatch')
                if t['origin']=='recovery_correct_cwd' and r.get('child_cwd')!=plan['cwd']:raise ValueError('child cwd mismatch')
                for p,k in ((Path(str(prefix)+'.stdout'),'stdout_sha256'),(Path(str(prefix)+'.chunkcounts.out'),'matrix_sha256'),(Path(str(prefix)+'.EMprobs.out'),'EM_sha256')):
                    if sha256(p)!=r[k]:raise ValueError('changed output')
                row.update(verified=True,stable=bool(r.get('stable',r.get('last_step_stable',False))),Ne=r['final_Ne'],mu=r['final_mutation'],reason='valid')
            except Exception as e:row['reason']=str(e)
        rows.append(row)
    groups=[]
    for ch,iid in sorted({(x['window'],x['recipient']) for x in rows}):
        groups.append({'window':ch,'recipient':iid,**group_gate([x for x in rows if x['window']==ch and x['recipient']==iid])})
    paths=[ROOT/'completion.jobs.tsv',ROOT/'completion.groups.tsv',ROOT/'completion.json']
    if any(x.exists() or x.is_symlink() for x in paths):raise FileExistsError('Fresh output required')
    space(32*1024**2)
    for p,data in zip(paths[:2],(rows,groups)):
        with p.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
    with paths[2].open('x') as f:
        json.dump({'expected_jobs':108,'verified_jobs':sum(x['verified'] for x in rows),'expected_groups':36,'passing_groups':sum(x['pass'] for x in groups),'all_em_pass':all(x['pass'] for x in groups),'c_accepted':False,'c_reason':'All EM groups, k=5/10/20 block and subgenome c checks required; no calibration inferred.','wrong_cwd_reused_jobs':sum(x['origin']=='v2_wrong_cwd' for x in rows),'jobs_sha256':sha256(paths[0]),'groups_sha256':sha256(paths[1]),'plan_sha256':EXPECTED},f,indent=2);f.write('\n')
    print(json.dumps({'verified':sum(x['verified'] for x in rows),'passing_groups':sum(x['pass'] for x in groups),'c_accepted':False}))

if __name__=='__main__':main()
