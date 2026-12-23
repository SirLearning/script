#!/usr/bin/env python3
"""Run exactly the first frozen LR24 directional EM low-start pilot."""
import argparse
import json
import math
import os
import re
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_lr24_cp import CP, limit, space

SETUP=PAINT/'chr1A_lr24_directional_v2_plan.json'
SETUP_HASH='006e9ce82a1203b323ddeefa0678fb2c318618435013271c4c04d9d1a9607b4d'

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--job-index',required=True,type=int);index=parser.parse_args().job_index
    if index<1 or index>=18: raise ValueError('Job index must be 1 through 17')
    if sha256(SETUP)!=SETUP_HASH or sha256(PLAN)!=PLAN_HASH: raise ValueError('Changed plan')
    plan=json.loads(SETUP.read_text()); freeze=json.loads(PLAN.read_text()); oldpath=PAINT/'chr1A_lr24_directional_em_plan.json'
    if sha256(oldpath)!=plan['previous_plan_sha256']: raise ValueError('Changed prior plan')
    old=json.loads(oldpath.read_text()); replay=json.loads((PAINT/'chr1A_lr24_fixed_replay_v2.status.json').read_text())
    if not replay['validated'] or replay['exit']!=0: raise ValueError('Fixed replay has not passed')
    if sha256(CP)!=plan['CP_sha256'] or old['donors']!=freeze['bases']['lr24'] or old['recipients']!=freeze['em_recipients']['lr24']: raise ValueError('Changed identities')
    prep=PAINT/'chr1A_lr24.cp_input.json'
    if sha256(prep)!=old['prep_sha256']: raise ValueError('Changed prepared input')
    prepared=json.loads(prep.read_text())
    for path,h in (prepared['input_sha256']|prepared['output_sha256']).items():
        if sha256(Path(path))!=h: raise ValueError('Changed CP input')
    for previous in plan['jobs'][:index]:
        pp=Path(previous['argv'][previous['argv'].index('-o')+1]); sp=Path(str(pp)+'.status.json')
        if not sp.is_file(): raise ValueError('Prior ordered EM job missing')
        z=json.loads(sp.read_text())
        if not z.get('validated') or not z.get('last_step_stable') or z.get('exit')!=0 or z.get('space_stop'): raise ValueError('Prior EM gate failed')
        if sha256(Path(str(pp)+'.stdout'))!=z['stdout_sha256'] or sha256(Path(str(pp)+'.chunkcounts.out'))!=z['matrix_sha256'] or sha256(Path(str(pp)+'.EMprobs.out'))!=z['EMprobs_sha256']: raise ValueError('Prior EM outputs changed')
    if index%3==0:
        prior=plan['jobs'][index-3:index]
        vals=[json.loads(Path(str(Path(x['argv'][x['argv'].index('-o')+1]))+'.status.json').read_text()) for x in prior]
        if any(max(z[k] for z in vals)/min(z[k] for z in vals)>2 for k in ('final_Ne','final_mutation')): raise ValueError('Prior multistart gate failed')
    job=plan['jobs'][index];argv=job['argv'];recip=job['recipient']; donors=old['donors']
    if recip!=old['recipients'][index//3] or job['tag'] not in ('low','high','default') or len(donors)!=24 or recip in donors or job['eligible_donor_haplotypes']!=24 or '-a' in argv or '-f' not in argv: raise ValueError('Invalid directional EM')
    fi=argv.index('-f')
    if argv[fi+2:fi+4]!=['0','0']: raise ValueError('Explicit donor range missing')
    config=Path(argv[fi+1])
    labels=[x.split() for x in config.read_text().splitlines()]
    if sha256(config)!=job['config_sha256'] or labels!=[[x,'D'] for x in donors]+[[recip,'R']]: raise ValueError('Donor/recipient config changed')
    prefix=Path(argv[argv.index('-o')+1]); log=Path(str(prefix)+'.stdout'); status=Path(str(prefix)+'.status.json')
    if list(PAINT.glob(prefix.name+'*')): raise FileExistsError('Existing pilot prefix')
    space(256*1024**2);env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1');now=time.monotonic();reason=None
    with log.open('x') as out:
        proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=out,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
        try:
            limits=Path(f'/proc/{proc.pid}/limits').read_text();address=next((x for x in limits.splitlines() if x.startswith('Max address space')),'unavailable')
            while True:
                try: code=proc.wait(timeout=.5);break
                except subprocess.TimeoutExpired:
                    try: space(0)
                    except OSError as e:
                        reason=str(e)
                        try: os.killpg(proc.pid,signal.SIGTERM)
                        except ProcessLookupError: pass
                        code=proc.wait();break
        except BaseException:
            try: os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError: pass
            proc.wait();raise
    record={'recipient':recip,'tag':job['tag'],'argv':argv,'exit':code,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'address_space_limit':address,'stdout_sha256':sha256(log),'eligible_donor_haplotypes':24}
    try:
        if code or reason: raise ValueError('Process failed or storage stop')
        text=log.read_text()
        if 'num donor pops = 24' not in text or 'Using individuals [1 - 1] as recipients' not in text or not re.search(r'N_e value\s*=\s*'+re.escape(f"{job['initial_Ne']:.6f}"),text): raise ValueError('Unexpected CP log')
        matrix=Path(str(prefix)+'.chunkcounts.out');lines=matrix.read_text().splitlines();head=lines[0].split();row=lines[1].split() if len(lines)==2 else []
        if head!=['Recipient']+donors or len(row)!=25 or row[0]!=recip: raise ValueError('Invalid CP recipient matrix')
        values=[float(x) for x in row[1:]];total=sum(values)
        if not all(math.isfinite(x) and x>=0 for x in values) or total<=1.05 or total>=.95*prepared['sites']: raise ValueError('Invalid/saturated row')
        em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
        if len(lines)!=12 or lines[0]!='EMPAR for '+recip: raise ValueError('EM recipient/iteration mismatch')
        data=[[float(x) for x in y.split()] for y in lines[1:]]
        if any(len(x)!=4 or not all(math.isfinite(y) for y in x) for x in data): raise ValueError('Invalid EM values')
        prev,end=data[-2],data[-1]
        if end[2]<=0 or not 0<end[3]<.5 or prev[2]==0 or prev[3]==0: raise ValueError('Invalid EM parameters')
        changes=[abs(end[k]-prev[k])/abs(prev[k]) for k in (2,3)]
        record.update({'validated':True,'row_sum':total,'self_excluded':'donor IDs and sole recipient are disjoint','final_Ne':end[2],'final_mutation':end[3],'last_relative_changes':changes,'last_step_stable':max(changes)<=.10,'matrix_sha256':sha256(matrix),'EMprobs_sha256':sha256(em)})
    except Exception as e: record.update({'validated':False,'error':str(e)})
    with status.open('x') as f:json.dump(record,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:record.get(k) for k in ('recipient','exit','validated','last_relative_changes','last_step_stable','error')}))
    if not record['validated'] or not record.get('last_step_stable'): raise SystemExit(2)

if __name__=='__main__':main()


