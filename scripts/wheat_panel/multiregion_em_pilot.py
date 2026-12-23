#!/usr/bin/env python3
"""Run one predeclared donor-recipient with three EM starts per basis."""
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

SETUP=PAINT/'chr1A_em_donor_only_plan.json'
SETUP_HASH='6d0e39ce4804ec138029ca47e1d54d297bf44c7ca2c5b711a97ba1782142cad0'

def main():
    if sha256(SETUP)!=SETUP_HASH or sha256(PLAN)!=PLAN_HASH: raise ValueError('Changed frozen plan')
    setup=json.loads(SETUP.read_text()); freeze=json.loads(PLAN.read_text())
    if sha256(CP)!=setup['CP_sha256']: raise ValueError('CP executable changed')
    env=os.environ.copy(); env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for basis in ('cl12','joint12_12','study6_6'):
        plan=setup['bases'][basis]; donors=plan['donors']; recipient=plan['recipients'][0]
        if donors!=freeze['bases'][basis] or plan['recipients']!=freeze['em_recipients'][basis] or len(set(plan['recipients']))!=len(plan['recipients']): raise ValueError('Invalid training-only membership')
        for suffix,h in (('phase',plan['phase_sha256']),('ids',plan['ids_sha256'])):
            if sha256(PAINT/f'chr1A_{basis}_em_donors.{suffix}')!=h: raise ValueError('EM donor input changed')
        starts=[]
        for job in [x for x in plan['jobs'] if x['recipient']==recipient]:
            argv=job['argv']; i=job['recipient_1based']; n=len(donors)-1
            if donors[i-1]!=recipient or job['eligible_donor_haplotypes']!=n or '-f' in argv or argv[argv.index('-a')+1:argv.index('-a')+3]!=[str(i),str(i)] or float(argv[argv.index('-n')+1])!=job['initial_Ne']: raise ValueError('Wrong EM donor configuration')
            prefix=Path(argv[argv.index('-o')+1]); log=Path(str(prefix)+'.stdout'); status=Path(str(prefix)+'.status.json')
            if list(PAINT.glob(prefix.name+'*')): raise FileExistsError('Existing pilot output')
            space(256*1024**2); now=time.monotonic(); reason=None
            with log.open('x') as out:
                proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=out,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
                try:
                    limits=Path(f'/proc/{proc.pid}/limits').read_text(); address=next((x for x in limits.splitlines() if x.startswith('Max address space')),'unavailable')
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
            rec={'basis':basis,'recipient':recipient,'tag':job['tag'],'argv':argv,'exit':code,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'address_space_limit':address,'stdout_sha256':sha256(log),'expected_nonself_haplotypes':n}
            try:
                if reason or code: raise ValueError('Process failed or stopped')
                text=log.read_text(); pattern=rf'Using individuals \[{i} - {i}\] as recipients'
                if not re.search(pattern,text) or f'num donor pops = {len(donors)}' not in text or 'Will condition each individual on every other individual' not in text: raise ValueError('Unexpected CP recipient/donor log')
                match=re.search(r'N_e value\s*=\s*([0-9.eE+-]+)',text)
                if not match or not math.isclose(float(match.group(1)),job['initial_Ne'],rel_tol=1e-6,abs_tol=1e-5): raise ValueError('Starting Ne mismatch')
                matrix=Path(str(prefix)+'.chunkcounts.out'); lines=matrix.read_text().splitlines(); head=lines[0].split(); row=lines[1].split() if len(lines)==2 else []
                if head!=['Recipient']+donors or len(row)!=len(donors)+1 or row[0]!=recipient or float(row[i])!=0: raise ValueError('Recipient/self-copy matrix mismatch')
                values=[float(x) for x in row[1:]]
                if any(not math.isfinite(x) or x<0 for x in values): raise ValueError('Invalid chunk values')
                row_sum=sum(values); nsites=json.loads((PAINT/f'chr1A_{basis}.cp_input.json').read_text())['sites']
                if row_sum<=1.05 or row_sum>=.95*nsites: raise ValueError('Saturated chunk row')
                em=Path(str(prefix)+'.EMprobs.out'); elines=em.read_text().splitlines()
                if len(elines)!=12 or elines[0]!='EMPAR for '+recipient: raise ValueError('EM iteration or recipient mismatch')
                parsed=[[float(x) for x in line.split()] for line in elines[1:]]
                if any(len(x)!=4 or not all(math.isfinite(y) for y in x) for x in parsed): raise ValueError('Nonfinite EM')
                prev,final=parsed[-2],parsed[-1]
                if final[2]<=0 or not 0<final[3]<.5: raise ValueError('Invalid final parameters')
                stable=all(abs(final[k]-prev[k])/abs(prev[k])<=.10 for k in (2,3) if prev[k]!=0) and all(prev[k]!=0 for k in (2,3))
                rec.update({'validated':True,'self_copy':0,'row_sum':row_sum,'final_Ne':final[2],'final_mutation':final[3],'last_step_stable':stable,'matrix_sha256':sha256(matrix),'EMprobs_sha256':sha256(em)})
                starts.append((final[2],final[3],stable))
            except Exception as e: rec.update({'validated':False,'error':str(e)})
            with status.open('x') as f: json.dump(rec,f,indent=2,allow_nan=False);f.write('\n')
            print(json.dumps({k:rec.get(k) for k in ('basis','recipient','tag','exit','validated','last_step_stable','error')}),flush=True)
            if not rec['validated'] or not rec['last_step_stable']: raise SystemExit(2)
        if len(starts)!=3 or any(max(x[k] for x in starts)/min(x[k] for x in starts)>2 for k in (0,1)):
            print(json.dumps({'basis':basis,'error':'multistart parameter stability gate failed'}),flush=True);raise SystemExit(2)

if __name__=='__main__':main()
