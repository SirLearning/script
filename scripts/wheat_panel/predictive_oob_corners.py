#!/usr/bin/env python3
"""Compare real OOB fixed CP corners to independently vectorized forward HMM."""
import csv
import json
import math
import os
import signal
import subprocess
import time
from pathlib import Path
import numpy as np
from inventory import sha256
from cp_likelihood_toy import RUN,space,FLOOR,DONORS,OBS,MISSING,POSITIONS,exhaustive
from multiregion_lr24_cp import CP,limit

ROOT=RUN/'cp/predictive_v1';PLAN=ROOT/'oob_corner_plan.json';HASH='10a24e82d1273b1edcba3be5ac30d6337b6ec4851676609dbab91a04bf235ace';OUT=ROOT/'oob_corners_v1'

def forward(donors,target,positions,rates,ne,mu):
    n=len(donors);matrix=np.array([list(x) for x in donors]);pi=np.full(n,1/n);total=0.0
    for k,base in enumerate(target):
        if k:
            q=-math.expm1(-ne*(positions[k]-positions[k-1])*max(rates[k-1],FLOOR));pi=(1-q)*pi+q/n
        if base!='9':pi=pi*np.where(matrix[:,k]==base,1-mu,mu)
        s=float(pi.sum())
        if not math.isfinite(s) or s<=0:raise ValueError('Invalid vectorized likelihood')
        total+=math.log(s);pi=pi/s
    return total

def main():
    if sha256(PLAN)!=HASH:raise ValueError('Changed OOB plan')
    plan=json.loads(PLAN.read_text())
    for target in (OBS,MISSING):
        for rates in ((1e-5,1e-5,1e-5),(0.,1e-5,1e-5)):
            if abs(forward(DONORS,target,POSITIONS,rates,100,.01)-exhaustive(target,rates))>1e-10:raise ValueError('Independent toy mismatch')
    if OUT.exists() or OUT.is_symlink():raise FileExistsError('Fresh corner output required')
    space();OUT.mkdir();results=[];env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for ch in plan['windows']:
        root=ROOT/f'oob_{ch}';summary=root/'summary.json';info=json.loads(summary.read_text())
        if not info['gate_pass']:raise ValueError('OOB mask gate failed')
        for p,h in (info['input_sha256']|info['output_sha256']).items():
            if sha256(Path(p))!=h:raise ValueError('Changed basis input')
        phase=root/'donors.phase';ids=root/'donors.ids';rec=root/'donors.rec';samples=[x.split()[0] for x in ids.read_text().splitlines()]
        if samples!=plan['donors_ordered'] or len(set(samples))!=24:raise ValueError('Wrong OOB donor order')
        with phase.open() as f:
            n=int(f.readline());sites=int(f.readline());pos=list(map(int,f.readline().split()[1:]));seq=[line.strip() for line in f]
        lines=rec.read_text().splitlines();rates=[float(x.split()[1]) for x in lines[1:]]
        if n!=24 or len(seq)!=24 or any(len(x)!=sites for x in seq) or len(pos)!=sites or len(rates)!=sites:raise ValueError('Malformed OOB input')
        recipient=plan['recipient'];idx=samples.index(recipient);target=seq[idx];donors=[x for i,x in enumerate(seq) if i!=idx];called=sum(x in '01' for x in target)
        if called!=sites or len(donors)!=23:raise ValueError('Unexpected OOB completeness')
        for corner in plan['corners']:
            ne=corner['Ne'];mu=corner['mu'];prefix=OUT/f'{ch}_n{ne}_m{str(mu).replace(".","p")}';log=Path(str(prefix)+'.stdout');status=Path(str(prefix)+'.status.json')
            if list(OUT.glob(prefix.name+'*')):raise FileExistsError('Existing corner prefix')
            argv=[str(CP),'cp','-j','-a',str(idx+1),str(idx+1),'-i','0','-n',str(ne),'-M',str(mu),'-s','0','-S','20261219','-g',str(phase),'-t',str(ids),'-r',str(rec),'-o',str(prefix)]
            space(256*1024**2);now=time.monotonic();reason=None
            with log.open('x') as f:
                proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=f,stderr=subprocess.STDOUT,cwd=str(RUN),env=env,preexec_fn=limit,start_new_session=True)
                try:
                    cwd=os.readlink(f'/proc/{proc.pid}/cwd')
                    if cwd!=str(RUN):raise ValueError('Child cwd mismatch')
                    while True:
                        try:proc.wait(timeout=.5)
                        except subprocess.TimeoutExpired:pass
                        try:space(0)
                        except OSError as e:
                            reason=str(e)
                            try:os.killpg(proc.pid,signal.SIGTERM)
                            except ProcessLookupError:pass
                            proc.wait();break
                        if proc.returncode is not None:break
                except BaseException:
                    try:os.killpg(proc.pid,signal.SIGTERM)
                    except ProcessLookupError:pass
                    proc.wait();raise
            row={'window':ch,'recipient':recipient,'Ne':ne,'mu':mu,'eligible_donors':23,'observed_calls':called,'argv':argv,'exit':proc.returncode,'space_stop':reason,'child_cwd':cwd,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log)}
            try:
                if proc.returncode or reason:raise ValueError('CP or storage failure')
                em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
                if len(lines)!=2 or lines[0]!='EMPAR for '+recipient:raise ValueError('Invalid likelihood rows')
                fields=lines[1].split()
                if len(fields)!=4 or fields[0]!='0' or float(fields[2])!=ne or not math.isclose(float(fields[3]),mu,abs_tol=1e-10):raise ValueError('Wrong fixed parameter row')
                official=float(fields[1]);vector=forward(donors,target,pos,rates,ne,mu);diff=abs(official-vector)
                if not all(math.isfinite(x) for x in (official,vector)) or diff>1e-6 or diff/called>1e-8:raise ValueError('Official/vector mismatch')
                matrix=Path(str(prefix)+'.chunkcounts.out');z=matrix.read_text().splitlines();header=z[0].split();rr=z[1].split() if len(z)==2 else []
                if header!=['Recipient']+samples or len(rr)!=25 or rr[0]!=recipient or float(rr[idx+1])!=0:raise ValueError('OOB self-copy mismatch')
                row.update({'validated':True,'official_logL':official,'vector_logL':vector,'abs_difference':diff,'per_call_difference':diff/called,'EM_sha256':sha256(em),'matrix_sha256':sha256(matrix)})
            except Exception as e:row.update({'validated':False,'error':str(e)})
            with status.open('x') as f:json.dump(row,f,indent=2,allow_nan=False);f.write('\n')
            print(json.dumps({k:row.get(k) for k in ('window','Ne','mu','exit','validated','abs_difference','error')}),flush=True)
            if not row['validated']:raise SystemExit(2)
            results.append(row)
    out=OUT/'summary.json'
    with out.open('x') as f:json.dump({'plan_sha256':HASH,'CP_sha256':sha256(CP),'script_sha256':sha256(Path(__file__).resolve()),'tasks':len(results),'max_abs_difference':max(x['abs_difference'] for x in results),'all_pass':True,'limits':'One preselected LR24 OOB recipient per SG; recipient contributes to MAC2 ascertainment; this is not independent prediction, an optimum or c calibration.'},f,indent=2);f.write('\n')
    print(json.dumps({'all_pass':True,'tasks':len(results),'sha256':sha256(out)}),flush=True)

if __name__=='__main__':main()
