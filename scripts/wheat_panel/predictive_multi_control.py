#!/usr/bin/env python3
"""Compare official fixed-likelihood single and multi-recipient outputs."""
import csv
import json
import math
import os
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from cp_likelihood_toy import RUN,space
from multiregion_lr24_cp import CP,limit

ROOT=RUN/'cp/predictive_v1'
FREEZE=ROOT/'freeze.json'
EXPECTED='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948'
OUT=ROOT/'multi_control_v1'

def main():
    if sha256(FREEZE)!=EXPECTED:raise ValueError('Changed predictive freeze')
    plan=json.loads(FREEZE.read_text());c=plan['cohorts']['lr24'];donors=c['donors'];recipients=c['tune'][:2]
    if len(donors)!=24 or len(set(donors))!=24 or len(set(recipients))!=2 or set(donors)&set(recipients) or set(recipients)&set(c['protected']):raise ValueError('Wrong training identities')
    inp=plan['raw_chr1']['chr1A']
    for p,h in plan['input_sha256'].items():
        if sha256(Path(p))!=h:raise ValueError('Changed frozen input')
    if OUT.exists() or OUT.is_symlink():raise FileExistsError('Fresh control directory required')
    phase=Path(inp['phase']);ids=Path(inp['ids']);rec=Path(inp['rec']);names=[x.split()[0] for x in ids.read_text().splitlines()]
    if len(names)!=len(set(names)) or not set(donors+recipients)<=set(names):raise ValueError('Missing or duplicate phase IDs')
    with phase.open() as f:
        n=int(f.readline());sites=int(f.readline());positions=f.readline();sequences=[line.strip() for line in f]
    if n!=len(names) or len(sequences)!=n or any(len(x)!=sites for x in sequences):raise ValueError('Malformed phase')
    index=names.index(recipients[0]);original=sequences[index];masked_index=next((i for i,x in enumerate(original) if x in '01'),None)
    if masked_index is None:raise ValueError('No observed site in first recipient')
    sequences[index]=original[:masked_index]+'9'+original[masked_index+1:]
    space();OUT.mkdir();masked=OUT/'masked.phase'
    with masked.open('x') as f:
        f.write(f'{n}\n{sites}\n{positions}');f.writelines(x+'\n' for x in sequences)
    inputs={'observed':phase,'masked':masked};results={};env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for state in ('observed','masked'):
        results[state]={}
        for group in ('multi','single0','single1'):
            selected=recipients if group=='multi' else [recipients[int(group[-1])]];prefix=OUT/f'{state}_{group}';cfg=OUT/f'{state}_{group}.donors';log=OUT/f'{state}_{group}.stdout';status=OUT/f'{state}_{group}.status.json'
            if list(OUT.glob(prefix.name+'*')):raise FileExistsError('Existing control prefix')
            space(256*1024**2)
            with cfg.open('x') as f:
                for iid in donors:f.write(f'{iid}\tD\n')
                for iid in selected:f.write(f'{iid}\tR\n')
            argv=[str(CP),'cp','-j','-f',str(cfg),'0','0','-i','0','-n','100','-M','0.01','-s','0','-S','20261219','-g',str(inputs[state]),'-t',str(ids),'-r',str(rec),'-o',str(prefix)]
            env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1');reason=None;start=time.monotonic()
            with log.open('x') as f:
                proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=f,stderr=subprocess.STDOUT,cwd=str(RUN),env=env,preexec_fn=limit,start_new_session=True)
                try:
                    child=os.readlink(f'/proc/{proc.pid}/cwd')
                    if child!=str(RUN):raise ValueError('Child cwd mismatch')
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
            r={'state':state,'group':group,'argv':argv,'exit':proc.returncode,'space_stop':reason,'elapsed_seconds':time.monotonic()-start,'child_cwd':child,'stdout_sha256':sha256(log)}
            try:
                if proc.returncode!=0 or reason:raise ValueError('CP or space failure')
                em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
                if len(lines)!=2*len(selected):raise ValueError('Unexpected EMPAR rows')
                values={}
                for i in range(0,len(lines),2):
                    if not lines[i].startswith('EMPAR for '):raise ValueError('Malformed EMPAR header')
                    iid=lines[i][10:];z=lines[i+1].split()
                    if iid in values or len(z)!=4 or z[0]!='0' or float(z[2])!=100 or float(z[3])!=.01 or not math.isfinite(float(z[1])):raise ValueError('Invalid fixed likelihood row')
                    values[iid]=float(z[1])
                if set(values)!=set(selected):raise ValueError('Recipient set mismatch')
                matrix=Path(str(prefix)+'.chunkcounts.out');lines=matrix.read_text().splitlines();matrixrows=[x.split() for x in lines[1:]]
                header=lines[0].split()
                if not header or header[0]!='Recipient' or len(header)!=25 or set(header[1:])!=set(donors) or len(set(header[1:]))!=24 or {x[0] for x in matrixrows}!=set(selected) or any(len(x)!=25 for x in matrixrows):raise ValueError('Donor/recipient output mismatch')
                r.update({'validated':True,'donor_order':header[1:],'likelihoods':values,'EM_sha256':sha256(em),'matrix_sha256':sha256(matrix),'config_sha256':sha256(cfg)})
            except Exception as e:r.update({'validated':False,'error':str(e)})
            with status.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
            print(json.dumps({'state':state,'group':group,'exit':proc.returncode,'validated':r['validated'],'error':r.get('error')}),flush=True)
            if not r['validated']:raise SystemExit(2)
            results[state][group]=r
    comparisons=[]
    for state in ('observed','masked'):
        for j,iid in enumerate(recipients):
            a=results[state]['multi']['likelihoods'][iid];b=results[state][f'single{j}']['likelihoods'][iid];calls=sites-(sequences[names.index(iid)].count('9') if state=='masked' else (original.count('9') if j==0 else sequences[names.index(iid)].count('9')));diff=abs(a-b)
            if not calls or diff>1e-6 or diff/calls>1e-8:raise ValueError('Multi/single likelihood mismatch')
            comparisons.append({'state':state,'sample':iid,'observed_calls':calls,'multi':a,'single':b,'absolute_difference':diff})
    out=OUT/'summary.json'
    with out.open('x') as f:json.dump({'freeze_sha256':EXPECTED,'source_phase_sha256':sha256(phase),'masked_phase_sha256':sha256(masked),'masked_sample':recipients[0],'masked_zero_based_site_index':masked_index,'comparisons':comparisons,'all_pass':True,'limits':'Two training recipients, one chr1A basis and deterministic one-cell mask; does not validate real genome-wide parameter identifiability.'},f,indent=2);f.write('\n')
    print(json.dumps({'all_pass':True,'comparisons':len(comparisons),'sha256':sha256(out)}))

if __name__=='__main__':main()
