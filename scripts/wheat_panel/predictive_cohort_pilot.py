#!/usr/bin/env python3
"""Validate fixed corners and single/multi missing controls on training-only cohorts."""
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
from cp_likelihood_toy import RUN,space
from multiregion_lr24_cp import CP,limit
from predictive_oob_corners import forward

ROOT=RUN/'cp/predictive_v1';FREEZE=ROOT/'freeze.json';FH='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948';VECTOR=ROOT/'multi_control_v1/vector_check.json';VH='3358bb5a8c965f0418971e2e3df028fa28649595f7a0279c7a658c48c824331a'

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1A','chr1B','chr1D'));p.add_argument('--cohort',required=True,choices=('lr24','cl8','joint16'));a=p.parse_args();ch=a.chrom;cohort=a.cohort
    if sha256(FREEZE)!=FH or sha256(VECTOR)!=VH:raise ValueError('Frozen split or vector control changed')
    f=json.loads(FREEZE.read_text());c=f['cohorts'][cohort];donors=c['donors'];recipients=[c['tune'][0],c['tune'][2]] if cohort=='joint16' else c['tune'][:2]
    if len(set(donors+recipients))!=len(donors)+2 or set(donors+recipients)&set(c['protected']):raise ValueError('Donor/tune/protected overlap')
    prepared=ROOT/f'training_{ch}';summ=prepared/'summary.json';s=json.loads(summ.read_text());basis=s['cohorts'][cohort]
    if not basis['gate_pass'] or s['freeze_sha256']!=FH:raise ValueError('Basis failed or freeze changed')
    for path,h in (s['input_sha256']|basis['output_sha256']).items():
        if sha256(Path(path))!=h:raise ValueError('Changed training basis')
    phase=prepared/f'{cohort}.phase';ids=prepared/f'{cohort}.ids';rec=prepared/f'{cohort}.rec';names=[x.split()[0] for x in ids.read_text().splitlines()]
    if len(names)!=len(set(names)) or not set(donors+recipients)<=set(names) or set(names)&set(c['protected']):raise ValueError('Missing tune or protected IDs in phase')
    with phase.open() as h:
        n=int(h.readline());sites=int(h.readline());positions=list(map(int,h.readline().split()[1:]));sequences=[x.strip() for x in h]
    rates=[float(x.split()[1]) for x in rec.read_text().splitlines()[1:]]
    if n!=len(names) or len(sequences)!=n or len(positions)!=sites or len(rates)!=sites or any(len(x)!=sites for x in sequences):raise ValueError('Malformed training phase')
    dseq=[sequences[names.index(i)] for i in donors]
    if any(set(x)-set('01') for x in dseq):raise ValueError('Incomplete donors')
    j=names.index(recipients[0]);original=sequences[j];masked_index=next((i for i,x in enumerate(original) if x in '01'),None)
    if masked_index is None:raise ValueError('First tune recipient has no observed calls')
    masked=list(sequences);masked[j]=original[:masked_index]+'9'+original[masked_index+1:]
    out=ROOT/f'pilot_{ch}_{cohort}'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh pilot prefix required')
    space(64*1024**2);out.mkdir();maskedpath=out/'masked.phase'
    with maskedpath.open('x') as h:
        h.write(f'{n}\n{sites}\nP '+' '.join(map(str,positions))+'\n');h.writelines(x+'\n' for x in masked)
    jobs=[]
    for state in ('observed','masked'):
        for group in ('multi','single0','single1'):jobs.append((state,group,100,.01))
    jobs += [('observed',f'corner{i}',ne,mu) for i,(ne,mu) in enumerate((ne,mu) for ne in (10,100000) for mu in (.0001,.1))]
    results={};env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for state,group,ne,mu in jobs:
        selected=recipients if group=='multi' or group.startswith('corner') else [recipients[int(group[-1])]];prefix=out/f'{state}_{group}';cfg=out/f'{state}_{group}.donors';log=out/f'{state}_{group}.stdout';status=out/f'{state}_{group}.status.json'
        if list(out.glob(prefix.name+'*')):raise FileExistsError('Prior pilot task')
        space(256*1024**2)
        with cfg.open('x') as h:
            for i in donors:h.write(f'{i}\tD\n')
            for i in selected:h.write(f'{i}\tR\n')
        argv=[str(CP),'cp','-j','-f',str(cfg),'0','0','-i','0','-n',str(ne),'-M',str(mu),'-s','0','-S','20261219','-g',str(phase if state=='observed' else maskedpath),'-t',str(ids),'-r',str(rec),'-o',str(prefix)]
        now=time.monotonic();reason=None
        with log.open('x') as h:
            proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=h,stderr=subprocess.STDOUT,cwd=str(RUN),env=env,preexec_fn=limit,start_new_session=True)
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
        row={'chromosome':ch,'cohort':cohort,'state':state,'group':group,'Ne':ne,'mu':mu,'argv':argv,'exit':proc.returncode,'space_stop':reason,'child_cwd':child,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log)}
        try:
            if proc.returncode or reason:raise ValueError('CP failed or stopped')
            text=log.read_text();match=re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)',text)
            if f'num donor pops = {len(donors)}' not in text:raise ValueError('Donor count mismatch')
            em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
            if len(lines)!=2*len(selected):raise ValueError('EMPAR row count mismatch')
            values={};checks=[]
            for i in range(0,len(lines),2):
                if not lines[i].startswith('EMPAR for '):raise ValueError('Bad EMPAR header')
                iid=lines[i][10:];z=lines[i+1].split()
                if iid in values or len(z)!=4 or z[0]!='0' or float(z[2])!=ne or not math.isclose(float(z[3]),mu,abs_tol=1e-10):raise ValueError('Wrong likelihood inputs')
                official=float(z[1]);target=(sequences if state=='observed' else masked)[names.index(iid)];called=sum(x in '01' for x in target);independent=forward(dseq,target,positions,rates,ne,mu);diff=abs(official-independent)
                if not called or not all(math.isfinite(x) for x in (official,independent)) or diff>1e-6 or diff/called>1e-8:raise ValueError('Independent likelihood mismatch')
                values[iid]=official;checks.append({'sample':iid,'calls':called,'official':official,'vector':independent,'abs_diff':diff})
            matrix=Path(str(prefix)+'.chunkcounts.out');rows=matrix.read_text().splitlines();header=rows[0].split();body=[x.split() for x in rows[1:]]
            if not header or header[0]!='Recipient' or len(header)!=len(donors)+1 or set(header[1:])!=set(donors) or len(body)!=len(selected) or {x[0] for x in body}!=set(selected) or any(len(x)!=len(donors)+1 for x in body):raise ValueError('CP matrix identity mismatch')
            row.update({'validated':True,'likelihoods':values,'vector_checks':checks,'EM_sha256':sha256(em),'matrix_sha256':sha256(matrix),'config_sha256':sha256(cfg),'rss_kib':int(match.group(1)) if match else None})
        except Exception as e:row.update({'validated':False,'error':str(e)})
        with status.open('x') as h:json.dump(row,h,indent=2,allow_nan=False);h.write('\n')
        print(json.dumps({'chromosome':ch,'cohort':cohort,'state':state,'group':group,'validated':row['validated'],'error':row.get('error')}),flush=True)
        if not row['validated']:raise SystemExit(2)
        results[state+'|'+group]=row
    for state in ('observed','masked'):
        for i,recipient in enumerate(recipients):
            m=results[state+'|multi']['likelihoods'][recipient];one=results[state+f'|single{i}']['likelihoods'][recipient]
            if abs(m-one)>1e-6:raise ValueError('Multi/single mismatch')
    outsum=out/'summary.json';allrows=list(results.values());checks=[x for row in allrows for x in row['vector_checks']]
    with outsum.open('x') as h:json.dump({'chromosome':ch,'cohort':cohort,'tasks':len(allrows),'masked_sample':recipients[0],'masked_zero_based_site_index':masked_index,'max_abs_diff':max(x['abs_diff'] for x in checks),'max_per_call_diff':max(x['abs_diff']/x['calls'] for x in checks),'elapsed_seconds':sum(x['elapsed_seconds'] for x in allrows),'peak_rss_kib':max((x['rss_kib'] or 0) for x in allrows),'input_sha256':{str(x):sha256(x) for x in (FREEZE,VECTOR,summ,phase,ids,rec)},'all_pass':True,'limits':'Two prespecified training recipients and one window; four corners and observed/masked controls validate computation only, not optimization or independence.'},h,indent=2);h.write('\n')
    print(json.dumps({'chromosome':ch,'cohort':cohort,'all_pass':True,'tasks':len(allrows),'summary_sha256':sha256(outsum)}),flush=True)

if __name__=='__main__':main()
