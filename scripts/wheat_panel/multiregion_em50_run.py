#!/usr/bin/env python3
"""Run all equally frozen 50-iteration starts; do not select a winner."""
import json
import math
import os
import re
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_lr24_cp import CP,limit,space

PLAN=PAINT/'chr1A_em50_sensitivity_plan.json'
EXPECTED='0a1c4c2bdeb41f880086bfaf25cf85ce581c3a1a906b91a2b3d755359b6959e5'

def main():
    if sha256(PLAN)!=EXPECTED:raise ValueError('Changed EM50 plan')
    plan=json.loads(PLAN.read_text())
    for p,h in plan['source_sha256'].items():
        if sha256(Path(p))!=h:raise ValueError('Changed source plan')
    donor=json.loads((PAINT/'chr1A_em_donor_only_plan.json').read_text());direction=json.loads((PAINT/'chr1A_lr24_directional_em_plan.json').read_text())
    if sha256(CP)!=donor['CP_sha256'] or sha256(CP)!=direction['CP_sha256'] or len(plan['jobs'])!=12:raise ValueError('Changed CP or job count')
    env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1');results=[]
    for job in plan['jobs']:
        basis=job['basis'];argv=job['argv'];recipient=job['recipient'];prefix=Path(argv[argv.index('-o')+1]);status=Path(str(prefix)+'.status.json');log=Path(str(prefix)+'.stdout')
        if list(PAINT.glob(prefix.name+'*')):raise FileExistsError('Existing job output '+str(prefix))
        if argv[argv.index('-i')+1]!='50' or float(argv[argv.index('-n')+1])!=job['initial_Ne']:raise ValueError('Wrong EM start')
        prep=PAINT/f'chr1A_{basis}.cp_input.json';prepared=json.loads(prep.read_text())
        for p,h in (prepared['input_sha256']|prepared['output_sha256']).items():
            if sha256(Path(p))!=h:raise ValueError('Changed prepared input '+p)
        if basis=='lr24':
            donors=direction['jobs'][0]['argv']; refs=direction['donors'];config=Path(argv[argv.index('-f')+1]);original=next(x for x in direction['jobs'] if x['recipient']==recipient and x['tag']==job['tag'])
            if sha256(config)!=original['config_sha256'] or argv[argv.index('-f')+2:argv.index('-f')+4]!=['0','0'] or [x.split() for x in config.read_text().splitlines()]!=[[x,'D'] for x in refs]+[[recipient,'R']] or recipient in refs:raise ValueError('Wrong directional recipient config')
        else:
            data=donor['bases'][basis];refs=data['donors'];index=refs.index(recipient)+1
            if argv[argv.index('-a')+1:argv.index('-a')+3]!=[str(index),str(index)] or sha256(Path(argv[argv.index('-g')+1]))!=data['phase_sha256'] or sha256(Path(argv[argv.index('-t')+1]))!=data['ids_sha256']:raise ValueError('Wrong self-excluding config')
        if job['eligible_donor_haplotypes']!=(len(refs) if basis=='lr24' else len(refs)-1):raise ValueError('Wrong effective donor count')
        space(256*1024**2);reason=None;now=time.monotonic()
        with log.open('x') as f:
            proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
            try:
                while True:
                    try:code=proc.wait(timeout=.5);break
                    except subprocess.TimeoutExpired:
                        try:space(0)
                        except OSError as e:
                            reason=str(e)
                            try:os.killpg(proc.pid,signal.SIGTERM)
                            except ProcessLookupError:pass
                            code=proc.wait();break
            except BaseException:
                try:os.killpg(proc.pid,signal.SIGTERM)
                except ProcessLookupError:pass
                proc.wait();raise
        rec={'basis':basis,'recipient':recipient,'tag':job['tag'],'argv':argv,'exit':code,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log),'eligible_donor_haplotypes':job['eligible_donor_haplotypes']}
        try:
            if code or reason:raise ValueError('Process failed or space stop')
            text=log.read_text(); expected_index=1 if basis=='lr24' else refs.index(recipient)+1
            if f'num donor pops = {len(refs)}' not in text or f'Using individuals [{expected_index} - {expected_index}] as recipients' not in text:raise ValueError('Recipient/donor log mismatch')
            m=re.search(r'N_e value\s*=\s*([0-9.eE+-]+)',text)
            if not m or not math.isclose(float(m.group(1)),job['initial_Ne'],rel_tol=1e-6,abs_tol=1e-5):raise ValueError('Start mismatch')
            cp=Path(str(prefix)+'.chunkcounts.out');lines=cp.read_text().splitlines();row=lines[1].split() if len(lines)==2 else []
            if lines[0].split()!=['Recipient']+refs or len(row)!=len(refs)+1 or row[0]!=recipient:raise ValueError('Matrix identities mismatch')
            if basis!='lr24' and float(row[refs.index(recipient)+1])!=0:raise ValueError('Nonzero self copy')
            vals=[float(x) for x in row[1:]];s=sum(vals);sites=prepared['sites']
            if not all(math.isfinite(x) and x>=0 for x in vals) or s<=1.05 or s>=.95*sites:raise ValueError('Invalid or saturated row')
            em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
            if len(lines)!=52 or lines[0]!='EMPAR for '+recipient:raise ValueError('EM rows mismatch')
            data=[[float(x) for x in line.split()] for line in lines[1:]]
            if any(len(row)!=4 or not all(math.isfinite(x) for x in row) for row in data):raise ValueError('Nonfinite EM')
            prev,end=data[-2:]
            if end[2]<=0 or not 0<end[3]<.5 or prev[2]<=0 or prev[3]<=0:raise ValueError('Invalid endpoint')
            changes=[abs(end[k]-prev[k])/abs(prev[k]) for k in (2,3)]
            rec.update({'validated':True,'row_sum':s,'self_copy':'excluded by disjoint donor file' if basis=='lr24' else 0,'final_Ne':end[2],'final_mutation':end[3],'last_relative_changes':changes,'stable':max(changes)<=.10,'matrix_sha256':sha256(cp),'EM_sha256':sha256(em)})
        except Exception as e:rec.update({'validated':False,'error':str(e)})
        with status.open('x') as f:json.dump(rec,f,indent=2,allow_nan=False);f.write('\n')
        results.append(rec);print(json.dumps({k:rec.get(k) for k in ('basis','tag','exit','validated','stable','error')}),flush=True)
        if reason:raise SystemExit(2)
    summary={}
    for basis in ('cl12','joint12_12','study6_6','lr24'):
        v=[x for x in results if x['basis']==basis]; valid=all(x['validated'] for x in v)
        pairwise=[]
        if valid:
            for i,a in enumerate(v):
                for b in v[i+1:]:pairwise.append({'starts':[a['tag'],b['tag']],'Ne_ratio':max(a['final_Ne'],b['final_Ne'])/min(a['final_Ne'],b['final_Ne']),'mutation_ratio':max(a['final_mutation'],b['final_mutation'])/min(a['final_mutation'],b['final_mutation'])})
        summary[basis]={'all_valid':valid,'all_stable':valid and all(x['stable'] for x in v),'pairwise':pairwise,'ratio_gate':valid and all(x['Ne_ratio']<=2 and x['mutation_ratio']<=2 for x in pairwise)}
    out=PAINT/'chr1A_em50_sensitivity.summary.json'
    if out.exists():raise FileExistsError('Existing summary')
    with out.open('x') as f:json.dump({'plan_sha256':EXPECTED,'basis':summary,'c_calibrated':False,'limits':'Single window and one training recipient per basis; all starts reported, not a c calibration.'},f,indent=2);f.write('\n')
    print(json.dumps({'summary':str(out),'sha256':sha256(out)}),flush=True)

if __name__=='__main__':main()
