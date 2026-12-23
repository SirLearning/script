#!/usr/bin/env python3
"""Prepare, or later execute, the frozen six-window LR24 EM grid serially."""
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
from multiregion_basis import PAINT,PLAN,PLAN_HASH
from multiregion_lr24_cp import CP,limit,space

SCOPE=PAINT/'em50_six_window_scope.json'
SCOPE_HASH='d4b2df03e535e448ced093766ef923407f3d56f1a8ee285a2d3258790d48b148'
ROOT=PAINT/'em50_lr24_expansion_v2'
WINDOWS=('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D')

def accepted_exit(code,reason,space_ok):
    return code==0 and not reason and space_ok

def validate_members(donors,recipients,holdouts):
    if len(donors)!=24 or len(set(donors))!=24 or len(recipients)!=6 or len(set(recipients))!=6 or set(donors)&set(recipients) or set(holdouts)&(set(donors)|set(recipients)):
        raise ValueError('Invalid or overlapping training/holdout IDs')

def source_inputs(ch):
    basis=PAINT/('chr1A_basis.summary.json' if ch=='chr1A' else f'{ch}_lr24.basis.json')
    prep=PAINT/f'{ch}_lr24.cp_input.json';b=json.loads(basis.read_text());p=json.loads(prep.read_text())
    if ch=='chr1A':
        if not b['bases']['lr24']['pass']:raise ValueError('1A basis failed')
        marker_hash=b['bases']['lr24']['marker_sha256'];call_hash=b['callability_sha256'];call=PAINT/'chr1A_basis.callability_blind.tsv'
    else:
        if not b['pass']:raise ValueError('Window basis failed')
        marker_hash=b['marker_sha256'];call_hash=b['callability_sha256'];call=PAINT/f'{ch}_lr24.callability_blind.tsv'
    if sha256(PAINT/f'{ch}_lr24.markers.tsv')!=marker_hash or sha256(call)!=call_hash:raise ValueError('Changed marker or callability')
    for file,h in (b['input_sha256']|p['output_sha256']).items():
        if sha256(Path(file))!=h:raise ValueError('Changed window input '+file)
    if p['donors']!=24 or p['sites']<100:raise ValueError('Wrong donor count/sites')
    names=[x.split()[0] for x in (PAINT/f'{ch}_lr24.ids').read_text().splitlines()]
    if len(names)!=len(set(names)):raise ValueError('Duplicate input IDs')
    return basis,prep,p,names

def dry():
    if sha256(PLAN)!=PLAN_HASH or sha256(SCOPE)!=SCOPE_HASH:raise ValueError('Changed frozen source')
    if ROOT.exists() or ROOT.is_symlink():raise FileExistsError('Fresh dry-plan directory required')
    freeze=json.loads(PLAN.read_text());scope=json.loads(SCOPE.read_text());donors=freeze['bases']['lr24'];recips=freeze['em_recipients']['lr24'];validate_members(donors,recips,freeze['blind_holdout_ids'])
    grid=[x for x in scope['tasks'] if x['basis']=='lr24']
    if len(grid)!=108 or sum(x['existing_pilot'] is not None for x in grid)!=3:raise ValueError('Unexpected scope grid')
    source={};reuse=[]
    for ch in WINDOWS:
        basis,prep,p,names=source_inputs(ch)
        if not set(donors+recips)<=set(names):raise ValueError('Training IDs absent in '+ch)
        source[ch]={'basis':str(basis),'basis_sha256':sha256(basis),'prep':str(prep),'prep_sha256':sha256(prep)}
    for x in grid:
        if x['existing_pilot']:
            prior=x['existing_pilot'];q=Path(prior['status']);r=json.loads(q.read_text())
            if sha256(q)!=prior['status_sha256'] or not r['validated'] or r['exit']!=0 or r['space_stop'] or r['recipient']!=x['recipient'] or r['tag']!=x['start']:raise ValueError('Invalid prior reuse')
            prefix=Path(r['argv'][r['argv'].index('-o')+1])
            for path,key in ((Path(str(prefix)+'.stdout'),'stdout_sha256'),(Path(str(prefix)+'.chunkcounts.out'),'matrix_sha256'),(Path(str(prefix)+'.EMprobs.out'),'EM_sha256')):
                if sha256(path)!=r[key]:raise ValueError('Prior reuse output changed')
            reuse.append(prior)
    space(32*1024**2);ROOT.mkdir();configs={}
    for ch in WINDOWS:
        for i,iid in enumerate(recips,1):
            path=ROOT/f'{ch}_r{i:02d}.donors'
            with path.open('x') as f:
                for donor in donors:f.write(f'{donor}\tD\n')
                f.write(f'{iid}\tR\n')
            configs[ch+'|'+iid]={'path':str(path),'sha256':sha256(path)}
    tasks=[]
    for x in grid:
        if x['existing_pilot']:continue
        ch=x['window'];iid=x['recipient'];tag=x['start'];idx=recips.index(iid)+1;start={'low':10.,'high':100000.,'default':400000/24}[tag];prefix=ROOT/f'{ch}_r{idx:02d}_{tag}'
        argv=[str(CP),'cp','-j','-f',configs[ch+'|'+iid]['path'],'0','0','-i','50','-in','-iM','-n',str(start),'-M','0.01','-s','0','-S','20261219','-g',str(PAINT/f'{ch}_lr24.phase'),'-t',str(PAINT/f'{ch}_lr24.ids'),'-r',str(PAINT/f'{ch}_lr24.rec'),'-o',str(prefix)]
        tasks.append({'window':ch,'recipient':iid,'tag':tag,'initial_Ne':start,'config_sha256':configs[ch+'|'+iid]['sha256'],'argv':argv})
    if len(tasks)!=105:raise ValueError('Unexpected task count')
    manifest=ROOT/'dry_plan.json'
    script=Path(__file__).resolve();test=script.with_name('test_multiregion_lr24_em50_driver.py')
    with manifest.open('x') as f:json.dump({'source_scope_sha256':SCOPE_HASH,'freeze_sha256':PLAN_HASH,'CP_sha256':sha256(CP),'driver_sha256':sha256(script),'test_sha256':sha256(test),'donors':donors,'recipients':recips,'windows':source,'reuse':reuse,'tasks':tasks,'status':'DRY PLAN ONLY; no job started; R54 review required','resource':'2 CPUs, 4GiB address-space cap, 2GiB painting cap, >=1TiB free, 256MiB pre-stage reserve; monitored including after child exit; no overwrites'},f,indent=2);f.write('\n')
    print(json.dumps({'new_tasks':len(tasks),'verified_reused':len(reuse),'sha256':sha256(manifest)}))

def run(manifest_hash):
    path=ROOT/'dry_plan.json'
    if not manifest_hash or sha256(path)!=manifest_hash:raise ValueError('Reviewed manifest hash required')
    plan=json.loads(path.read_text());freeze=json.loads(PLAN.read_text())
    if sha256(SCOPE)!=SCOPE_HASH or sha256(PLAN)!=PLAN_HASH or sha256(CP)!=plan['CP_sha256'] or sha256(Path(__file__).resolve())!=plan['driver_sha256'] or sha256(Path(__file__).resolve().with_name('test_multiregion_lr24_em50_driver.py'))!=plan['test_sha256']:raise ValueError('Changed plan/CP/code')
    validate_members(plan['donors'],plan['recipients'],freeze['blind_holdout_ids'])
    for ch,entry in plan['windows'].items():
        for key in ('basis','prep'):
            if sha256(Path(entry[key]))!=entry[key+'_sha256']:raise ValueError('Changed window manifest')
        source_inputs(ch)
    for prior in plan['reuse']:
        path=Path(prior['status'])
        if sha256(path)!=prior['status_sha256']:raise ValueError('Changed reused status')
        r=json.loads(path.read_text());prefix=Path(r['argv'][r['argv'].index('-o')+1])
        if not r['validated'] or r['exit']!=0 or r['space_stop']:raise ValueError('Prior job invalid')
        for source,key in ((Path(str(prefix)+'.stdout'),'stdout_sha256'),(Path(str(prefix)+'.chunkcounts.out'),'matrix_sha256'),(Path(str(prefix)+'.EMprobs.out'),'EM_sha256')):
            if sha256(source)!=r[key]:raise ValueError('Prior reused output changed')
    env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for t in plan['tasks']:
        argv=t['argv'];prefix=Path(argv[argv.index('-o')+1]);log=Path(str(prefix)+'.stdout');status=Path(str(prefix)+'.status.json')
        if prefix.parent!=ROOT or list(ROOT.glob(prefix.name+'*')):raise FileExistsError('Prior or partial job output')
        fi=argv.index('-f');config=Path(argv[fi+1])
        if argv[fi+2:fi+4]!=['0','0'] or sha256(config)!=t['config_sha256'] or [x.split() for x in config.read_text().splitlines()]!=[[x,'D'] for x in plan['donors']]+[[t['recipient'],'R']]:raise ValueError('Wrong donor config')
        space(256*1024**2);now=time.monotonic();reason=None
        with log.open('x') as out:
            proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=out,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
            try:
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
        rec={'window':t['window'],'recipient':t['recipient'],'tag':t['tag'],'exit':proc.returncode,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log),'argv':argv}
        try:
            if not accepted_exit(proc.returncode,reason,True):raise ValueError('Process or space gate failure')
            text=log.read_text();m=re.search(r'N_e value\s*=\s*([0-9.eE+-]+)',text)
            if 'num donor pops = 24' not in text or 'Using individuals [1 - 1] as recipients' not in text or not m or not math.isclose(float(m.group(1)),t['initial_Ne'],rel_tol=1e-6,abs_tol=1e-5):raise ValueError('Log identity/start mismatch')
            matrix=Path(str(prefix)+'.chunkcounts.out');lines=matrix.read_text().splitlines();row=lines[1].split() if len(lines)==2 else []
            if lines[0].split()!=['Recipient']+plan['donors'] or len(row)!=25 or row[0]!=t['recipient']:raise ValueError('Matrix recipient/donor mismatch')
            values=[float(x) for x in row[1:]];s=sum(values);sites=json.loads(Path(plan['windows'][t['window']]['prep']).read_text())['sites']
            if not all(math.isfinite(x) and x>=0 for x in values) or s<=1.05 or s>=.95*sites:raise ValueError('Invalid or saturated row')
            em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
            if len(lines)!=52 or lines[0]!='EMPAR for '+t['recipient']:raise ValueError('EM iteration/identity mismatch')
            values=[[float(x) for x in line.split()] for line in lines[1:]]
            if any(len(x)!=4 or not all(math.isfinite(y) for y in x) for x in values):raise ValueError('Nonfinite EM')
            previous,last=values[-2:]
            if previous[2]<=0 or previous[3]<=0 or last[2]<=0 or not 0<last[3]<.5:raise ValueError('Invalid EM endpoint')
            changes=[abs(last[k]-previous[k])/abs(previous[k]) for k in (2,3)]
            rec.update({'validated':True,'last_step_stable':max(changes)<=.1,'final_Ne':last[2],'final_mutation':last[3],'matrix_sha256':sha256(matrix),'EM_sha256':sha256(em)})
        except Exception as e:rec.update({'validated':False,'error':str(e)})
        with status.open('x') as f:json.dump(rec,f,indent=2);f.write('\n')
        print(json.dumps({k:rec.get(k) for k in ('window','recipient','tag','exit','validated','last_step_stable','error')}),flush=True)
        if not rec['validated']:raise SystemExit(2)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=('dry-plan','run'));p.add_argument('--manifest-sha256');a=p.parse_args()
    if a.mode=='dry-plan':dry()
    else:run(a.manifest_sha256)

if __name__=='__main__':main()
