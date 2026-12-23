#!/usr/bin/env python3
"""Prepare or run a checked recovery of the stopped LR24 EM grid."""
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
from multiregion_lr24_em50_driver import source_inputs,validate_members,accepted_exit,SCOPE,SCOPE_HASH

RUN=PAINT.parent
OLD=PAINT/'em50_lr24_expansion_v2/dry_plan.json'
OLD_HASH='e6ad0fa434c9f865855573ddf907d86a87eb2ffb80d122dbef47445552500bec'
ROOT=PAINT/'em50_lr24_recovery_v3'

def check_cwd(actual):
    if Path(actual)!=RUN:raise ValueError('Controller must start in the verified 52run directory')

def check_conflicts(commands,self_pid):
    needles=('multiregion_lr24_em50_driver.py','multiregion_lr24_em50_recovery_v3.py')
    for pid,args in commands:
        if pid!=self_pid and args and 'python' in Path(args[0]).name and any(any(n in a for n in needles) for a in args[1:]) and 'run' in args:
            raise RuntimeError('Concurrent LR24 EM controller detected')

def process_commands():
    out=[]
    for p in Path('/proc').iterdir():
        if not p.name.isdigit():continue
        try:args=p.joinpath('cmdline').read_bytes().split(b'\0');out.append((int(p.name),[a.decode(errors='replace') for a in args if a]))
        except FileNotFoundError:continue
        except PermissionError:raise RuntimeError('Cannot verify concurrent process table')
    return out

def verify_status(path,expected_hash=None,task=None):
    if expected_hash and sha256(path)!=expected_hash:raise ValueError('Reused status hash changed')
    r=json.loads(path.read_text())
    if not r.get('validated') or r.get('exit')!=0 or r.get('space_stop'):raise ValueError('Reused job invalid')
    if task and (r['argv']!=task['argv'] or r['recipient']!=task['recipient'] or r['tag']!=task['tag']):raise ValueError('Reused job identity changed')
    prefix=Path(r['argv'][r['argv'].index('-o')+1])
    for p,key in ((Path(str(prefix)+'.stdout'),'stdout_sha256'),(Path(str(prefix)+'.chunkcounts.out'),'matrix_sha256'),(Path(str(prefix)+'.EMprobs.out'),'EM_sha256')):
        if sha256(p)!=r[key]:raise ValueError('Reused output changed')
    return r

def dry():
    check_cwd(os.getcwd());check_conflicts(process_commands(),os.getpid())
    if sha256(OLD)!=OLD_HASH or sha256(PLAN)!=PLAN_HASH or sha256(SCOPE)!=SCOPE_HASH:raise ValueError('Changed frozen inputs')
    if ROOT.exists() or ROOT.is_symlink():raise FileExistsError('Fresh recovery directory required')
    old=json.loads(OLD.read_text());freeze=json.loads(PLAN.read_text());validate_members(old['donors'],old['recipients'],freeze['blind_holdout_ids'])
    if sha256(CP)!=old['CP_sha256'] or len(old['tasks'])!=105 or len(old['reuse'])!=3:raise ValueError('Wrong source grid or CP')
    for ch,x in old['windows'].items():
        if sha256(Path(x['basis']))!=x['basis_sha256'] or sha256(Path(x['prep']))!=x['prep_sha256']:raise ValueError('Window changed')
        source_inputs(ch)
    reused=[];partial=[];remaining=[]
    for item in old['reuse']:
        p=Path(item['status']);r=verify_status(p,item['status_sha256']);reused.append({'status':str(p),'status_sha256':sha256(p),'recipient':r['recipient'],'tag':r['tag'],'stable':r.get('stable',r.get('last_step_stable'))})
    for task in old['tasks']:
        prefix=Path(task['argv'][task['argv'].index('-o')+1]);status=Path(str(prefix)+'.status.json')
        if status.exists():
            r=verify_status(status,task=task);reused.append({'status':str(status),'status_sha256':sha256(status),'recipient':r['recipient'],'tag':r['tag'],'stable':r['last_step_stable']})
        else:
            leftovers=sorted(x for x in prefix.parent.glob(prefix.name+'*') if x.is_file() and not x.is_symlink())
            if leftovers:partial.append({'old_prefix':str(prefix),'files':{str(x):sha256(x) for x in leftovers}})
            remaining.append(task)
    if len(reused)!=9 or len(remaining)!=99 or len(partial)!=1:raise ValueError('Stopped state differs from expected 3+6+1 partial')
    space(32*1024**2);ROOT.mkdir();configs={}
    for ch in old['windows']:
        for i,iid in enumerate(old['recipients'],1):
            p=ROOT/f'{ch}_r{i:02d}.donors'
            with p.open('x') as f:
                for donor in old['donors']:f.write(f'{donor}\tD\n')
                f.write(f'{iid}\tR\n')
            configs[ch+'|'+iid]={'path':str(p),'sha256':sha256(p)}
    tasks=[]
    for task in remaining:
        ch=task['window'];iid=task['recipient'];tag=task['tag'];index=old['recipients'].index(iid)+1;argv=list(task['argv']);fi=argv.index('-f');argv[fi+1]=configs[ch+'|'+iid]['path'];argv[argv.index('-o')+1]=str(ROOT/f'{ch}_r{index:02d}_{tag}')
        if argv[fi+2:fi+4]!=['0','0']:raise ValueError('Wrong explicit range')
        tasks.append({**task,'config_sha256':configs[ch+'|'+iid]['sha256'],'argv':argv})
    script=Path(__file__).resolve();test=script.with_name('test_multiregion_em50_recovery_v3.py');manifest=ROOT/'dry_plan.json'
    with manifest.open('x') as f:json.dump({'original_manifest_sha256':OLD_HASH,'freeze_sha256':PLAN_HASH,'scope_sha256':SCOPE_HASH,'CP_sha256':sha256(CP),'script_sha256':sha256(script),'test_sha256':sha256(test),'cwd':str(RUN),'donors':old['donors'],'recipients':old['recipients'],'windows':old['windows'],'reused':reused,'partial':partial,'tasks':tasks,'status':'DRY ONLY; independent review required; no job launched','limitations':'Unstable completed results are retained as failures for downstream convergence/c gates; partial old output is not reused.'},f,indent=2);f.write('\n')
    print(json.dumps({'reused':len(reused),'unstable_reused':sum(x['stable'] is False for x in reused),'partial_preserved':len(partial),'new_tasks':len(tasks),'sha256':sha256(manifest)}))

def run(manifest_hash):
    check_cwd(os.getcwd());check_conflicts(process_commands(),os.getpid());path=ROOT/'dry_plan.json'
    if not manifest_hash or sha256(path)!=manifest_hash:raise ValueError('Reviewed recovery hash required')
    plan=json.loads(path.read_text())
    if plan['cwd']!=str(RUN) or sha256(OLD)!=OLD_HASH or sha256(PLAN)!=PLAN_HASH or sha256(SCOPE)!=SCOPE_HASH or sha256(CP)!=plan['CP_sha256'] or sha256(Path(__file__).resolve())!=plan['script_sha256'] or sha256(Path(__file__).resolve().with_name('test_multiregion_em50_recovery_v3.py'))!=plan['test_sha256']:raise ValueError('Changed recovery input or code')
    freeze=json.loads(PLAN.read_text());validate_members(plan['donors'],plan['recipients'],freeze['blind_holdout_ids'])
    for item in plan['reused']:verify_status(Path(item['status']),item['status_sha256'])
    for entry in plan['partial']:
        for p,h in entry['files'].items():
            if sha256(Path(p))!=h:raise ValueError('Old partial changed')
    for ch,x in plan['windows'].items():
        if sha256(Path(x['basis']))!=x['basis_sha256'] or sha256(Path(x['prep']))!=x['prep_sha256']:raise ValueError('Window changed')
        source_inputs(ch)
    env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for t in plan['tasks']:
        check_cwd(os.getcwd());argv=t['argv'];prefix=Path(argv[argv.index('-o')+1]);log=Path(str(prefix)+'.stdout');status=Path(str(prefix)+'.status.json')
        if prefix.parent!=ROOT or list(ROOT.glob(prefix.name+'*')):raise FileExistsError('Prior or partial recovery output')
        fi=argv.index('-f');cfg=Path(argv[fi+1]);
        if argv[fi+2:fi+4]!=['0','0'] or sha256(cfg)!=t['config_sha256'] or [x.split() for x in cfg.read_text().splitlines()]!=[[x,'D'] for x in plan['donors']]+[[t['recipient'],'R']]:raise ValueError('Wrong donor config')
        space(256*1024**2);now=time.monotonic();reason=None
        with log.open('x') as out:
            proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=out,stderr=subprocess.STDOUT,env=env,cwd=str(RUN),preexec_fn=limit,start_new_session=True)
            try:
                observed_cwd=os.readlink(f'/proc/{proc.pid}/cwd')
                if observed_cwd!=str(RUN):raise ValueError('Child cwd mismatch')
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
        record={'window':t['window'],'recipient':t['recipient'],'tag':t['tag'],'exit':proc.returncode,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log),'argv':argv,'child_cwd':observed_cwd}
        try:
            if not accepted_exit(proc.returncode,reason,True):raise ValueError('Process or space gate failure')
            text=log.read_text();m=re.search(r'N_e value\s*=\s*([0-9.eE+-]+)',text)
            if 'num donor pops = 24' not in text or 'Using individuals [1 - 1] as recipients' not in text or not m or not math.isclose(float(m.group(1)),t['initial_Ne'],rel_tol=1e-6,abs_tol=1e-5):raise ValueError('Log identity/start mismatch')
            matrix=Path(str(prefix)+'.chunkcounts.out');lines=matrix.read_text().splitlines();row=lines[1].split() if len(lines)==2 else []
            if lines[0].split()!=['Recipient']+plan['donors'] or len(row)!=25 or row[0]!=t['recipient']:raise ValueError('Matrix identity mismatch')
            values=[float(x) for x in row[1:]];total=sum(values);sites=json.loads(Path(plan['windows'][t['window']]['prep']).read_text())['sites']
            if not all(math.isfinite(x) and x>=0 for x in values) or total<=1.05 or total>=.95*sites:raise ValueError('Invalid/saturated row')
            em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
            if len(lines)!=52 or lines[0]!='EMPAR for '+t['recipient']:raise ValueError('EM iteration/identity mismatch')
            values=[[float(x) for x in line.split()] for line in lines[1:]]
            if any(len(x)!=4 or not all(math.isfinite(y) for y in x) for x in values):raise ValueError('Nonfinite EM')
            prev,last=values[-2:]
            if prev[2]<=0 or prev[3]<=0 or last[2]<=0 or not 0<last[3]<.5:raise ValueError('Invalid endpoint')
            changes=[abs(last[k]-prev[k])/abs(prev[k]) for k in (2,3)]
            record.update({'validated':True,'last_step_stable':max(changes)<=.1,'final_Ne':last[2],'final_mutation':last[3],'matrix_sha256':sha256(matrix),'EM_sha256':sha256(em)})
        except Exception as e:record.update({'validated':False,'error':str(e)})
        with status.open('x') as f:json.dump(record,f,indent=2);f.write('\n')
        print(json.dumps({k:record.get(k) for k in ('window','recipient','tag','exit','validated','last_step_stable','error')}),flush=True)
        if not record['validated']:raise SystemExit(2)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=('dry-plan','run'));p.add_argument('--manifest-sha256');a=p.parse_args()
    if a.mode=='dry-plan':dry()
    else:run(a.manifest_sha256)

if __name__=='__main__':main()
