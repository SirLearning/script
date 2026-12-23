#!/usr/bin/env python3
"""Validate pinned CP -i 0 against independent exact tiny HMM calculations."""
import itertools
import json
import math
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multiregion_lr24_cp import CP,limit

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/53run_wheat_ibd_calibration')
ROOT=RUN/'cp/likelihood_toy_v1'
DONORS=('0010','0101','1110','1101')
OBS='0011'
MISSING='9999'
POSITIONS=(100,200,300,400)
NE=100.0
MU=.01
FLOOR=1e-15

def emission(rec,donor,mu):
    return 1.0 if rec=='9' else (1-mu if rec==donor else mu)

def transition(i,j,rate,delta,ne):
    q=-math.expm1(-delta*ne*max(rate,FLOOR))
    return (1-q if i==j else 0)+q/len(DONORS)

def exhaustive(rec,rates):
    total=0.0
    for path in itertools.product(range(len(DONORS)),repeat=len(rec)):
        weight=emission(rec[0],DONORS[path[0]][0],MU)/len(DONORS)
        for k in range(1,len(rec)):
            weight*=transition(path[k-1],path[k],rates[k-1],POSITIONS[k]-POSITIONS[k-1],NE)*emission(rec[k],DONORS[path[k]][k],MU)
        total+=weight
    return math.log(total)

def normal_forward(rec,rates):
    alpha=[emission(rec[0],d[0],MU)/len(DONORS) for d in DONORS];s=sum(alpha);loglike=math.log(s);alpha=[x/s for x in alpha]
    for k in range(1,len(rec)):
        nxt=[emission(rec[k],DONORS[j][k],MU)*sum(alpha[i]*transition(i,j,rates[k-1],POSITIONS[k]-POSITIONS[k-1],NE) for i in range(len(DONORS))) for j in range(len(DONORS))]
        s=sum(nxt);loglike+=math.log(s);alpha=[x/s for x in nxt]
    return loglike

def space(reserve=32*1024**2):
    if RUN.resolve()!=RUN or not RUN.is_dir() or Path.cwd()!=RUN:raise ValueError('Wrong run root/cwd')
    parent=RUN/'cp'
    if parent.is_symlink():raise ValueError('Unverified cp directory')
    used=sum(x.stat().st_size for x in parent.rglob('*') if x.is_file() and not x.is_symlink()) if parent.exists() else 0
    if used+reserve>2*1024**3 or shutil.disk_usage(RUN).free<1024**4+reserve:raise OSError('Space gate')

def main():
    space()
    if ROOT.exists() or ROOT.is_symlink():raise FileExistsError('Fresh toy directory required')
    ROOT.parent.mkdir(exist_ok=True);ROOT.mkdir()
    ids=ROOT/'toy.ids';config=ROOT/'toy.donors'
    with ids.open('x') as f:
        for iid in ('D0','D1','D2','D3','T'):f.write(f'{iid}\t{iid}\t1\n')
    with config.open('x') as f:
        for iid in ('D0','D1','D2','D3'):f.write(f'{iid}\tD\n')
        f.write('T\tR\n')
    for label,rec in (('observed',OBS),('missing',MISSING)):
        with (ROOT/f'{label}.phase').open('x') as f:f.write('5\n4\nP '+' '.join(map(str,POSITIONS))+'\n'+'\n'.join((*DONORS,rec))+'\n')
    for label,rates in (('regular',(1e-5,1e-5,1e-5)),('floor',(0.,1e-5,1e-5))):
        with (ROOT/f'{label}.rec').open('x') as f:
            f.write('start.pos recom.rate.perbp\n')
            for pos,rate in zip(POSITIONS,(*rates,0.)):f.write(f'{pos}\t{rate}\n')
    tasks=(('dir_regular','observed','regular','directional',0),('all_regular','observed','regular','all',0),('dir_floor','observed','floor','directional',0),('all_floor','observed','floor','all',0),('missing_floor','missing','floor','directional',0),('em1_floor','observed','floor','directional',1))
    results=[];env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    for name,phase,mapname,mode,iters in tasks:
        prefix=ROOT/name;log=ROOT/f'{name}.stdout';status=ROOT/f'{name}.status.json'
        if list(ROOT.glob(name+'*')):raise FileExistsError('Existing toy output')
        argv=[str(CP),'cp','-j']+(['-f',str(config),'0','0'] if mode=='directional' else ['-a','5','5'])+['-i',str(iters)]+(['-in','-iM'] if iters else [])+['-n',str(NE),'-M',str(MU),'-s','0','-S','20261219','-g',str(ROOT/f'{phase}.phase'),'-t',str(ids),'-r',str(ROOT/f'{mapname}.rec'),'-o',str(prefix)]
        space(256*1024**2);reason=None;start=time.monotonic()
        with log.open('x') as out:
            proc=subprocess.Popen(['/usr/bin/time','-v',*argv],stdout=out,stderr=subprocess.STDOUT,env=env,cwd=str(RUN),preexec_fn=limit,start_new_session=True)
            try:
                actual=os.readlink(f'/proc/{proc.pid}/cwd')
                if actual!=str(RUN):raise ValueError('Child cwd mismatch')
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
        rec={'task':name,'argv':argv,'exit':proc.returncode,'space_stop':reason,'elapsed_seconds':time.monotonic()-start,'child_cwd':actual,'stdout_sha256':sha256(log)}
        try:
            if proc.returncode!=0 or reason:raise ValueError('CP process or space failure')
            em=Path(str(prefix)+'.EMprobs.out');lines=em.read_text().splitlines()
            if len(lines)!=iters+2 or lines[0]!='EMPAR for T':raise ValueError('Unexpected EMPAR shape')
            first=lines[1].split()
            if len(first)!=4 or first[0]!='0' or not math.isclose(float(first[2]),NE,abs_tol=1e-8) or not math.isclose(float(first[3]),MU,abs_tol=1e-8):raise ValueError('Incorrect fixed inputs')
            cp=float(first[1]);rates=(0.,1e-5,1e-5) if mapname=='floor' else (1e-5,1e-5,1e-5);truth=OBS if phase=='observed' else MISSING;exact=exhaustive(truth,rates);forward=normal_forward(truth,rates)
            if not all(math.isfinite(x) for x in (cp,exact,forward)) or abs(cp-exact)>1e-8 or abs(cp-forward)>1e-8:raise ValueError('Likelihood differs from independent calculations')
            matrix=Path(str(prefix)+'.chunkcounts.out');rows=matrix.read_text().splitlines();head=rows[0].split();values=rows[1].split() if len(rows)==2 else []
            if values[0]!='T' or (mode=='all' and (head[1:]!=['D0','D1','D2','D3','T'] or float(values[5])!=0)) or (mode=='directional' and head[1:]!=['D0','D1','D2','D3']):raise ValueError('Wrong donor or self-copy')
            if mapname=='floor' and 'Warning: recom rate very low' not in log.read_text():raise ValueError('Floor warning absent')
            rec.update({'validated':True,'first_log_likelihood':cp,'exhaustive_log_likelihood':exact,'forward_log_likelihood':forward,'abs_error':abs(cp-exact),'EM_sha256':sha256(em),'matrix_sha256':sha256(matrix)})
        except Exception as e:rec.update({'validated':False,'error':str(e)})
        with status.open('x') as f:json.dump(rec,f,indent=2,allow_nan=False);f.write('\n')
        results.append(rec);print(json.dumps({'task':name,'exit':proc.returncode,'validated':rec['validated'],'error':rec.get('error')}),flush=True)
        if not rec['validated']:raise SystemExit(2)
    if abs(results[2]['first_log_likelihood']-results[5]['first_log_likelihood'])>1e-8:raise ValueError('-i 0 and first -i 1 likelihood differ')
    out=ROOT/'summary.json'
    with out.open('x') as f:json.dump({'tasks':len(results),'all_pass':True,'CP_sha256':sha256(CP),'script_sha256':sha256(Path(__file__).resolve()),'max_abs_error':max(x['abs_error'] for x in results),'limits':'Four donor toy, four loci, single 1A-like rate map and fixed inputs; verifies implementation interoperability, not scientific calibration.'},f,indent=2);f.write('\n')
    print(json.dumps({'summary':str(out),'sha256':sha256(out),'all_pass':True}),flush=True)

if __name__=='__main__':main()
