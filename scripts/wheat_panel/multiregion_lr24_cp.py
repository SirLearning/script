#!/usr/bin/env python3
"""Bounded fixed-parameter LR24 directional painting; never runs EM."""
import csv
import json
import math
import os
import resource
import shutil
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH

CP=PAINT.parent.parent/'44run_finescale_ibd_pilot/finestructure_official_8b30759/build/fs'
PREP=PAINT/'chr1A_lr24.cp_input.json'
FREE=1024**4
CAP=2*1024**3
RESERVE=256*1024**2

def space(reserve):
    if PAINT.is_symlink() or PAINT.resolve()!=PAINT: raise ValueError('Unverified painting root')
    used=sum(x.stat().st_size for x in PAINT.rglob('*') if x.is_file() and not x.is_symlink())
    if used+reserve>CAP or shutil.disk_usage(PAINT).free<FREE+reserve: raise OSError('Storage gate')

def limit():
    resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
    if hasattr(os,'sched_getaffinity'):
        cpus=sorted(os.sched_getaffinity(0))
        if len(cpus)>2: os.sched_setaffinity(0,set(cpus[:2]))

def matrix(path, donors, recipients, nsites):
    with path.open() as f:
        header=f.readline().split()
        if header!=['Recipient']+donors: raise ValueError('Donor order mismatch')
        seen=set(); saturated=[]
        for line in f:
            r=line.split()
            if len(r)!=len(donors)+1 or r[0] not in recipients or r[0] in seen: raise ValueError('Bad recipient row')
            seen.add(r[0]); values=[float(x) for x in r[1:]]
            if not all(math.isfinite(x) and x>=0 for x in values) or sum(values)<=0: raise ValueError('Bad matrix value')
            if sum(values)<=1.05 or sum(values)>=.95*nsites: saturated.append(r[0])
        if seen!=set(recipients): raise ValueError('Missing recipient rows')
    return saturated

def main():
    if sha256(PLAN)!=PLAN_HASH: raise ValueError('Freeze hash changed')
    freeze=json.loads(PLAN.read_text()); prep=json.loads(PREP.read_text())
    for path,h in (prep['input_sha256']|prep['output_sha256']).items():
        if sha256(Path(path))!=h: raise ValueError('Prepared input changed: '+path)
    donors=freeze['bases']['lr24']; nsites=prep['sites']
    if len(donors)!=24 or len(set(donors))!=24 or prep['donors']!=24 or nsites!=12843: raise ValueError('Unexpected LR24 dimensions')
    donor_file=PAINT/'chr1A_lr24.donors'; ids_file=PAINT/'chr1A_lr24.ids'
    labels=[x.split() for x in donor_file.read_text().splitlines()]
    ids=[x.split() for x in ids_file.read_text().splitlines()]
    if any(len(x)!=2 for x in labels) or any(len(x)!=3 or x[0]!=x[1] or x[2]!='1' for x in ids): raise ValueError('Malformed IDs')
    if len({x[0] for x in labels})!=len(labels) or [x[0] for x in labels]!=[x[0] for x in ids]: raise ValueError('Duplicate or reordered IDs')
    if [x[0] for x in labels if x[1]=='D']!=donors or any(x[1] not in ('D','R') for x in labels): raise ValueError('Donor labels mismatch')
    recipients=[x[0] for x in labels if x[1]=='R']
    if len(recipients)!=prep['recipients'] or set(recipients)&set(donors): raise ValueError('Self-copy possible')
    prefix=PAINT/'chr1A_lr24_fixed'; log=Path(str(prefix)+'.stdout'); status=Path(str(prefix)+'.status.json')
    if list(PAINT.glob(prefix.name+'*')): raise FileExistsError('Fresh output prefix required')
    space(RESERVE)
    cmd=['/usr/bin/time','-v',str(CP),'cp','-j','-f',str(donor_file),'-g',str(PAINT/'chr1A_lr24.phase'),'-t',str(ids_file),'-r',str(PAINT/'chr1A_lr24.rec'),'-n','100','-M','0.01','-s','0','-o',str(prefix)]
    env=os.environ.copy(); env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    start=time.monotonic(); reason=None
    with log.open('x') as out:
        proc=subprocess.Popen(cmd,stdout=out,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
        try:
            limits=Path(f'/proc/{proc.pid}/limits').read_text()
            address=next((x for x in limits.splitlines() if x.startswith('Max address space')),'unavailable')
            while True:
                try:
                    code=proc.wait(timeout=.5); break
                except subprocess.TimeoutExpired:
                    try: space(0)
                    except OSError as e:
                        reason=str(e)
                        try: os.killpg(proc.pid,signal.SIGTERM)
                        except ProcessLookupError: pass
                        code=proc.wait(); break
        except BaseException:
            try: os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError: pass
            proc.wait(); raise
    record={'command':cmd,'exit':code,'space_stop':reason,'elapsed_seconds':time.monotonic()-start,'address_space_limit':address,'CP_sha256':sha256(CP),'prep_sha256':sha256(PREP),'stdout_sha256':sha256(log),'donors':donors,'recipient_count':len(recipients),'fixed_parameters':'Ne=100, mutation=0.01; no EM; exploratory only'}
    try:
        if reason or code: raise RuntimeError('CP failed or storage stop')
        space(0)
        files=[Path(str(prefix)+suffix) for suffix in ('.chunkcounts.out','.chunklengths.out','.mutationprobs.out','.regionchunkcounts.out','.regionsquaredchunkcounts.out')]
        if any(not x.is_file() or x.is_symlink() for x in files): raise ValueError('Missing CP outputs')
        saturated=matrix(files[0],donors,recipients,nsites)
        record.update({'validated':True,'zero_self_copy':'recipient and donor IDs disjoint','saturated_recipient_ids':saturated,'output_sha256':{str(x):sha256(x) for x in files}})
    except Exception as e:
        record.update({'validated':False,'validation_error':str(e)})
    with status.open('x') as f: json.dump(record,f,indent=2,allow_nan=False);f.write('\n')
    if not record['validated']: raise SystemExit(2)
    print(json.dumps({'exit':code,'recipients':len(recipients),'saturated':len(saturated),'elapsed':record['elapsed_seconds']}))

if __name__=='__main__': main()
