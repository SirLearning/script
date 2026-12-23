#!/usr/bin/env python3
"""Run fixed-parameter LR24 directional CP for one prevalidated window."""
import argparse
import json
import os
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT,PLAN,PLAN_HASH
from multiregion_lr24_cp import CP,limit,space,matrix

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1B','chr1D','chr3A','chr3B','chr3D'));ch=p.parse_args().chrom
    if sha256(PLAN)!=PLAN_HASH:raise ValueError('Freeze changed')
    freeze=json.loads(PLAN.read_text());donors=freeze['bases']['lr24'];base=PAINT/f'{ch}_lr24.basis.json';prep=PAINT/f'{ch}_lr24.cp_input.json';b=json.loads(base.read_text());x=json.loads(prep.read_text())
    if not b['pass'] or b['marker_sha256']!=sha256(PAINT/f'{ch}_lr24.markers.tsv') or b['callability_sha256']!=sha256(PAINT/f'{ch}_lr24.callability_blind.tsv') or x['sites']!=b['counts']['retained']:raise ValueError('Basis gate or hash failed')
    for path,h in (b['input_sha256']|x['output_sha256']).items():
        if sha256(Path(path))!=h:raise ValueError('Changed window input '+path)
    labels=[line.split() for line in (PAINT/f'{ch}_lr24.donors').read_text().splitlines()];ids=[line.split() for line in (PAINT/f'{ch}_lr24.ids').read_text().splitlines()]
    if len(donors)!=24 or len(set(donors))!=24 or any(len(x)!=2 for x in labels) or any(len(x)!=3 or x[0]!=x[1] or x[2]!='1' for x in ids) or len({x[0] for x in labels})!=len(labels) or [x[0] for x in labels]!=[x[0] for x in ids] or [x[0] for x in labels if x[1]=='D']!=donors or any(x[1] not in ('D','R') for x in labels):raise ValueError('Wrong donor/recipient identities')
    recipients=[x[0] for x in labels if x[1]=='R']
    if len(recipients)!=x['recipients'] or set(donors)&set(recipients):raise ValueError('Invalid recipients')
    prefix=PAINT/f'{ch}_lr24_fixed';log=Path(str(prefix)+'.stdout');status=Path(str(prefix)+'.status.json')
    if list(PAINT.glob(prefix.name+'*')):raise FileExistsError('Fresh output required')
    cmd=['/usr/bin/time','-v',str(CP),'cp','-j','-f',str(PAINT/f'{ch}_lr24.donors'),'0','0','-g',str(PAINT/f'{ch}_lr24.phase'),'-t',str(PAINT/f'{ch}_lr24.ids'),'-r',str(PAINT/f'{ch}_lr24.rec'),'-n','100','-M','0.01','-s','0','-o',str(prefix)]
    env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1');space(256*1024**2);now=time.monotonic();reason=None
    with log.open('x') as f:
        proc=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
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
    record={'command':cmd,'exit':code,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log),'donors':donors,'recipient_count':len(recipients),'CP_sha256':sha256(CP),'basis_sha256':sha256(base),'prep_sha256':sha256(prep)}
    try:
        if code or reason:raise ValueError('Process failed or stopped')
        files=[Path(str(prefix)+s) for s in ('.chunkcounts.out','.chunklengths.out','.mutationprobs.out','.regionchunkcounts.out','.regionsquaredchunkcounts.out')]
        if any(not f.is_file() or f.is_symlink() for f in files):raise ValueError('Missing CP output')
        saturated=matrix(files[0],donors,recipients,x['sites'])
        record.update({'validated':True,'saturated_recipient_ids':saturated,'zero_self_copy':'donors and recipients disjoint','output_sha256':{str(f):sha256(f) for f in files}})
    except Exception as e:record.update({'validated':False,'error':str(e)})
    with status.open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps({'chrom':ch,'exit':code,'validated':record['validated'],'saturated':len(record.get('saturated_recipient_ids',[])),'elapsed_seconds':record['elapsed_seconds']}))
    if not record['validated'] or record['saturated_recipient_ids']:raise SystemExit(2)

if __name__=='__main__':main()
