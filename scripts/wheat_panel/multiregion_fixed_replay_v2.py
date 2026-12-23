#!/usr/bin/env python3
"""Replay fixed 1A directional CP using explicit -f 0 0 and compare cells."""
import json
import math
import os
import signal
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_lr24_cp import CP,limit,space

PLAN=PAINT/'chr1A_lr24_directional_v2_plan.json'
EXPECTED='006e9ce82a1203b323ddeefa0678fb2c318618435013271c4c04d9d1a9607b4d'

def main():
    if sha256(PLAN)!=EXPECTED: raise ValueError('Changed replay plan')
    plan=json.loads(PLAN.read_text()); argv=plan['fixed_replay_argv']; prev=PAINT/'chr1A_lr24_fixed.status.json'
    if sha256(CP)!=plan['CP_sha256'] or sha256(prev)!=plan['fixed_status_sha256']:raise ValueError('Changed CP or prior status')
    original=PAINT/'chr1A_lr24_fixed.chunkcounts.out'
    if sha256(original)!=plan['fixed_matrix_sha256']:raise ValueError('Changed old matrix')
    old=json.loads(prev.read_text());prep=json.loads((PAINT/'chr1A_lr24.cp_input.json').read_text())
    for p,h in (prep['input_sha256']|prep['output_sha256']).items():
        if sha256(Path(p))!=h:raise ValueError('Changed prepared input')
    fi=argv.index('-f')
    if argv[fi+2:fi+4]!=['0','0'] or argv[argv.index('-o')+1]!=str(PAINT/'chr1A_lr24_fixed_replay_v2'):raise ValueError('Wrong explicit range or output')
    prefix=PAINT/'chr1A_lr24_fixed_replay_v2';log=Path(str(prefix)+'.stdout'); status=Path(str(prefix)+'.status.json')
    if list(PAINT.glob(prefix.name+'*')):raise FileExistsError('Existing replay output')
    space(256*1024**2);env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1');now=time.monotonic();reason=None
    with log.open('x') as out:
        proc=subprocess.Popen(argv,stdout=out,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,start_new_session=True)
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
    record={'command':argv,'exit':code,'space_stop':reason,'elapsed_seconds':time.monotonic()-now,'stdout_sha256':sha256(log),'plan_sha256':sha256(PLAN)}
    try:
        if code or reason:raise ValueError('Replay failed or stopped')
        new=Path(str(prefix)+'.chunkcounts.out')
        a=original.read_text().splitlines();b=new.read_text().splitlines()
        if len(a)!=len(b) or a[0]!=b[0]:raise ValueError('Row count or donor header mismatch')
        diff=0.0
        for x,y in zip(a[1:],b[1:]):
            p=x.split();q=y.split()
            if len(p)!=len(q) or p[0]!=q[0]:raise ValueError('Recipient row/order mismatch')
            for u,v in zip(p[1:],q[1:]):
                z,w=float(u),float(v)
                if not math.isfinite(z) or not math.isfinite(w):raise ValueError('Nonfinite value')
                diff=max(diff,abs(z-w))
        if diff>1e-6:raise ValueError('Cell difference exceeds 1e-6')
        record.update({'validated':True,'recipients':len(a)-1,'max_abs_difference':diff,'matrix_sha256':sha256(new),'identical_bytes':sha256(new)==sha256(original)})
    except Exception as e:record.update({'validated':False,'error':str(e)})
    with status.open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps({k:record.get(k) for k in ('exit','validated','recipients','max_abs_difference','identical_bytes','error')}))
    if not record['validated']:raise SystemExit(2)

if __name__=='__main__':main()
