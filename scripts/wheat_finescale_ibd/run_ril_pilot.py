#!/usr/bin/env python3
"""Run one pinned UW pilot with monitored limits and a fresh prefix."""
import argparse
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import time
from ril_freeze import RUN
from ril_pilot_prepare import sha, FROZEN, TRANSFER, CHROMS

JAVA='/data/home/tusr1/miniconda3/envs/popstruct/bin/java'
JAR=RUN.parent/'44run_finescale_ibd_pilot/official_sources/ibdseq.r1206.jar'
JAR_SHA='6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1'


def size(root):
    total=0
    for directory, _, files in os.walk(root, followlinks=False):
        for name in files:
            p=Path(directory)/name
            if not p.is_symlink(): total+=p.stat().st_size
    return total


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('chrom',choices=CHROMS); parser.add_argument('width',choices=('2','5')); args=parser.parse_args()
    if Path.cwd().resolve()!=RUN.resolve(): raise RuntimeError('Wrong cwd')
    if sha(RUN/'ril/freeze.json')!=FROZEN or sha(RUN/'ril/transfer_protocol.json')!=TRANSFER or sha(JAR)!=JAR_SHA: raise ValueError('Pinned input changed')
    root=RUN/'ril/pilot_v1'; prep=json.loads((root/'prepare.json').read_text()); audit=json.loads((root/'audit.json').read_text())
    if audit['status']!='passed': raise ValueError('Audit missing')
    entry=next(x for x in prep['rows'] if x['chromosome']==args.chrom and x['block_bp']==int(args.width)*1000000)
    inp=root/f'chr{args.chrom}_{args.width}Mb.vcf.gz'
    if sha(inp)!=entry['input_sha256'] or entry['input_sites']<100: raise ValueError('Input hash or minimum site gate')
    prefix=root/f'chr{args.chrom}_{args.width}Mb_uw'; status=Path(str(prefix)+'.status.json'); log=Path(str(prefix)+'.stdout')
    if list(root.glob(prefix.name+'.*')): raise FileExistsError('Prefix already used')
    if size(RUN)>=5*2**30 or shutil.disk_usage(RUN).free<2**40: raise RuntimeError('Storage gate')
    affinity=sorted(os.sched_getaffinity(0))[:2]
    if len(affinity)<2: raise RuntimeError('Two CPUs unavailable')
    def limits():
        os.setsid(); os.sched_setaffinity(0,affinity); resource.setrlimit(resource.RLIMIT_AS,(8*2**30,8*2**30))
    command=['/usr/bin/time','-v',JAVA,'-Xmx4g','-XX:ActiveProcessorCount=2','-XX:CompressedClassSpaceSize=128m','-XX:ReservedCodeCacheSize=128m','-jar',str(JAR),f'gt={inp}',f'out={prefix}','nthreads=2']
    started=time.time(); reason=None
    with log.open('x') as stream:
        proc=subprocess.Popen(command,cwd=RUN,stdout=stream,stderr=subprocess.STDOUT,preexec_fn=limits)
        while proc.poll() is None:
            if size(RUN)>=5*2**30 or shutil.disk_usage(RUN).free<2**40:
                reason='storage gate'; os.killpg(proc.pid,signal.SIGTERM); break
            time.sleep(2)
        code=proc.wait()
    if size(RUN)>=5*2**30 or shutil.disk_usage(RUN).free<2**40: reason='storage gate after exit'
    result={'command':command,'cwd':str(RUN),'pid':proc.pid,'affinity':affinity,'returncode':code,'stop_reason':reason,'elapsed_seconds':time.time()-started,'input_sha256':sha(inp),'jar_sha256':JAR_SHA,'status':'caller exit zero; outputs not yet audited' if code==0 and reason is None else 'failed'}
    with status.open('x') as stream: json.dump(result,stream,indent=2); stream.write('\n')
    print(json.dumps(result),flush=True)
    if result['status']=='failed': raise SystemExit(1)


if __name__=='__main__': main()
