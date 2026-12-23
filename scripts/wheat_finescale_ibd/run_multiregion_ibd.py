#!/usr/bin/env python3
"""Run seven pinned official 1A caller jobs on audited same-site inputs."""
import hashlib
import json
from pathlib import Path
import subprocess

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OLD=RUN.parent/'44run_finescale_ibd_pilot'
ROOT=RUN/'ibd/chr1A_official_v1'
MAP=RUN.parent/'51run_finescale_ibd_multichrom/maps/chr1A.map'
JAVA='/data/home/tusr1/miniconda3/envs/popstruct/bin/java'


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()


def main():
    uw=OLD/'official_sources/ibdseq.r1206.jar'
    hap=OLD/'hap_ibd_official_a3fdd2d/hap-ibd.jar'
    if sha(uw)!='6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1' or sha(hap)!='88a9565c0499d9f6840d6cdef56fe2b052cc4ac0ebaaacfe52d7a9a5e2f2d9a0':
        raise ValueError('Caller binary changed')
    if sha(MAP)!='d3a0034d8fffed017754b6bf816e4963af0a61857da95763e1d747ee047f1bde':
        raise ValueError('Map changed')
    inputs=json.loads((ROOT/'inputs.complete.json').read_text())
    audit=json.loads((ROOT/'inputs.audit.json').read_text())
    if audit['status']!='passed' or audit['samples']!=129 or audit['donors']!=24 or audit['sites']!=12843:
        raise ValueError('Input audit missing or invalid')
    for path,digest in inputs['output_sha256'].items():
        if sha(Path(path))!=digest: raise ValueError(f'Input changed: {path}')
    args=['-Xmx4g','-XX:ActiveProcessorCount=2','-XX:CompressedClassSpaceSize=128m','-XX:ReservedCodeCacheSize=128m']
    jobs=[]
    for name in ('all129','donor24','donor24_copy1','donor24_copy4'):
        prefix=ROOT/(name+'_uw')
        jobs.append((name+'_uw',[JAVA,*args,'-jar',str(uw),f'gt={ROOT/(name+".vcf.gz")}',f'out={prefix}','nthreads=2']))
    for name in ('donor24','donor24_copy1','donor24_copy4'):
        prefix=ROOT/(name+'_hap')
        jobs.append((name+'_hap',[JAVA,*args,'-jar',str(hap),f'gt={ROOT/(name+"_phased.vcf.gz")}',f'map={MAP}',f'out={prefix}','nthreads=2']))
    for name,command in jobs:
        if list(ROOT.glob(name+'.*')):
            raise FileExistsError(f'Output prefix exists: {name}')
        with (ROOT/(name+'.stdout')).open('x') as f:
            result=subprocess.run(['/usr/bin/time','-v']+command,cwd=RUN,stdout=f,stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'{name} exit {result.returncode}; retain partial output')
        print(name,'exit 0',flush=True)
    with (ROOT/'calls.complete.json').open('x') as f:
        json.dump({'jobs':[{'name':n,'command':c} for n,c in jobs],
                   'uw_sha256':sha(uw),'hap_sha256':sha(hap),'map_sha256':sha(MAP),
                   'inputs_audit_sha256':sha(ROOT/'inputs.audit.json'),'status':'all processes exit zero; result audit pending'},f,indent=2)
        f.write('\n')


if __name__=='__main__': main()
