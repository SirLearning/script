#!/usr/bin/env python3
"""Serial, fresh-prefix export of one frozen 129-sample multi-region window."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import stat
import subprocess
import time

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
PGEN=Path('/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered')
PLINK='/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2'


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()


def fingerprint(p):
    s=p.stat()
    if not stat.S_ISREG(s.st_mode): raise ValueError(f'Nonregular source: {p}')
    return {'size':s.st_size,'mtime_ns':s.st_mtime_ns,'ctime_ns':s.st_ctime_ns,'dev':s.st_dev,'ino':s.st_ino}


def disk_guard():
    total=sum((Path(root)/name).stat().st_size for root,_,files in os.walk(RUN) for name in files)
    if shutil.disk_usage(RUN).free<1024**4 or total>9*1024**3:
        raise RuntimeError(f'Disk floor/cap: run bytes {total}; preserve 1 GiB reserve')


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('chromosome',choices=('chr1B','chr1D','chr3A','chr3B','chr3D'))
    chrom=p.parse_args().chromosome
    roster=RUN/'design_v2/roster.tsv'; plan=RUN/'maps/window_plan_v1.json'; controls=RUN/'ibd/controls_remaining_plan.json'
    fixed={roster:'77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63',
           plan:'d016212d56e067d05be6a415e52ef1002b771aca7a3590aa6d3990c0fea92d9b',
           controls:'de8d20c62e4b03adf6c3d266d80b51aa2eaf0136806d425fcd10d2c21875a2cc'}
    if any(sha(path)!=digest for path,digest in fixed.items()): raise ValueError('Frozen input changed')
    mapping=RUN/'maps'/f'{chrom}.map'; cf=json.loads(controls.read_text())
    if sha(mapping)!=cf['map_sha256'][chrom]: raise ValueError('Frozen map changed')
    entries=[r for r in json.loads(plan.read_text())['windows'] if r['chromosome']==chrom]
    if len(entries)!=1 or not entries[0]['window']: raise ValueError('Invalid map selection')
    w=entries[0]['window']
    with roster.open(newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
    ids=[r['sample'] for r in rows]
    if len(ids)!=129 or len(set(ids))!=129: raise ValueError('Unexpected roster')
    keep=RUN/'genotypes/roster.keep'
    kept=[x for x in keep.read_text().splitlines() if x and not x.startswith('#')]
    if len(kept)!=129 or len(set(kept))!=129 or set(kept)!=set(ids): raise ValueError('Keep mismatch')
    prefix=RUN/'genotypes'/f'{chrom}_raw'
    outputs=[Path(str(prefix)+x) for x in ('.vcf.gz','.log')]+[RUN/'genotypes'/f'{chrom}_{x}' for x in ('extract.stdout','gt_qc.tsv','complete.json')]
    if any(x.exists() or x.is_symlink() for x in outputs): raise FileExistsError('Output or partial output exists')
    disk_guard(); start=time.monotonic()
    paths=[PGEN/(f'{chrom}.plink2'+suffix) for suffix in ('.pgen','.pvar','.psam')]
    before={str(x):fingerprint(x) for x in paths}
    source_hashes={str(x):sha(x) for x in paths}
    if any(fingerprint(x)!=before[str(x)] for x in paths): raise ValueError('Source changed during hashing')
    hash_seconds=time.monotonic()-start
    with paths[2].open(newline='') as f: psam=list(csv.DictReader(f,delimiter='\t'))
    source_ids=[r['#IID'] for r in psam]
    if len(source_ids)!=len(set(source_ids)) or not set(ids)<=set(source_ids): raise ValueError('PSAM join mismatch')
    command=[PLINK,'--pfile',str(PGEN/f'{chrom}.plink2'),'--allow-extra-chr','--chr',chrom,
             '--from-bp',str(w['start_bp']),'--to-bp',str(w['end_bp']),'--keep',str(keep),
             '--snps-only','just-acgt','--max-alleles','2','--export','vcf','bgz',
             '--threads','2','--memory','6000','--out',str(prefix)]
    disk_guard(); exported=time.monotonic()
    with (RUN/'genotypes'/f'{chrom}_extract.stdout').open('x') as f:
        result=subprocess.run(['/usr/bin/time','-v']+command,cwd=RUN,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode: raise RuntimeError(f'PLINK exit {result.returncode}; preserve partial output')
    export_seconds=time.monotonic()-exported
    if any(fingerprint(x)!=before[str(x)] for x in paths): raise ValueError('Source changed during export')
    validate_start=time.monotonic(); vcf=Path(str(prefix)+'.vcf.gz')
    counts=collections.Counter(); per_sample={}; n=0; previous=0; header=None; seen=set(); duplicate_ids=0
    with gzip.open(vcf,'rt') as f:
        for line in f:
            if line.startswith('#CHROM\t'):
                if header is not None: raise ValueError('Repeated header')
                header=line.rstrip('\n').split('\t')[9:]
                if len(header)!=129 or len(set(header))!=129 or set(header)!=set(ids): raise ValueError('VCF sample mismatch')
                per_sample={x:collections.Counter() for x in header}
            elif line.startswith('#'):
                if n: raise ValueError('Header after data')
            else:
                r=line.rstrip('\n').split('\t')
                if header is None or len(r)!=138 or r[0]!=chrom or r[8]!='GT' or len(r[3])!=1 or len(r[4])!=1 or r[3] not in 'ACGT' or r[4] not in 'ACGT' or r[3]==r[4]:
                    raise ValueError('Invalid chromosome, allele, format or width')
                pos=int(r[1])
                if not w['start_bp']<=pos<=w['end_bp'] or pos<=previous: raise ValueError('Unsorted, duplicate or out-of-range position')
                previous=pos
                if r[2] in seen: duplicate_ids+=1
                seen.add(r[2])
                for sample,gt in zip(header,r[9:]):
                    if gt not in ('0/0','0/1','1/0','1/1','./.'): raise ValueError(f'Invalid/phased GT: {chrom} {pos} {sample}')
                    counts[gt]+=1; per_sample[sample][gt]+=1
                n+=1
    if header is None or n==0 or sum(counts.values())!=129*n: raise ValueError('Empty export or denominator mismatch')
    with (RUN/'genotypes'/f'{chrom}_gt_qc.tsv').open('x',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['sample','sites','hom_ref','het','hom_alt','missing'],delimiter='\t'); writer.writeheader()
        for sample in header:
            x=per_sample[sample]; writer.writerow({'sample':sample,'sites':n,'hom_ref':x['0/0'],'het':x['0/1']+x['1/0'],'hom_alt':x['1/1'],'missing':x['./.']})
    vcf_hash=sha(vcf)
    report={'chromosome':chrom,'coordinates':[w['start_bp'],w['end_bp']],'samples':129,'sample_order':header,'records':n,
            'gt_counts':dict(counts),'duplicate_variant_ids':duplicate_ids,'vcf_sha256':vcf_hash,
            'roster_sha256':fixed[roster],'plan_sha256':fixed[plan],'controls_sha256':fixed[controls],'map_sha256':sha(mapping),
            'source_sha256':source_hashes,'source_stat_before_after':before,'hash_seconds':hash_seconds,'export_seconds':export_seconds,
            'validation_seconds':time.monotonic()-validate_start,'self_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'command':command,'limits':'PLINK export, no independent PGEN implementation, no missingness/MAF filter or imputation',
            'status':'complete'}
    with (RUN/'genotypes'/f'{chrom}_complete.json').open('x') as f: json.dump(report,f,indent=2); f.write('\n')
    print(chrom,n,'records, 129 IDs, source hashes verified, complete',flush=True)


if __name__=='__main__': main()
