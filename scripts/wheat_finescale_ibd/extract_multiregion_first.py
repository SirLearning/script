#!/usr/bin/env python3
"""Extract and audit the frozen 129-line 1A window without call filtering."""
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
PREV = RUN.parent / '51run_finescale_ibd_multichrom'
OLD = RUN.parent / '44run_finescale_ibd_pilot'
SOURCE = Path('/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered/chr1A.plink2')
PLINK = '/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2'


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def source_stats(prior):
    for suffix in ('.pgen','.pvar','.psam'):
        p=Path(str(SOURCE)+suffix)
        st=p.stat()
        if not stat.S_ISREG(st.st_mode):
            raise ValueError(f'Nonregular source {p}')
        current={'size':st.st_size,'mtime_ns':st.st_mtime_ns,'ctime_ns':st.st_ctime_ns,'dev':st.st_dev,'ino':st.st_ino}
        if prior['source'][str(p)]['stat']!=current:
            raise ValueError(f'Prior source stat differs: {p}')
    psam=Path(str(SOURCE)+'.psam')
    if sha(psam)!=prior['source'][str(psam)]['sha256']:
        raise ValueError('PSAM hash differs from prior plan')


def main():
    roster=RUN/'design_v2/roster.tsv'
    plan=RUN/'maps/window_plan_v1.json'
    prior_path=PREV/'painting/projection_full_v3/plan.json'
    if sha(roster)!='77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63':
        raise ValueError('Roster hash mismatch')
    if sha(plan)!='d016212d56e067d05be6a415e52ef1002b771aca7a3590aa6d3990c0fea92d9b':
        raise ValueError('Map plan hash mismatch')
    if sha(prior_path)!='dc9f60cd1254372a553991594bc995a823792440e4cf88545fca21b43ec4ae56':
        raise ValueError('Prior source provenance plan hash mismatch')
    prior=json.loads(prior_path.read_text())
    source_stats(prior)
    with roster.open(newline='') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    ids=[r['sample'] for r in rows]
    if len(ids)!=129 or len(set(ids))!=129:
        raise ValueError('Expected 129 unique frozen samples')
    with Path(str(SOURCE)+'.psam').open(newline='') as f:
        samples=list(csv.DictReader(f,delimiter='\t'))
    source_ids=[r['#IID'] for r in samples]
    if len(source_ids)!=len(set(source_ids)) or not set(ids)<=set(source_ids):
        raise ValueError('Missing/duplicate source PSAM IDs')
    map_plan=json.loads(plan.read_text())
    entries=[r for r in map_plan['windows'] if r['chromosome']=='chr1A']
    if len(entries)!=1:
        raise ValueError('Missing unique 1A window')
    entry=entries[0]
    anchor=OLD/'official_sources/csre_qc_v2/chr1A.anchors.tsv'
    mapping=PREV/'maps/chr1A.map'
    if sha(anchor)!=map_plan['source_anchor_sha256']['chr1A'] or sha(mapping)!=entry['prior_map_sha256']:
        raise ValueError('Map source hash mismatch')
    window=entry['window']
    if (window['start_bp'],window['end_bp'])!=(564138903,580094227):
        raise ValueError('Unexpected frozen coordinates')
    if shutil.disk_usage(RUN).free<1024**4:
        raise RuntimeError('Free space below 1 TiB')
    used=sum((Path(root)/n).stat().st_size for root,_,files in os.walk(RUN) for n in files)
    if used>int(9*1024**3):
        raise RuntimeError('Run near 10 GiB budget')
    dest=RUN/'genotypes'
    dest.mkdir()
    keep=dest/'roster.keep'
    with keep.open('x') as f:
        f.write('#IID\n')
        f.writelines(i+'\n' for i in ids)
    if set(keep.read_text().splitlines()[1:])!=set(ids):
        raise ValueError('Generated keep mismatch')
    prefix=dest/'chr1A_raw'
    command=[PLINK,'--pfile',str(SOURCE),'--allow-extra-chr','--chr','chr1A',
             '--from-bp',str(window['start_bp']),'--to-bp',str(window['end_bp']),
             '--keep',str(keep),'--snps-only','just-acgt','--max-alleles','2',
             '--export','vcf','bgz','--threads','2','--memory','6000','--out',str(prefix)]
    with (dest/'extract.stdout').open('x') as f:
        result=subprocess.run(['/usr/bin/time','-v']+command,cwd=RUN,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'PLINK exit {result.returncode}; retain partial outputs')
    source_stats(prior)
    counts=collections.Counter()
    per_sample={}
    n=0
    header=None
    previous=0
    variant_ids=set()
    duplicate_ids=0
    vcf=Path(str(prefix)+'.vcf.gz')
    with gzip.open(vcf,'rt') as f:
        for line in f:
            if line.startswith('#CHROM\t'):
                if header is not None:
                    raise ValueError('Repeated VCF header')
                header=line.rstrip('\n').split('\t')[9:]
                if len(header)!=129 or len(set(header))!=129 or set(header)!=set(ids):
                    raise ValueError('VCF roster mismatch')
                per_sample={i:collections.Counter() for i in header}
            elif line.startswith('#'):
                if n:
                    raise ValueError('Header after data')
            else:
                r=line.rstrip('\n').split('\t')
                if header is None or len(r)!=138 or r[0]!='chr1A' or r[8]!='GT' or len(r[3])!=1 or len(r[4])!=1 or r[3] not in 'ACGT' or r[4] not in 'ACGT' or r[3]==r[4]:
                    raise ValueError('Unexpected record width, chromosome or allele')
                pos=int(r[1])
                if not window['start_bp']<=pos<=window['end_bp'] or pos<=previous:
                    raise ValueError('Position outside window or duplicate/unsorted')
                previous=pos
                if r[2] in variant_ids:
                    duplicate_ids+=1
                variant_ids.add(r[2])
                for sample,gt in zip(header,r[9:]):
                    if gt not in ('0/0','0/1','1/0','1/1','./.'):
                        raise ValueError(f'Unexpected phased, partial or invalid GT at {pos} {sample}')
                    counts[gt]+=1
                    per_sample[sample][gt]+=1
                n+=1
    if header is None or n==0 or sum(counts.values())!=129*n:
        raise ValueError('Missing header, empty VCF or denominator mismatch')
    with (dest/'chr1A_gt_qc.tsv').open('x',newline='') as f:
        fields=['sample','sites','hom_ref','het','hom_alt','missing']
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t')
        w.writeheader()
        for sample in header:
            x=per_sample[sample]
            w.writerow({'sample':sample,'sites':n,'hom_ref':x['0/0'],'het':x['0/1']+x['1/0'],'hom_alt':x['1/1'],'missing':x['./.']})
    report={'chromosome':'chr1A','coordinates':[window['start_bp'],window['end_bp']],
            'samples':129,'sample_order':header,'records':n,'gt_counts':dict(counts),'duplicate_variant_ids':duplicate_ids,
            'vcf_sha256':sha(vcf),'roster_sha256':sha(roster),'keep_sha256':sha(keep),'map_sha256':sha(mapping),
            'anchor_sha256':sha(anchor),'plan_sha256':sha(plan),'source_prior_plan_sha256':sha(prior_path),
            'source_fingerprints':prior['source'],'source_fingerprint_note':'PGEN/PVAR full SHA from prior verified plan; all stat fields match before and after extraction; PSAM SHA rechecked now.',
            'command':command,'status':'complete; PLINK-exported unphased hardcalls; no missingness/MAF filter or imputation'}
    with (dest/'chr1A.complete.json').open('x') as f:
        json.dump(report,f,indent=2)
        f.write('\n')
    print(f'chr1A: {n} records, 129 samples, {duplicate_ids} duplicate IDs; complete',flush=True)


if __name__=='__main__':
    main()
