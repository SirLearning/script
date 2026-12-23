#!/usr/bin/env python3
"""Prepare audited same-site inputs for a frozen remaining window."""
import argparse
import collections
import contextlib
import csv
import gzip
import hashlib
import json
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):
            h.update(b)
    return h.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('chromosome',choices=('chr1B','chr1D','chr3A','chr3B','chr3D'))
    chrom=parser.parse_args().chromosome
    OUT=RUN/'ibd'/f'{chrom}_official_v1'
    roster=RUN/'design_v2/roster.tsv'
    mask=RUN/'painting'/f'{chrom}_lr24.markers.tsv'
    raw=RUN/'genotypes'/f'{chrom}_raw.vcf.gz'
    controls=RUN/'ibd/controls_remaining_plan.json'
    basis=RUN/'painting'/f'{chrom}_lr24.basis.json'
    expected={roster:'77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63',
              controls:'de8d20c62e4b03adf6c3d266d80b51aa2eaf0136806d425fcd10d2c21875a2cc'}
    if any(sha(p)!=h for p,h in expected.items()):
        raise ValueError('Frozen source hash mismatch')
    qc=json.loads(basis.read_text())
    completion=RUN/'genotypes'/f'{chrom}_complete.json'
    extracted=json.loads(completion.read_text())
    if qc['pass'] is not True or qc['chromosome']!=chrom or qc['marker_sha256']!=sha(mask) or qc['input_sha256'].get(str(raw))!=sha(raw) or extracted['vcf_sha256']!=sha(raw):
        raise ValueError('Marker gate mismatch')
    for path,digest in qc['input_sha256'].items():
        if sha(Path(path))!=digest: raise ValueError(f'Basis input changed: {path}')
    expected.update({mask:sha(mask),raw:sha(raw),basis:sha(basis),completion:sha(completion)})
    with roster.open(newline='') as f:
        roster_rows=list(csv.DictReader(f,delimiter='\t'))
    ids={r['sample'] for r in roster_rows}
    donors={r['sample'] for r in roster_rows if r['role']=='LR_donor'}
    if len(roster_rows)!=129 or len(ids)!=129 or len(donors)!=24:
        raise ValueError('Frozen roster mismatch')
    with mask.open(newline='') as f:
        markers=list(csv.DictReader(f,delimiter='\t'))
    keys=[(r['chrom'],r['pos'],r['id'],r['ref'],r['alt']) for r in markers]
    if len(keys)!=qc['counts']['retained'] or len(keys)<100 or len(set(keys))!=len(keys) or len({(x[0],x[1]) for x in keys})!=len(keys) or any(x[0]!=chrom for x in keys):
        raise ValueError('Marker manifest mismatch')
    keyset=set(keys)
    control=json.loads(controls.read_text())
    if {x for p in control['pairs'] for x in (p['copy_source'],p['copy_recipient'])}!=donors:
        raise ValueError('Control donor mismatch')
    intervals={str(int(r['target_cm'])):(r['start_bp'],r['end_bp']) for r in control['intervals'].get(chrom,[])}
    if chrom.startswith('chr3') and set(intervals)!={'1','4'}:
        raise ValueError('Missing fixed intervals')
    if chrom.startswith('chr1') and intervals:
        raise ValueError('Unexpected control interval')
    if OUT.exists() or OUT.is_symlink():
        raise FileExistsError('Fresh output directory required')
    OUT.mkdir()
    names=['all129','donor24','donor24_phased']
    if intervals: names+=['donor24_copy1','donor24_copy4','donor24_copy1_phased','donor24_copy4_phased']
    paths={name:OUT/f'{name}.vcf.gz' for name in names}
    counts=collections.Counter()
    changes=collections.defaultdict(lambda:[0,0])
    called={x:0 for x in ids}
    homo={x:0 for x in ids}
    het={x:0 for x in ids}
    seen=[]
    header=None
    with contextlib.ExitStack() as stack, gzip.open(raw,'rt') as inp:
        outs={name:stack.enter_context(gzip.GzipFile(fileobj=stack.enter_context(path.open('xb')),mode='wb',mtime=0)) for name,path in paths.items()}
        for line in inp:
            if line.startswith('#CHROM\t'):
                if header is not None:
                    raise ValueError('Repeated header')
                columns=line.rstrip('\n').split('\t')
                header=columns[9:]
                if len(header)!=129 or len(set(header))!=129 or set(header)!=ids:
                    raise ValueError('VCF roster mismatch')
                ix={x:i for i,x in enumerate(header)}
                ordered_donors=[x for x in header if x in donors]
                prefix='\t'.join(columns[:9]+ordered_donors)+'\n'
                outs['all129'].write(line.encode())
                for name in outs:
                    if name!='all129': outs[name].write(prefix.encode())
                continue
            if line.startswith('#'):
                for out in outs.values(): out.write(line.encode())
                continue
            r=line.rstrip('\n').split('\t')
            if header is None or len(r)!=138:
                raise ValueError('Invalid source VCF row')
            key=tuple(r[:5])
            if key not in keyset: continue
            if r[8]!='GT': raise ValueError('Unexpected GT format')
            gts=r[9:]
            if any(x not in ('0/0','0/1','1/0','1/1','./.') for x in gts):
                raise ValueError('Invalid or phased GT')
            if any(gts[ix[x]] not in ('0/0','1/1') for x in donors):
                raise ValueError('Training donor not complete homozygous')
            bit=1<<len(seen)
            for x,gt in zip(header,gts):
                if gt!='./.': called[x]|=bit
                if gt in ('0/0','1/1'): homo[x]|=bit
                if gt in ('0/1','1/0'): het[x]|=bit
            outs['all129'].write(line.encode())
            original={x:gts[ix[x]] for x in ordered_donors}
            versions={'donor24':original}
            pos=int(r[1])
            for label in intervals:
                altered=original.copy()
                if intervals[label][0]<=pos<=intervals[label][1]:
                    for pair in control['pairs']:
                        src,dst=pair['copy_source'],pair['copy_recipient']
                        changes[(label,src,dst)][0]+=1
                        changes[(label,src,dst)][1]+=original[src]!=original[dst]
                        altered[dst]=original[src]
                versions['donor24_copy'+label]=altered
            for name,values in versions.items():
                outrow='\t'.join(r[:9]+[values[x] for x in ordered_donors])+'\n'
                outs[name].write(outrow.encode())
                phased='\t'.join(r[:9]+[values[x].replace('/','|') for x in ordered_donors])+'\n'
                outs[name+'_phased'].write(phased.encode())
            seen.append(key)
    if header is None or seen!=keys:
        raise ValueError('Source records differ from ordered marker mask')
    with (OUT/'pair_callability.tsv').open('x',newline='') as f:
        fields=['sample1','sample2','sites','joint_called','joint_homozygous','joint_with_any_het']
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t'); w.writeheader()
        ordered=sorted(ids)
        for i,a in enumerate(ordered):
            for b in ordered[i+1:]:
                joint=called[a]&called[b]
                w.writerow({'sample1':a,'sample2':b,'sites':len(keys),'joint_called':joint.bit_count(),
                            'joint_homozygous':(homo[a]&homo[b]).bit_count(),
                            'joint_with_any_het':(joint&(het[a]|het[b])).bit_count()})
    with (OUT/'control_changes.tsv').open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['target_cm','source','recipient','sites_in_interval','altered_gt'])
        for (label,src,dst),(sites,changed) in sorted(changes.items()):
            w.writerow([label,src,dst,sites,changed])
    with (OUT/'inputs.complete.json').open('x') as f:
        json.dump({'samples':129,'donors':24,'markers':len(keys),'source_sha256':{str(p):h for p,h in expected.items()},
                   'output_sha256':{str(p):sha(p) for p in paths.values()},'chromosome':chrom,'controls':'12 fixed donor pairs with distinct 1/4 cM homozygous copies' if intervals else 'none: baseline only',
                   'callability':'called and homozygous marker bitsets, no callable-base inference','status':'complete'},f,indent=2)
        f.write('\n')
    print(f'{chrom}: 129 samples, 24 complete homozygous donors, {len(keys)} sites; inputs complete',flush=True)


if __name__=='__main__':
    main()
