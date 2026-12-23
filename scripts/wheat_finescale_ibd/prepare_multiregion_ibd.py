#!/usr/bin/env python3
"""Create same-site unphased and donor-homozygote engineering inputs."""
import collections
import contextlib
import csv
import gzip
import hashlib
import json
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OUT=RUN/'ibd/chr1A_official_v1'


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):
            h.update(b)
    return h.hexdigest()


def main():
    roster=RUN/'design_v2/roster.tsv'
    mask=RUN/'painting/chr1A_lr24.markers.tsv'
    raw=RUN/'genotypes/chr1A_raw.vcf.gz'
    controls=RUN/'ibd/chr1A_controls_plan.json'
    basis=RUN/'painting/chr1A_basis.summary.json'
    expected={roster:'77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63',
              mask:'edb4fbcbd5b99ac0f2b0cf9aa357403116ab613eba6d4b98b0241a3c5f6f2ad5',
              raw:'d2bda9e0cb211eba7e5a9b24991058d852f1c91899a73ff4114a8330fa4332e3',
              controls:'9ab9b34a47b280af84169b7b9fe1cbd581858ca1e1d59871056611b226102de0'}
    if any(sha(p)!=h for p,h in expected.items()):
        raise ValueError('Frozen source hash mismatch')
    qc=json.loads(basis.read_text())['bases']['lr24']
    if qc['pass'] is not True or qc['marker_sha256']!=expected[mask]:
        raise ValueError('Marker gate mismatch')
    with roster.open(newline='') as f:
        roster_rows=list(csv.DictReader(f,delimiter='\t'))
    ids={r['sample'] for r in roster_rows}
    donors={r['sample'] for r in roster_rows if r['role']=='LR_donor'}
    if len(roster_rows)!=129 or len(ids)!=129 or len(donors)!=24:
        raise ValueError('Frozen roster mismatch')
    with mask.open(newline='') as f:
        markers=list(csv.DictReader(f,delimiter='\t'))
    keys=[(r['chrom'],r['pos'],r['id'],r['ref'],r['alt']) for r in markers]
    if len(keys)!=12843 or len(set(keys))!=len(keys) or len({(x[0],x[1]) for x in keys})!=len(keys):
        raise ValueError('Marker manifest mismatch')
    keyset=set(keys)
    control=json.loads(controls.read_text())
    if {x for p in control['pairs'] for x in (p['copy_source'],p['copy_recipient'])}!=donors:
        raise ValueError('Control donor mismatch')
    intervals={str(int(r['target_cm'])):(r['start_bp'],r['end_bp']) for r in control['intervals']}
    if set(intervals)!={'1','4'}:
        raise ValueError('Missing fixed intervals')
    if OUT.exists() or OUT.is_symlink():
        raise FileExistsError('Fresh output directory required')
    OUT.mkdir()
    paths={name:OUT/f'{name}.vcf.gz' for name in ('all129','donor24','donor24_copy1','donor24_copy4','donor24_phased','donor24_copy1_phased','donor24_copy4_phased')}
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
            for label in ('1','4'):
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
                   'output_sha256':{str(p):sha(p) for p in paths.values()},'controls':'12 fixed donor pairs; copy homozygous calls only within frozen interval; distinct 1cM and 4cM outputs',
                   'callability':'called and homozygous marker bitsets, no callable-base inference','status':'complete'},f,indent=2)
        f.write('\n')
    print('129 samples, 24 complete homozygous donors, 12843 sites; control inputs complete',flush=True)


if __name__=='__main__':
    main()
