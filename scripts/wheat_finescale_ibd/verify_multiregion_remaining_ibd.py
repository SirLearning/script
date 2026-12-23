#!/usr/bin/env python3
"""Independently audit a remaining window's selected genotypes and controls."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('chromosome',choices=('chr1B','chr1D','chr3A','chr3B','chr3D'))
    chrom=parser.parse_args().chromosome
    ROOT=RUN/'ibd'/f'{chrom}_official_v1'
    output=ROOT/'inputs.audit.json'
    if output.exists() or output.is_symlink(): raise FileExistsError('Output exists')
    complete=json.loads((ROOT/'inputs.complete.json').read_text())
    for p,h in complete['output_sha256'].items():
        if sha(Path(p))!=h: raise ValueError(f'Changed output: {p}')
    with (RUN/'painting'/f'{chrom}_lr24.markers.tsv').open(newline='') as f:
        markers=list(csv.DictReader(f,delimiter='\t'))
    keys={(r['chrom'],r['pos'],r['id'],r['ref'],r['alt']) for r in markers}
    controls=json.loads((RUN/'ibd/controls_remaining_plan.json').read_text())
    intervals={str(int(x['target_cm'])):(x['start_bp'],x['end_bp']) for x in controls['intervals'].get(chrom,[])}
    names=['all129','donor24','donor24_phased']
    if intervals: names+=['donor24_copy1','donor24_copy4','donor24_copy1_phased','donor24_copy4_phased']
    streams={name:gzip.open(ROOT/f'{name}.vcf.gz','rt') for name in names}
    changed=collections.defaultdict(lambda:[0,0])
    source=RUN/'genotypes'/f'{chrom}_raw.vcf.gz'
    count=0
    try:
        with gzip.open(source,'rt') as raw:
            for line in raw:
                if line.startswith('#'):
                    values={name:f.readline() for name,f in streams.items()}
                    if line.startswith('#CHROM\t'):
                        head=line.rstrip('\n').split('\t'); all_ids=head[9:]
                        if values['all129']!=line: raise ValueError('All-sample header changed')
                        donor_ids=values['donor24'].rstrip('\n').split('\t')[9:]
                        if len(donor_ids)!=24 or len(set(donor_ids))!=24: raise ValueError('Donor header mismatch')
                        if any(v!=values['donor24'] for n,v in values.items() if n!='all129'): raise ValueError('Donor header inconsistency')
                        called={x:0 for x in all_ids}; homo={x:0 for x in all_ids}; het={x:0 for x in all_ids}
                    elif any(v!=line for v in values.values()): raise ValueError('VCF metadata changed')
                    continue
                r=line.rstrip('\n').split('\t')
                if tuple(r[:5]) not in keys: continue
                values={name:f.readline() for name,f in streams.items()}
                if values['all129']!=line: raise ValueError('Selected full-sample GT changed')
                source_gt=dict(zip(all_ids,r[9:]))
                bit=1<<count
                for s,gt in source_gt.items():
                    if gt!='./.': called[s]|=bit
                    if gt in ('0/0','1/1'): homo[s]|=bit
                    if gt in ('0/1','1/0'): het[s]|=bit
                expected={s:source_gt[s] for s in donor_ids}
                for mode in (['donor24']+(['donor24_copy1','donor24_copy4'] if intervals else [])):
                    derived=expected.copy()
                    if mode!='donor24':
                        label=mode[-1]
                        if intervals[label][0]<=int(r[1])<=intervals[label][1]:
                            for p in controls['pairs']:
                                a,b=p['copy_source'],p['copy_recipient']
                                changed[(label,a,b)][0]+=1
                                changed[(label,a,b)][1]+=expected[a]!=expected[b]
                                derived[b]=expected[a]
                    row=values[mode].rstrip('\n').split('\t')
                    phased=values[mode+'_phased'].rstrip('\n').split('\t')
                    if row[:9]!=r[:9] or row[9:]!=[derived[x] for x in donor_ids] or phased[:9]!=r[:9] or phased[9:]!=[derived[x].replace('/','|') for x in donor_ids]:
                        raise ValueError(f'Control or homozygous phase mismatch at {r[1]}')
                count+=1
        if any(f.read() for f in streams.values()): raise ValueError('Extra output records')
    finally:
        for f in streams.values(): f.close()
    with (ROOT/'control_changes.tsv').open(newline='') as f:
        recorded={(r['target_cm'],r['source'],r['recipient']):(int(r['sites_in_interval']),int(r['altered_gt'])) for r in csv.DictReader(f,delimiter='\t')}
    if {k:tuple(v) for k,v in changed.items()}!=recorded: raise ValueError('Altered-site audit mismatch')
    with (ROOT/'pair_callability.tsv').open(newline='') as f:
        pairs=list(csv.DictReader(f,delimiter='\t'))
    if len(pairs)!=129*128//2 or len({(r['sample1'],r['sample2']) for r in pairs})!=len(pairs):
        raise ValueError('Pair count mismatch')
    for p in pairs:
        a,b=p['sample1'],p['sample2']; joint=called[a]&called[b]
        if int(p['sites'])!=count or int(p['joint_called'])!=joint.bit_count() or int(p['joint_homozygous'])!=(homo[a]&homo[b]).bit_count() or int(p['joint_with_any_het'])!=(joint&(het[a]|het[b])).bit_count():
            raise ValueError('Pair denominator mismatch')
    if count!=len(keys) or len(keys)<100 or len(changed)!=(24 if intervals else 0): raise ValueError('Marker/control count mismatch')
    with output.open('x') as f:
        json.dump({'sites':count,'samples':len(all_ids),'donors':len(donor_ids),'pairs_checked':len(pairs),
                   'control_pair_intervals_checked':len(changed),'source_vcf_sha256':sha(source),
                   'limits':'VCF-to-derived GT comparison only; not independent PGEN validation','status':'passed'},f,indent=2)
        f.write('\n')
    print(f'Verified {chrom}: {count} sites, {len(names)} VCFs, 8256 pair denominators, {len(changed)} control intervals',flush=True)


if __name__=='__main__': main()
