#!/usr/bin/env python3
"""Freeze three prior-map windows and three independent non-overlap windows."""
import csv
import hashlib
import json
import math
from pathlib import Path

from plan_multichrom import select_window

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
PREV = RUN.parent / '51run_finescale_ibd_multichrom'
ANCHORS = RUN.parent / '44run_finescale_ibd_pilot/official_sources/csre_qc_v2'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    output = RUN / 'maps/window_plan_v1.json'
    if output.exists() or output.is_symlink():
        raise FileExistsError('Fresh plan required')
    prior_path = PREV / 'map_window_plan_v2.json'
    prior = json.loads(prior_path.read_text())
    selected = {r['chromosome']:r['window'] for r in prior['windows'] if r['status']=='selected'}
    result=[]
    anchor_hashes={}
    for sg in 'ABD':
        old=f'chr1{sg}'
        source=ANCHORS/f'{old}.anchors.tsv'
        anchor_hashes[old]=sha(source)
        if anchor_hashes[old] != prior['source_anchor_sha256'][old]:
            raise ValueError(f'Prior anchor changed: {old}')
        result.append({'chromosome':old,'role':'prior_51run_chr1','window':selected[old],
                       'prior_map':str(PREV/'maps'/f'{old}.map'),'prior_map_sha256':sha(PREV/'maps'/f'{old}.map')})
        chrom=f'chr3{sg}'
        source=ANCHORS/f'{chrom}.anchors.tsv'
        anchor_hashes[chrom]=sha(source)
        if anchor_hashes[chrom] != prior['source_anchor_sha256'][chrom]:
            raise ValueError(f'Prior anchor changed: {chrom}')
        rows=[]
        seen=set()
        with source.open(newline='') as f:
            for r in csv.DictReader(f,delimiter='\t'):
                pos, cm, block=int(r['bp']),float(r['relative_cm']),int(r['block'])
                if r['chromosome'] != chrom or r['marker'] in seen or not math.isfinite(cm):
                    raise ValueError('Invalid anchor record')
                if rows and (block<rows[-1][2] or (block==rows[-1][2] and (pos<=rows[-1][0] or cm<rows[-1][1]))):
                    raise ValueError('Unsorted map')
                seen.add(r['marker'])
                rows.append((pos,cm,block))
        excluded=(selected[chrom]['start_bp'],selected[chrom]['end_bp'])
        choice=select_window(rows,exclude=excluded)
        if choice and not (choice['end_bp']<excluded[0] or choice['start_bp']>excluded[1]):
            raise ValueError('Unexpected window overlap')
        result.append({'chromosome':chrom,'role':'new_nonoverlap_chr3',
                       'excluded_51run_bp':list(excluded),'window':choice,
                       'status':'selected' if choice else 'no_eligible_window'})
    with output.open('x') as f:
        json.dump({'purpose':'map-only preregistration; no genotype evidence',
                   'selection':'chr1 uses frozen 51run windows; chr3 uses the same exhaustive max genetic span ranking, <=16Mb, >=20 anchors, >=2cM, each step <=2Mb and <=2cM, maximum step <=50% of span; chr3 excludes prior 51run window, and does not overlap 44run chr1 windows',
                   'target':'prefer >=4cM; no change after genotype outcomes',
                   'prior_plan_sha256':sha(prior_path),'source_audit_sha256':sha(ANCHORS/'csre_audit.json'),
                   'source_anchor_sha256':anchor_hashes,'windows':result},f,indent=2,allow_nan=False)
        f.write('\n')
    print('Frozen 3 prior chr1 and 3 nonoverlapping chr3 map-only windows',flush=True)


if __name__=='__main__':
    main()
