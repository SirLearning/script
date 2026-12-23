#!/usr/bin/env python3
"""Freeze five map slices and three donor-control geometries without genotype access."""
import csv
import hashlib
import json
import math
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
ANCHORS=RUN.parent/'44run_finescale_ibd_pilot/official_sources/csre_qc_v2'


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    plan_path=RUN/'maps/window_plan_v1.json'
    control_path=RUN/'ibd/chr1A_controls_plan.json'
    roster_path=RUN/'design_v2/roster.tsv'
    fixed={plan_path:'d016212d56e067d05be6a415e52ef1002b771aca7a3590aa6d3990c0fea92d9b',
           control_path:'9ab9b34a47b280af84169b7b9fe1cbd581858ca1e1d59871056611b226102de0',
           roster_path:'77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63'}
    if any(sha(p)!=h for p,h in fixed.items()): raise ValueError('Frozen inputs changed')
    plan=json.loads(plan_path.read_text()); prior=json.loads(control_path.read_text())
    if len(prior['pairs'])!=12 or len({x for p in prior['pairs'] for x in (p['copy_source'],p['copy_recipient'])})!=24:
        raise ValueError('Expected fixed disjoint donor pairs')
    chromosomes=('chr1B','chr1D','chr3A','chr3B','chr3D')
    outputs=[RUN/'maps'/f'{c}.map' for c in chromosomes]+[RUN/'ibd/controls_remaining_plan.json']
    if any(p.exists() or p.is_symlink() for p in outputs): raise FileExistsError('Fresh outputs required')
    all_rows={}; map_hashes={}; intervals={}
    for c in chromosomes:
        matches=[r for r in plan['windows'] if r['chromosome']==c]
        if len(matches)!=1 or not matches[0]['window']: raise ValueError('Missing unique map window')
        entry=matches[0]; w=entry['window']; source=ANCHORS/f'{c}.anchors.tsv'
        if sha(source)!=plan['source_anchor_sha256'][c]: raise ValueError('Anchor hash changed')
        with source.open(newline='') as f:
            rows=[r for r in csv.DictReader(f,delimiter='\t') if w['start_bp']<=int(r['bp'])<=w['end_bp']]
        points=[(int(r['bp']),float(r['relative_cm'])) for r in rows]
        if len(rows)!=w['anchors'] or len({r['block'] for r in rows})!=1 or any(r['chromosome']!=c for r in rows):
            raise ValueError('Anchor inventory mismatch')
        if not points or points[0][0]!=w['start_bp'] or points[-1][0]!=w['end_bp'] or any(not math.isfinite(y) for _,y in points):
            raise ValueError('Map endpoints/nonfinite error')
        gaps=[b[0]-a[0] for a,b in zip(points,points[1:])]
        steps=[b[1]-a[1] for a,b in zip(points,points[1:])]
        span=points[-1][1]-points[0][1]
        if len(rows)<20 or points[-1][0]-points[0][0]>16000000 or span<2 or any(x<=0 or x>2000000 for x in gaps) or any(x<0 or x>2 for x in steps) or max(steps)/span>.5:
            raise ValueError('Map window fails frozen gate')
        all_rows[c]=rows
        if c.startswith('chr3'):
            center=(points[0][0]+points[-1][0])/2
            intervals[c]=[]
            for target in (1.0,4.0):
                choices=[]
                for i,a in enumerate(points):
                    for b in points[i+1:]:
                        delta=b[1]-a[1]
                        if delta>0: choices.append((round(abs(delta-target),9),abs((a[0]+b[0])/2-center),a[0],b[0],delta))
                if not choices: raise ValueError('No positive map interval')
                _,_,start,end,delta=min(choices)
                intervals[c].append({'target_cm':target,'start_bp':start,'end_bp':end,'actual_cm':delta})
    for c in chromosomes:
        path=RUN/'maps'/f'{c}.map'
        with path.open('x') as f:
            for r in all_rows[c]: f.write(f"{c}\t{r['marker']}\t{r['relative_cm']}\t{r['bp']}\n")
        map_hashes[c]=sha(path)
        entry=next(r for r in plan['windows'] if r['chromosome']==c)
        if c.startswith('chr1') and map_hashes[c]!=entry['prior_map_sha256']:
            raise ValueError('Recreated prior map differs')
    record={'source_sha256':{str(p):h for p,h in fixed.items()},'map_sha256':map_hashes,'pairs':prior['pairs'],
            'intervals':intervals,'selection':'anchor pair with smallest absolute cM error to 1 or 4, then nearest physical midpoint, then earliest coordinates',
            'limits':'Map-only choice before genotype access. Engineering copies do not validate natural IBD; 1 cM is below hap-IBD default 2 cM threshold.'}
    with outputs[-1].open('x') as f:
        json.dump(record,f,indent=2); f.write('\n')
    print('Frozen five map slices and three sets of 1/4 cM donor-control intervals',flush=True)


if __name__=='__main__': main()
