#!/usr/bin/env python3
"""Freeze donor-only pairs and map-based planted intervals without calling IBD."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
PREV=RUN.parent/'51run_finescale_ibd_multichrom'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    roster=RUN/'design_v2/roster.tsv'
    plan=RUN/'maps/window_plan_v1.json'
    vcf_report=RUN/'genotypes/chr1A.complete.json'
    mapping=PREV/'maps/chr1A.map'
    expected={roster:'77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63',
              plan:'d016212d56e067d05be6a415e52ef1002b771aca7a3590aa6d3990c0fea92d9b',
              mapping:'d3a0034d8fffed017754b6bf816e4963af0a61857da95763e1d747ee047f1bde'}
    if any(sha(p)!=h for p,h in expected.items()):
        raise ValueError('Frozen source hash changed')
    report=json.loads(vcf_report.read_text())
    if report['status'].split(';')[0]!='complete' or report['samples']!=129:
        raise ValueError('Source VCF is not complete')
    with roster.open(newline='') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    donors=[r for r in rows if r['role']=='LR_donor']
    regions=collections.defaultdict(list)
    for r in donors:
        regions[r['area']].append(r['sample'])
    if len(donors)!=24 or len(regions)!=6 or any(len(x)!=4 for x in regions.values()):
        raise ValueError('Expected four fixed LR donors per six regions')
    pairs=[]
    for area in sorted(regions):
        names=sorted(regions[area])
        for i in (0,2):
            pairs.append({'area':area,'copy_source':names[i],'copy_recipient':names[i+1]})
    if len({x for p in pairs for x in (p['copy_source'],p['copy_recipient'])})!=24:
        raise ValueError('Donor pair reuse')
    points=[]
    for line in mapping.read_text().splitlines():
        x=line.split()
        if len(x)!=4 or x[0]!='chr1A':
            raise ValueError('Unexpected map')
        points.append((int(x[3]),float(x[2])))
    if any(not math.isfinite(y) for _,y in points) or any(b[0]<=a[0] or b[1]<a[1] for a,b in zip(points,points[1:])):
        raise ValueError('Nonmonotonic or nonfinite map')
    middle=(points[0][0]+points[-1][0])/2
    intervals=[]
    for target in (1.0,4.0):
        options=[]
        for i,a in enumerate(points):
            for b in points[i+1:]:
                span=b[1]-a[1]
                if span>0:
                    options.append((round(abs(span-target),9),abs((a[0]+b[0])/2-middle),a[0],b[0],span))
        if not options:
            raise ValueError('No positive map span')
        _,_,start,end,span=min(options)
        intervals.append({'target_cm':target,'start_bp':start,'end_bp':end,'actual_cm':span,
                          'map_rule':'anchor endpoints; minimum absolute cM error, then closest physical midpoint, then coordinates'})
    out=RUN/'ibd'
    out.mkdir()
    with (out/'chr1A_controls_plan.json').open('x') as f:
        json.dump({'roster_sha256':sha(roster),'map_plan_sha256':sha(plan),'map_sha256':sha(mapping),
                   'source_vcf_sha256':report['vcf_sha256'],'pairs':pairs,'intervals':intervals,
                   'controls':'Each donor occurs once; compare untouched original vs separate engineered 1cM and 4cM homozygous copies. Only the exact future 24-donor training-only marker mask is eligible; report actual changed sites, original overlap and cohort-wide LD filtering shifts. No control was constructed or caller run.',
                   'limits':'Map is an imperfect family-specific proxy, targets are not independent biological truth, and positives do not calibrate natural IBD.'},f,indent=2)
        f.write('\n')
    print('Frozen',len(pairs),'within-region disjoint donor pairs and two map intervals; no caller',flush=True)


if __name__=='__main__':
    main()
