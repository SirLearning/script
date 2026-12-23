#!/usr/bin/env python3
"""Assess existing 2/5 Mb RIL input markers against pinned source blocks."""
import bisect
import csv
import gzip
import json
from pathlib import Path
from ril_freeze import RUN
from synopril_pilot_blocks import SOURCE, SHA
from ril_pilot_prepare import sha


def interpolate(bp, anchors):
    p=[x[0] for x in anchors]; i=bisect.bisect_left(p,bp)
    if i<len(p) and p[i]==bp: return anchors[i][1]
    if i==0 or i==len(p): raise ValueError('Unbracketed marker')
    a,b=anchors[i-1],anchors[i]
    return a[1]+(b[1]-a[1])*(bp-a[0])/(b[0]-a[0])


def main():
    if Path.cwd().resolve()!=RUN.resolve() or sha(SOURCE)!=SHA: raise ValueError('Wrong cwd or map')
    blocks=RUN/'ril/synopril_source_blocks_v1.tsv'
    if sha(blocks)!='aa5e4d991921ee688caff38c3140e94186d91ec860165e253b86c9cb40ac4ea8': raise ValueError('Source blocks changed')
    prep=json.loads((RUN/'ril/pilot_v1/prepare.json').read_text())
    rows=list(csv.DictReader(blocks.open(),delimiter='\t')); good=[r for r in rows if r['source_gate']=='True']
    if len(good)!=13: raise ValueError('Unexpected source block count')
    anchors={c:[] for c in ('1A','1B','1D','3B')}
    with SOURCE.open(newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['map'] in anchors and r['vld']=='TRUE': anchors[r['map']].append((int(r['phys']),float(r['gen'])))
    for c in anchors: anchors[c].sort()
    output=RUN/'ril/synopril_existing_feasibility_v1.tsv'
    with output.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['chrom','source_block','scheme_bp','source_start','source_end','input_sites','complete64_sites','span_cm','max_gap_bp','max_step_cm','max_step_fraction','pass','reasons'])
        for b in good:
            c=b['chrom']; start=int(b['start_bp']); end=int(b['end_bp']); a=[x for x in anchors[c] if start<=x[0]<=end]
            for width in (2000000,5000000):
                path=RUN/f'ril/pilot_v1/chr{c}_{width//1000000}Mb.vcf.gz'; positions=[]; total=0
                expected=next(x for x in prep['rows'] if x['chromosome']==c and x['block_bp']==width)
                if sha(path)!=expected['input_sha256']: raise ValueError('Input markers changed')
                with gzip.open(path,'rt') as v:
                    for line in v:
                        if line.startswith('#'): continue
                        r=line.rstrip('\n').split('\t'); bp=int(r[1])
                        if not start<=bp<=end: continue
                        total+=1
                        if len(r)!=73: raise ValueError('Invalid sample columns')
                        if all(gt in ('0/0','1/1') for gt in r[9:]): positions.append(bp)
                mapped=[(bp,interpolate(bp,a)) for bp in positions]; span=mapped[-1][1]-mapped[0][1] if len(mapped)>1 else 0
                gap=max((y[0]-x[0] for x,y in zip(mapped,mapped[1:])),default=0); step=max((y[1]-x[1] for x,y in zip(mapped,mapped[1:])),default=0); fraction=step/span if span>0 else None
                reasons=[]
                if len(positions)<100: reasons.append('lt100_complete')
                if span<2: reasons.append('span_lt2cM')
                if gap>2000000: reasons.append('gap_gt2Mb')
                if step>2: reasons.append('step_gt2cM')
                if fraction is None or fraction>.5: reasons.append('dominant_step')
                w.writerow([c,b['block'],width,start,end,total,len(positions),span,gap,step,fraction,not reasons,','.join(reasons)])
    print(output,flush=True)


if __name__=='__main__': main()
