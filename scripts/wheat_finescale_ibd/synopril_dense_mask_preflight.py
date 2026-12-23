#!/usr/bin/env python3
"""Preflight 250/500 kb masks on frozen development+tune RILs only."""
import collections
import csv
import io
import json
from pathlib import Path
import zipfile
from ril_freeze import RUN, ARCHIVE, ARCHIVE_SHA
from ril_pilot_prepare import sha, FROZEN, TRANSFER
from synopril_pilot_blocks import SOURCE, SHA
from synopril_existing_feasibility import interpolate

PLAN='fabcac213246002c9907395f70b1bf38ce2a0d8fccf778b3ac2a510eff33847c'
BLOCKS='aa5e4d991921ee688caff38c3140e94186d91ec860165e253b86c9cb40ac4ea8'


def summarize(positions, anchors):
    mapped=[(p,interpolate(p,anchors)) for p in positions]
    span=mapped[-1][1]-mapped[0][1] if len(mapped)>1 else 0
    gap=max((y[0]-x[0] for x,y in zip(mapped,mapped[1:])),default=0)
    step=max((y[1]-x[1] for x,y in zip(mapped,mapped[1:])),default=0)
    fraction=step/span if span>0 else None
    reasons=[]
    if len(positions)<100: reasons.append('lt100_complete')
    if span<2: reasons.append('span_lt2cM')
    if gap>2000000: reasons.append('gap_gt2Mb')
    if step>2: reasons.append('step_gt2cM')
    if fraction is None or fraction>.5: reasons.append('dominant_step')
    return span,gap,step,fraction,reasons


def main():
    if Path.cwd().resolve()!=RUN.resolve(): raise ValueError('Wrong cwd')
    checks=[(RUN/'ril/freeze.json',FROZEN),(RUN/'ril/transfer_protocol.json',TRANSFER),(RUN/'ril/hap_sensitivity_plan_v1.json',PLAN),(RUN/'ril/synopril_source_blocks_v1.tsv',BLOCKS),(SOURCE,SHA),(ARCHIVE,ARCHIVE_SHA)]
    if any(sha(p)!=s for p,s in checks): raise ValueError('Pinned input changed')
    plan=json.loads((RUN/'ril/freeze.json').read_text()); wanted=plan['groups']['development']+plan['groups']['tune'];
    if len(set(wanted))!=64 or set(wanted)&set(plan['groups']['final']): raise ValueError('Invalid cohort')
    blocks=list(csv.DictReader((RUN/'ril/synopril_source_blocks_v1.tsv').open(),delimiter='\t')); chroms={'1A','1B','1D','3B'}
    anchors={c:[] for c in chroms}; data={c:[] for c in chroms}
    with SOURCE.open(newline='') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['map'] in chroms and row['vld']=='TRUE': anchors[row['map']].append((int(row['phys']),float(row['gen'])))
    for c in chroms: anchors[c].sort()
    with zipfile.ZipFile(ARCHIVE) as z, z.open('csre_genotyping.txt') as raw:
        r=csv.reader(io.TextIOWrapper(raw,encoding='utf-8',newline=''),delimiter='\t'); header=next(r)
        if len(header)!=411 or len(set(header[5:]))!=406: raise ValueError('Source header changed')
        idx=[header.index(x) for x in wanted]
        for row in r:
            if len(row)!=411: raise ValueError('Bad row width')
            c=row[1]
            if c not in chroms: continue
            states=[row[i] for i in idx]
            if set(states)-{'A','B','-'}: raise ValueError('Invalid state')
            data[c].append((int(row[4]),row[3],states))
    for c in chroms:
        ids=collections.Counter(r[1] for r in data[c]); pos=collections.Counter(r[0] for r in data[c])
        data[c]=sorted(r for r in data[c] if ids[r[1]]==1 and pos[r[0]]==1)
    result=[]
    for b in blocks:
        c=b['chrom']; lo=int(b['start_bp']); hi=int(b['end_bp']); a=[v for v in anchors[c] if lo<=v[0]<=hi]
        for width in (250000,500000):
            if b['source_gate']!='True':
                result.append([c,b['block'],width,lo,hi,0,0,'','','','','','','False','source_gate_failed']); continue
            relevant=[r for r in data[c] if lo<=r[0]<=hi]; inp=[r for r in relevant if ((r[0]-1)//width)%2==0 and '-' not in r[2] and {'A','B'} <= set(r[2][:32])]
            held=sum(((r[0]-1)//width)%2==1 for r in relevant); positions=[r[0] for r in inp]
            span,gap,step,fraction,reasons=summarize(positions,a)
            result.append([c,b['block'],width,lo,hi,len(inp),held,positions[0] if positions else '',positions[-1] if positions else '',span,gap,step,fraction,str(not reasons),','.join(reasons)])
    output=RUN/'ril/hap_dense_preflight_v1.tsv'
    with output.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['chrom','block','mask_bp','source_start','source_end','complete64_input','heldout_sites','retained_first','retained_last','span_cm','max_gap_bp','max_step_cm','max_step_fraction','pass','reasons']); w.writerows(result)
    print(f'rows={len(result)} passing={sum(r[-2]=="True" for r in result)}',flush=True)


if __name__=='__main__': main()
