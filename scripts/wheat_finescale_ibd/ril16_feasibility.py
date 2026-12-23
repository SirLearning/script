#!/usr/bin/env python3
"""Preflight all four fixed 16-RIL batches; no caller or final cohort."""
import collections
import csv
import io
import json
from pathlib import Path
import zipfile
from ril_freeze import RUN, ARCHIVE, ARCHIVE_SHA
from ril_pilot_prepare import sha, FROZEN
from synopril_pilot_blocks import SOURCE, SHA
from synopril_dense_mask_preflight import summarize, BLOCKS

PLAN='ae6c2f8f076b4d59b15de11656f3af0a4af1c2480b75103fb29b24db44b4f350'


def main():
    if Path.cwd().resolve()!=RUN.resolve(): raise ValueError('Wrong cwd')
    checks=[(RUN/'ril/freeze.json',FROZEN),(RUN/'ril/ril16_feasibility_freeze_v1.json',PLAN),(RUN/'ril/synopril_source_blocks_v1.tsv',BLOCKS),(SOURCE,SHA),(ARCHIVE,ARCHIVE_SHA)]
    if any(sha(p)!=v for p,v in checks): raise ValueError('Pinned inputs changed')
    freeze=json.loads((RUN/'ril/freeze.json').read_text()); plan=json.loads((RUN/'ril/ril16_feasibility_freeze_v1.json').read_text()); batches=plan['batches']
    ids=[i for b in batches for role in ('development','tune') for i in b[role]]
    if len(ids)!=64 or len(set(ids))!=64 or set(ids)&set(freeze['groups']['final']): raise ValueError('Invalid roster')
    blocks=list(csv.DictReader((RUN/'ril/synopril_source_blocks_v1.tsv').open(),delimiter='\t')); chroms=set(plan['chromosomes']); anchors={c:[] for c in chroms}; data={c:[] for c in chroms}
    with SOURCE.open(newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['map'] in chroms and r['vld']=='TRUE': anchors[r['map']].append((int(r['phys']),float(r['gen'])))
    for c in chroms: anchors[c].sort()
    with zipfile.ZipFile(ARCHIVE) as z, z.open('csre_genotyping.txt') as raw:
        reader=csv.reader(io.TextIOWrapper(raw,encoding='utf-8',newline=''),delimiter='\t'); header=next(reader)
        if len(header)!=411 or len(set(header[5:]))!=406: raise ValueError('Bad source header')
        indices=[header.index(i) for i in ids]
        for row in reader:
            if len(row)!=411: raise ValueError('Bad row width')
            c=row[1]
            if c not in chroms: continue
            states=tuple(row[i] for i in indices)
            if set(states)-{'A','B','-'}: raise ValueError('Bad state')
            data[c].append((int(row[4]),row[3],states))
    for c in chroms:
        loc=collections.Counter(r[0] for r in data[c]); names=collections.Counter(r[1] for r in data[c])
        data[c]=sorted(r for r in data[c] if loc[r[0]]==1 and names[r[1]]==1)
    result=[]
    for b in blocks:
        c=b['chrom']; lo,hi=int(b['start_bp']),int(b['end_bp']); anchors_here=[v for v in anchors[c] if lo<=v[0]<=hi]
        for batch in batches:
            n=batch['batch']; start=16*(n-1)
            for width in plan['masks_bp']:
                if b['source_gate']!='True':
                    result.append([c,b['block'],n,width,lo,hi,0,0,'','','','','','','False','source_gate_failed']); continue
                relevant=[r for r in data[c] if lo<=r[0]<=hi]; held=sum(((r[0]-1)//width)%2==1 for r in relevant); pos=[]
                for bp,_,allstates in relevant:
                    states=allstates[start:start+16]
                    if ((bp-1)//width)%2==0 and '-' not in states and {'A','B'}<=set(states[:8]): pos.append(bp)
                span,gap,step,fraction,reasons=summarize(pos,anchors_here)
                result.append([c,b['block'],n,width,lo,hi,len(pos),held,pos[0] if pos else '',pos[-1] if pos else '',span,gap,step,fraction,str(not reasons),','.join(reasons)])
    output=RUN/'ril/ril16_feasibility_v1.tsv'
    with output.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['chrom','block','batch','mask_bp','source_start','source_end','complete16_input','heldout_sites','retained_first','retained_last','span_cm','max_gap_bp','max_step_cm','max_step_fraction','pass','reasons']); w.writerows(result)
    print(f'rows={len(result)} passing={sum(r[-2]=="True" for r in result)}',flush=True)


if __name__=='__main__': main()
