#!/usr/bin/env python3
"""Inventory every contiguous valid independent-map block for four pilot chromosomes."""
import csv
import hashlib
import math
from pathlib import Path
from ril_freeze import RUN

SOURCE=RUN.parent/'44run_finescale_ibd_pilot/map_synopril/MareyMap_Triticum_aestivum_GutierrezGonzalez2019.txt'
SHA='874a1143634afaed7ad33199898f83f6ae8d28829438f06a232d6a2798d30ce2'


def split(rows):
    blocks=[]; block=[]
    for bp,cm in rows:
        if block and (bp-block[-1][0]>2000000 or cm-block[-1][1]>2 or cm<block[-1][1]):
            blocks.append(block); block=[]
        block.append((bp,cm))
    if block: blocks.append(block)
    return blocks


def main():
    if Path.cwd().resolve()!=RUN.resolve(): raise RuntimeError('Wrong run cwd')
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=SHA: raise ValueError('Map changed')
    chrs=('1A','1B','1D','3B'); data={c:[] for c in chrs}
    with SOURCE.open(newline='') as stream:
        for r in csv.DictReader(stream,delimiter='\t'):
            if r['map'] not in data or r['vld']!='TRUE': continue
            bp=int(r['phys']); cm=float(r['gen'])
            if bp<1 or not math.isfinite(cm): raise ValueError('Invalid coordinate')
            data[r['map']].append((bp,cm))
    output=RUN/'ril/synopril_source_blocks_v1.tsv'
    with output.open('x',newline='') as stream:
        writer=csv.writer(stream,delimiter='\t'); writer.writerow(['chrom','block','start_bp','end_bp','anchors','span_cm','max_gap_bp','max_step_cm','max_step_fraction','source_gate'])
        for c in chrs:
            rows=sorted(data[c]);
            if len({x[0] for x in rows})!=len(rows): raise ValueError(f'Duplicate physical position: {c}')
            for n,b in enumerate(split(rows),1):
                span=b[-1][1]-b[0][1]; dx=max((y[0]-x[0] for x,y in zip(b,b[1:])),default=0); dy=max((y[1]-x[1] for x,y in zip(b,b[1:])),default=0); fraction=dy/span if span>0 else None
                passed=len(b)>=20 and span>=2 and fraction is not None and fraction<=.5
                writer.writerow([c,n,b[0][0],b[-1][0],len(b),span,dx,dy,fraction,passed])
    print('source blocks written',output,flush=True)


if __name__=='__main__': main()
