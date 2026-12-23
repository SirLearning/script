#!/usr/bin/env python3
"""Build fixed LR24 OOB MAC>=2 bases, retaining integrated map distances."""
import argparse
import csv
import json
import math
from pathlib import Path
from inventory import sha256,table
from cp_likelihood_toy import RUN,space,FLOOR

ROOT=RUN/'cp/predictive_v1';PLAN=ROOT/'oob_corner_plan.json';HASH='10a24e82d1273b1edcba3be5ac30d6337b6ec4851676609dbab91a04bf235ace';FREEZE=ROOT/'freeze.json'
OLD=RUN.parent/'52run_finescale_ibd_multiregion/painting'

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1A','chr1B','chr1D'));ch=p.parse_args().chrom
    if sha256(PLAN)!=HASH:raise ValueError('Changed OOB plan')
    plan=json.loads(PLAN.read_text());freeze=json.loads(FREEZE.read_text())
    if sha256(FREEZE)!=plan['freeze_sha256']:raise ValueError('Changed split freeze')
    donors=plan['donors_ordered'];cp=OLD/f'{ch}_lr24.cp_input.json';info=json.loads(cp.read_text())
    for path,h in info['output_sha256'].items():
        if sha256(Path(path))!=h:raise ValueError('Changed original CP input')
    phase=OLD/f'{ch}_lr24.phase';ids=OLD/f'{ch}_lr24.ids';rec=OLD/f'{ch}_lr24.rec';marker=OLD/f'{ch}_lr24.markers.tsv';basis=OLD/('chr1A_basis.summary.json' if ch=='chr1A' else f'{ch}_lr24.basis.json');b=json.loads(basis.read_text())
    marker_hash=b['bases']['lr24']['marker_sha256'] if ch=='chr1A' else b['marker_sha256']
    if sha256(marker)!=marker_hash:raise ValueError('Changed training marker list')
    samples=[r.split()[0] for r in ids.read_text().splitlines()]
    if len(samples)!=len(set(samples)) or not set(donors)<=set(samples) or len(donors)!=24:raise ValueError('Wrong donor set')
    with phase.open() as f:
        n=int(f.readline());nsites=int(f.readline());head=f.readline().split();seq=[x.strip() for x in f]
    positions=list(map(int,head[1:]));rows=table(marker);raw=rec.read_text().splitlines();maps=[x.split() for x in raw[1:]]
    if n!=len(samples) or len(seq)!=n or len(positions)!=nsites or len(rows)!=nsites or len(maps)!=nsites or any(len(x)!=nsites for x in seq) or any(int(rows[i]['pos'])!=positions[i] or int(maps[i][0])!=positions[i] for i in range(nsites)):raise ValueError('Phase/marker/map mismatch')
    dseq=[seq[samples.index(i)] for i in donors]
    if any(set(x)-set('01') for x in dseq):raise ValueError('Donors not complete homozygous')
    keep=[]
    for j in range(nsites):
        alt=sum(x[j]=='1' for x in dseq)
        if min(alt,24-alt)>=2:keep.append(j)
    rates=[float(x[1]) for x in maps]
    if any(not math.isfinite(x) or x<0 for x in rates):raise ValueError('Invalid rate')
    cumulative=[0.0]
    for j in range(1,nsites):
        if positions[j]<=positions[j-1]:raise ValueError('Positions not increasing')
        cumulative.append(cumulative[-1]+max(rates[j-1],FLOOR)*(positions[j]-positions[j-1]))
    gap=[positions[b]-positions[a] for a,b in zip(keep,keep[1:])];steps=[100*(cumulative[b]-cumulative[a]) for a,b in zip(keep,keep[1:])];span=100*(cumulative[keep[-1]]-cumulative[keep[0]]) if len(keep)>1 else 0
    valid=len(keep)>=100 and span>=2 and bool(gap) and max(gap)<=2000000 and max(steps)<=2 and max(steps)/span<=.5
    out=ROOT/f'oob_{ch}'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh OOB directory required')
    space(64*1024**2);out.mkdir();mk=out/'markers.tsv'
    with mk.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['chrom','pos','id','ref','alt'],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows[j] for j in keep)
    generated=[mk]
    if valid:
        op=out/'donors.phase';oi=out/'donors.ids';orr=out/'donors.rec';generated.extend((op,oi,orr))
        with op.open('x') as f:
            f.write(f'24\n{len(keep)}\nP '+' '.join(str(positions[j]) for j in keep)+'\n')
            for x in dseq:f.write(''.join(x[j] for j in keep)+'\n')
        with oi.open('x') as f:
            for i in donors:f.write(f'{i}\t{i}\t1\n')
        with orr.open('x') as f:
            f.write('start.pos recom.rate.perbp\n')
            for k,j in enumerate(keep):
                rate=(cumulative[keep[k+1]]-cumulative[j])/(positions[keep[k+1]]-positions[j]) if k+1<len(keep) else 0
                f.write(f'{positions[j]}\t{rate:.17g}\n')
    report={'chromosome':ch,'input_sites':nsites,'retained_MAC2':len(keep),'removed_MAC1':nsites-len(keep),'span_cm':span,'max_gap_bp':max(gap,default=None),'max_step_cm':max(steps,default=None),'gate_pass':valid,'input_sha256':{str(x):sha256(x) for x in (PLAN,FREEZE,cp,phase,ids,rec,marker,basis)},'output_sha256':{str(x):sha256(x) for x in generated},'limits':'24 complete donor haplotypes; same cohort includes heldout OOB recipient in MAC2 ascertainment. Map intervals integrated after applying 1e-15 per-bp floor; no independent prediction claim.'}
    with (out/'summary.json').open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'chromosome':ch,'input':nsites,'MAC2':len(keep),'span_cm':span,'gate_pass':valid}))
    if not valid:raise SystemExit(2)

if __name__=='__main__':main()
