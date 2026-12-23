#!/usr/bin/env python3
"""Prepare fixed LR24 donor-only marker mask and blind CP input for one window."""
import argparse
import bisect
import csv
import gzip
import json
import math
from pathlib import Path
from inventory import sha256,table
from multiregion_basis import ROOT,PAINT,PLAN,PLAN_HASH,MAP_PLAN,MAP_PLAN_HASH,space,classify

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1B','chr1D','chr3A','chr3B','chr3D'));a=p.parse_args();ch=a.chrom
    if sha256(PLAN)!=PLAN_HASH or sha256(MAP_PLAN)!=MAP_PLAN_HASH:raise ValueError('Changed frozen plan')
    freeze=json.loads(PLAN.read_text());plan=json.loads(MAP_PLAN.read_text()); wins=[x for x in plan['windows'] if x['chromosome']==ch]
    if len(wins)!=1:raise ValueError('Missing unique window')
    win=wins[0]['window'];vcf=ROOT/f'genotypes/{ch}_raw.vcf.gz';complete=ROOT/f'genotypes/{ch}_complete.json';mapfile=ROOT/f'maps/{ch}.map';anchor=ROOT.parent/f'44run_finescale_ibd_pilot/official_sources/csre_qc_v2/{ch}.anchors.tsv'
    manifest=json.loads(complete.read_text());ids=freeze['all_ids_ordered']; donors=freeze['bases']['lr24']
    if manifest['status']!='complete' or manifest['chromosome']!=ch or manifest['samples']!=129 or manifest['duplicate_variant_ids']!=0 or manifest['roster_sha256']!=freeze['roster_sha256'] or manifest['plan_sha256']!=MAP_PLAN_HASH or manifest['coordinates']!=[win['start_bp'],win['end_bp']]:raise ValueError('Extraction manifest mismatch')
    for path,h in ((vcf,manifest['vcf_sha256']),(mapfile,manifest['map_sha256']),(anchor,plan['source_anchor_sha256'][ch])):
        if sha256(path)!=h:raise ValueError('Source hash mismatch '+str(path))
    if len(ids)!=129 or len(set(ids))!=129 or len(donors)!=24 or len(set(donors))!=24 or not set(donors)<=set(ids):raise ValueError('Roster mismatch')
    src=[x for x in table(anchor) if win['start_bp']<=int(x['bp'])<=win['end_bp']]; mp=[x.split() for x in mapfile.read_text().splitlines() if x.strip()]
    if len(src)!=len(mp) or len(src)<20 or len({x['block'] for x in src})!=1:raise ValueError('Source map block mismatch')
    for r,x in zip(mp,src):
        if len(r)!=4 or r[0]!=ch or x['chromosome']!=ch or r[1]!=x['marker'] or int(r[3])!=int(x['bp']) or not math.isclose(float(r[2]),float(x['relative_cm']),abs_tol=1e-8,rel_tol=0):raise ValueError('Map anchor mismatch')
    pos=[int(x[3]) for x in mp];cm=[float(x[2]) for x in mp];gap=[y-x for x,y in zip(pos,pos[1:])];step=[y-x for x,y in zip(cm,cm[1:])];span=cm[-1]-cm[0]
    if not all(math.isfinite(x) for x in cm) or pos[0]!=win['start_bp'] or pos[-1]!=win['end_bp'] or min(gap)<=0 or min(step)<0 or max(gap)>2000000 or max(step)>2 or span<2 or max(step)/span>.5:raise ValueError('Map gate failed')
    marker=PAINT/f'{ch}_lr24.markers.tsv';report=PAINT/f'{ch}_lr24.basis.json';call=PAINT/f'{ch}_lr24.callability_blind.tsv'
    files={x:PAINT/f'{ch}_lr24.{x}' for x in ('phase','ids','donors','rec','blind_manifest.tsv','cp_input.json')}
    if any(x.exists() or x.is_symlink() for x in [marker,report,call,*files.values()]):raise FileExistsError('Fresh prefix required')
    space();counts=dict.fromkeys(('raw','donor_missing','donor_het','donor_monomorphic','retained'),0);seq={x:bytearray() for x in ids}; sites=[]; interpolated=[];seen=set();header=None;last=0
    with gzip.open(vcf,'rt') as f,marker.open('x',newline='') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['chrom','pos','id','ref','alt'])
        for line in f:
            if line.startswith('#CHROM'):
                if header is not None:raise ValueError('Repeated header')
                header=line.rstrip('\n').split('\t')[9:]
                if header!=manifest['sample_order'] or len(header)!=129 or set(header)!=set(ids):raise ValueError('Sample order mismatch')
                index={x:i+9 for i,x in enumerate(header)}
            elif line.startswith('#'):
                if last:raise ValueError('Misplaced header')
            else:
                r=line.rstrip('\n').split('\t')
                if header is None or len(r)!=138 or r[0]!=ch or r[8]!='GT' or r[3] not in ('A','C','G','T') or r[4] not in ('A','C','G','T') or r[3]==r[4]:raise ValueError('Invalid VCF row')
                bp=int(r[1]);id_=r[2]
                if not pos[0]<=bp<=pos[-1] or bp<=last or id_ in seen:raise ValueError('Unsorted/unbracketed/duplicate')
                last=bp;seen.add(id_);counts['raw']+=1
                if any(x not in ('0/0','0/1','1/0','1/1','./.') for x in r[9:]):raise ValueError('Unexpected phased or unsupported GT')
                state=classify([r[index[x]] for x in donors]);counts[state]+=1
                if state=='retained':
                    w.writerow(r[:5]);sites.append(bp);i=min(bisect.bisect_right(pos,bp)-1,len(pos)-2);interpolated.append(cm[i]+(cm[i+1]-cm[i])*(bp-pos[i])/(pos[i+1]-pos[i]))
                    for iid in ids:
                        gt=r[index[iid]];seq[iid].append(ord(gt[0]) if gt in ('0/0','1/1') else ord('9'))
                if counts['raw']%10000==0:space()
    if header is None or counts['raw']!=manifest['records']:raise ValueError('VCF record count mismatch')
    gap=[y-x for x,y in zip(sites,sites[1:])];step=[y-x for x,y in zip(interpolated,interpolated[1:])];span=interpolated[-1]-interpolated[0] if len(sites)>1 else 0
    valid=len(sites)>=100 and span>=2 and bool(gap) and max(gap)<=2000000 and max(step)<=2 and max(step)/span<=.5
    if any(57 in seq[i] for i in donors):raise ValueError('Donor contains missing')
    eligible={i:(len(sites)>0 and (len(sites)-seq[i].count(57))/len(sites)>=.5) for i in ids};names=donors+[i for i in ids if i not in donors and eligible[i]]
    space()
    with call.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','total','observed_homozygous','fraction','eligible_ge_0.5'])
        for i in ids:
            n=len(sites)-seq[i].count(57);w.writerow([i,len(sites),n,n/len(sites) if sites else 0,str(eligible[i]).lower()])
    if valid:
        with files['phase'].open('x') as f:
            f.write(f'{len(names)}\n{len(sites)}\nP '+' '.join(map(str,sites))+'\n')
            for i in names:f.write(seq[i].decode('ascii')+'\n')
        with files['ids'].open('x') as f:
            for i in names:f.write(f'{i}\t{i}\t1\n')
        with files['donors'].open('x') as f:
            for i in names:f.write(f'{i}\t{"D" if i in donors else "R"}\n')
        rates=[]
        with files['rec'].open('x') as f:
            f.write('start.pos recom.rate.perbp\n')
            for i,bp in enumerate(sites):
                rate=(interpolated[i+1]-interpolated[i])/(100*(sites[i+1]-bp)) if i+1<len(sites) else 0
                rates.append(rate);f.write(f'{bp}\t{rate:.12g}\n')
        with files['blind_manifest.tsv'].open('x',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','donor','eligible']);w.writerows([[i,str(i in donors).lower(),str(eligible[i]).lower()] for i in ids])
        with files['cp_input.json'].open('x') as f:
            json.dump({'donors':24,'recipients':len(names)-24,'sites':len(sites),'abstentions':129-len(names),'zero_or_floored_rate_intervals':sum(x<=1e-15 for x in rates[:-1]),'floor_added_cm':sum(max(0,1e-15-r)*(sites[i+1]-sites[i])*100 for i,r in enumerate(rates[:-1])),'output_sha256':{str(v):sha256(v) for k,v in files.items() if k!='cp_input.json'}},f,indent=2);f.write('\n')
    with report.open('x') as f:
        json.dump({'chromosome':ch,'counts':counts,'span_cm':span,'max_gap_bp':max(gap,default=None),'max_step_cm':max(step,default=None),'pass':valid,'marker_sha256':sha256(marker),'callability_sha256':sha256(call),'input_sha256':{str(x):sha256(x) for x in (PLAN,MAP_PLAN,vcf,complete,mapfile,anchor)},'limits':'LR24 donor-only; recipient labels and calls do not affect site selection. Source cohort ascertainment remains.'},f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'chrom':ch,'counts':counts,'span_cm':span,'pass':valid,'marker_sha256':sha256(marker)}))
    if not valid:raise SystemExit(2)

if __name__=='__main__':main()
