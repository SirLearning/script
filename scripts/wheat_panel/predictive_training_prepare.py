#!/usr/bin/env python3
"""Make donor-only chr1 cohort masks and training-only CP inputs, no protected GTs."""
import argparse
import bisect
import csv
import gzip
import json
import math
from pathlib import Path
from inventory import sha256
from cp_likelihood_toy import RUN,space
from multichrom_cp_prepare import validate_map
from multiregion_basis import classify

ROOT=RUN/'cp/predictive_v1';FREEZE=ROOT/'freeze.json';FH='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948';EXPORT=ROOT/'training_export_v1.json';EH='a1264ec2b9b2e51f96cb29ba8b511593f6d935eda5a2c576c7a3e9d21db34220'
OLD=RUN.parent/'51run_finescale_ibd_multichrom';MAP_PLAN=OLD/'map_window_plan_v2.json';MH='b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d'

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chrom',required=True,choices=('chr1A','chr1B','chr1D'));ch=p.parse_args().chrom
    for path,h in ((FREEZE,FH),(EXPORT,EH),(MAP_PLAN,MH)):
        if sha256(path)!=h:raise ValueError('Changed source plan')
    f=json.loads(FREEZE.read_text());export=json.loads(EXPORT.read_text());plan=json.loads(MAP_PLAN.read_text());source=f['raw_chr1'][ch];vcf=Path(source['vcf']);mapfile=OLD/f'maps/{ch}.map';anchor=RUN.parent/f'44run_finescale_ibd_pilot/official_sources/csre_qc_v2/{ch}.anchors.tsv'
    for path in (vcf,):
        if sha256(path)!=f['input_sha256'][str(path)]:raise ValueError('Changed VCF')
    pos,cm,win=validate_map(plan,ch,anchor,mapfile)
    permitted=export['training_ids_ordered'];protected=set().union(*(set(c['protected']) for c in f['cohorts'].values()))
    if len(permitted)!=45 or len(set(permitted))!=45 or set(permitted)&protected:raise ValueError('Wrong training export set')
    bases={key:f['cohorts'][key] for key in ('lr24','cl8','joint16','lr23_transfer')}
    if any(not set(c['donors']+c['tune'])<=set(permitted) or set(c['donors'])&set(c['tune']) for c in bases.values()):raise ValueError('Nontraining genotype requested')
    out=ROOT/f'training_{ch}'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh output directory required')
    space(64*1024**2);out.mkdir();counts={k:dict.fromkeys(('raw','donor_missing','donor_het','donor_monomorphic','retained'),0) for k in bases};seq={k:{i:bytearray() for i in v['donors']+v['tune']} for k,v in bases.items()};site={k:[] for k in bases};cms={k:[] for k in bases};handles={};writers={};header=None;last=0
    try:
        for k in bases:
            h=(out/f'{k}.markers.tsv').open('x',newline='');handles[k]=h;writers[k]=csv.writer(h,delimiter='\t',lineterminator='\n');writers[k].writerow(['chrom','pos','id','ref','alt'])
        with gzip.open(vcf,'rt') as inp:
            for line in inp:
                if line.startswith('#CHROM'):
                    if header is not None:raise ValueError('Repeated VCF header')
                    header=line.rstrip('\n').split('\t')[9:]
                    if len(header)!=129 or len(set(header))!=129 or not set(permitted)<=set(header):raise ValueError('Wrong source sample set')
                    ix={i:header.index(i)+9 for i in permitted}
                elif line.startswith('#'):
                    if last:raise ValueError('Misplaced header')
                else:
                    r=line.rstrip('\n').split('\t')
                    if header is None or len(r)!=138 or r[0]!=ch or r[8]!='GT' or r[3] not in ('A','C','G','T') or r[4] not in ('A','C','G','T') or r[3]==r[4]:raise ValueError('Malformed VCF')
                    bp=int(r[1])
                    if not pos[0]<=bp<=pos[-1] or bp<=last:raise ValueError('Unsorted/unbracketed site')
                    last=bp
                    # Only these 45 cells are inspected; protected genotype columns are ignored.
                    gt={i:r[ix[i]] for i in permitted}
                    if any(x not in ('0/0','0/1','1/0','1/1','./.') for x in gt.values()):raise ValueError('Invalid training GT')
                    for k,c in bases.items():
                        counts[k]['raw']+=1;state=classify([gt[i] for i in c['donors']]);counts[k][state]+=1
                        if state!='retained':continue
                        writers[k].writerow(r[:5]);site[k].append(bp);j=min(bisect.bisect_right(pos,bp)-1,len(pos)-2);cms[k].append(cm[j]+(cm[j+1]-cm[j])*(bp-pos[j])/(pos[j+1]-pos[j]))
                        for iid in seq[k]:
                            x=gt[iid];seq[k][iid].append(ord(x[0]) if x in ('0/0','1/1') else ord('9'))
                    if counts['lr24']['raw']%10000==0:space(32*1024**2)
    finally:
        for h in handles.values():h.close()
    if header is None or not last:raise ValueError('Empty source')
    summary={}
    for k,c in bases.items():
        sites=site[k];cs=cms[k];span=cs[-1]-cs[0] if len(cs)>1 else 0;gaps=[b-a for a,b in zip(sites,sites[1:])];steps=[b-a for a,b in zip(cs,cs[1:])]
        gate=len(sites)>=100 and span>=2 and bool(gaps) and max(gaps)<=2000000 and max(steps)<=2 and max(steps)/span<=.5
        eligible={i:(len(sites)>0 and (len(sites)-seq[k][i].count(57))/len(sites)>=.5) for i in c['tune']};names=c['donors']+[i for i in c['tune'] if eligible[i]]
        if any(57 in seq[k][i] for i in c['donors']):raise ValueError('Missing donor genotype')
        output=[out/f'{k}.markers.tsv'];call=out/f'{k}.callability.tsv';output.append(call)
        with call.open('x',newline='') as h:
            w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(['sample','observed','total','eligible'])
            for i in c['tune']:w.writerow([i,len(sites)-seq[k][i].count(57),len(sites),str(eligible[i]).lower()])
        if gate:
            phase=out/f'{k}.phase';ids=out/f'{k}.ids';rec=out/f'{k}.rec';config=out/f'{k}.donors';output.extend((phase,ids,rec,config));space(32*1024**2)
            with phase.open('x') as h:
                h.write(f'{len(names)}\n{len(sites)}\nP '+' '.join(map(str,sites))+'\n')
                for i in names:h.write(seq[k][i].decode('ascii')+'\n')
            with ids.open('x') as h:
                for i in names:h.write(f'{i}\t{i}\t1\n')
            with config.open('x') as h:
                for i in names:h.write(f'{i}\t{"D" if i in c["donors"] else "R"}\n')
            with rec.open('x') as h:
                h.write('start.pos recom.rate.perbp\n')
                for i,bp in enumerate(sites):h.write(f'{bp}\t{(cs[i+1]-cs[i])/(100*(sites[i+1]-bp)) if i+1<len(sites) else 0:.17g}\n')
        summary[k]={'counts':counts[k],'gate_pass':gate,'span_cm':span,'max_gap_bp':max(gaps,default=None),'max_step_cm':max(steps,default=None),'tune_total':len(eligible),'tune_eligible':sum(eligible.values()),'output_sha256':{str(x):sha256(x) for x in output}}
    with (out/'summary.json').open('x') as h:
        json.dump({'chromosome':ch,'freeze_sha256':FH,'export_sha256':EH,'input_sha256':{str(x):sha256(x) for x in (vcf,anchor,mapfile,MAP_PLAN)},'cohorts':summary,'limits':'Only frozen 45 training IID genotype cells inspected; protected IDs absent from all derived files. Masks are cohort-specific and source ascertainment is full-cohort.'},h,indent=2,allow_nan=False);h.write('\n')
    print(json.dumps({'chromosome':ch,'cohorts':{k:{'sites':v['counts']['retained'],'gate':v['gate_pass'],'tune_eligible':v['tune_eligible'],'tune_total':v['tune_total']} for k,v in summary.items()}}))
    if any(not v['gate_pass'] for v in summary.values()):raise SystemExit(2)

if __name__=='__main__':main()
