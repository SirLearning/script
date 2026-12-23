#!/usr/bin/env python3
"""Build donor-only homozygous polymorphic bases; do not run painting."""
import argparse
import bisect
import csv
import gzip
import json
import math
import pathlib
import shutil
from inventory import sha256
from multichrom_cp_prepare import validate_map

ROOT=pathlib.Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
PAINT=ROOT/'painting'
PLAN=ROOT/'painting/pilot_1A_freeze.json'
PLAN_HASH='160087737331f9f295481e19b18b04f6cca7b14e2c739aceed1c3103ac7e0e56'
MAP_PLAN=ROOT/'maps/window_plan_v1.json'
MAP_PLAN_HASH='d016212d56e067d05be6a415e52ef1002b771aca7a3590aa6d3990c0fea92d9b'
OLD=ROOT.parent/'51run_finescale_ibd_multichrom'
OLD_PLAN=OLD/'map_window_plan_v2.json'
OLD_HASH='b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d'
MAP=OLD/'maps/chr1A.map'
MAP_HASH='d3a0034d8fffed017754b6bf816e4963af0a61857da95763e1d747ee047f1bde'
ANCHORS=ROOT.parent/'44run_finescale_ibd_pilot/official_sources/csre_qc_v2/chr1A.anchors.tsv'
VCF=ROOT/'genotypes/chr1A_raw.vcf.gz'

def space():
    if PAINT.is_symlink() or PAINT.resolve()!=PAINT: raise ValueError('Unverified painting directory')
    used=sum(x.stat().st_size for x in PAINT.rglob('*') if x.is_file() and not x.is_symlink())
    if used>2*1024**3-32*1024**2 or shutil.disk_usage(PAINT).free<1024**4+32*1024**2: raise OSError('Painting storage or free space reserve reached')

def classify(gts):
    if any(x=='./.' for x in gts): return 'donor_missing'
    if any(x in ('0/1','1/0') for x in gts): return 'donor_het'
    if any(x not in ('0/0','1/1') for x in gts): raise ValueError('Unsupported genotype')
    return 'retained' if len(set(gts))==2 else 'donor_monomorphic'

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vcf-sha256',required=True,help='Verified completion-manifest checksum')
    a=p.parse_args()
    for path,h in ((PLAN,PLAN_HASH),(MAP_PLAN,MAP_PLAN_HASH),(OLD_PLAN,OLD_HASH),(MAP,MAP_HASH),(VCF,a.vcf_sha256)):
        if sha256(path)!=h: raise ValueError(f'Input hash mismatch: {path}')
    space(); freeze=json.loads(PLAN.read_text()); old=json.loads(OLD_PLAN.read_text()); new=json.loads(MAP_PLAN.read_text())
    pos,cm,win=validate_map(old,'chr1A',ANCHORS,MAP)
    newwin=[x for x in new['windows'] if x['chromosome']=='chr1A']
    if len(newwin)!=1 or newwin[0]['window']!=win or newwin[0]['prior_map_sha256']!=MAP_HASH: raise ValueError('New and old map plans differ')
    ids=freeze['all_ids_ordered']; bases=freeze['bases']; expected={'lr24':24,'cl12':12,'joint12_12':24,'study6_6':12}
    if len(ids)!=129 or len(set(ids))!=129 or set(bases)!=set(expected) or any(len(v)!=expected[k] or len(set(v))!=len(v) or not set(v)<=set(ids) for k,v in bases.items()): raise ValueError('Frozen sample/basis mismatch')
    files={k:PAINT/f'chr1A_{k}.markers.tsv' for k in bases}; report=PAINT/'chr1A_basis.summary.json'; calls=PAINT/'chr1A_basis.callability_blind.tsv'
    if any(x.exists() or x.is_symlink() for x in [*files.values(),report,calls]): raise FileExistsError('Fresh output required')
    counts={k:dict.fromkeys(('raw','donor_missing','donor_het','donor_monomorphic','retained'),0) for k in bases}
    info={k:{'coords':[],'cm':[],'call':dict.fromkeys(ids,0)} for k in bases}
    handles={}; writers={}; header=None; last=0
    try:
        for k,path in files.items():
            space(); handles[k]=path.open('x',newline=''); writers[k]=csv.writer(handles[k],delimiter='\t',lineterminator='\n'); writers[k].writerow(['chrom','pos','id','ref','alt'])
        with gzip.open(VCF,'rt') as f:
            for line in f:
                if line.startswith('#CHROM'):
                    if header is not None: raise ValueError('Repeated header')
                    header=line.rstrip('\n').split('\t')[9:]
                    if len(header)!=129 or len(set(header))!=129 or set(header)!=set(ids): raise ValueError('Sample inventory mismatch')
                    index={x:i+9 for i,x in enumerate(header)}
                elif line.startswith('#'):
                    if last: raise ValueError('Misplaced header')
                else:
                    r=line.rstrip('\n').split('\t')
                    if header is None or len(r)!=138 or r[0]!='chr1A' or r[8]!='GT' or r[3] not in ('A','C','G','T') or r[4] not in ('A','C','G','T') or r[3]==r[4]: raise ValueError('Invalid record')
                    bp=int(r[1])
                    if not pos[0]<=bp<=pos[-1] or bp<=last: raise ValueError('Unsorted or unbracketed position')
                    last=bp
                    if any(x not in ('0/0','0/1','1/0','1/1','./.') for x in r[9:]): raise ValueError('Unsupported or phased genotype')
                    for k,donors in bases.items():
                        counts[k]['raw']+=1; status=classify([r[index[x]] for x in donors]); counts[k][status]+=1
                        if status!='retained': continue
                        writers[k].writerow(r[:5]); info[k]['coords'].append(bp)
                        i=min(bisect.bisect_right(pos,bp)-1,len(pos)-2)
                        info[k]['cm'].append(cm[i]+(cm[i+1]-cm[i])*(bp-pos[i])/(pos[i+1]-pos[i]))
                        for iid in ids:
                            if r[index[iid]] in ('0/0','1/1'): info[k]['call'][iid]+=1
                    if counts['lr24']['raw']%10000==0: space()
    finally:
        for f in handles.values(): f.close()
    if header is None or not last: raise ValueError('Empty VCF')
    result={}
    for k in bases:
        c=counts[k]; x=info[k]; sites=x['coords']; cs=x['cm']; span=cs[-1]-cs[0] if len(cs)>1 else 0
        gaps=[b-a for a,b in zip(sites,sites[1:])]; steps=[b-a for a,b in zip(cs,cs[1:])]
        assert c['raw']==sum(c[y] for y in ('donor_missing','donor_het','donor_monomorphic','retained'))
        result[k]={'counts':c,'span_cm':span,'max_gap_bp':max(gaps,default=None),'max_step_cm':max(steps,default=None),'pass':len(sites)>=100 and span>=2 and bool(gaps) and max(gaps)<=2000000 and max(steps)<=2 and max(steps)/span<=.5,'marker_sha256':sha256(files[k])}
    space()
    with calls.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['basis','sample','total','observed_homozygous','fraction','eligible_ge_0.5'])
        for k in bases:
            n=counts[k]['retained']
            for iid in ids:
                c=info[k]['call'][iid]; fraction=c/n if n else 0
                w.writerow([k,iid,n,c,fraction,str(fraction>=.5).lower()])
    with report.open('x') as f:
        json.dump({'bases':result,'input_sha256':{str(x):sha256(x) for x in (PLAN,MAP_PLAN,OLD_PLAN,MAP,ANCHORS,VCF)},'callability_sha256':sha256(calls),'limits':'Donor-only sites; surrogate and heldout calls do not affect marker selection. VCF source ascertainment is all-cohort. No CP run.'},f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps({k:v['counts']|{'span_cm':v['span_cm'],'pass':v['pass']} for k,v in result.items()}))

if __name__=='__main__': main()
