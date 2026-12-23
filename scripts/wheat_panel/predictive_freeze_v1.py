#!/usr/bin/env python3
"""Freeze train-only predictive splits, windows and grids before checking calls."""
import hashlib
import json
import os
import shutil
from pathlib import Path
from inventory import sha256

BASE=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome')
RUN=BASE/'53run_wheat_ibd_calibration'
OLD=BASE/'52run_finescale_ibd_multiregion'
ROSTER=OLD/'painting/pilot_1A_freeze.json'
ROSTER_HASH='160087737331f9f295481e19b18b04f6cca7b14e2c739aceed1c3103ac7e0e56'
OUT=RUN/'cp/predictive_v1'

def main():
    if Path.cwd()!=RUN or RUN.resolve()!=RUN or sha256(ROSTER)!=ROSTER_HASH:raise ValueError('Invalid run cwd or roster')
    if OUT.exists() or OUT.is_symlink():raise FileExistsError('Fresh output required')
    if shutil.disk_usage(RUN).free<1024**4+32*1024**2:raise OSError('Free space gate')
    f=json.loads(ROSTER.read_text());meta=f['reference_metadata'];seed='20261219:'
    order=lambda xs:sorted(xs,key=lambda x:(hashlib.sha256((seed+x).encode()).hexdigest(),x))
    lr=order(f['bases']['lr24']);sur=order([i for i,r in meta.items() if r['role']=='LR_surrogate']);cl=order([i for i,r in meta.items() if r['role']=='CL_supplement'])
    if (len(lr),len(sur),len(cl))!=(24,22,12) or len(set(lr+sur+cl))!=58:raise ValueError('Unexpected reference roles')
    lr_tune=sur[::2];lr_hold=sur[1::2];cl_donor=cl[:8];cl_tune=cl[8:10];cl_hold=cl[10:];joint_lr=lr[:8]
    cohorts={'lr24':{'donors':lr,'tune':lr_tune,'protected':lr_hold},'cl8':{'donors':cl_donor,'tune':cl_tune,'protected':cl_hold},'joint16':{'donors':joint_lr+cl_donor,'tune':lr_tune[:2]+cl_tune,'protected':lr_hold[:2]+cl_hold},'lr23_transfer':{'donors':lr[1:],'tune':lr_tune,'protected':lr_hold}}
    for name,c in cohorts.items():
        if set(c['donors'])&set(c['tune']+c['protected']) or set(c['tune'])&set(c['protected']) or len(set(c['donors']+c['tune']+c['protected']))!=len(c['donors']+c['tune']+c['protected']):raise ValueError('Split overlap '+name)
    chroms={sg:{'tune':[f'chr{i}{sg}' for i in range(1,6)],'protected':[f'chr{i}{sg}' for i in (6,7)]} for sg in 'ABD'}
    prep={};sources={str(ROSTER):sha256(ROSTER)}
    for sg in 'ABD':
        ch='chr1'+sg;manifest=OLD/'genotypes'/('chr1A.complete.json' if sg=='A' else f'{ch}_complete.json');raw=OLD/f'genotypes/{ch}_raw.vcf.gz';m=json.loads(manifest.read_text())
        if not (m['status']=='complete' or m['status'].startswith('complete;')) or m['chromosome']!=ch or sha256(raw)!=m['vcf_sha256']:raise ValueError('Source VCF or completion mismatch '+ch)
        phase=OLD/f'painting/{ch}_lr24.phase';ids=OLD/f'painting/{ch}_lr24.ids';rec=OLD/f'painting/{ch}_lr24.rec';cp=OLD/f'painting/{ch}_lr24.cp_input.json';c=json.loads(cp.read_text())
        for p,h in c['output_sha256'].items():
            if sha256(Path(p))!=h:raise ValueError('Changed CP input')
        prep[ch]={'manifest':str(manifest),'vcf':str(raw),'phase':str(phase),'ids':str(ids),'rec':str(rec),'cp_input':str(cp)}
        for p in (manifest,raw,phase,ids,rec,cp):sources[str(p)]=sha256(p)
    OUT.mkdir()
    out=OUT/'freeze.json'
    spec={'seed':20261219,'ordering':'sha256(20261219:IID), byte lexical','cohorts':cohorts,'lr24_oob':{'donors_and_recipients':lr,'self_excluded':True,'mask':'LR24 complete homozygous, minor allele count >=2 among 24; fixed cohort ascertainment makes this an internal OOB comparator, not independent holdout'},'chromosomes':chroms,'raw_chr1':prep,'input_sha256':sources,'coarse_grid':{'Ne':[10,100,1000,10000,100000],'mutation':[0.0001,0.001,0.01,0.1]},'first_pilot_corners':{'Ne':[10,100000],'mutation':[0.0001,0.1]},'fine_grid':'For each interior coarse local maximum, exact log10 offsets -0.5,-0.25,0,0.25,0.5 on both axes; no adaptive extension.', 'masks':'Each cohort donor-complete homozygous polymorphic markers, MAC>=1 unless LR24 OOB MAC>=2; exact chr/position/ID/REF/ALT, strict retained >=100 SNP, >=2cM, <=2Mb/2cM gaps and <=50% single-step. Training and protected recipients never select sites; recipient 9 neutral, >=50% observed homozygous.', 'selection':'per recipient/window natural log likelihood / observed homozygous SNP count; equal recipient and window means; joint LR/CL recipient means weighted equally; finite all 20 cells, >=5 tuning chromosomes and >=5 recipients/components required; CL/joint n<5 descriptive only. Operational near-tie margin 0.001 nat/observed SNP is sensitivity threshold, not calibrated uncertainty. Unique interior winner required in >=4/5 leave-chromosome and >=80% leave-recipient analyses; any boundary/tie/gap/missing or unstable comparison means no accepted point.', 'transfer':'LR24 discovery out-of-bag self-exclusion (23 donors) and 23-donor directional leave-one-donor comparison are separate models; compare fixed same-cell per-observed-call loss and ranking with paired absolute loss difference <=0.001 nat/observed call and same winner within the fixed near-tie rule; report discordance, no assume transfer. OOB target genotypes contribute to MAC2 ascertainment: not independent heldout prediction.', 'validation':'Before any vectorized real grid: validate official multi-recipient vs independently run single-recipient -i0 likelihood for two frozen LR tune recipients on observed and deterministic first-observed-to-9 masked inputs; matched loci/map, per-recipient abs error <=1e-6 and <=1e-8 per observed call; preserve logs and raw. Additional independently implemented vectorized normalized forward must match official at four real grid corners and toy enumeration under both tolerances; otherwise disable vectorized path.', 'c':'Separate k/block diagnostic on fixed parameter grid; no likelihood selection may relax >=20 regional blocks per recipient, complete windows, k=5/10/20 and finite positive cross-k CV<=0.25. Never identify K by these fits.', 'pilot':'After reviewer approval of this immutable freeze: perform LR multi-vs-single controls then 2x2 corners on chr1A/B/D, one fixed tuning recipient per cohort/SG; no future chromosome genotype extraction until separate scope review.', 'limitations':'Training cohort labels define LR/CL only; no geographic, K10, phenotype or protected target labels used for selection. Protected IDs were previously exposed to earlier analyses and are not pristine external validation. CL/joint below n=5 cannot produce accepted optimum. Existing 7B previously failed retained marker spacing; no replacement.', 'script_sha256':sha256(Path(__file__).resolve())}
    with out.open('x') as h:json.dump(spec,h,indent=2,allow_nan=False);h.write('\n')
    print(json.dumps({'cohort_counts':{k:{j:len(v) for j,v in c.items()} for k,c in cohorts.items()},'grid_cells':20,'sha256':sha256(out)}))

if __name__=='__main__':main()
