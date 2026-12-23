#!/usr/bin/env python3
"""Freeze blind 1A pilot donors, training EM recipients and controls."""
import collections
import json
import pathlib
import shutil
from multiregion_freeze import BASE, digest, read

RUN = BASE / '52run_finescale_ibd_multiregion'
ROSTER = RUN / 'design_v2/roster.tsv'
EXPECTED = '77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63'
OUT = RUN / 'painting/pilot_1A_freeze.json'
REGIONS = ('Europe', 'East Asia', 'South & Central Asia', 'West Asia', 'Africa', 'Americas')
MATCHED = ('Europe', 'East Asia', 'Americas')

def make_plan(rows):
    if len(rows) != 129 or len({r['sample'] for r in rows}) != 129 or len({r['component_05'] for r in rows}) != 129:
        raise ValueError('Unexpected frozen cohort')
    groups = {role: [r for r in rows if r['role'] == role] for role in ('LR_donor','LR_surrogate','CL_supplement','component_holdout','study_holdout')}
    if [len(groups[x]) for x in groups] != [24,22,12,43,28]:
        raise ValueError('Unexpected role sizes')
    if any(r['type'] != 'LR' or r['whole_study_reserved'] != 'false' for role in ('LR_donor','LR_surrogate') for r in groups[role]):
        raise ValueError('LR reference not isolated')
    if any(r['type'] != 'CL' or r['whole_study_reserved'] != 'false' for r in groups['CL_supplement']):
        raise ValueError('CL supplement not isolated')
    lr = groups['LR_donor']; cl = groups['CL_supplement']; sur = groups['LR_surrogate']
    joint_lr = [r for r in lr if r['area'] in MATCHED]
    if len(joint_lr) != 12 or any(sum(r['area'] == x for r in joint_lr) != 4 for x in MATCHED):
        raise ValueError('Missing region-matched LR donors')
    study_lr, study_cl = [], []
    for area in MATCHED:
        local_l = [r for r in joint_lr if r['area'] == area]
        local_c = [r for r in cl if r['area'] == area]
        shared = sorted({r['study'] for r in local_l} & {r['study'] for r in local_c})
        for study in shared:
            ll = sorted((r for r in local_l if r['study'] == study), key=lambda r:r['sample'])
            cc = sorted((r for r in local_c if r['study'] == study), key=lambda r:r['sample'])
            for x,y in zip(ll,cc): study_lr.append(x); study_cl.append(y)
    if len(study_lr) != 6 or len(study_cl) != 6 or any(sum(r['area']==x for r in study_lr)!=2 for x in MATCHED):
        raise ValueError('Exact-study sensitivity no longer exactly 6+6')
    em_lr = [min((r for r in sur if r['area']==area), key=lambda r:r['sample']) for area in REGIONS]
    em_joint = []
    for area in MATCHED:
        em_joint.extend(sorted((r for r in joint_lr if r['area']==area),key=lambda r:r['sample'])[:2])
        em_joint.extend(sorted((r for r in cl if r['area']==area),key=lambda r:r['sample'])[:2])
    to_ids=lambda rs:[r['sample'] for r in rs]
    reference={r['sample']:{'role':r['role'],'area':r['area'],'study':r['study']} for r in lr+sur+cl}
    cases=sorted(r['sample'] for r in groups['component_holdout']+groups['study_holdout'])
    return {'roster_sha256':EXPECTED, 'all_ids_ordered': [r['sample'] for r in rows], 'reference_metadata':reference,
            'blind_holdout_ids':cases,'bases':{'lr24':to_ids(lr),'cl12':to_ids(cl),'joint12_12':to_ids(joint_lr+cl),'study6_6':to_ids(study_lr+study_cl)},
            'em_recipients':{'lr24':to_ids(em_lr),'cl12':to_ids(cl),'joint12_12':to_ids(em_joint),'study6_6':to_ids(study_lr+study_cl)},
            'em':{'iterations':10,'seed':20261219,'initial_mutation':0.01,'Ne_starts':['10','100000','400000/donor_haplotypes'],'self_donor_excluded':True,'last_relative_change_max':0.10,'across_start_parameter_max_ratio':2.0,'saturation_row_sum_min':1.05,'saturation_fraction_of_markers_max':0.95,'k_values':[5,10,20],'blocks_per_recipient_min':20,'cross_k_c_cv_max':0.25},
            'holdout_label_policy':'case class, geography, study and outcome stay quarantined until the blind fit, fixed QC and abstention rules are frozen; other prior use prevents a pristine test',
            'abstain':'recipient homozygous call fraction below 0.5; invalid/nonfinite/negative/zero CP vector or NNLS sum; rank deficient reference; missing required area or failed gates',
            'fit':'six LR areas only; nonnegative normalized donor profiles and regional averages; rank, condition, residual and leave-one-reference sensitivity; no ancestry or automatic OOD threshold',
            'limitations':'1A-only pilot, prior exposures, sparse study-region support; no CP run authorized by this freeze.'}

def main():
    if digest(ROSTER)!=EXPECTED or RUN.resolve()!=RUN or not RUN.is_dir(): raise ValueError('Frozen inputs changed')
    if OUT.exists() or OUT.is_symlink(): raise FileExistsError('Fresh output required')
    if not OUT.parent.is_dir(): OUT.parent.mkdir()
    if shutil.disk_usage(RUN).free<1024**4: raise OSError('Free space below 1 TiB')
    plan=make_plan(read(ROSTER)); plan['script_sha256']=digest(pathlib.Path(__file__).resolve())
    with OUT.open('x') as f: json.dump(plan,f,indent=2,sort_keys=True); f.write('\n')
    print(json.dumps({'path':str(OUT),'sha256':digest(OUT),'bases':{k:len(v) for k,v in plan['bases'].items()},'blind_holdouts':len(plan['blind_holdout_ids'])}))

if __name__=='__main__': main()
