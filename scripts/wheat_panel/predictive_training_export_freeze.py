#!/usr/bin/env python3
"""Freeze permitted training IDs and chr1-5 map windows; export no genotypes."""
import json
from pathlib import Path
from inventory import sha256
from cp_likelihood_toy import RUN,space

ROOT=RUN/'cp/predictive_v1';FREEZE=ROOT/'freeze.json';FROZEN='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948'
MAP=RUN.parent/'51run_finescale_ibd_multichrom/map_window_plan_v2.json';MAP_HASH='b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d'

def main():
    if sha256(FREEZE)!=FROZEN or sha256(MAP)!=MAP_HASH:raise ValueError('Changed freeze/map plan')
    f=json.loads(FREEZE.read_text());plan=json.loads(MAP.read_text());lr=f['cohorts']['lr24'];cl=f['cohorts']['cl8'];iid=lr['donors']+lr['tune']+cl['donors']+cl['tune'];protected=set().union(*(set(x['protected']) for x in f['cohorts'].values()))
    if len(iid)!=45 or len(set(iid))!=45 or protected&set(iid):raise ValueError('Training/protected overlap')
    selected=[]
    for sg in 'ABD':
        for chrom in range(1,6):
            name=f'chr{chrom}{sg}';matches=[x for x in plan['windows'] if x['chromosome']==name]
            if len(matches)!=1 or matches[0]['status']!='selected':raise ValueError('Missing frozen window '+name)
            selected.append({'chromosome':name,'window':matches[0]['window'],'anchor_sha256':plan['source_anchor_sha256'][name],'source':'training-only projection of 52run chr1 source' if chrom==1 else 'new chr2-5 source extraction; separate authorization required'})
    out=ROOT/'training_export_v1.json';keep=ROOT/'training45.keep'
    if out.exists() or out.is_symlink() or keep.exists() or keep.is_symlink():raise FileExistsError('Fresh manifest required')
    space()
    with keep.open('x') as h:
        h.write('#IID\n');h.writelines(x+'\n' for x in iid)
    with out.open('x') as h:
        json.dump({'training_ids_ordered':iid,'training_roles':{'lr24_donor':lr['donors'],'lr_tune':lr['tune'],'cl8_donor':cl['donors'],'cl_tune':cl['tune']},'excluded_all_protected_count':len(protected),'windows':selected,'prohibited_chromosomes':[f'chr{i}{sg}' for sg in 'ABD' for i in (6,7)],'keep_sha256':sha256(keep),'freeze_sha256':FROZEN,'map_plan_sha256':MAP_HASH,'requirements':'Only these 45 IDs may appear in any projected/extracted VCF/PGEN or intermediate; exact order, set and genotype/allele identity checks. Source chr1 VCF has 129 IDs and must be filtered to these 45 before use; do not export protected IDs. Chr2-5 extraction is not authorized by this manifest.', 'status':'FROZEN FOR REVIEW; no genotype export has occurred'},h,indent=2);h.write('\n')
    print(json.dumps({'ids':len(iid),'windows':len(selected),'keep_sha256':sha256(keep),'manifest_sha256':sha256(out)}))

if __name__=='__main__':main()
