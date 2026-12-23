#!/usr/bin/env python3
"""Score frozen six-window blind vectors only after independent approval."""
import argparse
import ast
import collections
import csv
import json
import math
import random
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_lr24_cp import space

REGIONS=('Europe','East Asia','South & Central Asia','West Asia','Africa','Americas')
MODELS=('primary','chr1','chr3','omit_chr1A','omit_chr3A','omit_chr1B','omit_chr3B','omit_chr1D','omit_chr3D','omit_sg_A','omit_sg_B','omit_sg_D')

def unique(rows,label):
    result={}
    for r in rows:
        iid=r['sample']
        if not iid or iid in result:raise ValueError('Duplicate/empty IID in '+label)
        result[iid]=r
    return result

def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))

def predict(value):
    if not value:return ''
    x=ast.literal_eval(value)
    if not isinstance(x,list) or len(x)!=6 or any(not isinstance(y,(int,float)) or not math.isfinite(y) or y<0 for y in x) or not math.isclose(sum(x),1,abs_tol=1e-6,rel_tol=1e-6):raise ValueError('Invalid regional vector')
    order=sorted(range(6),key=lambda i:(-x[i],i))
    return '' if abs(x[order[0]]-x[order[1]])<=1e-12 else REGIONS[order[0]]

def bootstrap_macro(rows,seed=20261219,draws=1000):
    components=sorted({r['component_05'] for r in rows})
    if len(components)<20 or len({r['study'] for r in rows})<2:return {'low':None,'high':None,'finite_draws':0}
    bycomp={c:[r for r in rows if r['component_05']==c] for c in components}
    areas=sorted({r['area'] for r in rows if r['area'] in REGIONS})
    rng=random.Random(seed);values=[]
    for _ in range(draws):
        sample=[r for _ in components for r in bycomp[rng.choice(components)]]
        rates=[]
        for area in areas:
            group=[r for r in sample if r['area']==area]
            if not group:break
            rates.append(sum(r['correct']=='true' for r in group)/len(group))
        if len(rates)==len(areas) and rates:values.append(sum(rates)/len(rates))
    values.sort()
    if len(values)<200:return {'low':None,'high':None,'finite_draws':len(values)}
    return {'low':values[int(.025*(len(values)-1))],'high':values[int(.975*(len(values)-1))],'finite_draws':len(values)}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--lock-sha256',required=True);a=p.parse_args();lockpath=PAINT/'six_window_score_lock.json'
    if sha256(lockpath)!=a.lock_sha256:raise ValueError('Score lock changed')
    lock=json.loads(lockpath.read_text())
    for path,h in lock['input_sha256'].items():
        if sha256(Path(path))!=h:raise ValueError('Changed locked input '+path)
    freeze=json.loads(Path(lock['freeze']).read_text());meta=freeze['reference_metadata'];cases=freeze['blind_holdout_ids']
    roster=unique(read(Path(lock['roster'])),'roster');blind=unique(read(Path(lock['blind'])),'blind aggregate');inventory=unique(read(Path(lock['inventory'])),'inventory')
    support=read(Path(lock['support']));pairs=[(r['sample'],r['window']) for r in support]
    windows=('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D')
    if len(cases)!=71 or len(set(cases))!=71 or set(cases)!=set(blind) or not set(cases)<=set(roster) or not set(cases)<=set(inventory) or len(pairs)!=426 or len(set(pairs))!=426 or set(pairs)!={(x,w) for x in cases for w in windows}:raise ValueError('Incomplete cases or support')
    groups=collections.Counter(m['area'] for m in meta.values() if m['role']=='LR_surrogate');majority=max(REGIONS,key=lambda x:(groups[x],-REGIONS.index(x)))
    studies=collections.defaultdict(collections.Counter);k10={sg:collections.defaultdict(collections.Counter) for sg in 'ABD'}
    for iid,m in meta.items():
        if m['role']!='LR_surrogate':continue
        studies[m['study']][m['area']]+=1
        for sg in 'ABD':
            if inventory[iid][sg]:k10[sg][inventory[iid][sg]][m['area']]+=1
    choose=lambda c:max(REGIONS,key=lambda x:(c[x],-REGIONS.index(x)))
    studymap={x:choose(c) for x,c in studies.items()};kmap={sg:{x:choose(c) for x,c in d.items()} for sg,d in k10.items()}
    out=[]
    for iid in cases:
        r=roster[iid];v=blind[iid];supported=v['complete_support']=='true'
        if v['complete_support'] not in ('true','false'):raise ValueError('Invalid support')
        kp=[kmap[sg].get(inventory[iid][sg],'') for sg in 'ABD'];known=all(kp)
        kv=[kp.count(x)/3 for x in REGIONS] if known else None;kpred=predict(str(kv)) if known else ''
        for model in MODELS:
            # Sensitivities are compared on the exact same all-six-supported cases.
            if supported and not v[model]:raise ValueError('Complete case lacks a planned model')
            prediction=predict(v[model]) if supported else ''
            represented=r['area'] in REGIONS
            out.append({'sample':iid,'component_05':r['component_05'],'role':r['role'],'type':r['type'],'area':r['area'],'study':r['study'],'model':model,'common_support':str(supported).lower(),'status':('scored' if prediction else ('incomplete_support' if not supported else 'tie_abstain')),'prediction':prediction,'correct':str(prediction==r['area']).lower() if represented else '', 'majority_predicted':majority,'majority_correct':str(majority==r['area']).lower() if represented else '', 'study_predicted':studymap.get(r['study'],''),'study_correct':str(studymap.get(r['study'],'')==r['area']).lower() if represented else '', 'k10_transductive_predicted':kpred,'k10_transductive_correct':str(kpred==r['area']).lower() if represented else '', 'prior_1A_projected':r['prior_1A_projected'],'component_prior_1A_projected':r['component_prior_1A_projected'],'prior_128':r['prior_128'],'prior_train32':r['prior_train32'],'prior_regional69':r['prior_regional69'],'component_prior_128':r['component_prior_128'],'component_prior_train32':r['component_prior_train32'],'component_prior_regional69':r['component_prior_regional69']})
    grouped=collections.defaultdict(list)
    for r in out:grouped[(r['model'],r['role'],r['type'],r['area'])].append(r)
    strata=[]
    for (model,role,kind,area),rows in sorted(grouped.items()):
        represented=area in REGIONS;n=len(rows);correct=sum(x['correct']=='true' for x in rows)
        strata.append({'model':model,'role':role,'type':kind,'area':area,'n':n,'supported':sum(x['common_support']=='true' for x in rows),'abstained':sum(x['status']!='scored' for x in rows),'correct':correct if represented else '', 'recall_including_abstentions':correct/n if represented else '', 'majority_correct':sum(x['majority_correct']=='true' for x in rows) if represented else '', 'study_scorable':sum(bool(x['study_predicted']) for x in rows),'study_correct':sum(x['study_correct']=='true' for x in rows) if represented else '', 'k10_scorable':sum(bool(x['k10_transductive_predicted']) for x in rows),'k10_correct':sum(x['k10_transductive_correct']=='true' for x in rows) if represented else ''})
    macro={}
    for model,role,kind in sorted({(r['model'],r['role'],r['type']) for r in out}):
        rows=[r for r in out if (r['model'],r['role'],r['type'])==(model,role,kind)];area_rows=[r for r in strata if (r['model'],r['role'],r['type'])==(model,role,kind) and r['area'] in REGIONS];vals=[r['recall_including_abstentions'] for r in area_rows]
        macro['|'.join((model,role,kind))]={'n':len(rows),'nonempty_represented_regions':len(vals),'macro_recall_including_abstentions':sum(vals)/len(vals) if vals else None,'component_bootstrap':bootstrap_macro(rows)}
    paths=[PAINT/'six_window_score_cases.tsv',PAINT/'six_window_score_strata.tsv',PAINT/'six_window_score_summary.json']
    if any(x.exists() or x.is_symlink() for x in paths):raise FileExistsError('Fresh score output required')
    space(32*1024**2)
    for p,rows in zip(paths[:2],(out,strata)):
        with p.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    with paths[2].open('x') as f:
        json.dump({'cases':71,'score_lock_sha256':sha256(lockpath),'training_majority':majority,'study_mapping':studymap,'k10_mapping_transductive':kmap,'uniform_expected_accuracy':1/6,'macro':macro,'case_sha256':sha256(paths[0]),'strata_sha256':sha256(paths[1]),'uncertainty_limits':'Component bootstrap assumes screened components independent, not established. Watkins study holdout has one study cluster, so no study uncertainty interval.','limits':'Post-exploration after 1A, prior-use cases, donor-proxy weights are not ancestry. Leave-out results use all-six matched cases; missing predictions abstain rather than impute.'},f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'cases':71,'case_model_rows':len(out),'strata':len(strata)}))

if __name__=='__main__':main()
