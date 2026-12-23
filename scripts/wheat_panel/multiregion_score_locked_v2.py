#!/usr/bin/env python3
"""Score frozen blind cases only after approval; every eligible ID remains in denominators."""
import argparse
import collections
import csv
import json
import math
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_pilot_freeze import REGIONS
from multiregion_lr24_cp import space

def load(path):
    with path.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))

def unique_rows(rows, label):
    result={}
    for row in rows:
        iid=row['sample']
        if not iid or iid in result: raise ValueError('Duplicate/empty sample in '+label)
        result[iid]=row
    return result

def validate_cases(cases, roster, blind, sensitivity, calls, expected=71):
    if len(cases)!=expected or len(set(cases))!=expected or set(cases)!=set(sensitivity) or not set(cases)<=set(calls) or not set(cases)<=set(roster):
        raise ValueError('Missing, duplicate or unexpected case')
    for iid in cases:
        call=calls[iid]
        fraction=float(call['fraction'])
        if not math.isfinite(fraction) or not 0<=fraction<=1 or call['eligible_ge_0.5'] not in ('true','false') or (call['eligible_ge_0.5']=='true')!=(fraction>=.5):
            raise ValueError('Invalid case callability')
        loo=sensitivity[iid]
        n=int(loo['valid_loo'])
        if not 0<=n<=22: raise ValueError('Invalid LOO count')
        if call['eligible_ge_0.5']=='false':
            if loo['status']!='missing_or_low_callability' or n!=0: raise ValueError('Low-call LOO mismatch')
        else:
            if iid not in blind: raise ValueError('Missing eligible case prediction')
            status=blind[iid]['status']
            if status=='scored' and (loo['status']!=('complete' if n==22 else 'incomplete_loo')): raise ValueError('Invalid scored LOO status')
            if status!='scored' and (loo['status']!=status or n!=0): raise ValueError('Invalid abstention LOO status')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--lock-sha256',required=True);a=p.parse_args()
    lockpath=PAINT/'chr1A_score_lock_v2.json'
    if sha256(lockpath)!=a.lock_sha256: raise ValueError('Scoring lock changed')
    lock=json.loads(lockpath.read_text())
    for path,h in lock['input_sha256'].items():
        if sha256(Path(path))!=h: raise ValueError('Scoring input changed: '+path)
    freeze=json.loads(Path(lock['freeze']).read_text()); meta=freeze['reference_metadata']
    roster=unique_rows(load(Path(lock['roster'])),'roster')
    blind=unique_rows(load(Path(lock['blind'])),'blind')
    sensitivity=unique_rows(load(Path(lock['sensitivity_path'])),'sensitivity')
    calls=unique_rows([r for r in load(Path(lock['callability'])) if r['basis']=='lr24'],'callability')
    cases=freeze['blind_holdout_ids']
    validate_cases(cases,roster,blind,sensitivity,calls)
    groups=collections.Counter(m['area'] for m in meta.values() if m['role']=='LR_surrogate')
    majority=max(REGIONS,key=lambda x:(groups[x],-REGIONS.index(x)))
    study_counts=collections.defaultdict(collections.Counter)
    for m in meta.values():
        if m['role']=='LR_surrogate': study_counts[m['study']][m['area']]+=1
    study_model={study:max(REGIONS,key=lambda x:(count[x],-REGIONS.index(x))) for study,count in study_counts.items()}
    out=[]
    for iid in cases:
        truth=roster[iid]; isrepresented=truth['area'] in REGIONS; pred=''; status='low_callability' if calls[iid]['eligible_ge_0.5']!='true' else 'missing_blind'
        if iid in blind and calls[iid]['eligible_ge_0.5']=='true':
            r=blind[iid]; status=r['status']
            if status=='scored':
                w=[float(r[x]) for x in REGIONS]
                if not all(math.isfinite(x) and x>=0 for x in w) or sum(w)<=0: raise ValueError('Invalid prediction weights')
                order=sorted(range(6),key=lambda j:(-w[j],j))
                if abs(w[order[0]]-w[order[1]])<=1e-12: status='tie_abstain'
                else: pred=REGIONS[order[0]]
        out.append({'sample':iid,'component_05':truth['component_05'],'role':truth['role'],'type':truth['type'],'area':truth['area'],'study':truth['study'],'represented':str(isrepresented).lower(),'prior_1A_projected':truth['prior_1A_projected'],'component_prior_1A_projected':truth['component_prior_1A_projected'],'prior_128':truth['prior_128'],'prior_train32':truth['prior_train32'],'prior_regional69':truth['prior_regional69'],'callability':calls[iid]['fraction'],'status':status,'predicted':pred,'correct':str(pred==truth['area']).lower() if isrepresented else '', 'majority_predicted':majority,'majority_correct':str(majority==truth['area']).lower() if isrepresented else '', 'study_predicted':study_model.get(truth['study'],''),'study_correct':str(study_model.get(truth['study'],'')==truth['area']).lower() if isrepresented else '', 'uniform_expected_correct':1/6 if isrepresented else '', 'loo_status':sensitivity[iid]['status'],'loo_valid':sensitivity[iid]['valid_loo']})
    grouped=collections.defaultdict(list)
    for r in out: grouped[(r['role'],r['type'],r['area'])].append(r)
    summary=[]
    for key,items in sorted(grouped.items()):
        represented=items[0]['represented']=='true'; n=len(items); correct=sum(x['correct']=='true' for x in items)
        summary.append({'role':key[0],'type':key[1],'area':key[2],'n':n,'represented':str(represented).lower(),'scored':sum(x['status']=='scored' for x in items),'abstained':sum(x['status']!='scored' for x in items),'correct':correct if represented else '', 'recall_including_abstentions':correct/n if represented else '', 'majority_correct':sum(x['majority_correct']=='true' for x in items) if represented else '', 'study_scorable':sum(bool(x['study_predicted']) for x in items), 'study_correct':sum(x['study_correct']=='true' for x in items) if represented else ''})
    macro={}
    for role,kind in sorted({(x['role'],x['type']) for x in summary}):
        values=[x['recall_including_abstentions'] for x in summary if x['role']==role and x['type']==kind and x['represented']=='true']
        macro[role+'|'+kind]={'nonempty_represented_regions':len(values),'macro_recall_including_abstentions':sum(values)/len(values) if values else None}
    paths=[PAINT/'chr1A_score_v2_cases.tsv',PAINT/'chr1A_score_v2_strata.tsv',PAINT/'chr1A_score_v2_summary.json']
    if any(x.exists() or x.is_symlink() for x in paths): raise FileExistsError('Fresh score output required')
    space(32*1024**2)
    for path,rows in zip(paths[:2],(out,summary)):
        with path.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    with paths[2].open('x') as f:
        json.dump({'cases':len(out),'scoring_lock_sha256':sha256(lockpath),'training_majority':majority,'training_study_baseline':study_model,'uniform_expected_accuracy':1/6,'macro_recall_rule':'mean of represented-region recalls within each role and type, including abstentions; report nonempty regions','macro_recall':macro,'case_sha256':sha256(paths[0]),'strata_sha256':sha256(paths[1]),'uncertainty':'Study-heldout set has one study cluster; no valid study-cluster interval. Screened components are not proven independent, so no calibrated population confidence.','limitations':'Previously assessed 1A exploratory cases; regional proxy, not ancestry; unknown and outside-reference remain in case denominators.'},f,indent=2);f.write('\n')
    print(json.dumps({'cases':len(out),'strata':len(summary)}))

if __name__=='__main__':main()

