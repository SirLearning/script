#!/usr/bin/env python3
"""Lock six-window hashes and compute case support without reading labels."""
import csv
import json
import math
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT,PLAN,PLAN_HASH
from multiregion_lr24_cp import space

SPEC=PAINT/'six_window_aggregation_freeze.json'
SPEC_HASH='4567d3c9f8b703ef9569df25e3888645c8cba32d09ebb624d8e1a6289c69928b'
WINDOWS=('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D')
REGIONS=('Europe','East Asia','South & Central Asia','West Asia','Africa','Americas')

def unique(path,where=None):
    with path.open(newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    out={}
    for r in rows:
        if where and not where(r):continue
        if not r['sample'] or r['sample'] in out:raise ValueError('Duplicate or empty IID '+str(path))
        out[r['sample']]=r
    return out

def vector(row):
    x=[float(row[k]) for k in REGIONS]
    if any(not math.isfinite(v) or v<0 for v in x) or not math.isclose(sum(x),1,rel_tol=1e-6,abs_tol=1e-6):raise ValueError('Invalid regional weight vector')
    return x

def mean(v):return [sum(x[i] for x in v)/len(v) for i in range(6)]

def main():
    if sha256(SPEC)!=SPEC_HASH or sha256(PLAN)!=PLAN_HASH:raise ValueError('Changed aggregation plan')
    spec=json.loads(SPEC.read_text());freeze=json.loads(PLAN.read_text());ids=freeze['blind_holdout_ids']
    if ids!=spec['case_ids_ordered'] or len(ids)!=71 or len(set(ids))!=71:raise ValueError('Changed case cohort')
    data={};hashes={str(SPEC):sha256(SPEC),str(PLAN):sha256(PLAN)}
    for ch in WINDOWS:
        fit=PAINT/f'{ch}_lr24_fit.blind.tsv';fitj=PAINT/f'{ch}_lr24_fit.json';status=PAINT/f'{ch}_lr24_fixed.status.json';sens=PAINT/f'{ch}_lr24_sensitivity.blind.tsv';sensj=PAINT/f'{ch}_lr24_sensitivity.json'
        call=PAINT/'chr1A_basis.callability_blind.tsv' if ch=='chr1A' else PAINT/f'{ch}_lr24.callability_blind.tsv'
        for p in (fit,fitj,status,sens,sensj,call):hashes[str(p)]=sha256(p)
        fj=json.loads(fitj.read_text());sj=json.loads(sensj.read_text());cp=json.loads(status.read_text())
        if fj['blind_output_sha256']!=sha256(fit) or sj['output_sha256']!=sha256(sens) or not cp['validated'] or cp['exit']!=0 or cp['space_stop'] or cp['saturated_recipient_ids']:raise ValueError('Invalid window evidence '+ch)
        for p,h in (fj['input_sha256']|sj['input_sha256']|cp['output_sha256']).items():
            if sha256(Path(p))!=h:raise ValueError('Changed window input '+p)
        fits=unique(fit);senses=unique(sens);calls=unique(call,(lambda r:r['basis']=='lr24') if ch=='chr1A' else None)
        if set(senses)!=set(ids) or not set(ids)<=set(calls):raise ValueError('Missing case sensitivity or callability')
        data[ch]=(fits,senses,calls)
    support=[];out=[]
    for iid in ids:
        vec={}
        for ch in WINDOWS:
            fits,senses,calls=data[ch];call=calls[iid];sen=senses[iid];n=int(sen['valid_loo'])
            if not 0<=n<=22:raise ValueError('Invalid leave-one-out count')
            fraction=float(call['fraction'])
            if not math.isfinite(fraction) or not 0<=fraction<=1 or call['eligible_ge_0.5'] not in ('true','false') or (call['eligible_ge_0.5']=='true')!=(fraction>=.5):raise ValueError('Invalid callability')
            eligible=call['eligible_ge_0.5']=='true';row=fits.get(iid);state='low_callability' if not eligible else ('missing_fit' if row is None else row['status'])
            if state=='scored' and sen['status']!=('complete' if n==22 else 'incomplete_loo'):raise ValueError('Sensitivity status mismatch')
            if state in ('low_callability','missing_fit') and (sen['status']!='missing_or_low_callability' or n!=0):raise ValueError('Low-call sensitivity mismatch')
            if state=='scored':vec[ch]=vector(row)
            support.append({'sample':iid,'window':ch,'status':state,'callability':call['fraction'],'loo_status':sen['status'],'loo_valid':n})
        def combined(chroms):
            return mean([vec[x] for x in chroms]) if all(x in vec for x in chroms) else None
        def primary(exclude=None):
            vals=[]
            for sg in 'ABD':
                ss=[f'chr1{sg}',f'chr3{sg}'];ss=[x for x in ss if x!=exclude]
                if not all(x in vec for x in ss):return None
                vals.append(mean([vec[x] for x in ss]))
            return mean(vals)
        row={'sample':iid,'complete_support':str(len(vec)==6).lower(),'primary':primary() or '','chr1':combined(('chr1A','chr1B','chr1D')) or '','chr3':combined(('chr3A','chr3B','chr3D')) or ''}
        for ch in WINDOWS:row['omit_'+ch]=primary(ch) or ''
        for sg in 'ABD':row['omit_sg_'+sg]=combined(tuple(ch for ch in WINDOWS if ch[-1]!=sg)) or ''
        out.append(row)
    supportfile=PAINT/'six_window_support.blind.tsv';blind=PAINT/'six_window_aggregation.blind.tsv';lock=PAINT/'six_window_output_lock.json'
    if any(x.exists() or x.is_symlink() for x in (supportfile,blind,lock)):raise FileExistsError('Fresh aggregate outputs required')
    space(32*1024**2)
    for p,rows in ((supportfile,support),(blind,out)):
        with p.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    with lock.open('x') as f:json.dump({'input_sha256':hashes,'support_sha256':sha256(supportfile),'blind_sha256':sha256(blind),'script_sha256':sha256(Path(__file__).resolve()),'cases':71,'complete':sum(x['complete_support']=='true' for x in out),'status':'No case labels read; requires review before joining labels','limits':'Predeclared fixed-weight summaries are post-exploration after 1A results. Missing scores are NA; no zero filling. Support is not biological independence.'},f,indent=2);f.write('\n')
    print(json.dumps({'cases':71,'complete':sum(x['complete_support']=='true' for x in out),'support_rows':len(support),'lock_sha256':sha256(lock)}))

if __name__=='__main__':main()
