#!/usr/bin/env python3
"""Audit all nine chr1 cohort pilots, training IDs and output hashes."""
import csv
import json
from pathlib import Path
from inventory import sha256
from cp_likelihood_toy import RUN,space

ROOT=RUN/'cp/predictive_v1';FREEZE=ROOT/'freeze.json';FH='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948';EXPORT=ROOT/'training_export_v1.json';EH='a1264ec2b9b2e51f96cb29ba8b511593f6d935eda5a2c576c7a3e9d21db34220'

def main():
    if sha256(FREEZE)!=FH or sha256(EXPORT)!=EH:raise ValueError('Changed scope')
    f=json.loads(FREEZE.read_text());ex=json.loads(EXPORT.read_text());allowed=set(ex['training_ids_ordered']);protected=set().union(*(set(x['protected']) for x in f['cohorts'].values()))
    if len(allowed)!=45 or allowed&protected:raise ValueError('Training/protected overlap')
    rows=[];files=[]
    for ch in ('chr1A','chr1B','chr1D'):
        prep=ROOT/f'training_{ch}';summary=prep/'summary.json';s=json.loads(summary.read_text())
        if s['freeze_sha256']!=FH or s['export_sha256']!=EH:raise ValueError('Wrong training scope')
        for path,h in s['input_sha256'].items():
            if sha256(Path(path))!=h:raise ValueError('Changed preparation input')
        for cohort in ('lr24','cl8','joint16','lr23_transfer'):
            q=s['cohorts'][cohort]
            for path,h in q['output_sha256'].items():
                if sha256(Path(path))!=h:raise ValueError('Changed training output')
            ids=[x.split()[0] for x in (prep/f'{cohort}.ids').read_text().splitlines()]
            if len(ids)!=len(set(ids)) or not set(ids)<=allowed or set(ids)&protected:raise ValueError('Nontraining ID in output')
        for cohort in ('lr24','cl8','joint16'):
            directory=ROOT/f'pilot_{ch}_{cohort}';pilot=directory/'summary.json';p=json.loads(pilot.read_text())
            if not p['all_pass'] or p['tasks']!=10:raise ValueError('Pilot failed or incomplete')
            for path,h in p['input_sha256'].items():
                if sha256(Path(path))!=h:raise ValueError('Changed pilot input')
            phase=prep/f'{cohort}.phase';masked=directory/'masked.phase';ids=[x.split()[0] for x in (prep/f'{cohort}.ids').read_text().splitlines()]
            with phase.open() as h: original=h.read().splitlines()
            with masked.open() as h: changed=h.read().splitlines()
            if len(original)!=len(changed) or original[:3]!=changed[:3] or len(original)!=len(ids)+3:raise ValueError('Masked phase shape changed')
            index=ids.index(p['masked_sample'])+3;site=p['masked_zero_based_site_index']
            if original[index][site] not in '01' or changed[index]!=original[index][:site]+'9'+original[index][site+1:] or any(a!=b for j,(a,b) in enumerate(zip(original,changed)) if j!=index):raise ValueError('Mask changed unintended cells')
            statuses=sorted(directory.glob('*.status.json'));bykey={}
            if len(statuses)!=10:raise ValueError('Wrong task count')
            for status in statuses:
                x=json.loads(status.read_text());argv=x['argv'];fi=argv.index('-f');prefix=Path(argv[argv.index('-o')+1])
                bykey[(x['state'],x['group'])]=x
                if not x['validated'] or x['exit']!=0 or x['space_stop'] or x['child_cwd']!=str(RUN) or argv[fi+2:fi+4]!=['0','0']:raise ValueError('Invalid CP status')
                for path,key in ((Path(str(prefix)+'.stdout'),'stdout_sha256'),(Path(str(prefix)+'.EMprobs.out'),'EM_sha256'),(Path(str(prefix)+'.chunkcounts.out'),'matrix_sha256'),(Path(argv[fi+1]),'config_sha256')):
                    if sha256(path)!=x[key]:raise ValueError('Changed CP output')
                for z in x['vector_checks']:
                    if z['abs_diff']>1e-6 or z['abs_diff']/z['calls']>1e-8:raise ValueError('Forward discrepancy')
            for state in ('observed','masked'):
                for j in range(2):
                    single=bykey[(state,f'single{j}')]['likelihoods'];iid=next(iter(single));multi=bykey[(state,'multi')]['likelihoods']
                    if iid not in multi or abs(single[iid]-multi[iid])>1e-6:raise ValueError('Multi/single mismatch')
            files.append(pilot);rows.append({'chromosome':ch,'cohort':cohort,'sites':s['cohorts'][cohort]['counts']['retained'],'tune_total':s['cohorts'][cohort]['tune_total'],'tune_eligible':s['cohorts'][cohort]['tune_eligible'],'tasks':p['tasks'],'max_abs_difference':p['max_abs_diff'],'elapsed_seconds':p['elapsed_seconds'],'peak_rss_kib':p['peak_rss_kib'],'masked_phase_sha256':sha256(masked),'summary_sha256':sha256(pilot)})
    out=ROOT/'cohort_pilot_audit_v2.tsv';report=ROOT/'cohort_pilot_audit_v2.json'
    if out.exists() or report.exists():raise FileExistsError('Fresh audit output required')
    space()
    with out.open('x',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    with report.open('x') as h:json.dump({'cohort_windows':len(rows),'tasks':sum(x['tasks'] for x in rows),'all_pass':True,'max_abs_difference':max(x['max_abs_difference'] for x in rows),'summed_CP_elapsed_seconds':sum(x['elapsed_seconds'] for x in rows),'max_CP_rss_kib':max(x['peak_rss_kib'] for x in rows),'audit_sha256':sha256(out),'input_summary_sha256':{str(x):sha256(x) for x in files},'limits':'Three chr1 windows, two training recipients per cohort, fixed four corners and masked controls; no full grid, protected genotypes or calibration.'},h,indent=2);h.write('\n')
    print(json.dumps({'cohort_windows':len(rows),'tasks':sum(x['tasks'] for x in rows),'max_abs_difference':max(x['max_abs_difference'] for x in rows),'sha256':sha256(report)}))

if __name__=='__main__':main()
