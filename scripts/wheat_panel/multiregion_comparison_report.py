#!/usr/bin/env python3
"""Descriptive common-denominator baselines and 300-dpi six-window figure."""
import collections
import csv
import json
import math
import os
import statistics
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from inventory import sha256
from multiregion_basis import PAINT,PLAN,PLAN_HASH
from multiregion_lr24_cp import space
from multiregion_six_score import REGIONS

PCA=PAINT.parent.parent/'22run_v4_pca/info'

def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))

def unique(rows):
    x={}
    for r in rows:
        if r['sample'] in x:raise ValueError('Duplicate IID')
        x[r['sample']]=r
    return x

def main():
    if hasattr(os,'sched_getaffinity'):
        cpus=sorted(os.sched_getaffinity(0))
        if len(cpus)>2:os.sched_setaffinity(0,set(cpus[:2]))
    if sha256(PLAN)!=PLAN_HASH:raise ValueError('Changed training freeze')
    freeze=json.loads(PLAN.read_text());score=PAINT/'six_window_score_cases.tsv';summary=PAINT/'six_window_score_summary.json';result=json.loads(summary.read_text())
    if sha256(score)!=result['case_sha256']:raise ValueError('Score changed')
    rows=[r for r in read(score) if r['model']=='primary']
    if len(rows)!=71 or len({r['sample'] for r in rows})!=71 or set(x['sample'] for x in rows)!=set(freeze['blind_holdout_ids']):raise ValueError('Unexpected case set')
    meta=freeze['reference_metadata'];train=[iid for iid,x in meta.items() if x['role']=='LR_surrogate']; pcs={};centroids={};scales={};input_paths=[PLAN,score,summary]
    for sg in 'ABD':
        path=PCA/f'{sg}.pca.scores.tsv';input_paths.append(path);pcs[sg]=unique(read(path))
        if not set(train)<=set(pcs[sg]):raise ValueError('Training PCA missing '+sg)
        values={i:[float(pcs[sg][i]['PC1']),float(pcs[sg][i]['PC2'])] for i in train}
        if any(not all(math.isfinite(x) for x in v) for v in values.values()):raise ValueError('Nonfinite training PC')
        means=[statistics.mean(v[j] for v in values.values()) for j in range(2)];sd=[statistics.pstdev(v[j] for v in values.values()) for j in range(2)]
        if any(x<=0 for x in sd):raise ValueError('Degenerate PCA')
        scales[sg]=(means,sd);centroids[sg]={}
        for area in REGIONS:
            selected=[values[i] for i in train if meta[i]['area']==area]
            if not selected:raise ValueError('Missing regional training PC centroid')
            centroids[sg][area]=[statistics.mean((v[j]-means[j])/sd[j] for v in selected) for j in range(2)]
    for r in rows:
        choices=[]
        for sg in 'ABD':
            q=pcs[sg].get(r['sample'])
            if not q:break
            try:v=[float(q['PC1']),float(q['PC2'])]
            except (KeyError,ValueError):break
            if not all(math.isfinite(x) for x in v):break
            means,sd=scales[sg];z=[(v[j]-means[j])/sd[j] for j in range(2)]
            distances={a:sum((z[j]-centroids[sg][a][j])**2 for j in range(2)) for a in REGIONS};order=sorted(REGIONS,key=lambda a:(distances[a],REGIONS.index(a)))
            if abs(distances[order[0]]-distances[order[1]])<=1e-12:break
            choices.append(order[0])
        pred=''
        if len(choices)==3:
            votes=collections.Counter(choices);order=sorted(REGIONS,key=lambda x:(-votes[x],REGIONS.index(x)))
            if votes[order[0]]>votes[order[1]]:pred=order[0]
        r['pca_transductive_predicted']=pred
    models={'proxy':'prediction','majority':'majority_predicted','study':'study_predicted','K10 (transductive)':'k10_transductive_predicted','PCA (transductive)':'pca_transductive_predicted'}
    groups=sorted({(r['role'],r['type']) for r in rows});table=[]
    for role,kind in groups:
        subset=[r for r in rows if (r['role'],r['type'])==(role,kind) and r['area'] in REGIONS]
        all_common=[r for r in subset if all(r[k] for k in models.values())]
        for model,key in models.items():
            covered=[r for r in subset if r[key]];correct=sum(r[key]==r['area'] for r in subset)
            represented=[area for area in REGIONS if any(r['area']==area for r in subset)]
            macro=statistics.mean(sum(r[key]==area for r in subset if r['area']==area)/sum(r['area']==area for r in subset) for area in represented) if represented else None
            common=[r for r in subset if r['prediction'] and r[key]]
            common_areas=[area for area in REGIONS if any(r['area']==area for r in common)]
            def cmacro(field):return statistics.mean(sum(r[field]==a for r in common if r['area']==a)/sum(r['area']==a for r in common) for a in common_areas) if common_areas else None
            all_areas=[area for area in REGIONS if any(r['area']==area for r in all_common)]
            all_macro=statistics.mean(sum(r[key]==area for r in all_common if r['area']==area)/sum(r['area']==area for r in all_common) for area in all_areas) if all_areas else None
            table.append({'role':role,'type':kind,'model':model,'submitted':len(subset),'covered':len(covered),'correct_all':correct,'accuracy_all':correct/len(subset) if subset else None,'macro_all_including_abstentions':macro,'common_with_proxy':len(common),'common_proxy_correct':sum(r['prediction']==r['area'] for r in common),'common_baseline_correct':sum(r[key]==r['area'] for r in common),'common_proxy_macro':cmacro('prediction'),'common_baseline_macro':cmacro(key),'common_all_models':len(all_common),'all_common_model_correct':sum(r[key]==r['area'] for r in all_common),'all_common_model_macro':all_macro})
    paths=[PAINT/'six_window_comparison.tsv',PAINT/'six_window_comparison.png',PAINT/'six_window_comparison.json',PAINT/'six_window_comparison.md']
    if any(p.exists() or p.is_symlink() for p in paths):raise FileExistsError('Fresh comparison outputs required')
    space(64*1024**2)
    with paths[0].open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(table)
    fig,axes=plt.subplots(2,2,figsize=(10,7),sharey=True,layout='constrained');colors=['#254e70','#6a7d82','#a36a43','#688f4e','#85619b']
    for ax,(role,kind) in zip(axes.flat,groups):
        subset=[next(x for x in table if (x['role'],x['type'],x['model'])==(role,kind,m)) for m in models]
        for i,(item,color) in enumerate(zip(subset,colors)):
            value=item['macro_all_including_abstentions'];ax.bar(i,value,color=color);ax.text(i,min(value+.025,.98),f"n={item['covered']}/{item['submitted']}",ha='center',va='bottom',fontsize=7,rotation=0)
        ax.set_title(('Component holdout' if role=='component_holdout' else 'Held-out study')+' — '+kind)
        ax.set_xticks(range(len(models)),['Proxy','Majority','Study','K10*','PCA*'],rotation=25,ha='right');ax.set_ylim(0,1.12);ax.set_ylabel('Macro recall (abstentions included)');ax.grid(axis='y',alpha=.2)
    fig.suptitle('Six-window regional proxy and baselines — exploratory')
    fig.text(.5,-.02,'* Transductive cohort-wide representation; n = covered / submitted. No ancestry interpretation.',ha='center',fontsize=8)
    fig.savefig(paths[1],dpi=300,bbox_inches='tight');plt.close(fig)
    with paths[2].open('x') as f:
        json.dump({'input_sha256':{str(p):sha256(p) for p in input_paths},'table_sha256':sha256(paths[0]),'figure_sha256':sha256(paths[1]),'pca':'Pre-existing cohort-wide PC1/PC2 for A/B/D (transductive); centroids and global per-PC scaling estimated on frozen 22 training surrogates only, three SG nearest-centroid votes; ties/missing abstain. This baseline was added after 1A exploration.','denominators':'All-submitted columns count abstentions incorrect; common columns restrict both proxy and comparison to exactly the same covered cases; macro averages nonempty represented regions.','limits':'70/71 cases had prior 1A projection; one has unverified prior use. Watkins transfer is one heldout study; no population or ancestry inference.'},f,indent=2);f.write('\n')
    with paths[3].open('x') as f:
        f.write('# Six-window baseline comparison\n\nThe [table](six_window_comparison.tsv) contains all-submitted and pairwise common-coverage denominators and macro recall. The [figure](six_window_comparison.png) shows all-submitted macro recall with coverage per bar. PCA and K10 use cohort-wide representations and are transductive; PCA was added after 1A exploration. Training-only study mappings abstain for unseen studies. The frozen LR donor proxy is not ancestry. Seventy of 71 cases had already been projected on 1A and the other case has unverified earlier use; this is not independent validation. See [provenance](six_window_comparison.json).\n')
    print(json.dumps({'cases':len(rows),'groups':len(groups),'table_rows':len(table),'png':str(paths[1])}))

if __name__=='__main__':main()
