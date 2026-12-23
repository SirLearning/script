#!/usr/bin/env python3
"""Produce frozen six-window IBD/CP descriptive release tables."""
import collections
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from pairwise_report import union

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OUT=RUN/'ibd/six_window_release_v1'
PREREG='5df801192585f17fe66004c99a0fed1bc5e02f29c0fe7f20e8b8bd0f2d207657'


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))


def write(p,rows,fields=None):
    if not rows and fields is None: raise ValueError(f'Empty output {p}')
    with p.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)


def length(x): return sum(b-a+1 for a,b in x)


def overlap(a,b):
    return union([(max(x,u),min(y,v)) for x,y in a for u,v in b if max(x,u)<=min(y,v)])


def main():
    reg=OUT/'preregistration.json'
    if sha(reg)!=PREREG: raise ValueError('Preregistration hash changed')
    pre=json.loads(reg.read_text())
    for p,h in pre['inputs_sha256'].items():
        if sha(Path(p))!=h: raise ValueError(f'Input changed: {p}')
    files=('caller_stats.tsv','ld_shifts.tsv','controls.tsv','window_pairs.tsv','window_segments.tsv',
           'pair_scope.tsv','group_scope.tsv','same24_geometry.tsv','same24_summary.tsv','network_sensitivity.tsv',
           'accession_sensitivity.tsv','cp_support.tsv','cp_donor_profiles.tsv','cp_rank.json','complete.json')
    if any((OUT/f).exists() or (OUT/f).is_symlink() for f in files): raise FileExistsError('Fresh outputs required')
    roster=read(RUN/'design_v2/roster.tsv'); info={r['sample']:r for r in roster}
    donors=set(pre['donor_ids']); recipients=set(pre['recipient_ids']); ids=sorted(info); windows=pre['windows']
    if len(ids)!=129 or len(donors)!=24 or len(recipients)!=105: raise ValueError('Roster mismatch')
    allpairs=list(itertools.combinations(ids,2)); donor_pairs=list(itertools.combinations(sorted(donors),2))
    stats=[]; shifts=[]; controls=[]; window_pairs=[]; library=[]; basis={}; segment_index={}; pair_index={}
    for c in windows:
        root=RUN/'ibd'/f'{c}_official_v1/results_v1'
        stats.extend([{'chromosome':c,**r} for r in read(root/'caller_stats.tsv')])
        shifts.extend([{'chromosome':c,**r} for r in read(root/'ld_retained_shifts.tsv')])
        if c in ('chr1A','chr3A','chr3B','chr3D'):
            controls.extend([{'chromosome':c,**r} for r in read(root/'controls_geometry.tsv')])
        rows=read(root/'pairwise.tsv')
        current={(r['cohort'],r['method'],r['sample1'],r['sample2']):r for r in rows}
        if len(current)!=len(rows): raise ValueError('Duplicate caller pair')
        for cohort,method,expect in [('all129','uw',allpairs),('donor24','uw',donor_pairs),('donor24','hap',donor_pairs)]:
            actual={(r['sample1'],r['sample2']) for r in rows if r['cohort']==cohort and r['method']==method}
            if actual!=set(expect): raise ValueError(f'Incomplete pair set {c} {cohort} {method}')
        for r in read(root/'segments.tsv'):
            key=(r['cohort'],r['method'],r['sample1'],r['sample2'])
            if r['cohort'] in ('all129','donor24'):
                segment_index.setdefault((c,)+key,[]).append((int(r['start_bp']),int(r['end_bp'])))
                if r['cohort']=='all129' and r['method']=='uw': library.append({'chromosome':c,**r})
        for pair in allpairs:
            r=current[('all129','uw',*pair)]
            n=int(r['joint_called']); sites=int(r['sites']); bp=int(r['candidate_bp']); span=pre['window_details'][c]['span_bp']
            if sites!=pre['window_details'][c]['marker_count'] or not 0<=n<=sites or not 0<=bp<=span:
                raise ValueError('Invalid pair denominator or span')
            eligible=n*2>=sites
            expected='unscorable_below_50pct_joint' if not eligible else 'candidate_reported' if bp else 'no_candidate_reported'
            if r['status']!=expected: raise ValueError('Pair eligibility mismatch')
            pairclass='-'.join(sorted((info[pair[0]]['type'],info[pair[1]]['type'])))
            x={'chromosome':c,'sample1':pair[0],'sample2':pair[1],'pair_class':pairclass,
               'role1':info[pair[0]]['role'],'role2':info[pair[1]]['role'],'sites':sites,'joint_called':n,
               'joint_homozygous':int(r['joint_homozygous']),'eligible':eligible,'status':expected,
               'candidate_bp_raw':bp,'sampled_marker_span_bp':span,'candidate_fraction':bp/span if eligible else 'NA'}
            window_pairs.append(x); pair_index[(c,*pair)]=x
        basis[c]=current
    if len(window_pairs)!=6*8256 or len(controls)!=4*72: raise ValueError('Unexpected exposure/control rows')
    write(OUT/'caller_stats.tsv',stats); write(OUT/'ld_shifts.tsv',shifts); write(OUT/'controls.tsv',controls)
    write(OUT/'window_pairs.tsv',window_pairs)
    write(OUT/'window_segments.tsv',library,['chromosome','cohort','method','sample1','sample2','start_bp','end_bp'])

    def scope_rows(omitted=None):
        result=[]
        active=[c for c in windows if c!=omitted]
        for a,b in allpairs:
            for scope in ('A','B','D','ABD'):
                selected=[c for c in active if scope=='ABD' or c.endswith(scope)]
                x=[pair_index[(c,a,b)] for c in selected]
                good=[r for r in x if r['eligible']]
                bysg=[[r['candidate_fraction'] for r in good if r['chromosome'].endswith(sg)] for sg in ('ABD' if scope=='ABD' else scope)]
                valid=len(good)==len(x) and all(bysg)
                value=sum(sum(v)/len(v) for v in bysg)/len(bysg) if valid else None
                result.append({'sample1':a,'sample2':b,'pair_class':x[0]['pair_class'],'scope':scope,
                               'required_windows':len(x),'eligible_windows':len(good),'sites_total':sum(r['sites'] for r in x),
                               'joint_called_total':sum(r['joint_called'] for r in x),'status':'assessed' if valid else 'unassessed',
                               'equal_sg_fraction':value if value is not None else 'NA'})
        return result
    scopes=scope_rows(); write(OUT/'pair_scope.tsv',scopes)
    group_rows=[]
    for scope,group in itertools.product(('A','B','D','ABD'),('LR-LR','CL-LR','CL-CL')):
        allrows=[r for r in scopes if r['scope']==scope and r['pair_class']==group]
        valid=[r for r in allrows if r['status']=='assessed']
        group_rows.append({'scope':scope,'pair_class':group,'all_pairs':len(allrows),'assessed_pairs':len(valid),
                           'unassessed_pairs':len(allrows)-len(valid),'mean_equal_sg_fraction':sum(r['equal_sg_fraction'] for r in valid)/len(valid) if valid else 'NA'})
    write(OUT/'group_scope.tsv',group_rows)

    geometry=[]; geometry_summary=[]
    for c in windows:
        for a,b in donor_pairs:
            u129=segment_index.get((c,'all129','uw',a,b),[])
            u24=segment_index.get((c,'donor24','uw',a,b),[])
            hap=segment_index.get((c,'donor24','hap',a,b),[])
            for left,right,name in ((u129,u24,'uw129_vs_uw24'),(u24,hap,'uw24_vs_hap24')):
                common=length(overlap(left,right)); total=length(left)+length(right)-common
                geometry.append({'chromosome':c,'sample1':a,'sample2':b,'comparison':name,'left_bp':length(left),'right_bp':length(right),
                                 'intersection_bp':common,'union_bp':total,'jaccard':common/total if total else 'NA'})
        for name in ('uw129_vs_uw24','uw24_vs_hap24'):
            x=[r for r in geometry if r['chromosome']==c and r['comparison']==name]
            numerator=sum(r['intersection_bp'] for r in x); denominator=sum(r['union_bp'] for r in x)
            geometry_summary.append({'chromosome':c,'comparison':name,'pairs':len(x),'both_positive_pairs':sum(r['left_bp']>0 and r['right_bp']>0 for r in x),
                                     'overlap_positive_pairs':sum(r['intersection_bp']>0 for r in x),'intersection_bp_sum':numerator,'union_bp_sum':denominator,
                                     'bp_jaccard':numerator/denominator if denominator else 'NA',
                                     'limits':'cohort frequencies and LD filters differ; no method equivalence'})
    write(OUT/'same24_geometry.tsv',geometry); write(OUT/'same24_summary.tsv',geometry_summary)

    network=[]; accession=[]
    for omitted in [None]+windows:
        values=scopes if omitted is None else scope_rows(omitted)
        vals=[r for r in values if r['scope']=='ABD']
        for threshold in (.01,.05,.10):
            valid=[r for r in vals if r['status']=='assessed']
            edges=[r for r in valid if r['equal_sg_fraction']>=threshold]
            active={s for r in edges for s in (r['sample1'],r['sample2'])}
            eligible_nodes={s for r in valid for s in (r['sample1'],r['sample2'])}
            network.append({'omitted_window':omitted or 'none','threshold':threshold,'assessed_pairs':len(valid),
                            'unassessed_pairs':len(vals)-len(valid),'edges':len(edges),
                            'assessed_isolates':len(eligible_nodes-active),'nodes_no_assessed_partner':len(set(ids)-eligible_nodes)})
        if omitted is None:
            for sample in ids:
                for group in ('LR-LR','CL-LR','CL-CL'):
                    sub=[r for r in vals if sample not in (r['sample1'],r['sample2']) and r['pair_class']==group]
                    valid=[r for r in sub if r['status']=='assessed']
                    accession.append({'excluded_sample':sample,'pair_class':group,'all_remaining_pairs':len(sub),'assessed_pairs':len(valid),
                                      'mean_equal_sg_fraction':sum(r['equal_sg_fraction'] for r in valid)/len(valid) if valid else 'NA',
                                      'edges_at_005':sum(r['equal_sg_fraction']>=.05 for r in valid)})
    write(OUT/'network_sensitivity.tsv',network); write(OUT/'accession_sensitivity.tsv',accession)

    cp_support=[]; profiles=[]; complete_vectors=[]
    for c in windows:
        cp=Path(pre['window_details'][c]['cp_path']); lines=cp.read_text().splitlines(); cp_donors=lines[0].split()[1:]
        cp_rows={x[0]:dict(zip(cp_donors,map(float,x[1:]))) for x in (line.split() for line in lines[1:])}
        for recipient in sorted(recipients):
            items=[]
            for donor in sorted(donors):
                a,b=sorted((recipient,donor)); items.append((donor,pair_index[(c,a,b)]))
            cp_row=cp_rows.get(recipient)
            all_eligible=all(r['eligible'] for _,r in items)
            ibd_sum=sum(r['candidate_bp_raw'] for _,r in items) if all_eligible else None
            cp_sum=sum(cp_row.values()) if cp_row is not None else None
            status='cp_absent' if cp_row is None else 'ibd_low_callability' if not all_eligible else 'ibd_zero' if ibd_sum==0 else 'cp_zero' if cp_sum==0 else 'matched'
            corr='NA'
            if status=='matched':
                x=np.array([r['candidate_bp_raw']/ibd_sum for _,r in items]); y=np.array([cp_row[d]/cp_sum for d,_ in items])
                if len(set(x))>1 and len(set(y))>1:
                    value=float(spearmanr(x,y).statistic)
                    if math.isfinite(value): corr=value
                for donor,r in items:
                    profiles.append({'chromosome':c,'recipient':recipient,'donor':donor,'role':info[recipient]['role'],
                                     'ibd_fraction':r['candidate_bp_raw']/ibd_sum,'cp_fraction':cp_row[donor]/cp_sum,
                                     'joint_called':r['joint_called'],'sites':r['sites']})
            cp_support.append({'chromosome':c,'recipient':recipient,'role':info[recipient]['role'],
                               'benchmark_71':info[recipient]['role'] in ('component_holdout','study_holdout'),
                               'status':status,'eligible_donor_pairs':sum(r['eligible'] for _,r in items),
                               'ibd_nonzero_donors':sum(r['candidate_bp_raw']>0 for _,r in items) if all_eligible else 'NA',
                               'spearman_donor_profile':corr})
    write(OUT/'cp_support.tsv',cp_support)
    write(OUT/'cp_donor_profiles.tsv',profiles,['chromosome','recipient','donor','role','ibd_fraction','cp_fraction','joint_called','sites'])
    rank={}
    for c in windows:
        subset=[r for r in profiles if r['chromosome']==c]
        valid=sorted({r['recipient'] for r in subset})
        if valid:
            lookup={(r['recipient'],r['donor']):r for r in subset}
            if len(lookup)!=len(valid)*24: raise ValueError('Incomplete matched donor profile')
            ix=np.array([[lookup[(s,d)]['ibd_fraction'] for d in sorted(donors)] for s in valid])
            cx=np.array([[lookup[(s,d)]['cp_fraction'] for d in sorted(donors)] for s in valid])
            rank[c]={'matched_recipients':len(valid),'ibd_rank':int(np.linalg.matrix_rank(ix)),'cp_rank':int(np.linalg.matrix_rank(cx))}
        else: rank[c]={'matched_recipients':0,'ibd_rank':'NA','cp_rank':'NA'}
    with (OUT/'cp_rank.json').open('x') as f:
        json.dump({'windows':rank,'limits':'Numerical rank and within-recipient correlation are descriptive only; CP and IBD features differ.'},f,indent=2); f.write('\n')
    with (OUT/'complete.json').open('x') as f:
        json.dump({'preregistration_sha256':sha(reg),'windows':len(windows),'samples':129,'pairs_per_window':8256,
                   'window_pair_rows':len(window_pairs),'same24_rows':len(geometry),'cp_support_rows':len(cp_support),
                   'control_rows':len(controls),'status':'descriptive postprocessing complete','limits':pre['limitations']},f,indent=2); f.write('\n')
    print('six windows;',len(window_pairs),'window pairs;',len(cp_support),'CP support rows',flush=True)


if __name__=='__main__': main()
