#!/usr/bin/env python3
"""Audit a remaining-window candidate geometry and donor controls."""
import argparse
import collections
import csv
import gzip
import itertools
import json
import math
from pathlib import Path
import re

from pairwise_report import cm_at, union

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')


def length(spans): return sum(b-a+1 for a,b in spans)


def intersect(a,b):
    return union([(max(x,u),min(y,v)) for x,y in a for u,v in b if max(x,u)<=min(y,v)])


def write(path,rows,fields=None):
    if not rows and fields is None: raise ValueError(f'No rows: {path}')
    with path.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('chromosome',choices=('chr1B','chr1D','chr3A','chr3B','chr3D'))
    chrom=p.parse_args().chromosome
    ROOT=RUN/'ibd'/f'{chrom}_official_v1'
    MAP=RUN/'maps'/f'{chrom}.map'
    dest=ROOT/'results_v1'
    dest.mkdir()
    complete=json.loads((ROOT/'calls.complete.json').read_text())
    if len(complete['jobs'])!=(7 if chrom.startswith('chr3') else 3): raise ValueError('Caller batch incomplete')
    with (RUN/'design_v2/roster.tsv').open(newline='') as f:
        roster=list(csv.DictReader(f,delimiter='\t'))
    info={r['sample']:r for r in roster}
    donors={r['sample'] for r in roster if r['role']=='LR_donor'}
    if len(info)!=129 or len(donors)!=24: raise ValueError('Roster mismatch')
    with (ROOT/'pair_callability.tsv').open(newline='') as f:
        calls={(r['sample1'],r['sample2']):r for r in csv.DictReader(f,delimiter='\t')}
    if len(calls)!=8256: raise ValueError('Pair denominator mismatch')
    with (RUN/'painting'/f'{chrom}_lr24.markers.tsv').open(newline='') as f:
        markers=list(csv.DictReader(f,delimiter='\t'))
    keys={(r['chrom'],r['pos'],r['id'],r['ref'],r['alt']) for r in markers}
    positions={int(r['pos']) for r in markers}
    if len(keys)<100 or len(positions)!=len(keys): raise ValueError('Marker identity mismatch')
    points=[(int(x[3]),float(x[2])) for x in (line.split() for line in MAP.read_text().splitlines())]
    if any(not math.isfinite(y) for _,y in points) or any(b[0]<=a[0] or b[1]<a[1] for a,b in zip(points,points[1:])):
        raise ValueError('Invalid map')
    calls_by={}
    stats=[]
    retained_sets={}
    jobs=[('all129','uw',set(info)),('donor24','uw',donors),('donor24','hap',donors)]
    if chrom.startswith('chr3'):
        jobs += [('donor24_copy1','uw',donors),('donor24_copy4','uw',donors),('donor24_copy1','hap',donors),('donor24_copy4','hap',donors)]
    for name,method,eligible_ids in jobs:
        prefix=ROOT/f'{name}_{method}'
        log=Path(str(prefix)+'.stdout').read_text()
        if 'Exit status: 0' not in log or 'End Time' not in log: raise ValueError('Caller log incomplete')
        samples=re.search(r'^\s*samples\s*:\s*(\d+)',log,re.M)
        observed_markers=re.search(r'^\s*markers\s*:\s*(\d+)',log,re.M)
        if not samples or int(samples.group(1))!=len(eligible_ids) or not observed_markers: raise ValueError('Caller sample/marker log mismatch')
        with gzip.open(ROOT/f'{name}.vcf.gz','rt') as f:
            polymorphic=set()
            for line in f:
                if line.startswith('#'): continue
                r=line.rstrip('\n').split('\t'); alleles={a for g in r[9:] for a in g.replace('|','/').split('/') if a!='.'}
                if alleles=={'0','1'}: polymorphic.add(tuple(r[:5]))
        if not polymorphic<=keys: raise ValueError('Unexpected polymorphic marker')
        n_ld='NA'; filtered_count='NA'; difference='NA'
        if method=='uw':
            min_match=re.search(r'^\s*>= minalleles\s*:\s*(\d+)',log,re.M)
            ld_match=re.search(r'^\s*LD-thinned\s*:\s*(\d+)',log,re.M)
            if not min_match or not ld_match or int(observed_markers.group(1))!=len(keys) or int(min_match.group(1))!=len(polymorphic):
                raise ValueError('UW marker/allele denominator mismatch')
            with Path(str(prefix)+'.r2.filtered').open() as f:
                filtered={tuple(line.split()) for line in f if line.strip()}
            if not filtered<=polymorphic or len(filtered)!=len(polymorphic)-int(ld_match.group(1)):
                raise ValueError('UW LD-filtered marker set mismatch')
            kept=polymorphic-filtered
            retained_sets[name]=kept
            n_ld=len(kept); filtered_count=len(filtered)
        else:
            if int(observed_markers.group(1))!=len(polymorphic):
                raise ValueError('hap marker count differs from observed polymorphic markers')
        filename=Path(str(prefix)+('.ibd' if method=='uw' else '.ibd.gz'))
        opener=open if method=='uw' else gzip.open
        groups=collections.defaultdict(list); copies=collections.defaultdict(set); line_count=0
        with opener(filename,'rt') as f:
            for line in f:
                r=line.split(); line_count+=1
                if len(r)!=8 or r[0] not in eligible_ids or r[2] not in eligible_ids or r[0]==r[2] or r[4]!=chrom:
                    raise ValueError('Invalid caller segment')
                a,b=int(r[5]),int(r[6]); score=float(r[7]); pair=tuple(sorted((r[0],r[2])))
                if a not in positions or b not in positions or a>b or not math.isfinite(score) or score<0:
                    raise ValueError('Invalid segment geometry or score')
                if method=='uw' and (r[1]!='0' or r[3]!='0'): raise ValueError('UW homolog fields mismatch')
                if method=='hap':
                    if r[1] not in ('1','2') or r[3] not in ('1','2') or abs(score-(cm_at(b,points)-cm_at(a,points)))>.0011:
                        raise ValueError('hap homolog or cM mismatch')
                    copies[(pair,a,b)].add((r[1],r[3]) if r[0]==pair[0] else (r[3],r[1]))
                groups[pair].append((a,b))
        if method=='hap' and (any(len(x)!=4 for x in copies.values()) or line_count!=4*len(copies)):
            raise ValueError('Unexpected homolog multiplicity')
        calls_by[(name,method)]={pair:union(spans) for pair,spans in groups.items()}
        stats.append({'cohort':name,'method':method,'samples':len(eligible_ids),'input_markers':len(keys),
                      'polymorphic_markers':len(polymorphic),'caller_reported_markers':int(observed_markers.group(1)),
                      'ld_removed':filtered_count,'ld_retained':n_ld,'raw_segment_lines':line_count,'candidate_pairs':len(groups)})
    shifts=[]
    baseline=retained_sets['donor24']
    for name in (['all129','donor24']+(['donor24_copy1','donor24_copy4'] if chrom.startswith('chr3') else [])):
        x=retained_sets[name]
        shifts.append({'cohort':name,'retained_markers':len(x),'shared_with_donor_baseline':len(x&baseline),
                       'lost_vs_donor_baseline':len(baseline-x),'gained_vs_donor_baseline':len(x-baseline),
                       'note':'all129 and donor24 have different cohort ascertainment' if name=='all129' else 'control perturbation changes cohort frequencies and LD'})
    pair_rows=[]; segment_rows=[]
    for name,method,eligible_ids in jobs:
        for pair in itertools.combinations(sorted(eligible_ids),2):
            gt=calls[pair]; spans=calls_by[(name,method)].get(pair,[])
            joint=int(gt['joint_called']); sites=int(gt['sites'])
            status='unscorable_below_50pct_joint' if joint*2<sites else 'candidate_reported' if spans else 'no_candidate_reported'
            pair_rows.append({'cohort':name,'method':method,'sample1':pair[0],'sample2':pair[1],
                              'role1':info[pair[0]]['role'],'role2':info[pair[1]]['role'],'sites':sites,'joint_called':joint,
                              'joint_homozygous':int(gt['joint_homozygous']),'status':status,'candidate_bp':length(spans),'candidate_intervals':len(spans)})
            for a,b in spans:
                segment_rows.append({'cohort':name,'method':method,'sample1':pair[0],'sample2':pair[1],'start_bp':a,'end_bp':b})
    plan=json.loads((RUN/'ibd/controls_remaining_plan.json').read_text())
    with (ROOT/'control_changes.tsv').open(newline='') as f:
        changes={(r['target_cm'],r['source'],r['recipient']):r for r in csv.DictReader(f,delimiter='\t')}
    control_rows=[]
    for interval in plan['intervals'].get(chrom,[]):
        label=str(int(interval['target_cm'])); truth=[(interval['start_bp'],interval['end_bp'])]
        for pair_record in plan['pairs']:
            source,recipient=pair_record['copy_source'],pair_record['copy_recipient']
            pair=tuple(sorted((source,recipient))); counts=changes[(label,source,recipient)]
            old_uw=calls_by[('donor24','uw')].get(pair,[]); old_hap=calls_by[('donor24','hap')].get(pair,[])
            new_uw=calls_by[(f'donor24_copy{label}','uw')].get(pair,[]); new_hap=calls_by[(f'donor24_copy{label}','hap')].get(pair,[])
            common=intersect(new_uw,new_hap)
            for method,old,new in (('uw',old_uw,new_uw),('hap',old_hap,new_hap),('exact_overlap',intersect(old_uw,old_hap),common)):
                inside=length(intersect(new,truth))
                control_rows.append({'target_cm':interval['target_cm'],'actual_cm':interval['actual_cm'],'start_bp':truth[0][0],'end_bp':truth[0][1],
                                     'area':pair_record['area'],'source':source,'recipient':recipient,'method':method,
                                     'selected_sites_in_interval':int(counts['sites_in_interval']),'changed_gt':int(counts['altered_gt']),
                                     'baseline_inside_bp':length(intersect(old,truth)),'control_inside_bp':inside,
                                     'baseline_control_inside_overlap_bp':length(intersect(intersect(old,new),truth)),
                                     'control_outside_bp':length(new)-inside,
                                     'limits':'engineered copy; no natural IBD truth; 1cM below hap default 2cM minimum'})
    write(dest/'caller_stats.tsv',stats)
    write(dest/'ld_retained_shifts.tsv',shifts)
    write(dest/'pairwise.tsv',pair_rows)
    write(dest/'segments.tsv',segment_rows,['cohort','method','sample1','sample2','start_bp','end_bp'])
    if control_rows: write(dest/'controls_geometry.tsv',control_rows)
    with (dest/'summary.json').open('x') as f:
        json.dump({'chromosome':chrom,'jobs':len(jobs),'pair_rows':len(pair_rows),'segment_rows':len(segment_rows),'control_rows':len(control_rows),
                   'constraints':'24 donor homozygotes only for hap; HBD excluded; 1cM control below hap 2cM seed/output; cohort-wide MAF/LD changes; 129 vs 24 not directly comparable'},f,indent=2)
        f.write('\n')
    print(len(jobs),'jobs;',len(pair_rows),'pair rows;',len(control_rows),'control comparisons',flush=True)


if __name__=='__main__': main()
