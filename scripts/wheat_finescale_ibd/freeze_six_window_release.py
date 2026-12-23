#!/usr/bin/env python3
"""Freeze source hashes and descriptive six-window reporting rules."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OUT=RUN/'ibd/six_window_release_v1'


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    if OUT.exists() or OUT.is_symlink(): raise FileExistsError('Fresh directory required')
    roster=RUN/'design_v2/roster.tsv'
    if sha(roster)!='77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63':
        raise ValueError('Roster hash changed')
    with roster.open(newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
    ids={r['sample'] for r in rows}; donors={r['sample'] for r in rows if r['role']=='LR_donor'}
    recipients=ids-donors
    if len(ids)!=129 or len(donors)!=24 or len(recipients)!=105 or sum(r['role'] in ('component_holdout','study_holdout') for r in rows)!=71:
        raise ValueError('Unexpected frozen roles')
    windows=['chr1A','chr3A','chr1B','chr3B','chr1D','chr3D']
    paths=[roster,RUN/'maps/window_plan_v1.json',RUN/'ibd/chr1A_controls_plan.json',RUN/'ibd/controls_remaining_plan.json']
    details={}
    for c in windows:
        root=RUN/'ibd'/f'{c}_official_v1'
        for name in ('caller_stats.tsv','pairwise.tsv','segments.tsv','ld_retained_shifts.tsv','summary.json'):
            paths.append(root/'results_v1'/name)
        if c in ('chr1A','chr3A','chr3B','chr3D'): paths.append(root/'results_v1/controls_geometry.tsv')
        mask=RUN/'painting'/f'{c}_lr24.markers.tsv'
        paths.append(mask)
        with mask.open(newline='') as f: markers=list(csv.DictReader(f,delimiter='\t'))
        pos=[int(r['pos']) for r in markers]
        if len(pos)<100 or any(b<=a for a,b in zip(pos,pos[1:])): raise ValueError('Invalid selected marker span')
        cp=RUN/'painting'/f'{c}_lr24_fixed_replay_v2.chunkcounts.out' if c=='chr1A' else RUN/'painting'/f'{c}_lr24_fixed.chunkcounts.out'
        paths.append(cp)
        lines=cp.read_text().splitlines(); header=lines[0].split()
        if header[0]!='Recipient' or len(header)!=25 or set(header[1:])!=donors: raise ValueError('CP donor orientation mismatch')
        seen=set()
        for line in lines[1:]:
            x=line.split()
            if len(x)!=25 or x[0] in seen or x[0] not in recipients or any(not math.isfinite(float(v)) or float(v)<0 for v in x[1:]):
                raise ValueError('CP recipient matrix mismatch')
            seen.add(x[0])
        details[c]={'marker_count':len(pos),'span_bp':pos[-1]-pos[0]+1,'first_bp':pos[0],'last_bp':pos[-1],
                    'cp_recipients':len(seen),'cp_missing_recipients':sorted(recipients-seen),'cp_path':str(cp)}
    if any(not p.is_file() for p in paths): raise FileNotFoundError('Missing source file')
    result={'status':'frozen_post_exploration_no_new_genotype_work','inputs_sha256':{str(p):sha(p) for p in paths},
            'windows':windows,'window_details':details,'donor_ids':sorted(donors),'recipient_ids':sorted(recipients),
            'rules':{'eligibility':'UW pair joint called selected markers >=50%; otherwise NA, never zero',
                     'physical_exposure':'first-to-last selected donor-marker span, not callable bases',
                     'sg_exposure':'both fixed windows in an SG must be eligible; all six for equal-SG result; report partial exposure separately',
                     'reference_overlap':'same donor pair and window, original 129 UW versus 24 UW/hap; different cohort LD/allele selection prevents causal comparison',
                     'controls':'fixed 12 donor pairs, original and separate 1/4 cM engineered copies on 1A and 3A/B/D; report preexisting geometry, changes, outside lengths and LD/monomorphic shifts',
                     'network':'post-exploration fixed 0.01/0.05/0.10 fractions from earlier pilot; NA edges are unassessed, never zero; leave-one-window and accession are sensitivities not CI',
                     'cp':'recipient row by donor column. Require CP row and all 24 IBD donor pairs eligible in each included window. Normalize each method over the same donors/windows only when sums positive; zero or missing vector is NA, never imputed. Show support, rank and descriptive within-row Spearman, not ancestry or method equivalence',
                     'roles':'71 component/study holdouts are benchmark cases with study confounding; other 34 recipients are reference-adjacent/supplement, not pooled as validation'},
            'limitations':'Selected windows and donors, unknown relatedness and all-cohort source ascertainment; no prospective IBD truth, ancestry validation or independent full-cohort claim.'}
    OUT.mkdir()
    with (OUT/'preregistration.json').open('x') as f: json.dump(result,f,indent=2); f.write('\n')
    print('Frozen six windows, 129 IDs, 24 donors and 105 recipients; no downstream statistics yet',flush=True)


if __name__=='__main__': main()
