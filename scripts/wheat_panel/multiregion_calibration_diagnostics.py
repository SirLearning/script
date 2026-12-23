#!/usr/bin/env python3
"""Summarize observed LR24 EM trajectories without accepting c."""
import collections
import csv
import json
import math
from pathlib import Path
from inventory import sha256
from multiregion_lr24_cp import space

ROOT=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion/painting/em50_lr24_recovery_v3')
PAINT=ROOT.parent

def main():
    comp=json.loads((ROOT/'completion.json').read_text());jobs=ROOT/'completion.jobs.tsv';groups=ROOT/'completion.groups.tsv'
    if sha256(jobs)!=comp['jobs_sha256'] or sha256(groups)!=comp['groups_sha256']:raise ValueError('Completion evidence changed')
    with jobs.open(newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    if len(rows)!=108:raise ValueError('Missing planned jobs')
    obs=[]
    for r in rows:
        path=Path(r['status_path'])
        if not path.is_file():continue
        status=json.loads(path.read_text());argv=status['argv'];prefix=Path(argv[argv.index('-o')+1]);em=Path(str(prefix)+'.EMprobs.out');matrix=Path(str(prefix)+'.chunkcounts.out')
        if not em.is_file() or not matrix.is_file():continue
        lines=em.read_text().splitlines();m=matrix.read_text().splitlines()
        try:
            prev=[float(x) for x in lines[-2].split()];last=[float(x) for x in lines[-1].split()];vals=[float(x) for x in m[1].split()[1:]]
            if len(prev)!=4 or len(last)!=4 or any(not math.isfinite(x) for x in prev+last+vals):raise ValueError('nonfinite')
            sites=json.loads((PAINT/f"{r['window']}_lr24.cp_input.json").read_text())['sites'];s=sum(vals)
            change=lambda i:abs(last[i]-prev[i])/abs(prev[i]) if prev[i] else None
            obs.append({'window':r['window'],'recipient':r['recipient'],'start':r['tag'],'verified':r['verified'],'stable':r['stable'],'origin':r['origin'],'Ne':last[2],'mu':last[3],'Ne_last_rel_change':change(2),'mu_last_rel_change':change(3),'chunk_sum':s,'sites':sites,'chunk_fraction':s/sites,'saturated':s<=1.05 or s>=.95*sites,'status_sha256':sha256(path),'EM_sha256':sha256(em),'matrix_sha256':sha256(matrix)})
        except (ValueError,IndexError,ZeroDivisionError):continue
    grouping=collections.defaultdict(list)
    for x in obs:grouping[(x['window'][-1],x['start'])].append(x)
    summaries=[]
    for (sg,tag),v in sorted(grouping.items()):
        summaries.append({'sg':sg,'start':tag,'observed':len(v),'verified':sum(x['verified']=='True' for x in v),'unstable_or_invalid':sum(x['stable']!='True' for x in v),'zero_mu':sum(x['mu']==0 for x in v),'saturated':sum(x['saturated'] for x in v),'Ne_min':min(x['Ne'] for x in v),'Ne_max':max(x['Ne'] for x in v),'mu_min':min(x['mu'] for x in v),'mu_max':max(x['mu'] for x in v),'chunk_fraction_min':min(x['chunk_fraction'] for x in v),'chunk_fraction_max':max(x['chunk_fraction'] for x in v)})
    paths=[PAINT/'lr24_calibration_trajectories.tsv',PAINT/'lr24_calibration_by_sg_start.tsv',PAINT/'lr24_calibration_diagnostics.json']
    if any(x.exists() or x.is_symlink() for x in paths):raise FileExistsError('Fresh outputs required')
    space(32*1024**2)
    for path,data in zip(paths[:2],(obs,summaries)):
        with path.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
    with paths[2].open('x') as f:
        json.dump({'planned':108,'observed_parseable':len(obs),'verified':comp['verified_jobs'],'passing_groups':comp['passing_groups'],'c_accepted':False,'completion_sha256':sha256(ROOT/'completion.json'),'trajectories_sha256':sha256(paths[0]),'by_sg_start_sha256':sha256(paths[1]),'limits':'50-iteration empirical trajectories only; missing and failed jobs are not replaced or selected. Fixed map and marker ascertainment matter. No c or ancestry claim; LR24 failure does not imply CL/joint/study failure.'},f,indent=2);f.write('\n')
    print(json.dumps({'planned':108,'observed_parseable':len(obs),'verified':comp['verified_jobs'],'c_accepted':False}))

if __name__=='__main__':main()
