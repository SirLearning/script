#!/usr/bin/env python3
"""Freeze the first LR24 out-of-bag corner pilot before marker inspection."""
import json
from pathlib import Path
from inventory import sha256
from cp_likelihood_toy import RUN,space

ROOT=RUN/'cp/predictive_v1';FREEZE=ROOT/'freeze.json';EXPECTED='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948'

def main():
    if sha256(FREEZE)!=EXPECTED:raise ValueError('Changed predictive freeze')
    f=json.loads(FREEZE.read_text());donors=f['lr24_oob']['donors_and_recipients'];recipient=donors[0]
    if len(donors)!=24 or len(set(donors))!=24:raise ValueError('Unexpected LR24 cohort')
    out=ROOT/'oob_corner_plan.json'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh plan required')
    space()
    with out.open('x') as h:
        json.dump({'freeze_sha256':EXPECTED,'donors_ordered':donors,'recipient':recipient,'windows':['chr1A','chr1B','chr1D'],'corners':[{'Ne':n,'mu':m} for n in (10,100000) for m in (.0001,.1)],'mode':'official -j -a index index -i 0 with recipient self excluded; 23 donor haplotypes', 'marker_rule':'intersection of frozen LR24 complete donor sites with MAC>=2 among all 24; exact identity, map integration and strict gap gates', 'vector_check':'independent normalized forward, compare each corner to official natural logL absolute<=1e-6 and per observed call<=1e-8; no vectorized search on any failure', 'limits':'The target contributes to MAC ascertainment; OOB likelihood is an internal comparator and not independent heldout prediction. These corners cannot identify an optimum.'},h,indent=2);h.write('\n')
    print(json.dumps({'recipient':recipient,'corners_per_SG':4,'sha256':sha256(out)}))

if __name__=='__main__':main()
