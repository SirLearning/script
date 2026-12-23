#!/usr/bin/env python3
"""Check independent forward likelihood on real observed and masked controls."""
import json
import math
from pathlib import Path
from inventory import sha256
from cp_likelihood_toy import RUN,space
from predictive_oob_corners import forward

ROOT=RUN/'cp/predictive_v1';FREEZE=ROOT/'freeze.json';CONTROL=ROOT/'multi_control_v1';SUMMARY=CONTROL/'summary.json';EXPECTED='7c6b50dfa1dc6fd46e67a29a62701a3993d9795dbdeb521f2869cee5b588b972'

def load_phase(path):
    with path.open() as f:
        n=int(f.readline());sites=int(f.readline());pos=list(map(int,f.readline().split()[1:]));seq=[x.strip() for x in f]
    if len(seq)!=n or len(pos)!=sites or any(len(x)!=sites for x in seq):raise ValueError('Malformed phase')
    return pos,seq

def main():
    if sha256(SUMMARY)!=EXPECTED:raise ValueError('Changed control summary')
    control=json.loads(SUMMARY.read_text());f=json.loads(FREEZE.read_text())
    if sha256(FREEZE)!=control['freeze_sha256']:raise ValueError('Changed predictive freeze')
    inp=f['raw_chr1']['chr1A'];phase=Path(inp['phase']);ids=Path(inp['ids']);rec=Path(inp['rec']);masked=CONTROL/'masked.phase'
    if sha256(phase)!=control['source_phase_sha256'] or sha256(masked)!=control['masked_phase_sha256']:raise ValueError('Changed phase')
    for p in (ids,rec):
        if sha256(p)!=f['input_sha256'][str(p)]:raise ValueError('Changed supporting input')
    names=[x.split()[0] for x in ids.read_text().splitlines()];pos,obs=load_phase(phase);mpos,mask=load_phase(masked)
    if pos!=mpos or len(names)!=len(set(names)) or len(names)!=len(obs) or len(mask)!=len(obs):raise ValueError('Phase identity mismatch')
    donorids=f['cohorts']['lr24']['donors'];donors=[obs[names.index(i)] for i in donorids];sample=control['masked_sample'];j=names.index(sample);k=control['masked_zero_based_site_index']
    if any(x!=y for i,(x,y) in enumerate(zip(obs,mask)) if i!=j) or obs[j][k] not in '01' or mask[j]!=obs[j][:k]+'9'+obs[j][k+1:]:raise ValueError('Masked phase changed other cells')
    rates=[float(x.split()[1]) for x in rec.read_text().splitlines()[1:]]
    if len(rates)!=len(pos):raise ValueError('Map length mismatch')
    outrows=[]
    for item in control['comparisons']:
        state=item['state'];iid=item['sample'];target=(obs if state=='observed' else mask)[names.index(iid)];called=sum(x in '01' for x in target)
        if called!=item['observed_calls'] or called==0:raise ValueError('Callable count mismatch')
        vector=forward(donors,target,pos,rates,100,.01);diff=abs(vector-item['multi'])
        if not math.isfinite(vector) or diff>1e-6 or diff/called>1e-8:raise ValueError('Vectorized real control mismatch')
        outrows.append({'state':state,'sample':iid,'observed_calls':called,'official':item['multi'],'vector':vector,'absolute_difference':diff,'per_call_difference':diff/called})
    if len(outrows)!=4:raise ValueError('Missing controls')
    out=CONTROL/'vector_check.json'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh output required')
    space()
    with out.open('x') as h:json.dump({'comparisons':outrows,'all_pass':True,'input_sha256':{str(x):sha256(x) for x in (FREEZE,SUMMARY,phase,ids,rec,masked)},'script_sha256':sha256(Path(__file__).resolve()),'limits':'Two tuning recipients at one setting; does not validate a full grid or prove generalization.'},h,indent=2,allow_nan=False);h.write('\n')
    print(json.dumps({'comparisons':len(outrows),'max_abs_difference':max(x['absolute_difference'] for x in outrows),'sha256':sha256(out)}))

if __name__=='__main__':main()
