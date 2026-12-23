#!/usr/bin/env python3
"""Preregister equal 50-iteration sensitivity, without running EM."""
import json
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_lr24_cp import space

def main():
    a=PAINT/'chr1A_em_donor_only_plan.json';b=PAINT/'chr1A_lr24_directional_v2_plan.json'
    if sha256(a)!='6d0e39ce4804ec138029ca47e1d54d297bf44c7ca2c5b711a97ba1782142cad0' or sha256(b)!='006e9ce82a1203b323ddeefa0678fb2c318618435013271c4c04d9d1a9607b4d':raise ValueError('Changed source plan')
    donor=json.loads(a.read_text());direction=json.loads(b.read_text());jobs=[]
    for name in ('cl12','joint12_12','study6_6','lr24'):
        group=donor['bases'][name] if name!='lr24' else direction
        pool=group['jobs'];recipient=pool[0]['recipient'];selected=[x for x in pool if x['recipient']==recipient]
        if [x['tag'] for x in selected]!=['low','high','default']:raise ValueError('Unexpected starts')
        for item in selected:
            argv=list(item['argv']);i=argv.index('-i')
            if argv[i+1]!='10':raise ValueError('Unexpected iteration count')
            argv[i+1]='50';o=argv.index('-o')+1;old=Path(argv[o]);argv[o]=str(old.with_name(old.name.replace('_em_', '_em50_').replace('_em_v2_', '_em50_v2_')))
            if name=='lr24':
                j=argv.index('-f')
                if argv[j+2:j+4]!=['0','0'] or '-a' in argv:raise ValueError('Wrong directional args')
            elif '-f' in argv or '-a' not in argv:raise ValueError('Wrong donor-only args')
            jobs.append({'basis':name,'recipient':recipient,'tag':item['tag'],'eligible_donor_haplotypes':item['eligible_donor_haplotypes'],'initial_Ne':item['initial_Ne'],'argv':argv})
    out=PAINT/'chr1A_em50_sensitivity_plan.json'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh plan required')
    for job in jobs:
        if list(PAINT.glob(Path(job['argv'][job['argv'].index('-o')+1]).name+'*')):raise FileExistsError('Existing EM50 prefix')
    space(32*1024**2)
    with out.open('x') as f:
        json.dump({'jobs':jobs,'source_sha256':{str(a):sha256(a),str(b):sha256(b)},'iterations':50,'gates':'All 3 starts reported equally; per-start finite Ne>0, 0<mu<0.5, last-step relative Ne and mu <=0.10, row sum >1.05 and <95% of sites; all pairwise endpoint Ne and mu ratios <=2. Preserve each failure. A converged endpoint alone does not validate c. No best start selection; no changed thresholds.','c_gate':'All planned windows and recipients, >=20 blocks per recipient at k=5/10/20 and cross-k CV<=0.25 remain required; this 1A sensitivity cannot pass c.','status':'FROZEN ONLY; no 50-iteration run authorized before R52 review','prior':'All 10-iteration successes and failures remain unchanged.'},f,indent=2);f.write('\n')
    print(json.dumps({'jobs':len(jobs),'sha256':sha256(out)}))

if __name__=='__main__':main()
