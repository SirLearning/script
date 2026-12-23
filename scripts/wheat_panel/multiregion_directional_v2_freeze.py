#!/usr/bin/env python3
"""Freeze corrected explicit -f ranges and a fixed-run replay; execute nothing."""
import json
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_lr24_cp import CP, space

OLD=PAINT/'chr1A_lr24_directional_em_plan.json'
OLDHASH='e778edd9bfd3492189f9ee86c9cb594f7aafbd585be66ea7dca0f324a712b268'

def corrected(argv, replacement):
    argv=list(argv);i=argv.index('-f');argv[i+2:i+2]=['0','0'];argv[argv.index('-o')+1]=str(replacement)
    return argv

def main():
    if sha256(PLAN)!=PLAN_HASH or sha256(OLD)!=OLDHASH: raise ValueError('Changed source plan')
    old=json.loads(OLD.read_text());fixed_path=PAINT/'chr1A_lr24_fixed.status.json';fixed=json.loads(fixed_path.read_text())
    if fixed['exit']!=0 or not fixed['validated'] or fixed['space_stop'] or sha256(CP)!=old['CP_sha256']: raise ValueError('Invalid original fixed run')
    for path,h in fixed['output_sha256'].items():
        if sha256(Path(path))!=h: raise ValueError('Fixed output changed')
    jobs=[]
    for item in old['jobs']:
        oldargv=item['argv'];cfg=Path(oldargv[oldargv.index('-f')+1])
        if sha256(cfg)!=item['config_sha256']: raise ValueError('Changed directional config')
        oldprefix=Path(oldargv[oldargv.index('-o')+1]);newprefix=oldprefix.with_name(oldprefix.name.replace('directional_em_','directional_em_v2_'))
        jobs.append({**item,'argv':corrected(oldargv,newprefix)})
    replay_prefix=PAINT/'chr1A_lr24_fixed_replay_v2'
    replay=corrected(fixed['command'],replay_prefix)
    output=PAINT/'chr1A_lr24_directional_v2_plan.json'
    if output.exists() or output.is_symlink() or list(PAINT.glob(replay_prefix.name+'*')): raise FileExistsError('Existing output')
    space(32*1024**2)
    with output.open('x') as f:
        json.dump({'previous_plan_sha256':OLDHASH,'CP_sha256':sha256(CP),'fixed_status_sha256':sha256(fixed_path),'fixed_matrix_sha256':sha256(PAINT/'chr1A_lr24_fixed.chunkcounts.out'),'fixed_replay_argv':replay,'comparison':'Exact donor header and recipient row order/IDs; finite numerical cell absolute difference <=1e-6; no newly added/dropped rows. Record input hashes, exit, resource, output hashes.','jobs':jobs,'status':'FROZEN only; no replay or new EM executed','limits':'Per-recipient directional -f config contains 24 disjoint donors and one LR surrogate R; explicit 0 0 selects all R in that one-recipient config. Do not execute before review.'},f,indent=2);f.write('\n')
    print(json.dumps({'jobs':len(jobs),'replay':True,'sha256':sha256(output)}))

if __name__=='__main__':main()
