#!/usr/bin/env python3
"""Prepare donor-only all-v-all EM configurations; do not execute them."""
import json
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_lr24_cp import CP, space

def main():
    if sha256(PLAN)!=PLAN_HASH: raise ValueError('Freeze changed')
    freeze=json.loads(PLAN.read_text()); outputs=[]; plans={}
    cp_source=PAINT.parent.parent/'44run_finescale_ibd_pilot/finestructure_official_8b30759/cp/ChromoPainterData.c'
    for b in ('cl12','joint12_12','study6_6'):
        prep_path=PAINT/f'chr1A_{b}.cp_input.json'; prep=json.loads(prep_path.read_text())
        for path,h in (prep['input_sha256']|prep['output_sha256']).items():
            if sha256(Path(path))!=h: raise ValueError('Changed input '+path)
        donors=freeze['bases'][b]; recipients=freeze['em_recipients'][b]
        if len(donors)!=len(set(donors)) or len(recipients)!=len(set(recipients)) or not set(recipients)<=set(donors): raise ValueError('Invalid donor EM recipients')
        phase=PAINT/f'chr1A_{b}.phase'; idspath=PAINT/f'chr1A_{b}.ids'
        ids=[x.split()[0] for x in idspath.read_text().splitlines()]
        with phase.open() as f:
            n=int(f.readline()); sites=int(f.readline()); positions=f.readline(); sequences=[line.strip() for line in f]
        if ids[:len(donors)]!=donors or len(ids)!=n or len(sequences)!=n or sites!=prep['sites'] or any(len(x)!=sites or '9' in x for x in sequences[:len(donors)]): raise ValueError('Donor-only phase mismatch')
        outphase=PAINT/f'chr1A_{b}_em_donors.phase'; outids=PAINT/f'chr1A_{b}_em_donors.ids'
        if any(x.exists() or x.is_symlink() for x in (outphase,outids)): raise FileExistsError('Fresh EM setup required')
        space(32*1024**2)
        with outphase.open('x') as f:
            f.write(f'{len(donors)}\n{sites}\n{positions}'); f.writelines(x+'\n' for x in sequences[:len(donors)])
        with outids.open('x') as f:
            for iid in donors: f.write(f'{iid}\t{iid}\t1\n')
        outputs.extend((outphase,outids))
        neligible=len(donors)-1; jobs=[]
        for iid in recipients:
            index=donors.index(iid)+1
            for tag,start in (('low',10.0),('high',100000.0),('default',400000/neligible)):
                prefix=PAINT/f'chr1A_{b}_em_{index:02d}_{tag}'
                cmd=[str(CP),'cp','-j','-a',str(index),str(index),'-i','10','-in','-iM','-n',str(start),'-M','0.01','-s','0','-S','20261219','-g',str(outphase),'-t',str(outids),'-r',str(PAINT/f'chr1A_{b}.rec'),'-o',str(prefix)]
                jobs.append({'recipient':iid,'recipient_1based':index,'eligible_donor_haplotypes':neligible,'initial_Ne':start,'tag':tag,'argv':cmd})
        plans[b]={'donors':donors,'recipients':recipients,'jobs':jobs,'prep_sha256':sha256(prep_path),'phase_sha256':sha256(outphase),'ids_sha256':sha256(outids)}
    out=PAINT/'chr1A_em_donor_only_plan.json'
    if out.exists() or out.is_symlink(): raise FileExistsError('Fresh EM plan required')
    with out.open('x') as f:
        json.dump({'bases':plans,'source_self_exclusion_sha256':sha256(cp_source),'CP_sha256':sha256(CP),'prior_all_vs_all_zero_diagonal':'51run/painting/chr1A_linked.chunkcounts.out','status':'prepared only, NO EM EXECUTED','limits':'Each -a job contains only frozen donor genomes; current recipient removed by CP source. Recheck self-copy, log, convergence, saturation and gate on actual run; default Ne uses actual non-self haploid donor count.'},f,indent=2);f.write('\n')
    print(json.dumps({'jobs':sum(len(x['jobs']) for x in plans.values()),'donor_counts':{b:len(x['donors']) for b,x in plans.items()},'plan_sha256':sha256(out)}))

if __name__=='__main__': main()
