#!/usr/bin/env python3
"""Preregister six-window training-only EM and c sensitivity; launch nothing."""
import json
import statistics
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT,PLAN,PLAN_HASH,MAP_PLAN,MAP_PLAN_HASH
from multiregion_lr24_cp import space

SOURCE=PAINT/'chr1A_em50_sensitivity_plan.json'
SOURCE_HASH='0a1c4c2bdeb41f880086bfaf25cf85ce581c3a1a906b91a2b3d755359b6959e5'

def main():
    if sha256(PLAN)!=PLAN_HASH or sha256(MAP_PLAN)!=MAP_PLAN_HASH or sha256(SOURCE)!=SOURCE_HASH:raise ValueError('Changed frozen plan')
    freeze=json.loads(PLAN.read_text());pilot=json.loads(SOURCE.read_text());wins=('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D');existing={};elapsed=[];sizes=0
    for job in pilot['jobs']:
        prefix=Path(job['argv'][job['argv'].index('-o')+1]);p=Path(str(prefix)+'.status.json');x=json.loads(p.read_text());
        if not x['validated'] or x['exit']!=0 or x['space_stop'] or sha256(Path(str(prefix)+'.stdout'))!=x['stdout_sha256'] or sha256(Path(str(prefix)+'.chunkcounts.out'))!=x['matrix_sha256'] or sha256(Path(str(prefix)+'.EMprobs.out'))!=x['EM_sha256']:raise ValueError('Prior pilot evidence changed')
        key='|'.join(('chr1A',job['basis'],job['recipient'],job['tag']));existing[key]={'status':str(p),'status_sha256':sha256(p)};elapsed.append(x['elapsed_seconds'])
        sizes+=sum(f.stat().st_size for f in PAINT.glob(prefix.name+'*') if f.is_file() and not f.is_symlink())
    if len(existing)!=12:raise ValueError('Expected twelve unique pilot jobs')
    tasks=[]
    for ch in wins:
        for basis in ('lr24','cl12','joint12_12','study6_6'):
            recipients=freeze['em_recipients'][basis]
            if len(recipients)!=(6 if basis=='lr24' else 12) or len(set(recipients))!=len(recipients):raise ValueError('Wrong frozen recipient set')
            for iid in recipients:
                for tag in ('low','high','default'):
                    key='|'.join((ch,basis,iid,tag));tasks.append({'window':ch,'basis':basis,'recipient':iid,'start':tag,'existing_pilot':existing.get(key)})
    if len(tasks)!=756 or sum(t['existing_pilot'] is not None for t in tasks)!=12:raise ValueError('Unexpected grid')
    out=PAINT/'em50_six_window_scope.json'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh scope required')
    space(32*1024**2)
    with out.open('x') as f:
        json.dump({'tasks':tasks,'counts':{'expected':756,'existing_1A_pilot':12,'new':744,'lr24_total':108,'lr24_reuse':3,'lr24_new':105,'per_other_basis_total':216,'per_other_basis_reuse':3,'per_other_basis_new':213},'pilot_timing':{'n':len(elapsed),'sum_seconds':sum(elapsed),'median_seconds':statistics.median(elapsed),'max_seconds':max(elapsed),'retained_bytes':sizes,'naive_new_serial_seconds':sum(elapsed)/len(elapsed)*744,'limits':'Rough extrapolation from one recipient and 1A only; other windows, recipients and marker counts may differ substantially. Measure before expansion.'},'starts':'10, 100000, 400000 divided by actual haploid nonself donor count; same 50 iterations, fixed seed and mutation, report all starts equally; previous exact pilots reused only after identity and hash checks.', 'selection':'Training-only frozen recipients; no heldout genotypes in parameter selection. Each basis/window uses its own donor-only complete homozygous polymorphic markers; strict map, spacing, sample, callability and output gates required. Missing future CL/joint/study bases are NOT created by this scope; they require separate review before execution.', 'validity':'Each task must have matching recipient/donor identities and count, self excluded, finite positive Ne and mutation (0,0.5), no saturated row, last-two relative changes <=10%. Each recipient/window must report every start and all pairwise endpoint Ne and mutation ratios <=2. No best-start selection; record failures and prohibit calibration if any planned component fails.', 'parameter_rule':'Only if all training recipients and starts for a window/basis pass, use median across all final Ne estimates and median across all final mutation estimates, with no selection of starts; otherwise window fails and c cannot be accepted.', 'c_gate':'For each basis and window run predefined k=5,10,20 with these training-only parameters only after review and complete EM. Within each SG aggregate both planned windows; every required recipient >=20 completed blocks at each k, every c finite and positive, cross-k CV<=0.25, all planned windows included and stable. Any missing/failed stage fails the gate; no K optimization. Passing is not biological validation.', 'resource':'At most 2 CPU and 4GiB, >=1TiB free, 2GiB cumulative painting cap with reserve and monitored writes; fresh prefixes, each output and input hash checked; no overwrites or deleted failures. No new job until independent review.', 'status':'SCOPE ONLY: no new 50-iteration or k/c tasks launched', 'source_sha256':{str(PLAN):sha256(PLAN),str(MAP_PLAN):sha256(MAP_PLAN),str(SOURCE):sha256(SOURCE)},'limitations':'One window per chromosome in two chromosomes per SG and unproven independence limit c; no ancestry claims.'},f,indent=2);f.write('\n')
    print(json.dumps({'expected':len(tasks),'reuse':len(existing),'new':len(tasks)-len(existing),'pilot_total_seconds':sum(elapsed),'pilot_bytes':sizes,'sha256':sha256(out)}))

if __name__=='__main__':main()
