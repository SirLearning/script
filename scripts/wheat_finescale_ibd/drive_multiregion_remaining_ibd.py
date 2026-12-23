#!/usr/bin/env python3
"""Monitored 2-CPU/8-GiB same-site caller stages for one reviewed window."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import time

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
SCRIPTS=Path(__file__).resolve().parent
PY='/data/home/tusr1/miniconda3/envs/stats/bin/python'


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()


def space():
    used=0
    for root,_,files in os.walk(RUN):
        for name in files:
            try: used+=(Path(root)/name).stat().st_size
            except FileNotFoundError: continue
    free=shutil.disk_usage(RUN).free
    return {'run_bytes':used,'free_bytes':free,'stop':used>9*1024**3 or free<1024**4}


def monitored(command,log_path,cwd,env,affinity,check_space=space,poll_seconds=2):
    def limits():
        os.sched_setaffinity(0,set(affinity))
        resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
    with log_path.open('x') as log:
        proc=subprocess.Popen(['/usr/bin/time','-v']+command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,
                              env=env,start_new_session=True,preexec_fn=limits)
        start=time.monotonic(); reason=None
        try:
            observed_affinity=sorted(os.sched_getaffinity(proc.pid))
            observed_as=resource.prlimit(proc.pid,resource.RLIMIT_AS)
            if observed_affinity!=affinity or observed_as!=(8*1024**3,8*1024**3):
                raise RuntimeError('Child affinity or address-space limit mismatch')
            while proc.poll() is None:
                time.sleep(poll_seconds)
                check=check_space()
                if check['stop']:
                    reason='space_guard_during_stage'
                    try: os.killpg(proc.pid,signal.SIGTERM)
                    except ProcessLookupError: pass
                    try: proc.wait(timeout=10)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid,signal.SIGKILL); proc.wait()
                    break
        except BaseException:
            if proc.poll() is None:
                os.killpg(proc.pid,signal.SIGTERM)
                try: proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid,signal.SIGKILL); proc.wait()
            raise
        code=proc.wait(); check=check_space()
        if check['stop'] and reason is None: reason='space_guard_after_stage'
    return {'command':command,'exit_code':code,'elapsed_seconds':time.monotonic()-start,
            'observed_child_affinity':observed_affinity,'observed_child_address_limit':observed_as,
            'space':check,'stop_reason':reason}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('chromosome',choices=('chr1B','chr1D','chr3A','chr3B','chr3D'))
    chrom=p.parse_args().chromosome
    roster=RUN/'design_v2/roster.tsv'; plan=RUN/'maps/window_plan_v1.json'; controls=RUN/'ibd/controls_remaining_plan.json'
    frozen={roster:'77b0da861e3271ee30674baf5b0972b0fe167c3c8291a81bb95b9b97dbecde63',
            plan:'d016212d56e067d05be6a415e52ef1002b771aca7a3590aa6d3990c0fea92d9b',
            controls:'de8d20c62e4b03adf6c3d266d80b51aa2eaf0136806d425fcd10d2c21875a2cc'}
    if any(sha(x)!=y for x,y in frozen.items()): raise ValueError('Frozen plan changed')
    basis=RUN/'painting'/f'{chrom}_lr24.basis.json'; marker=RUN/'painting'/f'{chrom}_lr24.markers.tsv'
    raw=RUN/'genotypes'/f'{chrom}_raw.vcf.gz'; raw_complete=RUN/'genotypes'/f'{chrom}_complete.json'
    qc=json.loads(basis.read_text()); raw_qc=json.loads(raw_complete.read_text())
    if qc['chromosome']!=chrom or qc['marker_sha256']!=sha(marker) or qc['input_sha256'].get(str(raw))!=sha(raw) or raw_qc['vcf_sha256']!=sha(raw):
        raise ValueError('Basis/VCF provenance mismatch')
    for path,digest in qc['input_sha256'].items():
        if sha(Path(path))!=digest: raise ValueError(f'Basis input changed: {path}')
    marker_hash=sha(marker); basis_hash=sha(basis); raw_hash=sha(raw)
    driver=RUN/'ibd'/f'{chrom}_driver_v1'; result=RUN/'ibd'/f'{chrom}_official_v1'
    if driver.exists() or driver.is_symlink() or result.exists() or result.is_symlink(): raise FileExistsError('Fresh prefix required')
    available=sorted(os.sched_getaffinity(0))
    if len(available)<2: raise RuntimeError('Fewer than two CPUs available for affinity')
    affinity=available[:2]
    scripts=[SCRIPTS/x for x in ('prepare_multiregion_remaining_ibd.py','verify_multiregion_remaining_ibd.py',
                                 'run_multiregion_remaining_ibd.py','summarize_multiregion_remaining_ibd.py')]
    script_hashes={str(x):sha(x) for x in scripts}
    before=space()
    if before['stop']: raise RuntimeError('Space guard at preflight')
    driver.mkdir()
    records=[]
    if qc['pass'] is not True:
        status={'chromosome':chrom,'status':'training_marker_gate_failed_no_caller','marker_sha256':marker_hash,'basis_sha256':basis_hash}
    else:
        env=os.environ.copy(); env.update({'OMP_NUM_THREADS':'2','OPENBLAS_NUM_THREADS':'1'})
        status={'chromosome':chrom,'status':'running','marker_sha256':marker_hash,'basis_sha256':basis_hash,'raw_sha256':raw_hash,
                'affinity_cpus':affinity,'per_process_address_space_bytes':8*1024**3,'preflight_space':before,
                'scripts_sha256':script_hashes,'stages':records}
        for stage,script in zip(('prepare','verify','callers','summary'),scripts):
            if any(sha(Path(path))!=digest for path,digest in script_hashes.items()): raise ValueError('Source script changed during run')
            if sha(marker)!=marker_hash or sha(basis)!=basis_hash or sha(raw)!=raw_hash: raise ValueError('Input changed during run')
            check=space()
            if check['stop']:
                status['status']='space_guard_before_stage'; status['space_event']=check; break
            command=[PY,'-B',str(script),chrom]
            record=monitored(command,driver/f'{stage}.stdout',RUN,env,affinity)
            record['stage']=stage
            records.append(record)
            if record['exit_code']!=0 or record['stop_reason']:
                status['status']=record['stop_reason'] or 'stage_failed'; break
            expected={'prepare':result/'inputs.complete.json','verify':result/'inputs.audit.json',
                      'callers':result/'calls.complete.json','summary':result/'results_v1/summary.json'}[stage]
            if not expected.is_file(): status['status']='completion_marker_missing'; break
            if stage=='verify' and json.loads(expected.read_text()).get('status')!='passed':
                status['status']='audit_failed'; break
        else:
            status['status']='all_stages_complete'
    with (driver/'status.json').open('x') as f:
        json.dump(status,f,indent=2); f.write('\n')
    print(chrom,status['status'],flush=True)
    if status['status'] not in ('all_stages_complete','training_marker_gate_failed_no_caller'):
        raise SystemExit(1)


if __name__=='__main__': main()
