#!/usr/bin/env python3
"""Run the fixed-parameter 128-target CP throughput pilot safely."""
import argparse
import json
import os
import subprocess
import time
from pathlib import Path
from inventory import sha256
from multichrom_batch import RUN, CP, child_limits, space_check
from projection_guard import check as projection_space, batch_dir, wait_monitored

bench=RUN/"painting/projection_bench_1A"
p=argparse.ArgumentParser(description=__doc__); p.add_argument("--batch",type=Path,default=RUN/"painting/projection_batch_128"); a=p.parse_args(); batch=a.batch
full=batch != RUN/"painting/projection_batch_128"
if full: batch_dir(batch); projection_space()
prepared=json.loads((batch/"batch_cp.json").read_text())
for name,digest in (prepared["output_sha256"] | prepared["reference_sha256"]).items():
    if sha256(Path(name))!=digest: raise ValueError("Prepared inputs or reference changed")
if prepared["donors"]!=8 or prepared["samples"]>128 or prepared["basis_sites"]!=38227: raise ValueError("Unexpected pilot dimensions")
space_check(RUN/"painting")
prefix=batch/"batch_cp_run"
command=["/usr/bin/time","-v",CP,"cp","-j","-f",batch/"batch_cp.donors","-g",batch/"batch_cp.phase","-t",batch/"batch_cp.ids","-r",bench/"benchmark.rec","-n","100","-M","0.01","-s","0","-o",prefix]
log=batch/"batch_cp_run.stdout"; status=batch/"batch_cp_run.status.json"
if any(x.exists() or x.is_symlink() for x in (log,status)): raise FileExistsError("Prior or interrupted CP attempt")
env=os.environ.copy(); env.update(OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="1"); start=time.monotonic()
with log.open("x") as f:
    monitored=full and os.environ.get("PROJECTION_DRIVER")!="1"
    proc=subprocess.Popen([str(x) for x in command],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=child_limits,start_new_session=monitored)
    try:
        limits=Path(f"/proc/{proc.pid}/limits").read_text()
        address=next(x for x in limits.splitlines() if x.startswith("Max address space"))
    except (OSError,StopIteration):
        address="unavailable"
    code,reason=wait_monitored(proc) if monitored else (proc.wait(),None)
if full: projection_space()
with status.open("x") as f:
    json.dump({"command":[str(x) for x in command],"exit":code,"stopped_by_space_gate":reason,"elapsed_seconds":time.monotonic()-start,"log_sha256":sha256(log),"time_process_address_space_limit":address},f,indent=2); f.write("\n")
if reason: raise RuntimeError(f"CP stopped by space gate: {reason}")
if code: raise SystemExit(code)
print("128-target CP throughput run completed")
