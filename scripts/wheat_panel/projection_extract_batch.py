#!/usr/bin/env python3
"""Extract only frozen training SNPs for one fixed label-blind batch."""
import argparse
import json
import os
import resource
import shutil
import subprocess
import time
from pathlib import Path
from inventory import sha256
from projection_guard import check as projection_space, batch_dir, wait_monitored

run=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom")
painting=run/"painting"; bench=painting/"projection_bench_1A"
p=argparse.ArgumentParser(description=__doc__); p.add_argument("--batch",type=Path,default=painting/"projection_batch_128"); p.add_argument("--roster",type=Path,default=painting/"projection_roster_v1"); a=p.parse_args()
batch=a.batch; roster=a.roster; doc=json.loads((batch/"batch.json").read_text()); freeze=json.loads((bench/"training_basis_v2.extract.json").read_text())
if batch != painting/"projection_batch_128": batch_dir(batch); projection_space()
if sha256(batch/"batch.keep")!=doc["batch_keep_sha256"] or sha256(batch/"batch.tsv")!=doc["batch_tsv_sha256"] or sha256(roster/"roster.json")!=doc["roster_sha256"]: raise ValueError("Batch/roster hash mismatch")
if sha256(bench/"training_basis_v2.extract.txt")!=freeze["extract_sha256"] or sha256(bench/"training_basis_v2.markers.tsv")!=freeze["allele_table_sha256"] or freeze["marker_count"]!=38227: raise ValueError("Marker basis hash mismatch")
used=sum(x.stat().st_size for x in painting.rglob("*") if x.is_file() and not x.is_symlink())
if used+200*1024**2>2*1024**3 or shutil.disk_usage(painting).free<1024**4: raise OSError("Painting disk or 1 TiB free-space gate failed")
prefix=batch/"extract_1A"; log=batch/"extract_1A.stdout"; status=batch/"extract_1A.status.json"
if any(x.exists() or x.is_symlink() for x in (log,status,Path(str(prefix)+".log"),Path(str(prefix)+".vcf.gz"))): raise FileExistsError("Prior or interrupted extraction retained")
command=["/usr/bin/time","-v","/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2","--pfile","/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered/chr1A.plink2","--allow-extra-chr","--keep",str(batch/"batch.keep"),"--extract",str(bench/"training_basis_v2.extract.txt"),"--export","vcf","bgz","--threads","2","--memory","6000","--out",str(prefix)]
def limits():
    resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3)); os.nice(10)
env=os.environ.copy(); env.update(OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="1"); start=time.monotonic()
with log.open("x") as f:
    monitored=batch != painting/"projection_batch_128" and os.environ.get("PROJECTION_DRIVER")!="1"
    result=subprocess.Popen(command,stdout=f,stderr=subprocess.STDOUT,preexec_fn=limits,env=env,start_new_session=monitored)
    code,reason=wait_monitored(result) if monitored else (result.wait(),None)
if batch != painting/"projection_batch_128": projection_space(reserve=0)
with status.open("x") as f: json.dump({"command":command,"exit":code,"stopped_by_space_gate":reason,"elapsed_seconds":time.monotonic()-start,"log_sha256":sha256(log)},f,indent=2); f.write("\n")
if reason: raise RuntimeError(f"Extraction stopped by space gate: {reason}")
if code: raise SystemExit(code)
print("incremental marker-only extraction complete")
