#!/usr/bin/env python3
"""Run ready map-gated windows serially; stop on partial or failed work."""
import argparse
import json
import os
import re
import resource
import shutil
import stat
import subprocess
import sys
import time
from pathlib import Path
from inventory import sha256

RUN=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom")
OLD=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot")
SCRIPTS=Path("/data/home/tusr1/git/script/scripts/wheat_panel")
PLAN_SHA="b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d"
PYTHON="/data/home/tusr1/miniconda3/envs/stats/bin/python"
CP=OLD/"finestructure_official_8b30759/build/fs"


def space_check(out):
    used=sum(x.stat().st_size for x in out.rglob("*") if x.is_file() and not x.is_symlink())
    if used+100*1024**2 > 2*1024**3 or shutil.disk_usage(out).free < 612*1024**2:
        raise OSError("Painting budget or free-space reserve exhausted")


def child_limits():
    resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
    os.nice(10)


def run_checked(command, log, status):
    if log.exists() or log.is_symlink() or status.exists() or status.is_symlink():
        raise FileExistsError(f"Prior or interrupted stage: {log}")
    env=os.environ.copy(); env.update(OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="1")
    started=time.monotonic()
    with log.open("x") as f:
        proc=subprocess.run([str(x) for x in command],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=child_limits,check=False)
    with status.open("x") as f:
        json.dump({"command":[str(x) for x in command],"exit":proc.returncode,"elapsed_seconds":time.monotonic()-started,"log_sha256":sha256(log)},f,indent=2); f.write("\n")
    return proc.returncode


def verify_prior(prefix):
    report=json.loads(Path(str(prefix)+".report.json").read_text())
    verified=json.loads(Path(str(prefix)+".verified.json").read_text())
    if not report["passed"]: raise ValueError("Prior report not passed")
    for stage in ("prepare", "verify"):
        status=json.loads(Path(str(prefix)+f".{stage}.status.json").read_text())
        if status["exit"] != 0 or sha256(Path(str(prefix)+f".{stage}.stdout")) != status["log_sha256"]:
            raise ValueError(f"Prior {stage} status/hash mismatch")
    for source,digest in (report["input_sha256"] | report["output_sha256"]).items():
        if sha256(Path(source)) != digest: raise ValueError(f"Prior hash mismatch: {source}")
    for mode in ("linked","unlinked"):
        stage=Path(str(prefix)+"_"+mode)
        status=json.loads(Path(str(stage)+".status.json").read_text())
        if status["exit"]!=0 or sha256(Path(str(stage)+".stdout"))!=verified[mode]["log_sha256"] or sha256(Path(str(stage)+".chunkcounts.out"))!=verified[mode]["matrix_sha256"]:
            raise ValueError("Prior CP completion/hash mismatch")


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("chromosomes",nargs="+"); args=p.parse_args()
    out=RUN/"painting"; plan=RUN/"map_window_plan_v2.json"
    if sha256(plan)!=PLAN_SHA or out.resolve() != out or not out.is_dir(): raise ValueError("Plan or output directory mismatch")
    document=json.loads(plan.read_text())
    for chrom in args.chromosomes:
        if not re.fullmatch(r"chr[1-7][ABD]",chrom): raise ValueError("Invalid chromosome")
        entry=[r for r in document["windows"] if r["chromosome"]==chrom]
        if len(entry)!=1: raise ValueError("Missing plan record")
        if entry[0]["status"]!="selected":
            print(f"{chrom}: skip unsupported map window",flush=True); continue
        prefix=out/chrom
        if Path(str(prefix)+".verified.json").exists():
            verify_prior(prefix); print(f"{chrom}: previously verified",flush=True); continue
        inputs=[RUN/"genotypes"/f"{chrom}_raw_vcf.vcf.gz",RUN/"maps"/f"{chrom}.map",OLD/"official_sources/csre_qc_v2"/f"{chrom}.anchors.tsv"]
        if any(not x.exists() for x in inputs):
            print(f"{chrom}: input not ready; stopping",flush=True); return
        if any(not stat.S_ISREG(x.stat().st_mode) for x in inputs): raise ValueError("Input not regular")
        space_check(out)
        pre=[PYTHON,"-B",SCRIPTS/"multichrom_cp_prepare.py",*inputs,plan,PLAN_SHA,OLD/"panel/cp_train32/train32.tsv",chrom,prefix]
        code=run_checked(pre,Path(str(prefix)+".prepare.stdout"),Path(str(prefix)+".prepare.status.json"))
        if code==2 and Path(str(prefix)+".report.json").exists():
            print(f"{chrom}: genotype gate not met; skipped",flush=True); continue
        if code!=0: raise RuntimeError(f"{chrom}: preflight exit {code}; retain partials")
        for mode in ("linked","unlinked"):
            space_check(out)
            cp_prefix=Path(str(prefix)+"_"+mode)
            cp=[CP,"cp","-j","-a","0","0","-g",Path(str(prefix)+".phase"),"-t",Path(str(prefix)+".ids")]
            cp.extend(["-r",Path(str(prefix)+".rec")] if mode=="linked" else ["-u"])
            cp.extend(["-n","100","-M","0.01","-s","0","-o",cp_prefix])
            code=run_checked(cp,Path(str(cp_prefix)+".stdout"),Path(str(cp_prefix)+".status.json"))
            if code!=0: raise RuntimeError(f"{chrom}/{mode}: CP exit {code}; retain partials")
        code=run_checked([PYTHON,"-B",SCRIPTS/"verify_multichrom_cp.py",prefix],Path(str(prefix)+".verify.stdout"),Path(str(prefix)+".verify.status.json"))
        if code!=0: raise RuntimeError(f"{chrom}: verification exit {code}")
        print(f"{chrom}: complete and verified",flush=True)


if __name__=="__main__": main()
