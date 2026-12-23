#!/usr/bin/env python3
"""Freeze or serially execute the reviewed 1A 2,555-target projection."""
import argparse
import csv
import json
import os
import resource
import subprocess
import time
from pathlib import Path
from inventory import sha256,table
from projection_guard import PAINTING,check,wait_monitored

ROOT=PAINTING/"projection_full_v3"; ROSTER=PAINTING/"projection_roster_v3"; BENCH=PAINTING/"projection_bench_1A"; FIRST=PAINTING/"projection_batch_128"
SCRIPTS=Path("/data/home/tusr1/git/script/scripts/wheat_panel"); PY="/data/home/tusr1/miniconda3/envs/stats/bin/python"
CP=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/finestructure_official_8b30759/build/fs")
SOURCE=Path("/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered/chr1A.plink2")
SOURCE_SHA={".pgen":"f709583dabc884e5a2be1ba28e53a97b5ea2e63370bc428b0fd5bfd019658be6",".pvar":"f7f68292ff2f3a122e40eafefee15b87be678b383260826d2274ef61b4fdc6c1",".psam":"09e5849afba26be81df0ded7fcfbaf9334addd2a4f36a170e66cac9bfb06f9f8"}
STAGES=("extract","check","prepare","cp","fit")
NESTED_STATUS=("extract_1A.status.json","batch_cp_run.status.json")
REQUIRED={"started.json","batch.tsv","batch.keep","batch.json","extract_1A.status.json","extract_1A.check.json","batch_cp.json","batch_cp_run.status.json","batch_cp_run.chunkcounts.out","batch_fit.json","batch_fit.blind.tsv"} | {f"driver_{s}.status.json" for s in STAGES}
PROGRAMS=("projection_driver.py","projection_guard.py","projection_extract_batch.py","projection_check_batch.py","projection_batch_prepare.py","projection_batch_cp.py","projection_batch_fit.py","inventory.py","multichrom_batch.py")


def batches(ids,first=128,size=128):
    if len(ids)!=len(set(ids)) or len(ids)!=2555 or first!=128 or size!=128: raise ValueError("Unexpected target roster")
    blocks=[{"offset":i,"ids":ids[i:i+size]} for i in range(first,len(ids),size)]
    flat=[v for b in blocks for v in b["ids"]]
    if len(blocks)!=19 or flat!=ids[first:] or len(set(flat))!=2427 or set(flat)&set(ids[:first]): raise ValueError("Batch coverage mismatch")
    return blocks


def classify(path,expected=None):
    if not path.exists() and not path.is_symlink(): return "unstarted"
    if path.is_symlink() or not path.is_dir(): return "partial"
    if not (path/"done.json").is_file(): return "partial"
    d=json.loads((path/"done.json").read_text())
    if not REQUIRED<=set(d.get("files",{})): raise ValueError("Incomplete completed-batch manifest")
    actual={x.name for x in path.iterdir() if x.name!="done.json" and x.is_file() and not x.is_symlink()}
    if any(x.is_symlink() or x.is_dir() for x in path.iterdir()) or actual!=set(d["files"]): raise ValueError("Completed batch file inventory changed")
    for name,digest in d["files"].items():
        f=path/name
        if f.is_symlink() or not f.is_file() or sha256(f)!=digest: raise ValueError("Completed batch changed")
    for stage in STAGES:
        status=json.loads((path/f"driver_{stage}.status.json").read_text())
        if status["exit"]!=0 or status.get("space_stop"): raise ValueError("Completed batch has failed or space-stopped stage")
    for name in NESTED_STATUS:
        status=json.loads((path/name).read_text())
        if status["exit"]!=0 or status.get("stopped_by_space_gate"): raise ValueError("Completed batch has failed or space-stopped nested process")
    if expected is not None:
        started=json.loads((path/"started.json").read_text())
        if started["offset"]!=expected["offset"] or started["ids"]!=expected["ids"] or d.get("offset")!=expected["offset"] or d.get("count")!=len(expected["ids"]) or [r["sample"] for r in table(path/"batch.tsv")]!=expected["ids"]: raise ValueError("Completed batch target manifest differs")
    return "complete"


def fingerprint(path):
    s=path.stat(); return {"size":s.st_size,"mtime_ns":s.st_mtime_ns,"ctime_ns":s.st_ctime_ns,"dev":s.st_dev,"ino":s.st_ino}


def static_inputs():
    paths=[ROSTER/"roster.json",ROSTER/"targets_blind.tsv",ROSTER/"targets.keep",BENCH/"training_basis_v2.extract.json",BENCH/"training_basis_v2.extract.txt",BENCH/"training_basis_v2.markers.tsv",BENCH/"benchmark.json",BENCH/"benchmark.phase",BENCH/"benchmark.ids",BENCH/"benchmark.rec",BENCH/"benchmark_cp.chunkcounts.out",BENCH/"benchmark_fit.fit.json",FIRST/"batch.tsv",FIRST/"batch.keep",FIRST/"batch.json",FIRST/"extract_1A.check.json",FIRST/"batch_cp.json",FIRST/"batch_cp_run.stdout",FIRST/"batch_cp_run.status.json",FIRST/"batch_cp_run.chunkcounts.out",FIRST/"batch_fit.blind.tsv",FIRST/"batch_fit.json",CP,Path("/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2")]
    paths += [SCRIPTS/name for name in PROGRAMS]
    return paths


def validate_first(ids):
    batch=table(FIRST/"batch.tsv"); first=[r["sample"] for r in batch]
    if first!=ids[:128] or any(r["eligible_projection"]!="true" or r["reference_component"]!="false" for r in batch): raise ValueError("Reused first 128 differs from frozen v3 roster")
    keep=(FIRST/"batch.keep").read_text().splitlines()
    if keep!=["#IID"]+first: raise ValueError("Reused first keep/order mismatch")
    cp=json.loads((FIRST/"batch_cp_run.status.json").read_text()); fit=json.loads((FIRST/"batch_fit.json").read_text())
    prepared=json.loads((FIRST/"batch_cp.json").read_text()); checked=json.loads((FIRST/"extract_1A.check.json").read_text())
    if cp["exit"]!=0 or sha256(FIRST/"batch_cp_run.stdout")!=cp["log_sha256"] or sha256(FIRST/"batch_cp_run.chunkcounts.out")!=fit["CP_matrix_sha256"] or sha256(FIRST/"batch_fit.blind.tsv")!=fit["blind_output_sha256"] or checked["sample_count"]!=128 or checked["matched_sites"]!=38227 or checked["absent_sites"]!=0: raise ValueError("First batch CP/fit incomplete or changed")
    for name,digest in (prepared["output_sha256"] | prepared["reference_sha256"]).items():
        if sha256(Path(name))!=digest: raise ValueError("Reused first batch input/reference changed")
    if [r["sample"] for r in table(FIRST/"batch_fit.blind.tsv")]!=first: raise ValueError("First fit sample/order mismatch")
    return first


def preflight():
    roster=json.loads((ROSTER/"roster.json").read_text())
    for name,digest in (roster["input_sha256"] | roster["output_sha256"]).items():
        if sha256(Path(name))!=digest: raise ValueError(f"Roster dependency changed: {name}")
    rows=table(ROSTER/"targets_blind.tsv"); eligible=sorted((r for r in rows if r["eligible_projection"]=="true"),key=lambda r:r["sample"])
    ids=[r["sample"] for r in eligible]
    if len(ids)!=2555 or any(r["reference_component"]!="false" for r in eligible): raise ValueError("Projection eligibility changed")
    keep=(ROSTER/"targets.keep").read_text().splitlines()
    if keep[0]!="#IID" or len(keep)!=2556 or set(keep[1:])!=set(ids): raise ValueError("Roster keep mismatch")
    first=validate_first(ids); blocks=batches(ids)
    extraction=json.loads((BENCH/"training_basis_v2.extract.json").read_text()); fit=json.loads((BENCH/"benchmark_fit.fit.json").read_text())
    if extraction["marker_count"]!=38227 or sha256(BENCH/"training_basis_v2.extract.txt")!=extraction["extract_sha256"] or sha256(BENCH/"training_basis_v2.markers.tsv")!=extraction["allele_table_sha256"] or sha256(BENCH/"benchmark_cp.chunkcounts.out")!=fit["cp_matrix_sha256"]: raise ValueError("Frozen basis/reference mismatch")
    return eligible,first,blocks


def limits(limit):
    def apply():
        resource.setrlimit(resource.RLIMIT_AS,(limit,limit)); os.nice(10)
    return apply


def run_stage(batch,name,script,extra,limit):
    check(); log=batch/f"driver_{name}.stdout"; status=batch/f"driver_{name}.status.json"
    if any(x.exists() or x.is_symlink() for x in (log,status)): raise FileExistsError("Partial stage retained")
    command=[PY,"-B",str(SCRIPTS/script),"--batch",str(batch),*extra]
    env=os.environ.copy(); env.update(OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="1",PROJECTION_DRIVER="1"); start=time.monotonic()
    with log.open("x") as f:
        proc=subprocess.Popen(command,stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limits(limit),start_new_session=True)
        code,reason=wait_monitored(proc)
    check(reserve=0)
    with status.open("x") as f: json.dump({"command":command,"exit":code,"space_stop":reason,"elapsed_seconds":time.monotonic()-start,"log_sha256":sha256(log)},f,indent=2); f.write("\n")
    if reason or code: raise RuntimeError(f"{batch.name}/{name} failed or hit space gate; partial outputs retained")


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("mode",choices=("prepare","run")); p.add_argument("--plan-sha256"); a=p.parse_args()
    check(); eligible,first,blocks=preflight(); by_id={r["sample"]:r for r in eligible}
    sources={str(Path(str(SOURCE)+ext)): {"sha256":digest,"stat":fingerprint(Path(str(SOURCE)+ext))} for ext,digest in SOURCE_SHA.items()}
    if a.mode=="prepare":
        if ROOT.exists() or ROOT.is_symlink(): raise FileExistsError("Frozen driver directory already exists")
        check(); ROOT.mkdir()
        plan={"targets":len(eligible),"reused_first_ids":first,"reused_first_count":128,"batches":blocks,"source":sources,"source_sha_note":"Full SHA256 values independently computed immediately before this plan; rehash before run, stat-check each stage.","static_sha256":{str(x.resolve()):sha256(x) for x in static_inputs()},"space":{"painting_cap_bytes":2*1024**3,"free_floor_bytes":1024**4,"stage_reserve_bytes":256*1024**2},"limits":"PLINK <=2 cores/8 GiB; CP <=2 cores/4 GiB; no heldout-label use, no imputation; 1A only", "partial_policy":"Any batch directory without a complete hash manifest is partial: stop, retain files, never overwrite."}
        check();
        with (ROOT/"plan.json").open("x") as f: json.dump(plan,f,indent=2); f.write("\n")
        print(f"dry plan: {len(eligible)} targets, reused 128, {len(blocks)} disjoint new batches, sha256={sha256(ROOT/'plan.json')}")
        return
    if ROOT.is_symlink() or not ROOT.is_dir() or ROOT.resolve()!=ROOT: raise ValueError("Driver root must be a non-symlink directory")
    if not a.plan_sha256 or sha256(ROOT/"plan.json")!=a.plan_sha256: raise ValueError("Reviewed plan hash required")
    plan=json.loads((ROOT/"plan.json").read_text())
    if plan["batches"]!=blocks or plan["reused_first_ids"]!=first or plan["source"]!=sources: raise ValueError("Frozen plan, targets or source metadata changed")
    for name,digest in plan["static_sha256"].items():
        if sha256(Path(name))!=digest: raise ValueError(f"Frozen script/reference changed: {name}")
    for name,info in plan["source"].items():
        if sha256(Path(name))!=info["sha256"]: raise ValueError("Source genotype checksum changed")
    for number,block in enumerate(blocks,1):
        batch=ROOT/f"batch_{number:02d}"; state=classify(batch,block)
        if state=="complete": print(f"{batch.name}: previously verified",flush=True); continue
        if state=="partial": raise RuntimeError(f"{batch.name}: partial state, retained for review")
        for name,info in plan["source"].items():
            if fingerprint(Path(name))!=info["stat"]: raise ValueError("Source metadata changed")
        check(); batch.mkdir(); selected=[by_id[i] for i in block["ids"]]
        check();
        with (batch/"started.json").open("x") as f: json.dump({"offset":block["offset"],"ids":block["ids"],"status":"partial_until_done"},f,indent=2); f.write("\n")
        check();
        with (batch/"batch.tsv").open("x",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(selected[0]),delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(selected)
        check();
        with (batch/"batch.keep").open("x") as f:
            f.write("#IID\n"); [f.write(r["sample"]+"\n") for r in selected]
        check();
        with (batch/"batch.json").open("x") as f:
            json.dump({"selection":"pre-frozen v3 lexicographic offset","count":len(selected),"roster_sha256":sha256(ROSTER/"roster.json"),"batch_tsv_sha256":sha256(batch/"batch.tsv"),"batch_keep_sha256":sha256(batch/"batch.keep")},f,indent=2); f.write("\n")
        for stage,script,extra,limit in (("extract","projection_extract_batch.py",["--roster",str(ROSTER)],8*1024**3),("check","projection_check_batch.py",[],4*1024**3),("prepare","projection_batch_prepare.py",[],4*1024**3),("cp","projection_batch_cp.py",[],4*1024**3),("fit","projection_batch_fit.py",[],4*1024**3)):
            for name,digest in plan["static_sha256"].items():
                if sha256(Path(name))!=digest: raise ValueError(f"Frozen reference/script changed: {name}")
            for name,info in plan["source"].items():
                if fingerprint(Path(name))!=info["stat"]: raise ValueError("Source metadata changed")
            run_stage(batch,stage,script,extra,limit)
        check(); files={str(x.relative_to(batch)):sha256(x) for x in batch.iterdir() if x.is_file() and not x.is_symlink()}
        with (batch/"done.json").open("x") as f: json.dump({"offset":block["offset"],"count":len(selected),"files":files},f,indent=2); f.write("\n")
        classify(batch,block)
        print(f"{batch.name}: complete {len(selected)}",flush=True)


if __name__=="__main__": main()
