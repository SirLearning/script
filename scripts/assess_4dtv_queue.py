#!/usr/bin/env python3
"""Stage immutable 4DTv assessments as verified upstream trees become ready."""
from __future__ import annotations

import fcntl
from collections import Counter
import json
import math
import os
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time
import uuid

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[name] = "1"
sys.dont_write_bytecode = True

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import assess_4dtv_trees as trees, assess_4dtv_reference as refs
from scripts.assess_4dtv_trees import BASE, sha256

QUEUE = BASE / "50run_v4_4dtv_assess_queue"
GRADIENT = BASE / "47run_v4_fasttree_gradient"
FULL = BASE / "48run_v4_fasttree_full"
OLD_INPUTS = BASE / "30run_v4_fasttree_p0/inputs"
UNITS = {"gradient": "v4-fasttree-gradient-47-20261219.service",
         "full": "v4-fasttree-full-48-20261219.service"}


def expected_labels(stage):
    if stage == "gradient":
        return {f"{sg}.{size}.r{rep}" for sg in "ABD"
                for size in (20000, 50000, 100000) for rep in (1, 2, 3)}
    if stage == "full":
        return {f"{sg}.full.r1" for sg in "ABD"}
    raise ValueError(f"unknown stage: {stage}")


def expected_input(stage, label, root, old_inputs=OLD_INPUTS):
    if label not in expected_labels(stage):
        raise ValueError(f"unexpected task label: {label}")
    directory = old_inputs if stage == "gradient" and label.startswith("A.") else root / "inputs"
    stem = label.rsplit(".r", 1)[0] if stage == "full" else label
    return directory / f"{stem}.fa"


def validate_input_path(input_path, expected):
    if (not expected.is_absolute() or input_path != expected or expected.is_symlink()
            or expected.parent.resolve(strict=True) != expected.parent
            or not expected.is_file() or expected.resolve(strict=True) != expected):
        raise ValueError("input path differs from expected task input")


def timing_metadata(metadata, label, tree, tree_hash):
    meta = json.loads(metadata.read_text())
    elapsed = meta.get("elapsed_seconds")
    if (meta.get("label") != label or meta.get("exit_code") != 0
            or meta.get("output", {}).get("path") != str(tree)
            or meta.get("output", {}).get("sha256") != tree_hash
            or not isinstance(elapsed, (int, float)) or not math.isfinite(elapsed) or elapsed < 0):
        raise ValueError(f"invalid timing metadata: {label}")
    return {"wall_seconds": elapsed, "metadata_sha256": sha256(metadata)}


def read_ready(stage, root):
    """Return None while pending; reject invalid or changed completed inputs."""
    filename = "trees_complete.json" if stage == "gradient" else "full_trees_complete.json"
    completion = root / "engine/state" / filename
    if not completion.exists():
        return None
    record = json.loads(completion.read_text())
    hashes = record.get("output_sha256", {})
    if record.get("status") != "trees_complete" or set(hashes) != expected_labels(stage):
        raise ValueError(f"invalid {stage} completion record")
    if stage == "gradient" and record.get("tree_count") != 27:
        raise ValueError("gradient tree count mismatch")
    specs = []
    for label in sorted(hashes):
        tree = root / "engine/trees" / f"{label}.nwk"
        marker = Path(f"{tree}.ok")
        if not tree.is_file() or not marker.is_file():
            raise ValueError(f"missing tree or marker: {label}")
        detail = json.loads(marker.read_text())
        input_path = Path(detail.get("input", {}).get("path", ""))
        expected = expected_input(stage, label, root)
        validate_input_path(input_path, expected)
        if (detail.get("label") != label or detail.get("exit_code") != 0
                or hashes[label] != sha256(tree)
                or detail.get("output", {}).get("sha256") != hashes[label]
                or detail.get("input", {}).get("sha256") != sha256(input_path)):
            raise ValueError(f"provenance mismatch: {label}")
        task_log = Path(detail.get("task_log", ""))
        metadata = task_log.with_suffix(".meta.json")
        timing = None
        if (task_log.parent == root / "engine/logs" and task_log.name.startswith(label + ".")
                and metadata.is_file() and not metadata.is_symlink()):
            timing = timing_metadata(metadata, label, tree, hashes[label])
        specs.append({"label": label, "tree": str(tree), "input": str(input_path),
                      "tree_sha256": hashes[label], "marker_sha256": sha256(marker),
                      "timing": timing})
    return {"completion_sha256": sha256(completion), "trees": specs}


def acquire_lock(directory=QUEUE):
    """Hold one exclusive, nonblocking run lock until the descriptor is closed."""
    fd = os.open(directory / "queue.lock", os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BaseException:
        os.close(fd)
        raise
    return fd


def source_fingerprint():
    paths = [Path(__file__), Path(trees.__file__), Path(refs.__file__), trees.ENGINE,
             Path("/data/home/tusr1/git/script/src/python/genetics/genomics/population/tree.py")]
    return {str(path): sha256(path) for path in paths}


def baseline_fingerprint():
    paths = set()
    for spec in trees.default_manifest():
        paths.update((Path(spec["path"]), Path(spec["alignment"])))
        if spec.get("marker"):
            paths.add(Path(spec["marker"]))
    for sg in "ABD":
        paths.update(refs.input_paths(sg).values())
    return {str(path): sha256(path) for path in sorted(paths)}


def validate_previous(path, sources, baseline):
    record = json.loads(path.read_text())
    if (record.get("sources") != sources or record.get("baseline_inputs") != baseline
            or record.get("status") != "complete"):
        raise ValueError(f"prior stage incomplete or source changed: {path}")
    return record


def upstream_specs(ready):
    result = []
    for item in ready["trees"]:
        sg = item["label"].split(".")[0]
        result.append({"subgenome": sg, "id": item["label"], "path": item["tree"],
                       "alignment": item["input"], "support_scale": 1,
                       "support_kind": "SH"})
    return result


def select_pairs(ids, stage):
    """Return deterministic nonredundant stage pairs within one subgenome."""
    selected = set()
    def add(a, b):
        if a in ids and b in ids and a != b:
            selected.add(tuple(sorted((a, b))))
    gradients = sorted(x for x in ids if x.startswith("gradient:"))
    if stage == "baseline":
        for a in ids:
            for b in ids:
                add(a, b)
    elif stage == "gradient":
        for a in gradients:
            _, label = a.split(":", 1)
            _, size, rep = label.split(".")
            for b in gradients:
                _, b_label = b.split(":", 1)
                _, b_size, b_rep = b_label.split(".")
                if (size == b_size and rep != b_rep) or (rep == b_rep and size != b_size):
                    add(a, b)
            for target in ("baseline:iq2_ml", "baseline:iq2_ufboot", f"baseline:fasttree_{rep}"):
                add(a, target)
    elif stage == "full":
        full = next((x for x in ids if x.startswith("full:")), None)
        if full:
            for other in ids:
                add(full, other)
    return sorted(selected)


def judge_level(pairs, records, sg, size):
    token = f".{size}."
    relevant = [p for p in pairs if p["subgenome"] == sg and p["a"].startswith("gradient:")
                and p["b"].startswith("gradient:") and token in p["a"] and token in p["b"]]
    directions = [p[f"major100_{direction}"] for p in relevant for direction in ("a_to_b", "b_to_a")]
    matches = [x for x in records if x["subgenome"] == sg and token in x["id"]]
    exact = [x["exact"] / x["major"] for x in directions if x["major"]]
    near = [x["near"] / x["major"] for x in directions if x["major"]]
    support = [x["support_major100"]["ge95"] / x["support_major100"]["total"]
               for x in matches if x["support_major100"] and x["support_major100"]["total"]]
    complete = (len(relevant) == 3 and len({(p["a"], p["b"]) for p in relevant}) == 3
                and len(directions) == len(exact) == len(near) == 6 and len(support) == len(matches) == 3)
    direction_pass = complete and all(e >= .95 or n >= .99 for e, n in zip(exact, near))
    support_pass = complete and min(support) >= .90
    polytomy_pass = complete and all(x["nonroot_polytomies"] == 0 for x in matches)
    return {"subgenome": sg, "size": size, "replicate_pairs": len(relevant),
            "exact_median": statistics.median(exact) if exact else None,
            "exact_worst": min(exact) if exact else None,
            "near_median": statistics.median(near) if near else None,
            "near_worst": min(near) if near else None,
            "major_sh_median": statistics.median(support) if support else None,
            "major_sh_worst": min(support) if support else None,
            "direction_pass": direction_pass, "support_pass": support_pass,
            "polytomy_pass": polytomy_pass, "pass": bool(direction_pass and support_pass and polytomy_pass)}


def run_stage(stage, ready, sources, baseline_inputs):
    start_wall, start_cpu = time.monotonic(), time.process_time()
    engine = trees.load_engine()
    baseline = trees.default_manifest()
    trees.validate_specs(baseline)
    gradient = upstream_specs(ready["gradient"]) if "gradient" in ready else []
    full = upstream_specs(ready["full"]) if "full" in ready else []
    sets = {"baseline": baseline, "gradient": gradient, "full": full}
    records, pairs, refs_out = [], [], []
    for sg in "ABD":
        selected = [(f"{group}:{item['id']}", item) for group, specs in sets.items()
                    for item in specs if item["subgenome"] == sg]
        parsed = {}
        names = trees.alignment_names(BASE / f"17run_v4_nj_4dtv_tree/work/{sg}/{sg}.ml20k.fa")
        paths = refs.input_paths(sg)
        reference = refs.load_reference(sg, paths)
        rng = np.random.default_rng(20261214)
        quartets = engine._distinct_quartets(rng, len(names), 20000)
        for key, item in selected:
            tree, summary = trees.describe_tree(engine, item)
            if tree.names != names:
                raise ValueError(f"{key}: taxa differ from original alignment")
            mapping = np.array([tree.name_to_node[name] for name in names], dtype=np.int64)
            parsed[key] = (tree, tree.quartet_codes(mapping[quartets]))
            if (stage == "baseline" and key.startswith("baseline:")) or key.startswith(stage + ":"):
                summary["nodes"] = tree.n_nodes
                records.append(summary)
                eligible, tip_rows = refs.analyse_tree(tree, sg, reference, 20261219, 10, len(names))
                fields = [x for x in tip_rows[0] if x not in ("sample", "neighbor_count")]
                refs_out.append({"subgenome": sg, "tree": key, "eligible": len(eligible),
                                 "sampled": len(tip_rows),
                                 "ties": sum(row["neighbor_count"] > 10 for row in tip_rows),
                                 "max_neighbors": max(row["neighbor_count"] for row in tip_rows),
                                 "class_counts": {label: dict(Counter(reference[name]["labels"][i] for name in eligible))
                                                  for i, label in enumerate(("k5", "k10", "evolution"))},
                                 "means": {field: float(np.mean([row[field] for row in tip_rows])) for field in fields},
                                 "inputs": {name: sha256(path) for name, path in paths.items()}})
        for a, b in select_pairs(parsed, stage):
            pairs.append({"subgenome": sg, "a": a, "b": b,
                          **trees.compare_pair(parsed[a][0], parsed[b][0], parsed[a][1], parsed[b][1])})
    frontier = []
    if stage == "gradient":
        for sg in "ABD":
            for size in (20000, 50000, 100000):
                frontier.append(judge_level(pairs, records, sg, size))
                times = [item["timing"]["wall_seconds"] if item["timing"] else None for item in ready["gradient"]["trees"]
                         if item["label"].startswith(f"{sg}.{size}.")]
                frontier[-1]["elapsed_seconds_median"] = (statistics.median(times)
                    if len(times) == 3 and all(isinstance(x, (int, float)) for x in times) else None)
    decisions = []
    for sg in "ABD":
        levels = [row for row in frontier if row["subgenome"] == sg]
        if levels:
            passing = [row["size"] for row in levels if row["pass"]]
            decisions.append({"subgenome": sg, "lowest_passing_size": min(passing) if passing else None,
                              "interpretation": "lowest passing marker count; no passing size means empirical tradeoff only"})
    return {"status": "complete", "stage": stage, "sources": sources, "baseline_inputs": baseline_inputs,
            "upstream": ready, "trees": records, "pairs": pairs, "reference": refs_out,
            "empirical_frontier": frontier,
            "decisions": decisions,
            "timing": {"wall_seconds": time.monotonic() - start_wall,
                       "cpu_seconds": time.process_time() - start_cpu,
                       "peak_rss_kib_process_lifetime": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
            "limits": "all eligible tips, unit-edge neighbors with ties, matched random controls; labels and PCA are related descriptive references, not ground truth"}


def save_once(path, payload):
    temp = path.with_name(f".{path.name}.{uuid.uuid4().hex}.pending")
    with temp.open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.link(temp, path, follow_symlinks=False)


def verify_snapshot(sources, baseline, ready):
    if source_fingerprint() != sources or baseline_fingerprint() != baseline:
        raise ValueError("source or baseline input changed during assessment")
    for stage, record in ready.items():
        if read_ready(stage, GRADIENT if stage == "gradient" else FULL) != record:
            raise ValueError(f"{stage} inputs changed during assessment")


def checked_stage(stage, ready, sources, baseline):
    result = run_stage(stage, ready, sources, baseline)
    verify_snapshot(sources, baseline, ready)
    return result


def require_running(stage):
    result = subprocess.run(["systemctl", "--user", "show", UNITS[stage], "-p", "ActiveState", "-p", "Result"],
                            check=True, capture_output=True, text=True)
    props = dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)
    if props.get("ActiveState") not in ("active", "activating"):
        raise RuntimeError(f"{stage} service not running and completion record absent: {props}")


def check_ready_or_running(stage, root):
    found = read_ready(stage, root)
    if found is not None:
        return found
    try:
        require_running(stage)
    except RuntimeError:
        # The service may publish its completion and exit between the two reads.
        found = read_ready(stage, root)
        if found is not None:
            return found
        raise
    return None


def main():
    os.nice(19)
    fd = acquire_lock()
    try:
        sources = source_fingerprint()
        baseline = baseline_fingerprint()
        baseline_path = QUEUE / "baseline.json"
        if baseline_path.exists():
            validate_previous(baseline_path, sources, baseline)
        else:
            save_once(baseline_path, checked_stage("baseline", {}, sources, baseline))
        ready = {}
        for stage, root in (("gradient", GRADIENT), ("full", FULL)):
            output = QUEUE / f"{stage}.json"
            while True:
                found = check_ready_or_running(stage, root)
                if found is not None:
                    ready[stage] = found
                    break
                time.sleep(60)
            if output.exists():
                prior = validate_previous(output, sources, baseline)
                if prior["upstream"] != ready:
                    raise ValueError(f"upstream changed after {stage} assessment")
            else:
                if stage == "full" and read_ready("gradient", GRADIENT) != ready["gradient"]:
                    raise ValueError("gradient inputs changed after assessment")
                save_once(output, checked_stage(stage, ready.copy(), sources, baseline))
    except Exception as exc:
        save_once(QUEUE / f"failure.{uuid.uuid4().hex}.json",
                  {"status": "failed", "error_type": type(exc).__name__, "error": str(exc)})
        raise
    finally:
        os.close(fd)


if __name__ == "__main__":
    main()
