"""Read existing v4 trees, validate and package them in the numbered delivery run."""

import csv
import fcntl
import gzip
import hashlib
import json
import re
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

import numpy as np

OUT = Path.cwd()
if OUT.name != "31run_v4_tree_delivery":
    raise RuntimeError("Run from 31run_v4_tree_delivery")
BASE = OUT.parent
FT = BASE / "17run_v4_nj_4dtv_tree"
IQ = BASE / "24run_v4_iqtree/trees"
sys.path.insert(0, str(BASE / "25run_v4_tree_quality"))
from tree_quality_analysis import TreeData, _distinct_quartets  # noqa: E402


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def save(path, data):
    if path.exists():
        require(path.read_bytes() == data.encode(), f"Existing output differs: {path}")
        return
    with path.open("x", encoding="utf8") as out:
        out.write(data)


def read_tree(s, path, names):
    require(path.read_text().strip().endswith(";"), "Incomplete Newick")
    t = TreeData(s, dict(tree_id=path.name, path=path, support_type="numeric",
                         role="candidate", label=path.name))
    require(t.names == names and not t.duplicate_names, f"Sample mismatch in {path}")
    require(t.root_children >= 3 and not t.n_single_child, "Invalid unrooted layout")
    return t


def check_support(t, scale):
    require(not t.edge_missing[1:].any() and np.isfinite(t.edge_len).all()
            and min(t.edge_len) >= 0, "Missing, negative or nonfinite lengths")
    require(t.splits and all(v["support"] is not None and 0 <= v["support"] <= scale
                            for v in t.splits.values()), "Invalid branch support")


def compare(t, other):
    q = _distinct_quartets(np.random.default_rng(20261214), len(t.names), 20000)
    a, b = [x.quartet_codes(np.array([x.name_to_node[n] for n in t.names])[q])
            for x in (t, other)]
    valid = (a != 0) & (b != 0)
    sa, sb = set(t.splits), set(other.splits)
    return dict(rf=len(sa ^ sb) / (len(sa) + len(sb)),
                shared=len(sa & sb), resolved=int(valid.sum()),
                quartet_disagreement=float((a[valid] != b[valid]).mean()) if valid.any() else None)


def collapsed(t, keep):
    # Retain original node labels. Omit lengths on the topology-only tree.
    nodes = {t.splits[k]["node"] for k in keep}
    parts = {}
    for i in reversed(range(t.n_nodes)):
        if t.is_leaf[i]:
            parts[i] = t.order[i].name
        else:
            group = ",".join(parts.pop(j) for j in t.child_idx[i])
            if not i:
                return f"({group});\n"
            parts[i] = f"({group}){t.order[i].name}" if i in nodes else group


def prefix(s):
    return IQ / f"v4.4dtv.{s}.iqtree"


def inputs(s):
    work = FT / "work" / s
    names = sorted(row.split()[1] for row in (work / f"{s}.merged.fam").read_text().splitlines())
    logs = Path(str(prefix(s)) + ".log").read_text()
    qc = {n: (float(p), status) for n, p, status in re.findall(
        r"(?m)^\s*\d+\s+(\S+)\s+([\d.]+)%\s+(passed|failed)", logs)}
    group = BASE / f"20run_v4_composites/info/{s}.common.clusters.k10.tsv"
    with group.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    require(sorted(qc) == names == sorted(r["sample"] for r in rows), "QC, K10 or IID mismatch")
    return names, rows, qc


def package(s, final):
    dest = OUT / ("IQTREE" if final else "FastTree") / s
    names, rows, qc = inputs(s)
    ft = FT / f"trees/{s}/{s}.ml20k.support.nwk"
    src = Path(str(prefix(s)) + ".treefile") if final else ft
    ref = ft if final else FT / f"trees/{s}/{s}.ml20k.nwk"
    t, r = [read_tree(s, p, names) for p in (src, ref)]
    scale = 100 if final else 1
    check_support(t, scale)
    strong = {k for k, v in t.splits.items() if v["support"] >= 0.95 * scale
              and t.edge_len[v["node"]] > 0}
    keep = strong.intersection(r.splits)
    require(keep, "No corroborated splits")
    large = {k for k, v in t.splits.items() if v["size"] >= 100}
    report = dict(tips=len(names), source=str(src), reference=str(ref),
                  support="UFBoot %" if final else "SH-like 0-1",
                  internal_splits=len(t.splits), strong=len(strong), corroborated=len(keep),
                  large=len(large), large_strong=len(large & strong),
                  large_corroborated=len(large & keep), zero_edges=int((t.edge_len[1:] == 0).sum()),
                  polytomies=t.n_polytomy + int(t.root_children > 3),
                  high_N=[n for n in names if qc[n][0] > 50], comparison=compare(t, r))
    if final:
        consensus = Path(str(prefix(s)) + ".contree")
        c = read_tree(s, consensus, names)
        report["consensus"] = compare(t, c)
        logs = Path(str(prefix(s)) + ".log").read_text()
        report["warnings"] = [x for x in logs.splitlines() if x.startswith("WARNING")]
        report["bootstrap_checks"] = [x for x in logs.splitlines()
                                      if "correlation coefficient" in x.lower()][-3:]
    dest.mkdir(parents=True, exist_ok=True)
    save(dest / "full.nwk", src.read_text())
    if final:
        save(dest / "consensus.nwk", consensus.read_text())
        save(dest / "report.iqtree", Path(str(prefix(s)) + ".iqtree").read_text())
    save(dest / "conservative.nwk", collapsed(t, keep))
    rebuilt = read_tree(s, dest / "conservative.nwk", names)
    require(set(rebuilt.splits) == keep, "Collapsed tree changed a retained split")
    require((dest / "full.nwk").read_bytes() == src.read_bytes(), "Copy mismatch")
    header = "sample\tK10\tmax_q\tconfidence_label\tN_pct\tcomposition_test\tN_over_50pct\n"
    lines = []
    for row in rows:
        n = row["sample"]
        p, status = qc[n]
        lines.append(f"{n}\t{row['admix_cluster']}\t{row['max_q']}\t"
                     f"{row['admix_cluster_confident']}\t{p}\t{status}\t{int(p > 50)}\n")
    save(dest / "samples.tsv", header + "".join(lines))
    save(dest / "quality.json", json.dumps(report, indent=2, allow_nan=False) + "\n")
    manifest = "".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
        for p in sorted(dest.iterdir()) if p.name != "SHA256SUMS")
    save(dest / "SHA256SUMS", manifest)
    print(s, report, flush=True)


def inspect(s):
    base = str(prefix(s))
    log = Path(base + ".log").read_text()
    if re.search(r"(?m)^Date and Time:", log) and "Analysis results written to" in log:
        require(all(Path(base + x).stat().st_size for x in [".treefile", ".contree", ".iqtree"]),
                "Incomplete IQ-TREE output")
        require("ERROR:" not in log and "-B 1000" in log and "GTR+F+R4+ASC" in log,
                "Check IQ-TREE errors or settings")
        return "finished"
    ck = Path(base + ".ckp.gz")
    with gzip.open(ck, "rb") as handle:
        match = re.search(rb"curIteration:\s*(\d+)", handle.read())
    age = int((time.time() - ck.stat().st_mtime) / 60)
    active = False
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.joinpath("comm").read_text().strip() == "iqtree2":
                active |= base.encode() in proc.joinpath("cmdline").read_bytes().split(b"\0")
        except (PermissionError, ProcessLookupError, FileNotFoundError):
            continue
    label = "running" if active else "ALERT_missing_process"
    if age > 480:
        label += "_stale_checkpoint"
    return f"{label} iteration={int(match[1]) if match else '?'} checkpoint_age_min={age}"


def watch():
    with (OUT / "monitor.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        sys.stdout = sys.stderr = (OUT / "monitor.log").open("a", buffering=1)
        print(datetime.now(), "Watching A, B and D")
        while True:
            done = 0
            for s in "ABD":
                try:
                    dest = OUT / "IQTREE" / s
                    checks = dest / "SHA256SUMS"
                    if not checks.exists():
                        state = inspect(s)
                        if state != "finished":
                            print(datetime.now(), s, state, flush=True)
                            continue
                        package(s, True)
                    entries = checks.read_text().splitlines()
                    require(len(entries) >= 6, "Incomplete manifest")
                    for entry in entries:
                        digest, filename = entry.split("  ", 1)
                        require(hashlib.sha256((dest / filename).read_bytes()).hexdigest() == digest,
                                f"Digest mismatch in {filename}")
                    done += 1
                except Exception:
                    print(datetime.now(), s, "ALERT", flush=True)
                    traceback.print_exc()
            if done == 3:
                print(datetime.now(), "Three IQ-TREE packages validated", flush=True)
                return
            time.sleep(1800)


def viewer():
    template = Path(__file__).with_name("v4_tree_viewer.html").read_text()
    data = {}
    for s in "ABD":
        path = OUT / "FastTree" / s
        with (path / "samples.tsv").open() as handle:
            data[s] = dict(samples=list(csv.reader(handle, delimiter="\t"))[1:],
                           full=(path / "full.nwk").read_text(),
                           conservative=(path / "conservative.nwk").read_text())
    payload = json.dumps(data, separators=(",", ":")).replace("<", r"\u003c")
    save(OUT / "trees.html", template.replace("DATA_PLACEHOLDER", payload))


if __name__ == "__main__":
    if sys.argv[1:] == ["watch"]:
        watch()
    elif sys.argv[1:] == ["viewer"]:
        viewer()
    elif sys.argv[1:] == ["baseline"]:
        for sg in "ABD":
            if not (OUT / "FastTree" / sg / "SHA256SUMS").exists():
                package(sg, False)
    else:
        raise SystemExit("Choose baseline, viewer or watch")
