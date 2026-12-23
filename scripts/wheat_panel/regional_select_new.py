#!/usr/bin/env python3
"""Select a deterministic untouched LR holdout cohort, one per component."""
import argparse
import collections
import csv
import json
from pathlib import Path
from inventory import sha256, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("run", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
freeze_path = a.output / "freeze.json"
freeze = json.loads(freeze_path.read_text())
for name, digest in freeze["input_sha256"].items():
    if sha256(Path(name)) != digest:
        raise ValueError(f"Frozen input changed: {name}")
inv = {r["sample"]: r for r in table(a.run / "panel/inventory_v2/inventory.tsv")}
old = {r["sample"] for r in table(a.run / "compare_17_33/panel.tsv")}
splits = [r for r in table(a.run / "panel/relationship_v3/splits.tsv") if r["threshold"] == "0.05" and r["seed"] == "20261219"]
old_components = {r["component"] for r in splits if r["sample"] in old}
candidates = [r for r in splits if r["type"] == "LR" and r["split"] == "holdout" and r["sample"] not in old and r["component"] not in old_components]
if len({r["sample"] for r in candidates}) != len(candidates):
    raise ValueError("Duplicate candidate IDs")
by_area = collections.defaultdict(list)
for r in candidates:
    by_area[inv[r["sample"]]["area_coarse"] or "UNKNOWN"].append(r)
selected, used = [], set()
areas = ["East Asia", "Europe"] + sorted(set(by_area) - {"East Asia", "Europe"})
for area in areas:
    want = 24 if area in ("East Asia", "Europe") else 3
    count = 0
    for r in sorted(by_area[area], key=lambda r: r["sample"]):
        if r["component"] in used:
            continue
        selected.append(r)
        used.add(r["component"])
        count += 1
        if count == want:
            break
    if area in ("East Asia", "Europe") and count < 20:
        raise ValueError(f"Only {count} distinct components for {area}")
with (a.output / "new_holdout.tsv").open("x", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "type", "area", "study", "component", "source_split", "reference_scope"])
    for r in selected:
        m = inv[r["sample"]]
        area = m["area_coarse"] or "UNKNOWN"
        w.writerow([r["sample"], r["type"], area, m["study"] or "UNKNOWN", r["component"], r["split"], "represented" if area in ("Europe", "East Asia") else "outside_or_unknown"])
with (a.output / "new_holdout.keep").open("x") as f:
    f.write("#IID\n")
    for r in selected:
        f.write(r["sample"] + "\n")
print("selected", len(selected), dict(collections.Counter(inv[r["sample"]]["area_coarse"] or "UNKNOWN" for r in selected)))
