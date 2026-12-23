#!/usr/bin/env python3
"""Prepare LR-only European/East-Asian surrogate and heldout CP inputs."""
import argparse
import bisect
import csv
import gzip
import math
from pathlib import Path
from inventory import table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("vcf", type=Path)
p.add_argument("map", type=Path)
p.add_argument("panel", type=Path)
p.add_argument("inventory", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
paths = [Path(str(a.output) + x) for x in (".phase", ".ids", ".donors", ".rec", ".manifest.tsv")]
if any(x.exists() or x.is_symlink() for x in paths):
    raise FileExistsError("Fresh output prefix required")
panel = table(a.panel)
info = {r["sample"]: r for r in table(a.inventory)}
if len(panel) != 128 or len({r["sample"] for r in panel}) != 128:
    raise ValueError("Expected 128 unique sample IDs")
train = [r for r in panel if r["split"] == "train" and r["type"] == "LR"]
regional = {}
for area in ("Europe", "East Asia"):
    regional[area] = sorted((r for r in train if info[r["sample"]]["area_coarse"] == area), key=lambda r: r["sample"])
    if len(regional[area]) < 8:
        raise ValueError(f"Insufficient training LR in {area}")
# Freeze lexicographic training-only identities; do not inspect target calls.
surrogates = regional["Europe"][:4] + regional["East Asia"][:4]
backbone = regional["Europe"][4:8] + regional["East Asia"][4:8]
holdout = sorted((r for r in panel if r["split"] == "holdout" and r["type"] in ("LR", "CL")), key=lambda r: r["sample"])
selected = backbone + surrogates + holdout
if len(holdout) != 32 or len({r["component"] for r in selected}) != len(selected):
    raise ValueError("Expected 32 heldout IDs and distinct detected components")
selected_ids = [r["sample"] for r in selected]
anchors = [line.split() for line in a.map.read_text().splitlines() if line.strip()]
if len(anchors) < 2 or any(len(x) != 4 for x in anchors):
    raise ValueError("Invalid map")
chrom = anchors[0][0]
positions = [int(x[3]) for x in anchors]
cms = [float(x[2]) for x in anchors]
if any(x[0] != chrom for x in anchors) or any(not math.isfinite(x) for x in cms) or any(x >= y for x, y in zip(positions, positions[1:])) or any(x > y for x, y in zip(cms, cms[1:])):
    raise ValueError("Invalid ordered map")
sequences = {i: [] for i in selected_ids}
sites, previous = [], None
with gzip.open(a.vcf, "rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            ids = line.rstrip().split("\t")[9:]
            if len(ids) != 128 or len(set(ids)) != 128 or set(ids) != {r["sample"] for r in panel}:
                raise ValueError("VCF panel mismatch")
            index = {iid: i for i, iid in enumerate(ids)}
        elif not line.startswith("#"):
            row = line.rstrip().split("\t")
            if len(row) != 137 or row[0] != chrom or row[8] != "GT" or len(row[3]) != 1 or len(row[4]) != 1 or row[3] not in "ACGT" or row[4] not in "ACGT" or row[3] == row[4]:
                raise ValueError("Invalid GT-only SNP")
            pos = int(row[1])
            if not positions[0] <= pos <= positions[-1] or (previous is not None and pos <= previous):
                raise ValueError("Invalid VCF position")
            previous = pos
            gt = {iid: row[9 + index[iid]] for iid in selected_ids}
            if any(x not in ("0/0", "1/1", "0/1", "1/0", "./.") for x in gt.values()):
                raise ValueError("Unexpected GT")
            # Strictly observed in all training backbone and surrogates, and
            # polymorphic in the training donor backbone. Heldout never filters.
            if any(gt[i] not in ("0/0", "1/1") for i in selected_ids[:16]) or len({gt[i] for i in selected_ids[:8]}) != 2:
                continue
            sites.append(pos)
            for iid in selected_ids:
                sequences[iid].append(gt[iid][0] if gt[iid] in ("0/0", "1/1") else "9")
if len(sites) < 100:
    raise ValueError("Fewer than 100 training-defined usable sites")
included = [r for r in selected if r in backbone or r in surrogates or sequences[r["sample"]].count("9") / len(sites) <= .5]
interpolated = []
for pos in sites:
    idx = min(bisect.bisect_right(positions, pos)-1, len(positions)-2)
    interpolated.append(cms[idx] + (cms[idx+1]-cms[idx]) * (pos-positions[idx]) / (positions[idx+1]-positions[idx]))
with paths[0].open("x") as f:
    f.write(f"{len(included)}\n{len(sites)}\nP " + " ".join(map(str, sites)) + "\n")
    for r in included:
        f.write("".join(sequences[r["sample"]]) + "\n")
with paths[1].open("x") as f:
    for r in included:
        f.write(f'{r["sample"]}\t{r["sample"]}\t1\n')
with paths[2].open("x") as f:
    for r in included:
        f.write(f'{r["sample"]}\t{"D" if r in backbone else "R"}\n')
with paths[3].open("x") as f:
    f.write("start.pos recom.rate.perbp\n")
    for i, pos in enumerate(sites):
        rate = (interpolated[i+1]-interpolated[i])/(100*(sites[i+1]-pos)) if i+1 < len(sites) else 0
        f.write(f"{pos}\t{rate:.12g}\n")
with paths[4].open("x", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "type", "area", "component", "role", "sites", "homozygous_observed", "fraction", "included"])
    for r in selected:
        obs = len(sites) - sequences[r["sample"]].count("9")
        role = "backbone" if r in backbone else "surrogate" if r in surrogates else "holdout"
        w.writerow([r["sample"], r["type"], info[r["sample"]]["area_coarse"] or "UNKNOWN", r["component"], role, len(sites), obs, obs/len(sites), str(r in included).lower()])
print(f"{chrom} training sites={len(sites)} included={len(included)} holdout={len(included)-16}")
