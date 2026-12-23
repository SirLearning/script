#!/usr/bin/env python3
"""Match untouched recipients to frozen LR donor phase by exact alleles."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from inventory import sha256, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("run", type=Path)
p.add_argument("directory", type=Path)
p.add_argument("sg", choices=list("ABD"))
a = p.parse_args()
root = a.directory / f"chr1{a.sg}"
outputs = [Path(str(root) + x) for x in ("_new.phase", "_new.ids", "_new.donors", "_new.manifest.tsv")]
if any(p.exists() or p.is_symlink() for p in outputs):
    raise FileExistsError("Fresh prefix required")
freeze = json.loads((a.directory / "freeze.json").read_text())
for path, expected in freeze["input_sha256"].items():
    if sha256(Path(path)) != expected:
        raise ValueError(f"Frozen reference changed: {path}")
markers = table(Path(str(root) + ".markers.tsv"))
keys = [(r["chrom"], r["pos"], r["id"], r["ref"], r["alt"]) for r in markers]
if len(keys) != len(set(keys)) or len({(r[0],r[1]) for r in keys}) != len(keys):
    raise ValueError("Duplicate frozen site")
index = {k: i for i, k in enumerate(keys)}
by_position = {(k[0],k[1]): k for k in keys}
old = a.run / "panel/regional_lr_v1" / f"chr1{a.sg}"
with Path(str(old) + ".phase").open() as f:
    old_count = int(f.readline()); k = int(f.readline()); positions = f.readline().split(); sequences = [line.strip() for line in f]
old_ids = [line.split()[0] for line in Path(str(old) + ".ids").read_text().splitlines()]
old_meta = {r["sample"]: r for r in table(Path(str(old) + ".manifest.tsv"))}
if len(old_ids) != old_count or len(sequences) != old_count or k != len(keys) or [str(x) for x in positions[1:]] != [r[1] for r in keys]:
    raise ValueError("Frozen phase dimensions mismatch")
donors = old_ids[:8]
if any(old_meta[i]["role"] != "backbone" or old_meta[i]["type"] != "LR" or len(sequences[j]) != k or set(sequences[j]) - {"0","1"} for j, i in enumerate(donors)):
    raise ValueError("Donor reference is not strictly complete observed LR")
cohort = table(a.directory / "new_holdout.tsv")
if len({r["sample"] for r in cohort}) != len(cohort):
    raise ValueError("Duplicate target")
target = {r["sample"]: r for r in cohort}
calls = {}
seen = set()
with gzip.open(Path(str(root) + "_holdout.vcf.gz"), "rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            names = line.rstrip().split("\t")[9:]
            if len(names) != len(set(names)) or not set(names) <= set(target):
                raise ValueError("Unexpected samples")
            calls = {name: ["9"] * k for name in names}
        elif not line.startswith("#"):
            row = line.rstrip().split("\t")
            if len(row) != 9+len(names) or row[8] != "GT":
                raise ValueError("Unexpected VCF row")
            key = tuple(row[:5])
            if (key[0],key[1]) not in by_position or by_position[(key[0],key[1])] != key or key in seen:
                raise ValueError(f"Unexpected, ambiguous or flipped variant: {key}")
            seen.add(key)
            j = index[key]
            for name, gt in zip(names, row[9:]):
                if gt not in ("0/0", "0/1", "1/0", "1/1", "./."):
                    raise ValueError("Unexpected genotype")
                calls[name][j] = gt[0] if gt in ("0/0", "1/1") else "9"
eligible = [r for r in cohort if r["sample"] in calls and (k-calls[r["sample"]].count("9"))/k >= .5]
with outputs[0].open("x") as f:
    f.write(f"{8+len(eligible)}\n{k}\nP " + " ".join(r[1] for r in keys) + "\n")
    for seq in sequences[:8]: f.write(seq + "\n")
    for r in eligible: f.write("".join(calls[r["sample"]]) + "\n")
with outputs[1].open("x") as f:
    for iid in donors + [r["sample"] for r in eligible]: f.write(f"{iid}\t{iid}\t1\n")
with outputs[2].open("x") as f:
    for iid in donors: f.write(f"{iid}\tD\n")
    for r in eligible: f.write(f'{r["sample"]}\tR\n')
with outputs[3].open("x", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "area", "study", "component", "scope", "sites", "matched_variants", "observed_homozygous", "callable_fraction", "status"])
    for r in cohort:
        iid = r["sample"]
        count = k-calls[iid].count("9") if iid in calls else 0
        status = "absent_sample" if iid not in calls else "scored" if count/k >= .5 else "low_callability"
        w.writerow([iid, r["area"], r["study"], r["component"], r["reference_scope"], k, len(seen), count, count/k, status])
print(f"chr1{a.sg} matched {len(seen)}/{k} variants, {len(calls)}/{len(cohort)} samples, {len(eligible)} eligible")
