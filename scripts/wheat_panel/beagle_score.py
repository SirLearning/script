#!/usr/bin/env python3
"""Verify masked calls and score unordered genotype recovery by split and stratum."""
import argparse
import collections
import csv
import gzip
import itertools
import math
from pathlib import Path
from inventory import table


def records(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                yield ("header", line.rstrip().split("\t")[9:])
            elif not line.startswith("#"):
                row = line.rstrip().split("\t")
                yield ("record", row)


def unordered(gt):
    gt = gt.split(":")[0].replace("|", "/")
    if gt in ("0/0", "1/1"):
        return gt
    if gt in ("0/1", "1/0"):
        return "0/1"
    if "." in gt:
        return None
    raise ValueError(f"Unexpected GT: {gt}")


def interval(success, total):
    if not total:
        return "", ""
    z = 1.959963984540054
    p = success / total
    den = 1 + z*z/total
    centre = (p + z*z/(2*total)) / den
    delta = z*math.sqrt(p*(1-p)/total + z*z/(4*total*total))/den
    return centre-delta, centre+delta


p = argparse.ArgumentParser(description=__doc__)
p.add_argument("prefix", type=Path, help="Mask prefix, with .masked/.unmasked VCF and .truth.tsv")
p.add_argument("predicted", type=Path)
p.add_argument("panel", type=Path)
p.add_argument("inventory", type=Path)
p.add_argument("smiss", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
if a.output.exists() or a.output.is_symlink():
    raise FileExistsError("Fresh output required")
meta = {r["sample"]: r for r in table(a.panel)}
areas = {r["sample"]: r["area_coarse"] or "UNKNOWN" for r in table(a.inventory)}
miss = {r["#IID"]: int(r["MISSING_CT"]) / int(r["OBS_CT"]) for r in table(a.smiss)}
truth = {}
for r in table(Path(str(a.prefix) + ".truth.tsv")):
    key = (r["chrom"], r["pos"], r["id"], r["sample"])
    if key in truth or r["sample"] not in meta:
        raise ValueError("Duplicate or unknown truth key")
    truth[key] = r
seen = set()
groups = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0])
masked = Path(str(a.prefix) + ".masked.vcf.gz")
unmasked = Path(str(a.prefix) + ".unmasked.vcf.gz")
ids = None
for items in itertools.zip_longest(records(unmasked), records(masked), records(a.predicted)):
    if any(x is None for x in items) or len({x[0] for x in items}) != 1:
        raise ValueError("VCF record/header count mismatch")
    if items[0][0] == "header":
        if ids is not None or items[0][1] != items[1][1] or items[0][1] != items[2][1]:
            raise ValueError("VCF sample/header mismatch")
        ids = items[0][1]
        if len(ids) != 128 or len(set(ids)) != 128 or set(ids) != set(meta):
            raise ValueError("Unexpected samples")
        continue
    if ids is None:
        raise ValueError("Records before header")
    original, inputrow, outputrow = [x[1] for x in items]
    if any(len(r) != 9 + len(ids) for r in (original, inputrow, outputrow)) or original[:5] != inputrow[:5] or original[:5] != outputrow[:5]:
        raise ValueError("VCF coordinate/allele/width mismatch")
    if original[8] != "GT" or inputrow[8] != "GT" or outputrow[8].split(":")[0] != "GT":
        raise ValueError("Unexpected FORMAT")
    counts = collections.Counter(unordered(gt) for iid, gt in zip(ids, inputrow[9:]) if meta[iid]["split"] == "train" and unordered(gt) is not None)
    baseline = min(counts, key=lambda x: (-counts[x], x)) if counts else None
    for i, iid in enumerate(ids):
        key = (original[0], original[1], original[2], iid)
        before, after = unordered(original[9+i]), unordered(inputrow[9+i])
        if key not in truth:
            if before != after:
                raise ValueError("Unexpected changed unmasked GT")
            continue
        if key in seen or before is None or after is not None or before != unordered(truth[key]["original_gt"]):
            raise ValueError("Truth key not masked or inconsistent")
        seen.add(key)
        r = truth[key]
        if r["type"] != meta[iid]["type"] or r["split"] != meta[iid]["split"]:
            raise ValueError("Truth metadata disagrees with panel")
        predicted = unordered(outputrow[9+i])
        maf = r["training_maf"]
        maf_bin = "UNKNOWN" if maf == "NA" else "<0.01" if float(maf) < .01 else "0.01-0.05" if float(maf) < .05 else "0.05-0.2" if float(maf) < .2 else ">=0.2"
        site_miss = float(r["site_missing_fraction"])
        sample_miss = miss[iid]
        strata = [("overall", "ALL"), ("type", r["type"]), ("area", areas[iid]), ("sample", iid), ("truth_genotype", before), ("training_maf", maf_bin), ("site_missing", "<0.1" if site_miss < .1 else "0.1-0.2" if site_miss < .2 else ">=0.2"), ("sample_missing", "<0.1" if sample_miss < .1 else "0.1-0.2" if sample_miss < .2 else ">=0.2")]
        for dimension, label in strata:
            values = groups[(original[0], r["split"], dimension, label)]
            values[0] += 1
            values[1] += predicted is not None
            values[2] += predicted == before if predicted is not None else False
            values[3] += baseline is not None
            values[4] += baseline == before if baseline is not None else False
            values[5] += predicted == before if predicted is not None and baseline is not None else False
if seen != set(truth):
    raise ValueError("Missing truth calls in VCF outputs")
with a.output.open("x", newline="") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(["chrom", "split", "stratum", "value", "masked", "scorable", "correct", "accuracy", "wilson_low", "wilson_high", "baseline_scorable", "baseline_correct", "baseline_accuracy", "unscorable"])
    for key, (n, scored, correct, base_n, base_correct, _) in sorted(groups.items()):
        low, high = interval(correct, scored)
        writer.writerow([*key, n, scored, correct, correct/scored if scored else "", low, high, base_n, base_correct, base_correct/base_n if base_n else "", n-scored])
print(f"verified and scored {len(seen)} unique masked genotypes")
