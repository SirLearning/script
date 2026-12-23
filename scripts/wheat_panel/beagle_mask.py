#!/usr/bin/env python3
"""Make fixed, blinded genotype masks on existing 128-sample SNP VCFs."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from inventory import sha256, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("vcf", type=Path)
p.add_argument("panel", type=Path)
p.add_argument("out", type=Path)
p.add_argument("--map", required=True, type=Path)
p.add_argument("--seed", type=int, default=20261219)
a = p.parse_args()
paths = [Path(str(a.out) + s) for s in (".masked.vcf.gz", ".unmasked.vcf.gz", ".truth.tsv", ".manifest.json")]
if any(x.exists() or x.is_symlink() for x in paths):
    raise FileExistsError("Use a fresh output prefix")
meta = {r["sample"]: r for r in table(a.panel)}
if len(meta) != 128:
    raise ValueError("Expected 128 unique panel samples")
counts = {"sites": 0, "observed": 0, "original_missing": 0, "masked": 0}
anchors = [line.split() for line in a.map.read_text().splitlines() if line.strip()]
if len(anchors) < 2 or any(len(x) != 4 for x in anchors):
    raise ValueError("Invalid map rows")
chroms = {x[0] for x in anchors}
map_positions = [int(x[3]) for x in anchors]
map_cm = [float(x[2]) for x in anchors]
if len(chroms) != 1 or any(not math.isfinite(x) for x in map_cm) or any(x >= y for x, y in zip(map_positions, map_positions[1:])) or any(x > y for x, y in zip(map_cm, map_cm[1:])):
    raise ValueError("Map must have one chromosome and ordered finite anchors")
chrom = next(iter(chroms))
with gzip.open(a.vcf, "rt") as source, gzip.open(paths[0], "xt") as masked, gzip.open(paths[1], "xt") as original, paths[2].open("x", newline="") as truth:
    writer = csv.writer(truth, delimiter="\t", lineterminator="\n")
    writer.writerow(["chrom", "pos", "id", "sample", "type", "split", "original_gt", "training_maf", "site_missing_fraction"])
    ids = None
    previous = None
    for line in source:
        if line.startswith("##chrSet="):
            continue  # PLINK extension is not a valid standard VCF header.
        if line.startswith("#"):
            if counts["sites"]:
                raise ValueError("VCF header encountered after records")
            if line.startswith("#CHROM"):
                if ids is not None or counts["sites"]:
                    raise ValueError("Repeated or misplaced VCF header")
                ids = line.rstrip().split("\t")[9:]
                if len(ids) != 128 or set(ids) != set(meta):
                    raise ValueError("VCF sample inventory mismatch")
            masked.write(line)
            original.write(line)
            continue
        row = line.rstrip().split("\t")
        if ids is None or len(row) != 137 or row[8] != "GT" or row[3] not in "ACGT" or row[4] not in "ACGT" or len(row[3]) != 1 or len(row[4]) != 1:
            raise ValueError("Expected 128-sample biallelic ACGT GT-only VCF")
        position = int(row[1])
        if row[0] != chrom or row[3] == row[4] or not map_positions[0] <= position <= map_positions[-1] or (previous is not None and position <= previous):
            raise ValueError("VCF chromosome/coordinates/alleles invalid or outside map")
        previous = position
        gt = row[9:]
        if any(x not in ("0/0", "0/1", "1/0", "1/1", "./.") for x in gt):
            raise ValueError("Unexpected or already phased GT")
        training = [x for iid, x in zip(ids, gt) if meta[iid]["split"] == "train" and x != "./."]
        alt = sum(x.count("1") for x in training)
        maf = min(alt, 2 * len(training) - alt) / (2 * len(training)) if training else "NA"
        missing_fraction = gt.count("./.") / len(gt)
        clean = row[:]
        clean[7] = "."  # Never expose source INFO summaries of masked calls.
        original.write("\t".join(clean) + "\n")
        for i, (iid, value) in enumerate(zip(ids, gt)):
            if value == "./.":
                counts["original_missing"] += 1
                continue
            counts["observed"] += 1
            draw = int.from_bytes(hashlib.sha256(f"{a.seed}:{row[0]}:{row[1]}:{row[2]}:{iid}".encode()).digest()[:8], "big")
            if draw % 100 < 2:
                clean[9+i] = "./."
                writer.writerow([row[0], row[1], row[2], iid, meta[iid]["type"], meta[iid]["split"], value, maf, missing_fraction])
                counts["masked"] += 1
        masked.write("\t".join(clean) + "\n")
        counts["sites"] += 1
with paths[3].open("x") as f:
    json.dump({"seed": a.seed, "threshold": "SHA256 first 64 bits modulo 100 < 2, observed GT only", "counts": counts, "input_vcf_sha256": sha256(a.vcf), "panel_sha256": sha256(a.panel), "map_sha256": sha256(a.map), "limitations": "Original SNP ascertainment used all 128 samples. Masking is transductive: Beagle sees other unmasked genotypes of holdout individuals. Training-only MAF is descriptive truth-side metadata. Masked genotypes and source INFO are absent from input; phase accuracy is not assessed."}, f, indent=2)
    f.write("\n")
