#!/usr/bin/env python3
"""Cross-check BED pair discordance against a PLINK-produced VCF."""
import argparse
import gzip
import json
from pathlib import Path
import numpy as np
from relationships import markers

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("prefix", type=Path)
p.add_argument("prune", type=Path)
p.add_argument("vcf", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
ids = ["ABD_0051", "ABD_0977"]
calls, n = markers(a.prefix, a.prune, ids)
bed_joint = (calls[0] != 1) & (calls[1] != 1)
bed_mismatch = bed_joint & (calls[0] != calls[1])
got = []
with gzip.open(a.vcf, "rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            samples = line.rstrip().split("\t")[9:]
            if samples != ids:
                raise ValueError("Unexpected PLINK sample order")
        elif not line.startswith("#"):
            row = line.rstrip().split("\t")
            if row[8] != "GT":
                raise ValueError("Expected GT-only VCF")
            got.append(row[9:])
if len(got) != n:
    raise ValueError("PLINK marker count differs")
vcf_joint = np.array([all("." not in gt for gt in row) for row in got])
vcf_mismatch = np.array([j and row[0] != row[1] for row, j in zip(got, vcf_joint)])
if not np.array_equal(bed_joint, vcf_joint) or not np.array_equal(bed_mismatch, vcf_mismatch):
    raise ValueError("PLINK VCF and BED discordance differ")
with a.output.open("x") as f:
    json.dump({"samples": ids, "markers": n, "joint_called": int(bed_joint.sum()), "discordant": int(bed_mismatch.sum()), "per_marker_agreement": True}, f, indent=2)
    f.write("\n")
print(f"verified {n} sites, {bed_joint.sum()} jointly called, {bed_mismatch.sum()} discordant")
