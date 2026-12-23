#!/usr/bin/env python3
"""Convert strict homozygous VCF to haploid CP input and interpolate map."""
import argparse
import bisect
import csv
import gzip
import math
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("vcf", type=Path)
p.add_argument("map", type=Path)
p.add_argument("prefix", type=Path)
a = p.parse_args()
paths = [Path(str(a.prefix) + ext) for ext in (".phase", ".ids", ".rec")]
if any(x.exists() or x.is_symlink() for x in paths):
    raise FileExistsError("Use fresh output prefix")
anchors = [line.split() for line in a.map.read_text().splitlines() if line.strip()]
positions = [int(r[3]) for r in anchors]
cms = [float(r[2]) for r in anchors]
if len(anchors) < 2 or any(len(r) != 4 for r in anchors) or len({r[0] for r in anchors}) != 1 or any(not math.isfinite(x) for x in cms) or any(x >= y for x, y in zip(positions, positions[1:])) or any(x > y for x, y in zip(cms, cms[1:])):
    raise ValueError("Map positions must strictly increase and cM be nondecreasing")
names, sites, sequences = None, [], None
with gzip.open(a.vcf, "rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            names = line.rstrip().split("\t")[9:]
            if len(names) != 32 or len(set(names)) != 32:
                raise ValueError("Expected 32 unique samples")
            sequences = [[] for _ in names]
        elif not line.startswith("#"):
            row = line.rstrip().split("\t")
            if names is None or len(row) != 9 + len(names) or row[0] != anchors[0][0]:
                raise ValueError("VCF width or chromosome does not match map")
            if row[3] not in ("A", "C", "G", "T") or row[4] not in ("A", "C", "G", "T") or row[3] == row[4]:
                raise ValueError("Expected biallelic ACGT SNP")
            pos = int(row[1])
            if sites and pos <= sites[-1]:
                raise ValueError("Site positions must increase")
            if row[8] != "GT" or any(x not in ("0/0", "1/1") for x in row[9:]):
                raise ValueError("Expected strictly observed diploid homozygous GT")
            sites.append(pos)
            for seq, gt in zip(sequences, row[9:]):
                seq.append(gt[0])
if not sites or sites[0] < positions[0] or sites[-1] > positions[-1]:
    raise ValueError("No sites or map does not bracket sites")
interpolated = []
for pos in sites:
    idx = min(bisect.bisect_right(positions, pos) - 1, len(positions) - 2)
    interpolated.append(cms[idx] + (cms[idx + 1] - cms[idx]) * (pos - positions[idx]) / (positions[idx + 1] - positions[idx]))
with paths[0].open("x") as f:
    f.write(f"{len(names)}\n{len(sites)}\nP " + " ".join(map(str, sites)) + "\n")
    for seq in sequences:
        f.write("".join(seq) + "\n")
with paths[1].open("x") as f:
    for name in names:
        f.write(f"{name}\tALL\t1\n")
with paths[2].open("x") as f:
    f.write("start.pos recom.rate.perbp\n")
    for i, pos in enumerate(sites):
        rate = (interpolated[i + 1] - interpolated[i]) / (100 * (sites[i + 1] - pos)) if i + 1 < len(sites) else 0
        f.write(f"{pos}\t{rate:.12g}\n")
print(f"samples={len(names)} sites={len(sites)} zero_rates={sum(x == y for x, y in zip(interpolated, interpolated[1:]))}")
