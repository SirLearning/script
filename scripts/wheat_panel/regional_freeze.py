#!/usr/bin/env python3
"""Freeze previously trained LR regional reference and exact marker alleles."""
import argparse
import gzip
import json
from pathlib import Path
from inventory import sha256

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("run", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
prior = a.run / "panel/regional_lr_v1"
files = [a.run / "compare_17_33/panel.tsv", a.run / "panel/inventory_v2/inventory.tsv", a.run / "panel/relationship_v3/splits.tsv"]
for sg in "ABD":
    base = prior / f"chr1{sg}"
    vcf = a.run / f"compare_17_33/chr1{sg}_10k.vcf.gz"
    for suffix in (".phase", ".manifest.tsv", "_cp.chunkcounts.out"):
        files.append(Path(str(base) + suffix))
    map_path = a.run / f"map_synopril/17_33Mb/chr1{sg}_33Mb.map"
    files.extend([vcf, map_path])
    with Path(str(base) + ".phase").open() as f:
        n = int(f.readline()); k = int(f.readline()); positions = f.readline().split()
    if positions[0] != "P" or len(positions) != k + 1 or n < 16:
        raise ValueError("Invalid frozen training phase")
    expected = [int(x) for x in positions[1:]]
    expected_set = set(expected)
    if len(expected_set) != len(expected):
        raise ValueError("Duplicate frozen position")
    found = []
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                r = line.rstrip().split("\t")
                if int(r[1]) in expected_set:
                    found.append(r[:5])
    if [int(r[1]) for r in found] != expected or any(r[0] != f"chr1{sg}" or r[3] == r[4] for r in found):
        raise ValueError("Frozen marker alleles cannot be uniquely recovered")
    with (a.output / f"chr1{sg}.markers.tsv").open("x") as f:
        f.write("chrom\tpos\tid\tref\talt\n")
        for r in found:
            f.write("\t".join(r) + "\n")
    with (a.output / f"chr1{sg}.snplist").open("x") as f:
        for r in found:
            f.write(r[2] + "\n")
    files.append(a.output / f"chr1{sg}.markers.tsv")
    files.append(a.output / f"chr1{sg}.snplist")
with (a.output / "freeze.json").open("x") as f:
    json.dump({"input_sha256": {str(x.resolve()): sha256(x) for x in files}, "reference": "exact v1 LR backbone/surrogates, marker order and CP copy matrices", "map": "SynOpRIL v1", "callability_floor": 0.5, "cp": "-j -n 100 -M 0.01 -s 0, no EM", "selection": "among 0.05/20261219 holdout LR representatives exclude all prior 128 IDs and their components; lexicographically take 24 East Asia then 24 Europe, then up to 3 per other area; globally one per component; no genotype or target outcome ranking", "caveats": "all-sample-ascertained source 10k sites; components do not prove unrelatedness; region labels only proxies"}, f, indent=2)
    f.write("\n")
print("frozen marker alleles, ordered reference, parameters, and hashes")
