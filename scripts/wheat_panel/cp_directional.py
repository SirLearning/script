#!/usr/bin/env python3
"""Create distinct LR donor and CL recipient labels for strict CP phase data."""
import argparse
from pathlib import Path
from inventory import table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("work", type=Path)
a = p.parse_args()
meta = {r["sample"]: r["type"] for r in table(a.work / "train32.tsv")}
names = [line.split()[0] for line in (a.work / "cp_chr1A.ids").read_text().splitlines()]
if len(meta) != 32 or len(names) != 32 or set(names) != set(meta) or list(meta.values()).count("LR") != 16 or list(meta.values()).count("CL") != 16:
    raise ValueError("Expected 16 unique LR donors and 16 distinct CL recipients")
with (a.work / "directional.ids").open("x") as f:
    for name in names:
        f.write(f"{name}\t{name}\t1\n")
with (a.work / "directional.donors").open("x") as f:
    for name in names:
        f.write(f"{name}\t{'D' if meta[name] == 'LR' else 'R'}\n")
