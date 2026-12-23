#!/usr/bin/env python3
"""List strictly complete, homozygous, polymorphic training-panel sites."""
import argparse
from pathlib import Path
from inventory import table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("gcount", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
rows = table(a.gcount)
with a.out.open("x") as f:
    for r in rows:
        if int(r["MISSING_CT"]) == 0 and int(r["HET_REF_ALT_CTS"]) == 0 and int(r["OBS_CT"]) == 32 and int(r["HOM_REF_CT"]) > 0 and int(r["HOM_ALT1_CT"]) > 0:
            f.write(r["ID"] + "\n")
