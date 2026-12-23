#!/usr/bin/env python3
"""Select up to 16 per LR/CL by worst, then summed chromosome missingness."""
import argparse
import csv
from pathlib import Path

from inventory import table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", type=Path)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    rates = {}
    for sg in "ABD":
        for r in table(args.work / f"chr1{sg}.smiss"):
            rates.setdefault(r["#IID"], {})[sg] = int(r["MISSING_CT"]) / int(r["OBS_CT"])
    candidates = [r for r in table(args.panel) if r["split"] == "train" and r["type"] in ("LR", "CL")]
    selected, components = [], set()
    for kind in ("LR", "CL"):
        group = [r for r in candidates if r["type"] == kind]
        if any(set(rates.get(r["sample"], {})) != set("ABD") for r in group):
            raise ValueError("Missing chromosome sample QC")
        group.sort(key=lambda r: (max(rates[r["sample"]].values()), sum(rates[r["sample"]].values()), r["sample"]))
        count = 0
        for r in group:
            if r["component"] in components:
                continue
            components.add(r["component"])
            selected.append(r)
            count += 1
            if count == 16:
                break
        if count != 16:
            raise ValueError(f"Insufficient distinct components in {kind}")
    with (args.work / "train32.tsv").open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "type", "component", "split", "A_missing", "B_missing", "D_missing"])
        for r in selected:
            w.writerow([r["sample"], r["type"], r["component"], r["split"], *(rates[r["sample"]][sg] for sg in "ABD")])
    with (args.work / "train32.keep").open("x") as f:
        f.write("#IID\n")
        for r in selected:
            f.write(r["sample"] + "\n")


if __name__ == "__main__":
    main()
