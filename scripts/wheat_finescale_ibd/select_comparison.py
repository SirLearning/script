#!/usr/bin/env python3
"""Select a reproducible balanced 128-IID component-separated engineering panel."""
import argparse
import csv
import random
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("splits", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    manifest, keep = args.output / "panel.tsv", args.output / "panel.keep"
    if any(x.exists() or x.is_symlink() for x in (manifest, keep)):
        raise FileExistsError("Panel output exists")
    with args.splits.open(newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["threshold"] == "0.05" and r["seed"] == "20261219"]
    if len(rows) != len({r["sample"] for r in rows}):
        raise ValueError("Duplicate sample in chosen partition")
    rng = random.Random(20261219)
    used, chosen = set(), []
    for split, count in (("holdout", 16), ("tune", 16), ("train", 32)):
        for group in ("LR", "CL"):
            options = sorted((r for r in rows if r["split"] == split and r["type"] == group and r["representative"] == "true"), key=lambda r: r["sample"])
            rng.shuffle(options)
            accepted = []
            for r in options:
                if r["component"] not in used:
                    accepted.append(r)
                    used.add(r["component"])
                    if len(accepted) == count:
                        break
            if len(accepted) != count:
                raise ValueError(f"Insufficient unique components in {split}/{group}")
            chosen.extend(accepted)
    with manifest.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample", "type", "component", "split", "unassessed_pairs"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows({k: r[k] for k in w.fieldnames} for r in chosen)
    with keep.open("x") as f:
        f.write("#IID\n" + "\n".join(sorted(r["sample"] for r in chosen)) + "\n")


if __name__ == "__main__":
    main()
