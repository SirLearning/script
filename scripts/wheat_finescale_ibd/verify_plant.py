#!/usr/bin/env python3
"""Independently verify planted GT changes and unchanged background records."""
import argparse
import gzip
import itertools
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("planted", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    truth = json.loads(Path(str(args.planted) + ".truth.json").read_text())
    stats = {r["recipient"]: {"source": r["source"], "joint_called": 0, "changed": 0} for r in truth["pairs"]}
    records = 0
    with gzip.open(args.original, "rt") as a, gzip.open(args.planted, "rt") as b:
        for left, right in itertools.zip_longest(a, b):
            if left is None or right is None:
                raise ValueError("VCF line count mismatch")
            if left.startswith("#"):
                if left != right:
                    raise ValueError("VCF header mismatch")
                if left.startswith("#CHROM"):
                    ids = left.rstrip("\n").split("\t")[9:]
                continue
            x, y = left.rstrip("\n").split("\t"), right.rstrip("\n").split("\t")
            if x[:9] != y[:9] or len(x) != len(y) or len(x) != len(ids) + 9:
                raise ValueError("Record mismatch")
            pos = int(x[1])
            inside = truth["start_bp_inclusive"] <= pos < truth["end_bp_exclusive"]
            gt = x[8].split(":").index("GT")
            for j, iid in enumerate(ids, 9):
                expected = x[j]
                if inside and iid in stats:
                    source_i = ids.index(stats[iid]["source"]) + 9
                    source, target = x[source_i].split(":"), x[j].split(":")
                    if source[gt] != "./." and target[gt] != "./.":
                        stats[iid]["joint_called"] += 1
                        stats[iid]["changed"] += source[gt] != target[gt]
                        target[gt] = source[gt]
                        expected = ":".join(target)
                if y[j] != expected:
                    raise ValueError(f"Unexpected change at {x[0]}:{pos}, sample {iid}")
            records += 1
    for expected in truth["pairs"]:
        actual = stats[expected["recipient"]]
        if any(actual[k] != expected[k] for k in ("source", "joint_called", "changed")):
            raise ValueError("Truth counts do not match observed edits")
    with args.output.open("x") as f:
        json.dump({"records": records, "pairs": len(stats), "status": "pass"}, f)
        f.write("\n")


if __name__ == "__main__":
    main()
