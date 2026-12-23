#!/usr/bin/env python3
"""Verify every VCF field, allowing only homozygous GT separator changes."""
import argparse
import gzip
import itertools
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("phased", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--chrom", required=True)
    args = p.parse_args()
    records = 0
    seen_header = False
    with gzip.open(args.original, "rt") as a, gzip.open(args.phased, "rt") as b:
        for left, right in itertools.zip_longest(a, b):
            if left is None or right is None:
                raise ValueError("Line count mismatch")
            if left.startswith("#"):
                if left != right:
                    raise ValueError("Header differs")
                if left.startswith("#CHROM"):
                    if seen_header:
                        raise ValueError("Duplicate header")
                    ids = left.rstrip("\n").split("\t")[9:]
                    if len(ids) != 32 or len(set(ids)) != 32:
                        raise ValueError("Invalid sample header")
                    seen_header = True
                continue
            x, y = left.rstrip("\n").split("\t"), right.rstrip("\n").split("\t")
            if not seen_header or len(x) != 41 or len(y) != 41 or x[:9] != y[:9] or x[0] != args.chrom:
                raise ValueError("Record or chromosome mismatch")
            gt = x[8].split(":").index("GT")
            for old, new in zip(x[9:], y[9:]):
                old_fields, new_fields = old.split(":"), new.split(":")
                if old_fields[gt] not in ("0/0", "1/1"):
                    raise ValueError("Input is not complete homozygous")
                old_fields[gt] = old_fields[gt].replace("/", "|")
                if old_fields != new_fields:
                    raise ValueError("Unexpected genotype change")
            records += 1
    if not seen_header or not records:
        raise ValueError("Empty input")
    with args.output.open("x") as f:
        json.dump({"chromosome": args.chrom, "records": records, "samples": 32, "status": "pass"}, f)
        f.write("\n")


if __name__ == "__main__":
    main()
