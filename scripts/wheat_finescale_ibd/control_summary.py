#!/usr/bin/env python3
"""Summarize matched untouched and planted modified-caller segment overlaps."""
import argparse
import collections
import json
import re
from pathlib import Path


def union_overlap(intervals, start, end):
    spans = sorted((max(a, start), min(b + 1, end)) for a, b in intervals if b >= start and a < end)
    total = 0
    left = right = None
    for a, b in spans:
        if left is None:
            left, right = a, b
        elif a <= right:
            right = max(right, b)
        else:
            total += right - left
            left, right = a, b
    return total + (right - left if left is not None else 0)


def read_call(prefix, chrom, ids):
    log = Path(str(prefix) + ".log").read_text()
    if "End Time" not in log:
        raise ValueError("Caller log incomplete")
    result = collections.defaultdict(list)
    with Path(str(prefix) + ".ibd").open() as f:
        for line in f:
            r = line.split()
            if len(r) != 8 or r[0] not in ids or r[2] not in ids or r[4] != chrom:
                raise ValueError("Invalid segment")
            start, end = int(r[5]), int(r[6])
            if not 17000000 <= start <= end <= 33000000:
                raise ValueError("Segment outside input interval")
            result[tuple(sorted((r[0], r[2])))].append((start, end))
    n = sum(1 for _ in Path(str(prefix) + ".scorefreq").open()) - 1
    excluded = sum(1 for _ in Path(str(prefix) + ".r2.filtered").open())
    passed = re.search(r">= minalleles\s*:\s*(\d+)", log)
    if passed is None or n + excluded != int(passed.group(1)) or int(passed.group(1)) > 10000:
        raise ValueError("Scored marker counts do not match panel")
    return result, {"input": 10000, "minalleles_passed": int(passed.group(1)), "ld_retained": n, "ld_excluded": excluded}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    truth_intervals = {r["chromosome"]: r for r in json.loads((args.directory / "truth_intervals.json").read_text())}
    ids = set((args.directory / "panel.keep").read_text().splitlines()[1:])
    if len(ids) != 128:
        raise ValueError("Expected 128 sample IDs")
    report = []
    for sg in "ABD":
        chrom = "chr1" + sg
        baseline, base_n = read_call(args.directory / (chrom + "_ibdseq_baseline"), chrom, ids)
        for kind in ("short", "long"):
            truth = json.loads((args.directory / f"{chrom}_plant_{kind}.vcf.gz.truth.json").read_text())
            check = json.loads((args.directory / f"{chrom}_plant_{kind}.check.json").read_text())
            if check != {"records": 10000, "pairs": 16, "status": "pass"}:
                raise ValueError("Planted control verification missing")
            calls, control_n = read_call(args.directory / f"{chrom}_ibdseq_{kind}", chrom, ids)
            low, high = truth["start_bp_inclusive"], truth["end_bp_exclusive"]
            pair_rows = []
            for r in truth["pairs"]:
                key = tuple(sorted((r["source"], r["recipient"])))
                pair_rows.append({**r, "baseline_overlap_bp": union_overlap(baseline[key], low, high),
                                  "planted_overlap_bp": union_overlap(calls[key], low, high)})
            report.append({"chromosome": chrom, "kind": kind, "map_truth": truth_intervals[chrom][kind],
                           "baseline_marker_counts": base_n, "planted_marker_counts": control_n,
                           "pairs": pair_rows})
    with args.output.open("x") as f:
        json.dump({"purpose": "engineering control; not validated biological IBD", "results": report}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
