#!/usr/bin/env python3
"""Report physical and genetic-step gates without crossing CsRe gaps."""
import argparse
import csv
import json
import math
from pathlib import Path


def summarize(blocks, bp_limit=2000000, cm_limit=2.0):
    intervals = bad_bp = bad_cm = masked = valid_runs = longest = 0
    max_bp = 0
    max_cm = 0.
    valid_start = valid_end = None
    proposals = []
    for block in blocks:
        if len(block) < 2:
            continue
        for (a, ca), (b, cb) in zip(block, block[1:]):
            dx, dy = b - a, cb - ca
            if dx <= 0 or not math.isfinite(ca) or not math.isfinite(cb) or dy < 0:
                raise ValueError("Nonmonotonic or nonfinite map")
            intervals += 1
            max_bp, max_cm = max(max_bp, dx), max(max_cm, dy)
            fail_bp, fail_cm = dx > bp_limit, dy > cm_limit
            bad_bp += fail_bp
            bad_cm += fail_cm
            if fail_bp or fail_cm:
                masked += dx
                if valid_start is not None:
                    proposals.append((valid_start, valid_end))
                    valid_runs += 1
                    longest = max(longest, valid_end - valid_start)
                    valid_start = valid_end = None
            else:
                if valid_start is None:
                    valid_start = a
                valid_end = b
        if valid_start is not None:
            proposals.append((valid_start, valid_end))
            valid_runs += 1
            longest = max(longest, valid_end - valid_start)
            valid_start = valid_end = None
    return {"source_blocks": len(blocks), "intervals": intervals, "physical_gaps_gt_2mb": bad_bp,
            "genetic_steps_gt_2cm": bad_cm, "masked_bp": masked, "valid_blocks": valid_runs,
            "longest_valid_bp": longest, "max_gap_bp": max_bp, "max_step_cm": max_cm,
            "longest_valid_intervals": sorted(proposals, key=lambda p: p[1] - p[0], reverse=True)[:3]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mapdir", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    result = []
    for n in range(1, 8):
        for sg in "ABD":
            chrom = f"chr{n}{sg}"
            grouped = {}
            with (args.mapdir / f"{chrom}.anchors.tsv").open(newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r["chromosome"] != chrom:
                        raise ValueError("Chromosome mismatch")
                    grouped.setdefault(int(r["block"]), []).append((int(r["bp"]), float(r["relative_cm"])))
            info = summarize(list(grouped.values()))
            result.append({"chromosome": chrom, **info, "source_note": "2A/7D introgression context requires independent assessment" if chrom in ("chr2A", "chr7D") else ""})
    with args.output.open("x") as f:
        json.dump({"thresholds": {"max_bp_gap": 2000000, "max_cm_step": 2}, "semantics": "masked bp sums disjoint bad anchor intervals; no outside-span coverage claim", "chromosomes": result}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
