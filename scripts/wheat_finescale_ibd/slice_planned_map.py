#!/usr/bin/env python3
"""Emit one reviewed anchor-bounded PLINK map from the immutable window plan."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plan", type=Path)
    p.add_argument("anchors", type=Path)
    p.add_argument("chromosome")
    p.add_argument("output", type=Path)
    args = p.parse_args()
    report = Path(str(args.output) + ".json")
    if any(x.exists() or x.is_symlink() for x in (args.output, report)):
        raise FileExistsError("Output exists")
    plan = json.loads(args.plan.read_text())
    if hashlib.sha256(args.anchors.read_bytes()).hexdigest() != plan["source_anchor_sha256"][args.chromosome]:
        raise ValueError("Anchor hash differs from frozen plan")
    chosen = [r for r in plan["windows"] if r["chromosome"] == args.chromosome]
    if len(chosen) != 1 or chosen[0]["status"] != "selected":
        raise ValueError("Chromosome has no unique selected window")
    window = chosen[0]["window"]
    with args.anchors.open(newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if window["start_bp"] <= int(r["bp"]) <= window["end_bp"]]
    points = [(int(r["bp"]), float(r["relative_cm"])) for r in rows]
    if len(rows) != window["anchors"] or len({r["marker"] for r in rows}) != len(rows) or len({r["block"] for r in rows}) != 1:
        raise ValueError("Anchor count, uniqueness or block mismatch")
    if any(r["chromosome"] != args.chromosome for r in rows) or points[0][0] != window["start_bp"] or points[-1][0] != window["end_bp"]:
        raise ValueError("Anchor chromosome or bracket mismatch")
    steps = [(b[0] - a[0], b[1] - a[1]) for a, b in zip(points, points[1:])]
    span = points[-1][1] - points[0][1]
    if not all(math.isfinite(x[1]) for x in points) or span < 2 or points[-1][0] - points[0][0] > 16000000 or any(dx <= 0 or dx > 2000000 or dy < 0 or dy > 2 for dx, dy in steps) or max(x[1] for x in steps) / span > .5:
        raise ValueError("Window gate failed")
    with args.output.open("x") as f:
        for r in rows:
            f.write(f"{args.chromosome}\t{r['marker']}\t{r['relative_cm']}\t{r['bp']}\n")
    with report.open("x") as f:
        json.dump({"chromosome": args.chromosome, "anchors": len(rows), "start_bp": points[0][0], "end_bp": points[-1][0], "span_cm": span, "max_gap_bp": max(x[0] for x in steps), "max_step_cm": max(x[1] for x in steps), "status": "map-gate-passed; genotype support pending"}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
