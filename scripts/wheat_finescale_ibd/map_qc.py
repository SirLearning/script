#!/usr/bin/env python3
"""Validate and extract bracketed IWGSC v1 chromosome map intervals."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def interval(points, start, end):
    if any(not math.isfinite(cm) for _, cm in points):
        raise ValueError("Nonfinite genetic coordinate")
    points = sorted(points)
    if not points or start >= end or points[0][0] > start or points[-1][0] < end:
        raise ValueError("Map does not bracket interval")
    merged = []
    for pos, cm in points:
        if merged and pos == merged[-1][0]:
            if cm != merged[-1][1]:
                raise ValueError("Conflicting genetic positions at one physical position")
        else:
            merged.append((pos, cm))
    left = max(i for i, x in enumerate(merged) if x[0] <= start)
    right = min(i for i, x in enumerate(merged) if x[0] >= end)
    subset = merged[left:right + 1]
    if any(b[1] < a[1] for a, b in zip(subset, subset[1:])):
        raise ValueError("Genetic map decreases within bracketed interval")
    def interpolate(pos):
        for a, b in zip(subset, subset[1:]):
            if a[0] <= pos <= b[0]:
                return a[1] + (b[1] - a[1]) * (pos - a[0]) / (b[0] - a[0])
        raise ValueError("Interpolation position outside map")
    return subset, interpolate(start), interpolate(end)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--start", type=int, default=20000000)
    p.add_argument("--ends", type=int, nargs="+", default=[25000000, 50000000])
    p.add_argument("--max-gap", type=int)
    args = p.parse_args()
    data = args.source.read_bytes()
    digest = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
    if digest != "ffee3a799cb4fa071f2afc30075d2d9afe02c228":
        raise ValueError("Unexpected source blob")
    rows = list(csv.DictReader(data.decode("utf-8").splitlines(), delimiter="\t"))
    paths = [args.output / f"chr1{sg}_{end // 1000000}Mb.map" for sg in "ABD" for end in args.ends]
    paths.append(args.output / "map_qc.json")
    if any(path.exists() or path.is_symlink() for path in paths):
        raise FileExistsError("Output exists")
    reports = []
    slices = []
    for sg in "ABD":
        relevant = [r for r in rows if r["map"] == "1" + sg and r["vld"] == "TRUE"]
        points = [(int(r["phys"]), float(r["gen"])) for r in relevant]
        for end in args.ends:
            selected, start_cm, end_cm = interval(points, args.start, end)
            max_gap = max(b[0] - a[0] for a, b in zip(selected, selected[1:]))
            steps = [(b[1] - a[1], a[0], b[0]) for a, b in zip(selected, selected[1:])]
            max_step, step_start, step_end = max(steps)
            if args.max_gap is not None and max_gap > args.max_gap:
                raise ValueError(f"Map gap exceeds limit: chr1{sg} {max_gap}")
            reports.append({"chromosome": "chr1" + sg, "start_bp": args.start, "end_bp": end,
                            "bracketing_anchors": len(selected), "first_anchor_bp": selected[0][0],
                            "last_anchor_bp": selected[-1][0], "max_anchor_gap_bp": max_gap,
                            "distinct_genetic_positions": len({x[1] for x in selected}),
                            "plateau_steps": sum(step[0] == 0 for step in steps),
                            "max_cm_step": max_step, "max_cm_step_start_bp": step_start, "max_cm_step_end_bp": step_end,
                            "steps_gt_2_cm": sum(step[0] > 2 for step in steps),
                            "max_step_fraction_of_interval_span": max_step / (end_cm - start_cm) if end_cm > start_cm else None,
                            "start_cm_interpolated": start_cm, "end_cm_interpolated": end_cm,
                            "span_cm": end_cm - start_cm, "extrapolated": False})
            slices.append((sg, selected))
    for path, (sg, selected) in zip(paths, slices):
        with path.open("x") as f:
            for pos, cm in selected:
                f.write(f"chr1{sg}\t.\t{cm:.12g}\t{pos}\n")
    with paths[-1].open("x") as f:
        json.dump({"source_git_blob": digest, "source_build": "IWGSC RefSeq v1.0 as documented by publication", "excluded": "5A (source vld FALSE)", "intervals": reports}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
