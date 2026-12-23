#!/usr/bin/env python3
"""Union candidate segments by individual pair; report map-step sensitivity."""
import argparse
import bisect
import collections
import csv
import gzip
import itertools
import json
import math
from pathlib import Path


def union(spans):
    result = []
    for a, b in sorted(spans):
        if result and a <= result[-1][1] + 1:
            result[-1] = (result[-1][0], max(result[-1][1], b))
        else:
            result.append((a, b))
    return result


def subtract(spans, masks):
    result = spans
    for lo, hi in masks:
        new = []
        for a, b in result:
            if b < lo or a > hi:
                new.append((a, b))
            else:
                if a < lo:
                    new.append((a, lo - 1))
                if b > hi:
                    new.append((hi + 1, b))
        result = new
    return result


def cm_at(position, points):
    xs = [x[0] for x in points]
    i = bisect.bisect_right(xs, position) - 1
    if i < 0 or position > xs[-1]:
        raise ValueError("Position not bracketed")
    if i == len(points) - 1:
        return points[-1][1]
    a, b = points[i], points[i + 1]
    return a[1] + (b[1] - a[1]) * (position - a[0]) / (b[0] - a[0])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("panel", type=Path)
    p.add_argument("mapdir", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    outputs = [args.output / x for x in ("segments.tsv", "pairwise.tsv", "matrices.json", "summary.json")]
    if any(x.exists() or x.is_symlink() for x in outputs):
        raise FileExistsError("Output exists")
    with args.panel.open(newline="") as f:
        panel = list(csv.DictReader(f, delimiter="\t"))
    labels = {r["sample"]: r["type"] for r in panel}
    if len(labels) != 32 or len(panel) != 32:
        raise ValueError("Expected 32 distinct IDs")
    ids = sorted(labels)
    raw, pairs, matrices, summaries = [], [], {}, []
    for sg in "ABD":
        chrom = "chr1" + sg
        map_rows = [line.split() for line in (args.mapdir / f"{chrom}_33Mb.map").read_text().splitlines()]
        if any(len(r) != 4 or r[0] != chrom for r in map_rows):
            raise ValueError("Map chromosome mismatch")
        points = [(int(r[3]), float(r[2])) for r in map_rows]
        if any(not math.isfinite(cm) for _, cm in points) or any(b[0] <= a[0] or b[1] < a[1] for a, b in zip(points, points[1:])):
            raise ValueError("Invalid map")
        masks = [(a[0], b[0]) for a, b in zip(points, points[1:]) if b[1] - a[1] > 2]
        positions = []
        sample_ids = None
        with gzip.open(args.run / f"{chrom}_train32_homo_phased.vcf.gz", "rt") as f:
            for line in f:
                if line.startswith("#CHROM"):
                    if sample_ids is not None:
                        raise ValueError("Repeated VCF header")
                    sample_ids = line.rstrip().split("\t")[9:]
                    if len(sample_ids) != 32 or len(set(sample_ids)) != 32 or set(sample_ids) != set(ids):
                        raise ValueError("Sample mismatch")
                elif not line.startswith("#"):
                    if sample_ids is None:
                        raise ValueError("Missing VCF header")
                    r = line.rstrip().split("\t")
                    if r[0] != chrom or len(r) != 41:
                        raise ValueError("VCF mismatch")
                    gt = r[8].split(":").index("GT")
                    if any(x.split(":")[gt] not in ("0|0", "1|1") for x in r[9:]):
                        raise ValueError("VCF not complete homozygous")
                    positions.append(int(r[1]))
        if not positions or any(b <= a for a, b in zip(positions, positions[1:])):
            raise ValueError("Invalid positions")
        valid = set(positions)
        clean_n = sum(not any(a <= pos <= b for a, b in masks) for pos in positions)
        for method in ("hapibd", "ibdseq"):
            prefix = args.run / f"{chrom}_train32_{method}"
            if "End Time" not in Path(str(prefix) + ".log").read_text():
                raise ValueError("Caller did not complete")
            segment_file = Path(str(prefix) + (".ibd.gz" if method == "hapibd" else ".ibd"))
            opener = gzip.open if method == "hapibd" else open
            groups = collections.defaultdict(list)
            with opener(segment_file, "rt") as f:
                for line in f:
                    r = line.split()
                    if len(r) != 8 or r[0] not in labels or r[2] not in labels or r[0] == r[2] or r[4] != chrom:
                        raise ValueError("Invalid segment row")
                    a, b = int(r[5]), int(r[6])
                    if a > b or a not in valid or b not in valid:
                        raise ValueError("Segment endpoints not in input marker set")
                    key = tuple(sorted((r[0], r[2])))
                    groups[key].append((a, b))
                    raw.append([chrom, method, r[0], r[1], r[2], r[3], a, b, r[7], any(a <= hi and b >= lo for lo, hi in masks)])
            called_pairs = len(groups)
            matrix_bp = [[None if i == j else 0 for j in range(32)] for i in range(32)]
            for i, j in itertools.combinations(range(32), 2):
                key = (ids[i], ids[j])
                spans = union(groups[key])
                clean = subtract(spans, masks)
                bp = sum(b - a + 1 for a, b in spans)
                clean_bp = sum(b - a + 1 for a, b in clean)
                cm = sum(cm_at(b, points) - cm_at(a, points) for a, b in spans)
                clean_cm = sum(cm_at(b, points) - cm_at(a, points) for a, b in clean)
                cross = any(a <= hi and b >= lo for a, b in spans for lo, hi in masks)
                group = "-".join(sorted((labels[key[0]], labels[key[1]])))
                pairs.append([chrom, method, *key, group, len(spans), bp, cm, clean_bp, clean_cm, len(positions), clean_n, cross])
                matrix_bp[i][j] = matrix_bp[j][i] = bp
            matrices[f"{chrom}_{method}"] = matrix_bp
            summaries.append({"chromosome": chrom, "method": method, "input_markers": len(positions), "markers_outside_steps_gt_2cm": clean_n, "jump_intervals": masks, "raw_segment_rows": sum(map(len, groups.values())), "pairs_with_calls": called_pairs})
    with outputs[0].open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["chromosome", "method", "IID1", "hap1", "IID2", "hap2", "start_bp", "end_bp_inclusive", "caller_value_cm_or_lod", "touches_step_gt_2cm"]); w.writerows(raw)
    with outputs[1].open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["chromosome", "method", "IID1", "IID2", "pair_type", "union_intervals", "union_bp", "union_cm_interpolated", "union_bp_excluding_jumps", "union_cm_excluding_jumps", "joint_called_markers", "joint_called_markers_excluding_jumps", "touches_step_gt_2cm"]); w.writerows(pairs)
    with outputs[2].open("x") as f:
        json.dump({"sample_order": ids, "diagonal": "null", "off_diagonal_zero": "no candidate call with all input markers called", "units": "union bp", "matrices": matrices}, f)
        f.write("\n")
    with outputs[3].open("x") as f:
        json.dump({"purpose": "unvalidated engineering-only candidates", "caveat": "map cM steps are coarse; clipping is post-call sensitivity, not caller rerun", "results": summaries}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
