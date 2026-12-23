#!/usr/bin/env python3
"""Select map-only engineering windows; no genotype or caller jobs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def select_window(rows, exclude=None, max_bp=16000000, min_anchors=20):
    """Maximize cM span among anchor-bounded windows passing explicit gates."""
    best = None
    eligible = target_count = 0
    for start in range(len(rows)):
        max_step = 0.
        max_gap = 0
        for end in range(start + 1, len(rows)):
            a, b, prev = rows[start], rows[end], rows[end - 1]
            dx, dy = b[0] - prev[0], b[1] - prev[1]
            if b[2] != a[2] or dx <= 0 or dy < 0 or dx > 2000000 or dy > 2:
                break
            if b[0] - a[0] > max_bp:
                break
            max_step = max(max_step, dy)
            max_gap = max(max_gap, dx)
            if exclude and not (b[0] < exclude[0] or a[0] > exclude[1]):
                continue
            span = b[1] - a[1]
            n = end - start + 1
            if n >= min_anchors and span >= 2 and max_step / span <= .5:
                eligible += 1
                target_count += span >= 4
                candidate = (round(span, 9), n, -a[0], -b[0], max_step, span, max_gap)
                if best is None or candidate[:4] > best[:4]:
                    best = candidate
    if best is None:
        return None
    _, n, neg_start, neg_end, step, span, gap = best
    return {"start_bp": -neg_start, "end_bp": -neg_end, "span_bp": neg_start - neg_end,
            "span_cm": span, "anchors": n, "max_step_cm": step, "max_gap_bp": gap,
            "max_step_fraction": step / span, "target_4cm_met": span >= 4,
            "eligible_windows": eligible, "eligible_at_least_4cm": target_count}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mapdir", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    result = []
    source_hashes = {}
    for n in range(1, 8):
        for sg in "ABD":
            chrom = f"chr{n}{sg}"
            rows, markers = [], set()
            source = args.mapdir / f"{chrom}.anchors.tsv"
            source_hashes[chrom] = hashlib.sha256(source.read_bytes()).hexdigest()
            with source.open(newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r["chromosome"] != chrom:
                        raise ValueError("Chromosome mismatch")
                    if r["marker"] in markers:
                        raise ValueError("Duplicate marker ID")
                    markers.add(r["marker"])
                    pos, cm, block = int(r["bp"]), float(r["relative_cm"]), int(r["block"])
                    if not math.isfinite(cm):
                        raise ValueError("Nonfinite genetic coordinate")
                    if rows and (block < rows[-1][2] or (block == rows[-1][2] and (pos <= rows[-1][0] or cm < rows[-1][1]))):
                        raise ValueError("Unsorted or nonmonotonic map block")
                    rows.append((pos, cm, block))
            selected = select_window(rows, exclude=(17000000, 33000000) if n == 1 else None)
            result.append({"chromosome": chrom, "status": "selected" if selected else "no_eligible_window",
                           "window": selected, "note": "2A/7D introgression context requires independent assessment" if chrom in ("chr2A", "chr7D") else ""})
    with args.output.open("x") as f:
        json.dump({"purpose": "map-only engineering preflight; not a genotype feasibility claim",
                   "selection": "exhaustive anchor pairs; max span cM rounded to 1e-9, then anchor count, then earliest coordinates; <=16Mb, >=20 anchors, >=2cM, each step <=2Mb and <=2cM, max step <=50% of span; chr1 excludes 17-33Mb",
                   "source_anchor_sha256": source_hashes,
                   "source_audit_sha256": hashlib.sha256((args.mapdir / "csre_audit.json").read_bytes()).hexdigest(),
                   "windows": result}, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
