#!/usr/bin/env python3
"""Record short fixed-bp and approximately 4 cM anchor-bounded truth intervals."""
import argparse
import json
from pathlib import Path
from map_qc import interval


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mapdir", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    results = []
    for sg in "ABD":
        points = []
        for line in (args.mapdir / f"chr1{sg}_33Mb.map").read_text().splitlines():
            row = line.split()
            if len(row) != 4 or row[0] != "chr1" + sg:
                raise ValueError("Invalid map slice")
            points.append((int(row[3]), float(row[2])))
        _, short_start, short_end = interval(points, 24000000, 24999999)
        anchors = [(bp, cm) for bp, cm in points if 17000000 <= bp <= 33000000]
        candidates = [(abs((b[1] - a[1]) - 4), abs((a[0] + b[0]) / 2 - 25000000), a, b)
                      for i, a in enumerate(anchors) for b in anchors[i + 1:] if b[0] > a[0]]
        _, _, a, b = min(candidates)
        results.append({"chromosome": "chr1" + sg,
                        "short": {"start_bp_inclusive": 24000000, "end_bp_exclusive": 25000000,
                                  "start_cm": short_start, "end_cm": short_end, "span_cm": short_end - short_start},
                        "long": {"start_bp_inclusive": a[0], "end_bp_exclusive": b[0] + 1,
                                 "start_cm": a[1], "last_included_anchor_cm": b[1], "span_cm": b[1] - a[1],
                                 "selection": "anchor pair closest to 4 cM, midpoint breaks ties"}})
    with args.output.open("x") as f:
        json.dump(results, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
