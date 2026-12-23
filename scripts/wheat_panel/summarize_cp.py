#!/usr/bin/env python3
"""Check CP self-copy and summarize within-panel copy-count proportions."""
import argparse
import collections
import csv
import math
from pathlib import Path
from inventory import sha256, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("work", type=Path)
a = p.parse_args()
meta = {r["sample"]: r["type"] for r in table(a.work / "train32.tsv")}
if len(meta) != 32:
    raise ValueError("Expected 32 unique training IDs")
output = a.work / "copy_summary_v2.tsv"
summary = []
for sg in "ABD":
    for mode in ("linked", "unlinked"):
        path = a.work / f"all_chr1{sg}_{mode}.chunkcounts.out"
        with path.open() as f:
            header = f.readline().split()
            donors = header[1:]
            if header[0] != "Recipient" or len(donors) != 32 or set(donors) != set(meta):
                raise ValueError("Unexpected donor matrix header")
            grouped = collections.defaultdict(list)
            seen = set()
            for line in f:
                cols = line.split()
                if len(cols) != 33 or cols[0] not in meta or cols[0] in seen:
                    raise ValueError("Invalid recipient row")
                recipient, values = cols[0], [float(v) for v in cols[1:]]
                seen.add(recipient)
                if any(not math.isfinite(v) or v < 0 for v in values) or values[donors.index(recipient)] != 0 or sum(values) <= 0:
                    raise ValueError("Invalid counts, zero total, or nonzero self-copy")
                for kind in ("LR", "CL"):
                    fraction = sum(v for donor, v in zip(donors, values) if meta[donor] == kind) / sum(values)
                    donor_counts = {k: sum(meta[d] == k and d != recipient for d in donors) for k in ("LR", "CL")}
                    per_donor = {k: sum(v for d, v in zip(donors, values) if meta[d] == k) / donor_counts[k] for k in ("LR", "CL")}
                    normalized = per_donor[kind] / sum(per_donor.values())
                    grouped[meta[recipient], kind].append((fraction, donor_counts[kind] / 31, normalized))
            if seen != set(meta):
                raise ValueError("Incomplete recipients")
            for (recipient_type, donor_type), values in sorted(grouped.items()):
                summary.append([sg, mode, recipient_type, donor_type, len(values), *(sum(v[i] for v in values) / len(values) for i in range(3)), sha256(path)])
with output.open("x", newline="") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(["subgenome", "mode", "recipient_type", "donor_type", "n_recipients", "mean_within_panel_copy_fraction", "equal_per_donor_reference", "mean_donor_normalized_fraction", "matrix_sha256"])
    writer.writerows(summary)
print("verified 6 complete 32x32 matrices; all diagonal counts zero")
