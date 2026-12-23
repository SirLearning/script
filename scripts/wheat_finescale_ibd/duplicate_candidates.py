#!/usr/bin/env python3
"""Compare same-germplasm independent IIDs on sampled hardcalls, not identity proof."""
import argparse
import collections
import csv
import json
import os
import stat
from pathlib import Path

import numpy as np


def compare(a, b):
    ma, mb = a == 1, b == 1
    joint = ~ma & ~mb
    return np.stack((joint.sum(axis=0), ((a != b) & joint).sum(axis=0), (ma ^ mb).sum(axis=0), (ma & mb).sum(axis=0)), axis=1)


def validate_metadata(rows, keep_lines):
    labels = {r["sample"]: r["type"] for r in rows}
    if len(labels) != len(rows):
        raise ValueError("Duplicate metadata ID")
    if not keep_lines or keep_lines[0] != "#IID" or len(keep_lines) != 3541:
        raise ValueError("Invalid common LR/CL header or count")
    keep = set(keep_lines[1:])
    if len(keep) != 3540 or any(labels.get(i) not in ("LR", "CL") for i in keep):
        raise ValueError("Invalid or unmatched LR/CL IDs")
    return keep, labels


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("metadata", type=Path)
    p.add_argument("--output-tag", default="genomeqc_duplicate_all")
    args = p.parse_args()
    output = args.run / (args.output_tag + ".tsv")
    complete = args.run / (args.output_tag + ".complete")
    if any(x.exists() or x.is_symlink() for x in (output, complete)):
        raise FileExistsError("Output exists")
    manifest = json.loads((args.run / "genomeqc_manifest.json").read_text())
    if len(manifest) != 21 or {r["chromosome"] for r in manifest} != {f"chr{i}{sg}" for i in range(1, 8) for sg in "ABD"}:
        raise ValueError("Invalid chromosome inventory")
    with args.metadata.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    keep, labels = validate_metadata(rows, (args.run / "common_LR_CL.keep").read_text().splitlines())
    groups = collections.defaultdict(list)
    for r in rows:
        if r["sample"] in keep and r["germplasm_id"]:
            groups[r["germplasm_id"]].append(r["sample"])
    pairs = sorted((key, a, b) for key, ids in groups.items() for i, a in enumerate(sorted(set(ids))) for b in sorted(set(ids))[i + 1:])
    totals = {sg: np.zeros((len(pairs), 4), dtype=np.int64) for sg in "ABD"}
    for rec in manifest:
        source = Path(rec["prefix"])
        if source != Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/33run_v4_k10_diversity") / (rec["chromosome"] + ".random"):
            raise ValueError("Unexpected input prefix")
        bed, fam = Path(str(source) + ".bed"), Path(str(source) + ".fam")
        for path in (bed, fam):
            if not stat.S_ISREG(os.lstat(path).st_mode):
                raise ValueError(f"Not regular: {path}")
        ids = [line.split()[1] for line in fam.read_text().splitlines()]
        n, markers = len(ids), rec["markers"]
        if n != rec["samples"] or bed.stat().st_size != 3 + ((n + 3) // 4) * markers:
            raise ValueError("BED/FAM mismatch")
        with bed.open("rb") as f:
            if f.read(3) != b"\x6c\x1b\x01":
                raise ValueError("Invalid BED magic")
        index = {iid: i for i, iid in enumerate(ids)}
        if len(index) != n or any(a not in index or b not in index for _, a, b in pairs):
            raise ValueError("Candidate IID not uniquely present")
        ia = np.asarray([index[a] for _, a, _ in pairs])
        ib = np.asarray([index[b] for _, _, b in pairs])
        data = np.memmap(bed, dtype=np.uint8, mode="r", offset=3, shape=(markers, (n + 3) // 4))
        for start in range(0, markers, 2048):
            chunk = data[start:start + 2048]
            a = (chunk[:, ia // 4] >> (2 * (ia % 4))) & 3
            b = (chunk[:, ib // 4] >> (2 * (ib % 4))) & 3
            totals[rec["chromosome"][-1]] += compare(a, b)
        del data
    with output.open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["germplasm_id", "IID1", "IID2", "type1", "type2", "subgenome", "joint_called", "discordant", "one_missing", "both_missing", "discordance_fraction"])
        for i, pair in enumerate(pairs):
            for sg in "ABD":
                joint, mismatch, one_missing, both_missing = (int(v) for v in totals[sg][i])
                w.writerow([*pair, labels[pair[1]], labels[pair[2]], sg, joint, mismatch, one_missing, both_missing, mismatch / joint if joint else "NA"])
    with complete.open("x") as f:
        f.write(f"{len(pairs)} independent-IID candidate pairs; 21 sampled chromosomes\n")


if __name__ == "__main__":
    main()
