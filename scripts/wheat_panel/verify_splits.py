#!/usr/bin/env python3
"""Check collision edges and accession groups do not cross a reported split."""
import argparse
import collections
import json
from pathlib import Path

from inventory import sha256, table
from relationships import SEEDS, THRESHOLDS, partition


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("results", type=Path)
    a = p.parse_args()
    inventory = table(a.inventory)
    with (a.results / "summary.json").open() as f:
        summary = json.load(f)
    for name in ("collisions.tsv", "splits.tsv", "coverage.tsv"):
        if sha256(a.results / name) != summary["output_sha256"][name]:
            raise ValueError(f"Output hash mismatch: {name}")
    if sha256(a.inventory) not in summary["input_sha256"].values():
        raise ValueError("Inventory hash mismatch")
    rows = table(a.results / "splits.tsv")
    edges = table(a.results / "collisions.tsv")
    primary = {r["sample"]: r for r in inventory if r["scope"] == "primary_LR_CL"}
    variants = collections.defaultdict(dict)
    for r in rows:
        key = (r["threshold"], r["seed"])
        if r["sample"] in variants[key] or r["sample"] not in primary:
            raise ValueError("Duplicate or unknown split sample")
        variants[key][r["sample"]] = r
    for (threshold, seed), samples in variants.items():
        if set(samples) != set(primary):
            raise ValueError("Incomplete primary split inventory")
        roots = collections.defaultdict(set)
        alt_roots = collections.defaultdict(set)
        accessions = collections.defaultdict(set)
        for iid, row in samples.items():
            roots[row["component"]].add(row["split"] if row["split"] != "excluded" else "")
            alt_roots[row["component"]].add(row["alternate_split"] if row["alternate_split"] != "excluded" else "")
            expected = partition(row["component"], int(seed))
            if row["split"] != (expected if row["representative"] == "true" else "excluded"):
                raise ValueError("Incorrect primary assignment")
            if row["alternate_split"] != (expected if row["alternate_representative"] == "true" else "excluded"):
                raise ValueError("Incorrect alternate assignment")
            if primary[iid]["germplasm_id"]:
                accessions[primary[iid]["germplasm_id"]].add(row["component"])
        if any(len(v - {""}) > 1 for v in roots.values()) or any(len(v - {""}) > 1 for v in alt_roots.values()) or any(len(v) > 1 for v in accessions.values()):
            raise ValueError(f"Component or accession crosses partitions: {threshold}/{seed}")
        for edge in edges:
            if float(edge["pooled_discordance"]) <= float(threshold):
                if samples[edge["IID1"]]["component"] != samples[edge["IID2"]]["component"]:
                    raise ValueError(f"Edge crosses components: {threshold}/{seed}")
    if set(variants) != {(str(t), str(s)) for t in THRESHOLDS for s in SEEDS}:
        raise ValueError("Expected exact threshold and seed combinations")
    print(f"verified {len(variants)} partitions, {len(primary)} primary samples, {len(edges)} candidate edges")


if __name__ == "__main__":
    main()
