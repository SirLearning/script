#!/usr/bin/env python3
"""Exploratory near-copy screen and component-preserving sample partitions."""
import argparse
import collections
import csv
import hashlib
import json
import stat
from pathlib import Path

import numpy as np

from inventory import sha256, table

SGS = "ABD"
MAX_MARKERS = 10000
MIN_JOINT = 1000
MIN_JOINT_FRACTION = 0.5
THRESHOLDS = (0.01, 0.025, 0.05)
SEEDS = (20261219, 20261220, 20261221)


class Components:
    def __init__(self, ids):
        self.parent = {x: x for x in ids}

    def root(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y):
        a, b = self.root(x), self.root(y)
        if a != b:
            self.parent[max(a, b)] = min(a, b)


def markers(prefix, prune, ids):
    paths = [Path(str(prefix) + ext) for ext in (".bed", ".bim", ".fam")]
    for path in [*paths, prune]:
        if not stat.S_ISREG(path.stat().st_mode):
            raise ValueError(f"Not a regular file: {path}")
    fam = [line.split()[1] for line in paths[2].read_text().splitlines()]
    if len(fam) != len(set(fam)) or any(i not in fam for i in ids):
        raise ValueError(f"Missing or duplicate sample in {paths[2]}")
    idx = np.array([fam.index(i) for i in ids])
    bim = [line.split()[1] for line in paths[1].read_text().splitlines()]
    if len(bim) != len(set(bim)):
        raise ValueError(f"Duplicate marker ID: {paths[1]}")
    keep = set(prune.read_text().splitlines())
    which = np.array([i for i, name in enumerate(bim) if name in keep], dtype=int)
    if len(which) != len(keep):
        raise ValueError(f"Prune markers absent from {paths[1]}")
    width = (len(fam) + 3) // 4
    if paths[0].stat().st_size != 3 + width * len(bim):
        raise ValueError("Unexpected BED length")
    with paths[0].open("rb") as f:
        if f.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Invalid SNP-major BED header")
    bed = np.memmap(paths[0], mode="r", dtype=np.uint8, offset=3, shape=(len(bim), width))
    # Result is samples by selected markers, preserving PLINK two-bit codes.
    values = ((bed[which[:, None], idx[None, :] // 4] >> (2 * (idx[None, :] % 4))) & 3).T
    return values, len(which)


def partition(root, seed):
    value = int.from_bytes(hashlib.sha256(f"{seed}:{root}".encode()).digest()[:8], "big") / 2**64
    return "train" if value < .7 else "tune" if value < .85 else "holdout"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("source", type=Path)
    p.add_argument("pruned", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    names = ("collisions.tsv", "splits.tsv", "coverage.tsv", "summary.json", "complete")
    paths = [a.output / n for n in names]
    if any(x.exists() or x.is_symlink() for x in paths):
        raise FileExistsError("Use a fresh output directory")
    rows = table(a.inventory)
    primary = [r for r in rows if r["scope"] == "primary_LR_CL"]
    ids = sorted(r["sample"] for r in primary)
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate primary IID")
    by_id = {r["sample"]: r for r in rows}
    all_accessions = collections.defaultdict(list)
    for r in rows:
        if r["germplasm_id"].strip():
            all_accessions[r["germplasm_id"].strip()].append(r["sample"])
    n = len(ids)
    joints, mismatches, counts, hashes = [], [], {}, {str(a.inventory.resolve()): sha256(a.inventory)}
    for sg in SGS:
        blocks = []
        for chrom in range(1, 8):
            label = f"chr{chrom}{sg}"
            prefix = a.source / (label + ".random")
            prune = a.pruned / (label + ".prune.in")
            block, count = markers(prefix, prune, ids)
            blocks.append(block)
            hashes[str(prune.resolve())] = sha256(prune)
            for ext in (".bed", ".bim", ".fam"):
                path = Path(str(prefix) + ext)
                hashes[str(path.resolve())] = sha256(path)
        genotypes = np.concatenate(blocks, axis=1)
        if genotypes.shape[1] > MAX_MARKERS:
            # Deterministic evenly spaced thinning after LD pruning.
            genotypes = genotypes[:, np.linspace(0, genotypes.shape[1] - 1, MAX_MARKERS, dtype=int)]
        counts[sg] = int(genotypes.shape[1])
        if counts[sg] < MIN_JOINT:
            raise ValueError(f"Insufficient markers on {sg}")
        called = (genotypes != 1).astype(np.float32)
        joint = called @ called.T
        matches = np.zeros_like(joint)
        for code in (0, 2, 3):
            indicator = (genotypes == code).astype(np.float32)
            matches += indicator @ indicator.T
        joints.append(joint.astype(np.int32))
        mismatches.append(np.rint(joint - matches).astype(np.int32))
    component_sets = {threshold: Components(ids) for threshold in THRESHOLDS}
    accession = collections.defaultdict(list)
    for r in primary:
        if r["germplasm_id"].strip():
            accession[r["germplasm_id"].strip()].append(r["sample"])
    for group in accession.values():
        for iid in group[1:]:
            for comp in component_sets.values():
                comp.union(group[0], iid)
    low = 0
    low_by_sample = np.zeros(n, dtype=np.int32)
    edges = {t: 0 for t in THRESHOLDS}
    with paths[0].open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["IID1", "IID2", "A_joint", "A_discordant", "B_joint", "B_discordant", "D_joint", "D_discordant", "pooled_discordance", "same_accession", "cross_type"])
        for i in range(n):
            js = np.stack([m[i, i + 1:] for m in joints])
            ds = np.stack([m[i, i + 1:] for m in mismatches])
            valid = np.all(js >= np.array([max(MIN_JOINT, int(np.ceil(MIN_JOINT_FRACTION * counts[sg]))) for sg in SGS])[:, None], axis=0)
            low += int((~valid).sum())
            low_by_sample[i] += int((~valid).sum())
            low_by_sample[i + 1:] += (~valid).astype(np.int32)
            rates = np.divide(ds.sum(axis=0), js.sum(axis=0), out=np.full(js.shape[1], np.inf), where=js.sum(axis=0) > 0)
            for k in np.flatnonzero(valid & (rates <= THRESHOLDS[-1])):
                j = i + 1 + int(k)
                x, y = ids[i], ids[j]
                for t, comp in component_sets.items():
                    if rates[k] <= t:
                        comp.union(x, y)
                        edges[t] += 1
                rx, ry = by_id[x], by_id[y]
                writer.writerow([x, y, int(js[0, k]), int(ds[0, k]), int(js[1, k]), int(ds[1, k]), int(js[2, k]), int(ds[2, k]), float(rates[k]), bool(rx["germplasm_id"] and rx["germplasm_id"] == ry["germplasm_id"]), rx["type"] != ry["type"]])
    # An alternative representative is the lexicographically last eligible
    # sample per accession; membership remains unchanged by this sensitivity.
    alt_groups = collections.defaultdict(list)
    for r in primary:
        if r["qc_eligible"] == "true":
            key = ("accession", r["germplasm_id"].strip()) if r["germplasm_id"].strip() else ("sample", r["sample"])
            alt_groups[key].append(r["sample"])
    alt_reps = {max(g) for g in alt_groups.values()}
    representative = np.array([by_id[i]["representative"] == "true" for i in ids])
    alternate = np.array([i in alt_reps for i in ids])
    across_unassessed = []
    joint_floors = [max(MIN_JOINT, int(np.ceil(MIN_JOINT_FRACTION * counts[sg]))) for sg in SGS]
    for threshold, comp in component_sets.items():
        for seed in SEEDS:
            split_labels = np.array([partition(comp.root(i), seed) for i in ids])
            total = {"primary": 0, "alternate": 0}
            for i in range(n):
                valid = np.ones(n - i - 1, dtype=bool)
                for mat, floor in zip(joints, joint_floors):
                    valid &= mat[i, i + 1:] >= floor
                cross = (~valid) & (split_labels[i + 1:] != split_labels[i])
                if representative[i]:
                    total["primary"] += int((cross & representative[i + 1:]).sum())
                if alternate[i]:
                    total["alternate"] += int((cross & alternate[i + 1:]).sum())
            across_unassessed.append({"threshold": threshold, "seed": seed, **total})
    coverage = collections.Counter()
    with paths[1].open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["threshold", "seed", "sample", "type", "representative", "alternate_representative", "unassessed_pairs", "component", "split", "alternate_split"])
        for t, comp in component_sets.items():
            for seed in SEEDS:
                for index, iid in enumerate(ids):
                    r = by_id[iid]
                    root = comp.root(iid)
                    split = partition(root, seed) if r["representative"] == "true" else "excluded"
                    alt_split = partition(root, seed) if iid in alt_reps else "excluded"
                    writer.writerow([t, seed, iid, r["type"], r["representative"], str(iid in alt_reps).lower(), int(low_by_sample[index]), root, split, alt_split])
                    for label in ("all_primary", "qc_eligible" if r["qc_eligible"] == "true" else "qc_excluded", split, "alternate_" + alt_split):
                        for field in ("type", "study", "country", "area_coarse", "A", "B", "D"):
                            coverage[t, seed, label, field, r[field] or "UNKNOWN"] += 1
    with paths[2].open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["threshold", "seed", "split", "field", "value", "n"])
        writer.writerows([*k, v] for k, v in sorted(coverage.items()))
    groups = [g for g in all_accessions.values() if len(g) > 1]
    conflicts = {field: sum(len({by_id[i][field] for i in g if by_id[i][field]}) > 1 for g in groups) for field in ("type", "study", "country", "area_coarse", "A", "B", "D")}
    component_stats = {}
    for t, comp in component_sets.items():
        sizes = collections.Counter(comp.root(i) for i in ids)
        component_stats[t] = {"count": len(sizes), "largest_all_primary": max(sizes.values())}
    primary_counts = collections.Counter((r["type"], r["qc_eligible"], r["representative"]) for r in primary)
    summary = {"samples": n, "markers_per_subgenome": counts, "all_pairs": n * (n - 1) // 2, "pairs_below_joint_floor": low, "samples_with_unassessed_pairs": int((low_by_sample > 0).sum()), "unassessed_across_split_representative_pairs": across_unassessed, "minimum_joint": MIN_JOINT, "minimum_joint_fraction_per_subgenome": MIN_JOINT_FRACTION, "candidate_edges": edges, "component_stats": component_stats, "shared_accession_groups_all_metadata": len(groups), "accession_metadata_conflicts_all_metadata": conflicts, "primary_counts_by_type_qc_representative": [{"type": k[0], "qc_eligible": k[1], "representative": k[2], "n": v} for k, v in sorted(primary_counts.items())], "alternative_representatives_changed": sum(r["representative"] == "true" and r["sample"] not in alt_reps for r in primary), "input_sha256": hashes, "limitations": "Exploratory discordance screen, not kinship or proof of independence; 21 prior random variant samples were LD-pruned using all source samples. Pairs below callability floor are not assessed, so relationship leakage remains possible. Same accession and discordance edges form connected components; split hashes do not use geography, K10 or study. Different component does not imply unrelated. Supplementary samples contribute to accession metadata conflict counts but are not partitioned."}
    summary["output_sha256"] = {p.name: sha256(p) for p in paths[:3]}
    with paths[3].open("x") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")
    with paths[4].open("x") as f:
        f.write("complete\n")


if __name__ == "__main__":
    main()
