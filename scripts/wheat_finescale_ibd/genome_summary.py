#!/usr/bin/env python3
"""Validate and summarize the 21 sampled-panel PLINK reports."""
import argparse
import collections
import csv
import json
import os
import re
import stat
from pathlib import Path

import numpy as np


def read_table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("metadata", type=Path)
    p.add_argument("--output-tag", default="genomeqc_")
    args = p.parse_args()
    outputs = [args.run / (args.output_tag + n) for n in ("samples_sg.tsv", "chromosomes.tsv", "duplicate_candidates.tsv", "complete.json")]
    if any(x.exists() or x.is_symlink() for x in outputs):
        raise FileExistsError("Choose a fresh run or prefix; outputs already exist")
    manifest = json.loads((args.run / "genomeqc_manifest.json").read_text())
    rows = read_table(args.metadata)
    meta = {r["sample"]: r for r in rows}
    expected_chroms = {f"chr{i}{sg}" for i in range(1, 8) for sg in "ABD"}
    if len(meta) != len(rows) or len(manifest) != 21 or {r["chromosome"] for r in manifest} != expected_chroms:
        raise ValueError("Duplicate metadata IDs or incomplete manifest")
    keep_lines = (args.run / "common_LR_CL.keep").read_text().splitlines()
    keep = set(keep_lines[1:])
    if keep_lines[0] != "#IID" or len(keep_lines) != 3541 or len(keep) != 3540 or any(i not in meta or meta[i]["type"] not in ("LR", "CL") for i in keep):
        raise ValueError("Invalid common LR/CL keep list")
    groups = collections.defaultdict(list)
    for r in rows:
        if r["sample"] in keep and r["germplasm_id"]:
            groups[r["germplasm_id"]].append(r["sample"])
    candidates = sorted((key, a, b) for key, ids in groups.items() for i, a in enumerate(sorted(ids)) for b in sorted(ids)[i + 1:])
    chosen = candidates[:5]
    pair_counts = {pair: [0, 0] for pair in chosen}
    sums = collections.defaultdict(lambda: [0, 0, 0])
    chrom_rows = []
    for record in manifest:
        chrom, n, markers = record["chromosome"], record["samples"], record["markers"]
        source = Path(record["prefix"])
        expected_source = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/33run_v4_k10_diversity") / f"{chrom}.random"
        if source != expected_source:
            raise ValueError(f"Unexpected source: {chrom}")
        for suffix in (".bed", ".fam", ".bim"):
            if not stat.S_ISREG(os.lstat(str(source) + suffix).st_mode):
                raise ValueError(f"Non-regular input: {chrom}{suffix}")
        fam = [line.split()[:2] for line in Path(str(source) + ".fam").read_text().splitlines()]
        if len(fam) != n or len({x[1] for x in fam}) != n or not keep.issubset({x[1] for x in fam}):
            raise ValueError(f"Common samples missing or duplicate: {chrom}")
        out = args.run / f"genomeqc_{chrom}"
        log = Path(str(out) + ".log").read_text()
        options = {line.strip() for line in log.splitlines() if line.startswith("  --")}
        if not re.search(r"^End time: .+", log, re.M) or not {"--sample-counts cols=fid,hom,het,missing", "--missing", f"--bfile {source}", f"--out {out}"}.issubset(options):
            raise ValueError(f"Missing completion/options: {chrom}")
        scount = read_table(Path(str(out) + ".scount"))
        smiss = read_table(Path(str(out) + ".smiss"))
        vmiss = read_table(Path(str(out) + ".vmiss"))
        if len(scount) != n or len(smiss) != n or len(vmiss) != markers:
            raise ValueError(f"Report row count mismatch: {chrom}")
        by_class = collections.defaultdict(list)
        for i, (s, m) in enumerate(zip(scount, smiss)):
            if [s["#FID"], s["IID"]] != fam[i] or [m["#FID"], m["IID"]] != fam[i] or s["IID"] not in meta:
                raise ValueError(f"Sample join mismatch: {chrom}")
            hom, het, missing = (int(s[k]) for k in ("HOM_CT", "HET_CT", "MISSING_CT"))
            if hom + het + missing != markers or int(m["MISSING_CT"]) != missing or int(m["OBS_CT"]) != markers:
                raise ValueError(f"Sample denominator mismatch: {chrom}, {s['IID']}")
            group = meta[s["IID"]]["type"]
            by_class[group].append((hom, het, missing))
            total = sums[(s["IID"], chrom[-1], group)]
            for j, value in enumerate((hom, het, missing)):
                total[j] += value
        with Path(str(source) + ".bim").open() as bim:
            if any(v["#CHROM"] != chrom or v["ID"] != line.split()[1] for v, line in zip(vmiss, bim)):
                raise ValueError(f"Site identity/order mismatch: {chrom}")
        if any(int(v["OBS_CT"]) != n for v in vmiss) or sum(int(v["MISSING_CT"]) for v in vmiss) != sum(int(s["MISSING_CT"]) for s in scount):
            raise ValueError(f"Site denominator mismatch: {chrom}")
        for group, values in by_class.items():
            hom, het, missing = np.asarray(values, dtype=np.int64).sum(axis=0)
            span = record["last_bp"] - record["first_bp"] + 1
            chrom_rows.append([chrom, group, len(values), markers, record["first_bp"], record["last_bp"], record["max_gap_bp"], markers * 1e6 / span, record["duplicate_coordinate_records"], record["non_acgt_allele_records"], int(hom), int(het), int(missing), missing / (hom + het + missing), het / (hom + het) if hom + het else "NA"])
        index = {row[1]: i for i, row in enumerate(fam)}
        data = np.memmap(str(source) + ".bed", dtype=np.uint8, mode="r", offset=3, shape=(markers, (n + 3) // 4))
        for key, a, b in chosen:
            if a not in index or b not in index:
                raise ValueError("Candidate IID missing")
            ai, bi = index[a], index[b]
            ga = (data[:, ai // 4] >> (2 * (ai % 4))) & 3
            gb = (data[:, bi // 4] >> (2 * (bi % 4))) & 3
            joint = (ga != 1) & (gb != 1)
            pair_counts[(key, a, b)][0] += int(joint.sum())
            pair_counts[(key, a, b)][1] += int(((ga != gb) & joint).sum())
        del data
    with outputs[0].open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["IID", "subgenome", "type", "hom", "het", "missing", "called", "total", "missing_fraction", "het_among_called", "flag_missing_gt_0.2", "flag_het_gt_0.05"])
        for (iid, sg, group), (hom, het, missing) in sorted(sums.items()):
            called, total = hom + het, hom + het + missing
            mf, hf = missing / total if total else None, het / called if called else None
            w.writerow([iid, sg, group, hom, het, missing, called, total, mf if mf is not None else "NA", hf if hf is not None else "NA", mf > .2 if mf is not None else "NA", hf > .05 if hf is not None else "NA"])
    with outputs[1].open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["chromosome", "type", "samples", "markers", "first_sampled_bp", "last_sampled_bp", "max_internal_sample_gap_bp", "markers_per_observed_span_mb", "duplicate_coordinate_records", "non_acgt_allele_records", "hom", "het", "missing", "missing_fraction", "het_among_called"])
        w.writerows(chrom_rows)
    with outputs[2].open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["germplasm_id", "IID1", "IID2", "joint_called", "discordant", "discordance_fraction"])
        for key, counts in pair_counts.items():
            w.writerow([*key, *counts, counts[1] / counts[0] if counts[0] else "NA"])
    with outputs[3].open("x") as f:
        json.dump({"chromosomes": 21, "candidate_pairs_available": len(candidates), "candidate_pairs_checked": len(chosen), "status": "complete", "flags": "descriptive only; no automatic exclusion", "sampled_variant_only": True}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
