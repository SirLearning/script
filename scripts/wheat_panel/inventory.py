#!/usr/bin/env python3
"""Build a provisional, auditable sample inventory from existing sampled QC.

This stage does not infer kinship, choose validation splits, or establish that
different accessions are independent. QC denominators count sampled variants.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import stat
from pathlib import Path

SUBGENOMES = "ABD"
MIN_SAMPLED_SITES = 10000
MAX_MISSING = 0.20
MAX_HET = 0.05


def regular(path):
    if not stat.S_ISREG(path.stat().st_mode):
        raise ValueError(f"Input is not a regular file: {path}")


def table(path):
    regular(path)
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build(meta, qc):
    ids = [r["sample"] for r in meta]
    if not all(ids) or len(ids) != len(set(ids)):
        raise ValueError("Empty or duplicate metadata sample ID")
    known = set(ids)
    calls = {}
    for r in qc:
        key = (r["IID"], r["subgenome"])
        if key in calls or key[0] not in known or key[1] not in tuple(SUBGENOMES):
            raise ValueError(f"Duplicate or invalid QC key: {key}")
        total, called, missing, het = (int(r[k]) for k in ("total", "called", "missing", "het"))
        if min(total, called, missing, het) < 0 or called + missing != total or het > called:
            raise ValueError(f"Invalid QC counts: {key}")
        calls[key] = (total, called, missing, het)

    rows = []
    accessions = collections.defaultdict(list)
    for m in meta:
        sample, kind, accession = m["sample"], m["type"], m["germplasm_id"].strip()
        row = {k: m.get(k, "") for k in ("sample", "germplasm_id", "germplasm_name", "type", "study", "country", "area_coarse", "A", "B", "D")}
        row["scope"] = "primary_LR_CL" if kind in ("LR", "CL") else "supplementary"
        reasons = []
        if kind not in ("LR", "CL"):
            reasons.append("supplementary_type")
        missing_rates, het_rates = [], []
        for sg in SUBGENOMES:
            counts = calls.get((sample, sg))
            row[f"{sg}_qc_present"] = str(counts is not None).lower()
            if counts is None:
                reasons.append(f"{sg}_no_qc")
                for field in ("total", "called", "missing", "het", "missing_fraction", "het_among_called"):
                    row[f"{sg}_{field}"] = ""
                continue
            total, called, missing, het = counts
            for field, value in zip(("total", "called", "missing", "het"), counts):
                row[f"{sg}_{field}"] = value
            miss = missing / total if total else math.nan
            heter = het / called if called else math.nan
            row[f"{sg}_missing_fraction"] = miss if math.isfinite(miss) else ""
            row[f"{sg}_het_among_called"] = heter if math.isfinite(heter) else ""
            if total < MIN_SAMPLED_SITES or called < MIN_SAMPLED_SITES:
                reasons.append(f"{sg}_low_denominator")
            if not math.isfinite(miss) or miss > MAX_MISSING:
                reasons.append(f"{sg}_missing_gt_0.20_or_undefined")
            if not math.isfinite(heter) or heter > MAX_HET:
                reasons.append(f"{sg}_het_gt_0.05_or_undefined")
            missing_rates.append(miss)
            het_rates.append(heter)
        row["accession_missing"] = str(not accession).lower()
        row["qc_eligible"] = str(not reasons).lower()
        row["reasons"] = ";".join(reasons)
        row["representative"] = "false"
        row["representative_id"] = ""
        row["relationship_status"] = "not_screened"
        row["split"] = "not_assigned"
        rows.append(row)
        if not reasons:
            # Empty accession IDs never collapse distinct samples together.
            key = ("accession", accession) if accession else ("sample", sample)
            accessions[key].append((max(missing_rates), sum(missing_rates), max(het_rates), sample, row))
    for candidates in accessions.values():
        candidates.sort(key=lambda x: x[:4])
        selected = candidates[0][3]
        for _, _, _, sample, row in candidates:
            row["representative_id"] = selected
            row["representative"] = str(sample == selected).lower()
            if sample != selected:
                row["reasons"] = "nonrepresentative_same_accession"
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("qc", type=Path)
    p.add_argument("output_dir", type=Path, help="Existing directory; outputs must not exist")
    args = p.parse_args()
    outputs = [args.output_dir / n for n in ("inventory.tsv", "inventory_summary.json", "inventory.complete")]
    if any(p.exists() or p.is_symlink() for p in outputs):
        raise FileExistsError("Inventory outputs already exist; use a fresh directory")
    rows = build(table(args.metadata), table(args.qc))
    if not rows:
        raise ValueError("Empty inventory")
    counts = collections.Counter((r["scope"], r["qc_eligible"], r["representative"]) for r in rows)
    summary = {
        "input_sha256": {str(p.resolve()): sha256(p) for p in (args.metadata, args.qc)},
        "samples": len(rows),
        "counts": [{"scope": k[0], "qc_eligible": k[1], "representative": k[2], "n": n} for k, n in sorted(counts.items())],
        "thresholds": {"minimum_total_and_called_per_subgenome": MIN_SAMPLED_SITES, "maximum_missing_fraction": MAX_MISSING, "maximum_het_among_called": MAX_HET},
        "ranking": ["maximum_subgenome_missing_fraction", "sum_subgenome_missing_fraction", "maximum_subgenome_het_fraction", "sample_id"],
        "limitations": "Provisional QC and representative selection on sampled variants; no cross-accession relationship screening or validation splits. Missing accession IDs remain separate. No independence or ancestry claim.",
    }
    with outputs[0].open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary["inventory_sha256"] = sha256(outputs[0])
    with outputs[1].open("x") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")
    with outputs[2].open("x") as f:
        f.write("complete\n")


if __name__ == "__main__":
    main()
