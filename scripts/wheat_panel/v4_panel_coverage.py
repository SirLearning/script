#!/usr/bin/env python3
"""Build the shared v4 full-sample baseline for IBD and CP feasibility checks.

This reads sample lists and metadata tables only: no genotype files, variant
files, or protected samples are opened. It joins exact IIDs, retains all 5,704
v4 samples, records missing metadata explicitly, and writes aggregate coverage
plus a per-old-target deviation table. K10 labels stay separated by subgenome.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

SUBGENOMES = ("A", "B", "D")
PC_COLUMNS = tuple(f"PC{i}" for i in range(1, 21))
K10_Q_COLUMNS = tuple(f"Q{i}" for i in range(1, 11))

V4_DIR = Path("/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered")
META = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv")
SAMPLES32 = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/32run_v4_evolution_evidence/FastTree/samples.tsv")
INVENTORY = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/panel/inventory_v2/inventory.tsv")
ROSTER = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/projection_roster_v3/targets_audit.tsv")
K10_Q = {
    sg: Path(f"/data/home/tusr1/01projects/vmap4/22popstruct.genome/20run_v4_composites/archive/{sg}.common.admixture.k10.Q.tsv")
    for sg in SUBGENOMES
}
DEFAULT_OUT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/56run_wheat_cp_stability/coverage_v1")

FULL_COLUMNS = (
    "sample", "in_A", "in_B", "in_D", "type", "scope", "study",
    "population", "ploidy_classified", "evolution_classified", "area_coarse",
)
for _sg in SUBGENOMES:
    FULL_COLUMNS += (f"K10_{_sg}",) + tuple(f"{pc}_{_sg}" for pc in PC_COLUMNS)

OLD_COLUMNS = (
    "sample", "old_type", "old_split", "old_area", "old_study", "old_scope",
    "in_baseline", "new_type", "new_scope", "new_study", "new_area_coarse",
    "new_in_A", "new_in_B", "new_in_D", "type_match", "area_match",
    "study_match", "deviation",
)

MISSING_COLUMNS = ("kind", "sample", "source", "field", "value")
K10_COLUMNS = ("subgenome", "k10_32run", "k10_20run_argmax", "n_samples", "unique_target")
INPUT_COLUMNS = ("role", "path", "bytes", "sha256")


def _read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _require_columns(rows, required):
    if not rows:
        raise ValueError("empty table")
    missing = [col for col in required if col not in rows[0]]
    if missing:
        raise ValueError(f"missing columns: {missing}")


def _unique_by(rows, key, label):
    out = {}
    for row in rows:
        value = row.get(key, "")
        if not value:
            raise ValueError(f"empty {key} in {label}")
        if value in out:
            raise ValueError(f"duplicate {key} in {label}: {value}")
        out[value] = row
    return out


def parse_psam(lines):
    if not lines:
        raise ValueError("empty psam")
    header = lines[0].rstrip("\r\n").split("\t")
    if not header or header[0] != "#IID":
        raise ValueError("psam header does not start with #IID")
    ids = []
    for line in lines[1:]:
        fields = line.rstrip("\r\n").split("\t")
        if not fields or not fields[0]:
            raise ValueError("empty psam IID")
        ids.append(fields[0])
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate IID in psam")
    return ids


def read_psam(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return parse_psam(handle.readlines())


def validate_psams(by_chr, universe):
    expected = {f"{n}{sg}" for sg in SUBGENOMES for n in range(1, 8)}
    if set(by_chr) != expected:
        missing = sorted(expected - set(by_chr))
        extra = sorted(set(by_chr) - expected)
        raise ValueError(f"psam chromosome set mismatch; missing={missing} extra={extra}")
    edge = list(universe)
    if len(edge) != len(set(edge)):
        raise ValueError("duplicate IID in chrUn")
    if any(not value for value in edge):
        raise ValueError("empty IID in chrUn")
    members = {}
    for sg in SUBGENOMES:
        first = list(by_chr[f"1{sg}"])
        if len(first) != len(set(first)):
            raise ValueError(f"duplicate IID in {sg} psam")
        for n in range(2, 8):
            current = list(by_chr[f"{n}{sg}"])
            if len(current) != len(set(current)):
                raise ValueError(f"duplicate IID in {sg} psam")
            if current != first:
                raise ValueError(f"psam sample sets or order differ within subgenome {sg}")
        members[sg] = first
    union = set().union(*(set(members[sg]) for sg in SUBGENOMES))
    if union != set(edge):
        raise ValueError(f"chrUn and A/B/D sample ID mismatch: {len(union ^ set(edge))} differing IDs")
    return {"universe": edge, "members": members}


def validate_metadata(rows):
    _require_columns(rows, ("sample", "population", "ploidy_classified",
                            "evolution_classified", "area_coarse"))
    return _unique_by(rows, "sample", "16run metadata")


def validate_inventory(rows):
    _require_columns(rows, ("sample", "type", "scope", "area_coarse", "study"))
    return _unique_by(rows, "sample", "44run inventory")


def validate_roster(rows):
    _require_columns(rows, ("sample", "eligible_projection", "type", "split",
                            "area", "study", "scope"))
    _unique_by(rows, "sample", "51run targets_audit")
    return rows


def select_old_targets(rows):
    rows = validate_roster(rows)
    return [row for row in rows if row["eligible_projection"] == "true"]


def validate_samples32(rows):
    required = ("sample", "subgenome", "K10") + PC_COLUMNS
    _require_columns(rows, required)
    out = {}
    for row in rows:
        sample = row.get("sample", "")
        sg = row.get("subgenome", "")
        if not sample:
            raise ValueError("empty sample in 32run samples")
        if sg not in SUBGENOMES:
            raise ValueError(f"invalid subgenome in 32run samples: {sg}")
        if not row.get("K10", ""):
            raise ValueError(f"empty K10 for {sample} {sg}")
        for col in PC_COLUMNS:
            try:
                value = float(row[col])
            except (TypeError, ValueError):
                raise ValueError(f"non-numeric {col} for {sample} {sg}") from None
            if not math.isfinite(value):
                raise ValueError(f"non-finite {col} for {sample} {sg}")
        key = (sample, sg)
        if key in out:
            raise ValueError(f"duplicate sample/subgenome in 32run samples: {key}")
        out[key] = row
    return out


def read_k10_q(path):
    rows = _read_tsv(path)
    _require_columns(rows, ("sample",) + K10_Q_COLUMNS)
    labels = {}
    for row in rows:
        sample = row.get("sample", "")
        if not sample:
            raise ValueError(f"empty sample in {path}")
        if sample in labels:
            raise ValueError(f"duplicate sample in {path}: {sample}")
        values = []
        for col in K10_Q_COLUMNS:
            try:
                value = float(row[col])
            except (TypeError, ValueError):
                raise ValueError(f"non-numeric {col} for {sample}") from None
            if not math.isfinite(value):
                raise ValueError(f"non-finite {col} for {sample}") from None
            values.append(value)
        top = max(values)
        if sum(1 for value in values if value == top) != 1:
            raise ValueError(f"tied K10 Q maximum for {sample} in {path}")
        labels[sample] = f"C{values.index(top) + 1}"
    return labels


def build_baseline(universe, sg_members, meta_by_sample, inv_by_sample, samples32_by_pair):
    members = {sg: set(sg_members[sg]) for sg in SUBGENOMES}
    if len(universe) != len(set(universe)):
        raise ValueError("duplicate IID in baseline universe")
    rows = []
    for sample in sorted(universe):
        meta = meta_by_sample.get(sample, {})
        inv = inv_by_sample.get(sample, {})
        row = {
            "sample": sample,
            "in_A": "true" if sample in members["A"] else "false",
            "in_B": "true" if sample in members["B"] else "false",
            "in_D": "true" if sample in members["D"] else "false",
            "type": inv.get("type", ""),
            "scope": inv.get("scope", ""),
            "study": inv.get("study", ""),
            "population": meta.get("population", ""),
            "ploidy_classified": meta.get("ploidy_classified", ""),
            "evolution_classified": meta.get("evolution_classified", ""),
            "area_coarse": meta.get("area_coarse", ""),
        }
        for sg in SUBGENOMES:
            pair = samples32_by_pair.get((sample, sg))
            row[f"K10_{sg}"] = pair.get("K10", "") if pair else ""
            for pc in PC_COLUMNS:
                row[f"{pc}_{sg}"] = pair.get(pc, "") if pair else ""
        rows.append(row)
    if any(None in row.values() for row in rows):
        raise ValueError("baseline row contains missing column")
    return rows


def _counts(subset):
    kinds = Counter(row["type"] for row in subset)
    return {"n": len(subset), "LR": kinds.get("LR", 0), "CL": kinds.get("CL", 0),
            "Other": kinds.get("Other", 0)}


def coverage_by_sg(rows):
    specs = [
        ("A", lambda r: r["in_A"] == "true"),
        ("B", lambda r: r["in_B"] == "true"),
        ("D", lambda r: r["in_D"] == "true"),
        ("common_A_B_D", lambda r: r["in_A"] == "true" and r["in_B"] == "true" and r["in_D"] == "true"),
        ("union_A_B_D", lambda r: r["in_A"] == "true" or r["in_B"] == "true" or r["in_D"] == "true"),
    ]
    return [{"subgenome": name, **_counts([r for r in rows if check(r)])} for name, check in specs]


def coverage_by_label(rows, field):
    groups = defaultdict(list)
    for row in rows:
        groups[row[field]].append(row)
    out = []
    for label in sorted(groups):
        subset = groups[label]
        out.append({
            field: label,
            "n": len(subset),
            "in_A": sum(r["in_A"] == "true" for r in subset),
            "in_B": sum(r["in_B"] == "true" for r in subset),
            "in_D": sum(r["in_D"] == "true" for r in subset),
            "common": sum(r["in_A"] == "true" and r["in_B"] == "true" and r["in_D"] == "true"
                          for r in subset),
        })
    return out


def coverage_by_type(rows):
    return coverage_by_label(rows, "type")


def coverage_by_evolution(rows):
    return coverage_by_label(rows, "evolution_classified")


def coverage_by_area(rows):
    return coverage_by_label(rows, "area_coarse")


def coverage_by_k10(rows):
    out = []
    for sg in SUBGENOMES:
        present = [row for row in rows if row[f"in_{sg}"] == "true"]
        groups = defaultdict(list)
        for row in present:
            groups[row[f"K10_{sg}"]].append(row)
        for label in sorted(groups):
            subset = groups[label]
            kinds = Counter(row["type"] for row in subset)
            out.append({
                "subgenome": sg,
                "K10": label,
                "n": len(subset),
                "LR": kinds.get("LR", 0),
                "CL": kinds.get("CL", 0),
                "Other": kinds.get("Other", 0),
            })
    return out


def old_target_deviation(old_rows, baseline_by_sample):
    out = []
    for old in sorted(old_rows, key=lambda row: row["sample"]):
        sample = old["sample"]
        new = baseline_by_sample.get(sample)
        if new is None:
            out.append({
                "sample": sample,
                "old_type": old.get("type", ""),
                "old_split": old.get("split", ""),
                "old_area": old.get("area", ""),
                "old_study": old.get("study", ""),
                "old_scope": old.get("scope", ""),
                "in_baseline": "false",
                "new_type": "", "new_scope": "", "new_study": "", "new_area_coarse": "",
                "new_in_A": "", "new_in_B": "", "new_in_D": "",
                "type_match": "false", "area_match": "false", "study_match": "false",
                "deviation": "missing_from_baseline",
            })
            continue
        type_match = old.get("type", "") == new["type"]
        area_match = old.get("area", "") == new["area_coarse"]
        study_match = old.get("study", "") == new["study"]
        deviations = []
        if not type_match:
            deviations.append("type_mismatch")
        if not area_match:
            deviations.append("area_mismatch")
        if not study_match:
            deviations.append("study_mismatch")
        out.append({
            "sample": sample,
            "old_type": old.get("type", ""),
            "old_split": old.get("split", ""),
            "old_area": old.get("area", ""),
            "old_study": old.get("study", ""),
            "old_scope": old.get("scope", ""),
            "in_baseline": "true",
            "new_type": new["type"],
            "new_scope": new["scope"],
            "new_study": new["study"],
            "new_area_coarse": new["area_coarse"],
            "new_in_A": new["in_A"],
            "new_in_B": new["in_B"],
            "new_in_D": new["in_D"],
            "type_match": "true" if type_match else "false",
            "area_match": "true" if area_match else "false",
            "study_match": "true" if study_match else "false",
            "deviation": ";".join(deviations) if deviations else "none",
        })
    return out


def _is_missing(value):
    return value is None or value.strip() == "" or value.strip() in ("NA", "No data", "nan")


def collect_missing(universe, sg_members, meta_by_sample, inv_by_sample, samples32_by_pair,
                    old_rows, baseline_by_sample):
    members = {sg: set(sg_members[sg]) for sg in SUBGENOMES}
    source = set(universe)
    records = []
    for sample in sorted(set(meta_by_sample) - source):
        records.append({"kind": "source_row_not_in_v4", "sample": sample,
                        "source": "16run_metadata", "field": "", "value": ""})
    for sample in sorted(universe):
        meta = meta_by_sample.get(sample)
        if meta is None:
            records.append({"kind": "v4_missing_metadata", "sample": sample,
                            "source": "16run_metadata", "field": "", "value": ""})
        else:
            for field in ("population", "ploidy_classified", "evolution_classified", "area_coarse"):
                value = meta.get(field, "")
                if _is_missing(value):
                    records.append({"kind": "missing_value", "sample": sample,
                                    "source": "16run_metadata", "field": field, "value": value})
        inv = inv_by_sample.get(sample)
        if inv is None:
            records.append({"kind": "v4_missing_inventory", "sample": sample,
                            "source": "44run_inventory", "field": "", "value": ""})
        else:
            for field in ("type", "scope", "study"):
                value = inv.get(field, "")
                if _is_missing(value):
                    records.append({"kind": "missing_value", "sample": sample,
                                    "source": "44run_inventory", "field": field, "value": value})
        for sg in SUBGENOMES:
            if sample in members[sg] and (sample, sg) not in samples32_by_pair:
                records.append({"kind": "missing_k10_pc", "sample": sample,
                                "source": "32run_samples", "field": sg, "value": ""})
        if sample not in baseline_by_sample:
            records.append({"kind": "baseline_row_missing", "sample": sample,
                            "source": "baseline", "field": "", "value": ""})
    for old in old_rows:
        if old["sample"] not in baseline_by_sample:
            records.append({"kind": "old_target_missing_from_baseline", "sample": old["sample"],
                            "source": "51run_targets", "field": "", "value": ""})
    records.sort(key=lambda row: (row["kind"], row["sample"], row["field"], row["source"]))
    return records


def k10_conflict_check(samples32_by_pair, q_by_sg):
    rows = []
    summary = {}
    for sg in SUBGENOMES:
        q = q_by_sg.get(sg, {})
        pairs = defaultdict(Counter)
        missing_q = []
        for (sample, row_sg), row in samples32_by_pair.items():
            if row_sg != sg:
                continue
            if sample not in q:
                missing_q.append(sample)
                continue
            pairs[row["K10"]][q[sample]] += 1
        missing_s32 = sorted(sample for sample in q if (sample, sg) not in samples32_by_pair)
        mapping = {}
        label_conflicts = 0
        for label in sorted(pairs):
            targets = pairs[label]
            if len(targets) == 1:
                mapping[label] = next(iter(targets))
            else:
                label_conflicts += 1
            rows.append({
                "subgenome": sg,
                "k10_32run": label,
                "k10_20run_argmax": sorted(targets)[0] if len(targets) == 1 else "|".join(sorted(targets)),
                "n_samples": sum(targets.values()),
                "unique_target": "true" if len(targets) == 1 else "false",
            })
        sample_conflicts = 0
        for (sample, row_sg), row in samples32_by_pair.items():
            if row_sg != sg or sample not in q:
                continue
            label = row["K10"]
            if label not in mapping or mapping[label] != q[sample]:
                sample_conflicts += 1
        bijective = (
            label_conflicts == 0
            and len(mapping) == len(pairs)
            and len(set(mapping.values())) == len(mapping)
            and set(mapping.values()) == set(q.values())
            and not missing_q
            and not missing_s32
        )
        summary[sg] = {
            "n_q": len(q),
            "n_s32": sum(1 for (_sample, row_sg) in samples32_by_pair if row_sg == sg),
            "bijective": bijective,
            "label_conflicts": label_conflicts,
            "sample_conflicts": sample_conflicts,
            "missing_q": len(missing_q),
            "missing_s32": len(missing_s32),
        }
    return rows, summary


def sha256_bytes(payload):
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def input_rows():
    entries = []
    for sg in SUBGENOMES:
        for n in range(1, 8):
            entries.append((f"psam_chr{n}{sg}", V4_DIR / f"chr{n}{sg}.plink2.psam"))
    entries.extend([
        ("psam_chrUn", V4_DIR / "chrUn.plink2.psam"),
        ("metadata_16run", META),
        ("samples32_k10_pc", SAMPLES32),
        ("inventory_44run", INVENTORY),
        ("old_targets_51run", ROSTER),
    ])
    for sg in SUBGENOMES:
        entries.append((f"k10_q_20run_{sg}", K10_Q[sg]))
    rows = []
    for role, path in sorted(entries, key=lambda item: item[0]):
        rows.append({
            "role": role,
            "path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        })
    return rows


def summarize(rows, old_table, old_rows, missing, meta_row_count, input_count, k10_summary):
    sg_table = {row["subgenome"]: row for row in coverage_by_sg(rows)}
    types = Counter(row["type"] for row in rows)
    old_types = Counter(row["old_type"] for row in old_table)
    deviations = Counter()
    for row in old_table:
        for item in row["deviation"].split(";"):
            if item != "none":
                deviations[item] += 1
    old_split = Counter(row["old_split"] for row in old_table)
    old_scope = Counter(row["old_scope"] for row in old_table)
    old_samples = {row["sample"] for row in old_table}
    type_samples = {kind: {row["sample"] for row in rows if row["type"] == kind}
                    for kind in ("LR", "CL", "Other")}
    missing_counts = Counter(row["kind"] for row in missing)
    summary = {
        "baseline": {
            "total": len(rows),
            "A": sg_table["A"]["n"],
            "B": sg_table["B"]["n"],
            "D": sg_table["D"]["n"],
            "common_A_B_D": sg_table["common_A_B_D"]["n"],
            "union_A_B_D": sg_table["union_A_B_D"]["n"],
            "types": {kind: types.get(kind, 0) for kind in ("LR", "CL", "Other")},
        },
        "old_targets": {
            "selected": len(old_rows),
            "LR": old_types.get("LR", 0),
            "CL": old_types.get("CL", 0),
            "in_baseline": sum(row["in_baseline"] == "true" for row in old_table),
            "missing_from_baseline": deviations.get("missing_from_baseline", 0),
            "type_mismatch": deviations.get("type_mismatch", 0),
            "area_mismatch": deviations.get("area_mismatch", 0),
            "study_mismatch": deviations.get("study_mismatch", 0),
            "split": {key: old_split.get(key, 0) for key in sorted(old_split)},
            "scope": {key: old_scope.get(key, 0) for key in sorted(old_scope)},
            "new_not_old": {kind: len(type_samples[kind] - old_samples) for kind in ("LR", "CL", "Other")},
        },
        "metadata": {
            "rows": meta_row_count,
            "not_in_v4": missing_counts.get("source_row_not_in_v4", 0),
            "v4_missing": missing_counts.get("v4_missing_metadata", 0),
            "area_no_data": missing_counts.get("missing_value", 0),
        },
        "missing": dict(sorted(missing_counts.items())),
        "k10_label_check": {
            sg: {key: value for key, value in k10_summary.items()}
            for sg, k10_summary in sorted(k10_summary.items())
        },
        "inputs": {"files": input_count},
        "limits": (
            "Aggregate baseline only; no individual evaluation, no genotype read, no CP/IBD "
            "call, no protected-sample flag. K10 labels are per subgenome and are not merged. "
            "Old targets were previously exposed and are not an independent validation cohort."
        ),
    }
    return summary


def check_acceptance(summary):
    base = summary.get("baseline", {})
    old = summary.get("old_targets", {})
    checks = [
        ("baseline total", base.get("total"), 5704),
        ("baseline A", base.get("A"), 5470),
        ("baseline B", base.get("B"), 5470),
        ("baseline D", base.get("D"), 5270),
        ("common A/B/D", base.get("common_A_B_D"), 5036),
        ("union A/B/D", base.get("union_A_B_D"), 5704),
        ("LR", base.get("types", {}).get("LR"), 1964),
        ("CL", base.get("types", {}).get("CL"), 1576),
        ("old targets", old.get("selected"), 2555),
        ("old LR", old.get("LR"), 1539),
        ("old CL", old.get("CL"), 1016),
    ]
    for label, got, expected in checks:
        if got != expected:
            raise ValueError(f"acceptance mismatch for {label}: expected {expected}, got {got}")


def write_tsv_exclusive(path, columns, rows):
    if path.is_symlink() or path.exists():
        raise FileExistsError(path)
    with open(path, "x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_text_exclusive(path, text):
    if path.is_symlink() or path.exists():
        raise FileExistsError(path)
    with open(path, "x", encoding="utf-8") as handle:
        handle.write(text)


def build_readme(summary, missing_rows, k10_rows):
    base = summary["baseline"]
    old = summary["old_targets"]
    missing = summary["missing"]
    k10 = summary["k10_label_check"]
    k10_text = "; ".join(
        f"{sg}: bijective={str(k10[sg]['bijective']).lower()}, conflicts={k10[sg]['sample_conflicts']}"
        for sg in SUBGENOMES
    )
    lines = [
        "# v4 full-sample baseline (coverage_v1)",
        "",
        "Shared sample/marker basis for IBD and CP feasibility checks. This is an aggregate",
        "baseline and a metadata table, not an individual evaluation. Inputs were sample-list and",
        "metadata tables only: no genotype or variant records were opened, and no CP or IBD caller",
        "was run. No protected-sample flag is included.",
        "",
        "## Counts",
        "",
        f"- All v4 samples: {base['total']}; A {base['A']}, B {base['B']}, D {base['D']}.",
        f"- Common to A/B/D: {base['common_A_B_D']}; union of A/B/D: {base['union_A_B_D']}.",
        f"- Type: LR {base['types']['LR']}, CL {base['types']['CL']}, Other {base['types']['Other']}.",
        f"- Old 2555 projection targets: {old['selected']} = {old['LR']} LR + {old['CL']} CL.",
        f"- Old targets present in baseline: {old['in_baseline']}; missing: {old['missing_from_baseline']}; "
        f"type/area/study mismatches: {old['type_mismatch']}/{old['area_mismatch']}/{old['study_mismatch']}.",
        f"- Old target split: " + ", ".join(f"{k} {v}" for k, v in old["split"].items()) + ".",
        f"- New LR/CL not in old targets: LR {old['new_not_old']['LR']}, CL {old['new_not_old']['CL']}.",
        "",
        "## Explicit missing and checks",
        "",
        f"- 16run metadata rows: {summary['metadata']['rows']}; not in v4: {summary['metadata']['not_in_v4']}; "
        f"v4 samples missing metadata: {summary['metadata']['v4_missing']}.",
        f"- area_coarse missing-value rows (including literal 'No data'): {summary['metadata']['area_no_data']}; "
        "all retained as rows in the full list and listed in `missing_records.tsv`.",
        f"- Missing records by kind: " + ", ".join(f"{k} {v}" for k, v in missing.items()) + ".",
        f"- 20run common K10 label check (used only as a conflict check, not to redefine K10): {k10_text}.",
        "",
        "## Method",
        "",
        "- Exact IID join; all 5,704 v4 samples retained. A/B/D membership comes from the 22",
        "  `v4_filtered` psam tables (seven chromosomes per subgenome plus `chrUn`).",
        "- Canonical population labels come from the 16run metadata; type/scope/study come from",
        "  the 44run inventory; per-subgenome K10 and PC1-PC20 come from the 32run FastTree",
        "  `samples.tsv`. K10 columns stay separate (`K10_A`, `K10_B`, `K10_D`); C labels are",
        "  never merged across subgenomes. Samples absent from a subgenome get blank K10/PC cells.",
        "- Old targets are the 2555 rows with `eligible_projection=true` in the 51run roster.",
        "- `missing_records.tsv` records metadata rows absent from v4, missing values, missing",
        "  K10/PC cells, and any old target absent from the baseline. K10 label check uses the",
        "  20run common-cohort K10 Q tables; 32run labels are a per-subgenome bijective relabeling",
        "  of the Q argmax with zero sample conflicts.",
        "",
        "## Files",
        "",
        "- `v4_panel_coverage.tsv`: 5,704 rows with membership, metadata, per-sg K10 and PC1-PC20.",
        "- `coverage_by_sg.tsv`, `coverage_by_type.tsv`, `coverage_by_evolution.tsv`,",
        "  `coverage_by_area.tsv`, `coverage_by_k10.tsv`: aggregate coverage tables.",
        "- `old_target_deviation.tsv`, `old_target_summary.tsv`: old-target comparison and counts.",
        "- `k10_label_check.tsv`: 32run versus 20run K10 label mapping check.",
        "- `missing_records.tsv`: explicit missing records; `input_hashes.tsv`: SHA-256 of inputs.",
        "- `summary.json`: machine-readable counts.",
        "",
        "## Limits",
        "",
        "Old targets have prior use and are not an independent validation cohort. The 16run",
        "metadata contains literal missing labels (`No data`); these are retained, not imputed.",
        "This baseline supports sample matching and aggregate coverage only. It does not evaluate",
        "individual ancestry, IBD, CP scores, or protected samples.",
        "",
        "## Commands",
        "",
        "Tests:",
        "",
        "```bash",
        "cd /data/home/tusr1/git/script && env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \\",
        "  /data/home/tusr1/miniconda3/envs/stats/bin/python -B -m unittest \\",
        "  scripts.wheat_panel.test_v4_panel_coverage",
        "```",
        "",
        "Build (new destination only; existing output is refused):",
        "",
        "```bash",
        "env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \\",
        "  /data/home/tusr1/miniconda3/envs/stats/bin/python -B \\",
        "  /data/home/tusr1/git/script/scripts/wheat_panel/v4_panel_coverage.py \\",
        "  --out /data/home/tusr1/01projects/vmap4/22popstruct.genome/56run_wheat_cp_stability/coverage_v1",
        "```",
        "",
    ]
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(DEFAULT_OUT),
                        help="new output directory (must not already exist)")
    args = parser.parse_args(argv)

    by_chr = {}
    for sg in SUBGENOMES:
        for n in range(1, 8):
            by_chr[f"{n}{sg}"] = read_psam(V4_DIR / f"chr{n}{sg}.plink2.psam")
    universe = read_psam(V4_DIR / "chrUn.plink2.psam")
    psams = validate_psams(by_chr, universe)

    meta_rows = _read_tsv(META)
    metadata = validate_metadata(meta_rows)
    inventory_rows = _read_tsv(INVENTORY)
    inventory = validate_inventory(inventory_rows)
    samples32 = validate_samples32(_read_tsv(SAMPLES32))
    old_rows = select_old_targets(_read_tsv(ROSTER))
    q_by_sg = {sg: read_k10_q(K10_Q[sg]) for sg in SUBGENOMES}

    rows = build_baseline(psams["universe"], psams["members"], metadata, inventory, samples32)
    baseline_by = {row["sample"]: row for row in rows}
    old_table = old_target_deviation(old_rows, baseline_by)
    missing = collect_missing(psams["universe"], psams["members"], metadata, inventory,
                              samples32, old_rows, baseline_by)
    k10_rows, k10_summary = k10_conflict_check(samples32, q_by_sg)
    hashes = input_rows()

    summary = summarize(rows, old_table, old_rows, missing, len(meta_rows), len(hashes), k10_summary)
    check_acceptance(summary)

    out = Path(args.out)
    if out.is_symlink() or out.exists():
        raise FileExistsError(f"output directory already exists: {out}")
    out.mkdir(parents=False, exist_ok=False)

    write_tsv_exclusive(out / "v4_panel_coverage.tsv", FULL_COLUMNS, rows)
    write_tsv_exclusive(out / "coverage_by_sg.tsv",
                        ("subgenome", "n", "LR", "CL", "Other"), coverage_by_sg(rows))
    write_tsv_exclusive(out / "coverage_by_type.tsv",
                        ("type", "n", "in_A", "in_B", "in_D", "common"), coverage_by_type(rows))
    write_tsv_exclusive(out / "coverage_by_evolution.tsv",
                        ("evolution_classified", "n", "in_A", "in_B", "in_D", "common"),
                        coverage_by_evolution(rows))
    write_tsv_exclusive(out / "coverage_by_area.tsv",
                        ("area_coarse", "n", "in_A", "in_B", "in_D", "common"),
                        coverage_by_area(rows))
    write_tsv_exclusive(out / "coverage_by_k10.tsv",
                        ("subgenome", "K10", "n", "LR", "CL", "Other"), coverage_by_k10(rows))
    write_tsv_exclusive(out / "old_target_deviation.tsv", OLD_COLUMNS, old_table)
    old_summary = summary["old_targets"]
    old_summary_rows = [
        {"metric": "selected", "value": old_summary["selected"]},
        {"metric": "LR", "value": old_summary["LR"]},
        {"metric": "CL", "value": old_summary["CL"]},
        {"metric": "in_baseline", "value": old_summary["in_baseline"]},
        {"metric": "missing_from_baseline", "value": old_summary["missing_from_baseline"]},
        {"metric": "type_mismatch", "value": old_summary["type_mismatch"]},
        {"metric": "area_mismatch", "value": old_summary["area_mismatch"]},
        {"metric": "study_mismatch", "value": old_summary["study_mismatch"]},
    ]
    old_summary_rows.extend({"metric": f"split_{key}", "value": value}
                            for key, value in old_summary["split"].items())
    old_summary_rows.extend({"metric": f"new_{kind}_not_old", "value": value}
                            for kind, value in old_summary["new_not_old"].items())
    write_tsv_exclusive(out / "old_target_summary.tsv", ("metric", "value"), old_summary_rows)
    write_tsv_exclusive(out / "k10_label_check.tsv", K10_COLUMNS, k10_rows)
    write_tsv_exclusive(out / "missing_records.tsv", MISSING_COLUMNS, missing)
    write_tsv_exclusive(out / "input_hashes.tsv", INPUT_COLUMNS, hashes)
    write_text_exclusive(out / "summary.json", json.dumps(summary, indent=2, sort_keys=True) + "\n")
    write_text_exclusive(out / "README.md", build_readme(summary, missing, k10_rows))
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
