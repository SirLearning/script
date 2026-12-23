#!/usr/bin/env python3
"""Build the R85D projection inclusion-bias table (aggregate only)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

SUBGENOMES = ("A", "B", "D")
TYPES = ("LR", "CL", "LR+CL", "Other")
K10_LABELS = tuple(f"C{i}" for i in range(1, 11))
AREA_ALL = "All"

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
BASELINE = ROOT / "56run_wheat_cp_stability/coverage_v1/v4_panel_coverage.tsv"
OLD_TARGETS = ROOT / "56run_wheat_cp_stability/coverage_v1/old_target_deviation.tsv"
LEDGER = ROOT / "52run_finescale_ibd_multiregion/design_v2/usage_ledger.tsv"
META16 = ROOT / "16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv"
INFO = {sg: ROOT / f"20run_v4_composites/info/{sg}.common.meta.clustered.k10.tsv"
        for sg in SUBGENOMES}
DEFAULT_OUT = ROOT / "56run_wheat_cp_stability/inclusion_v1"

AREA_COLUMNS = (
    "type", "area_coarse",
    "baseline_n", "old_n",
    "coverage_numerator", "coverage_denominator", "coverage_pct",
    "baseline_share_pct", "old_share_pct", "share_delta_pp",
    "component_baseline_n", "component_old_n", "component_sample_coverage_pct",
    "components_baseline", "components_old", "component_coverage_pct",
)
K10_COLUMNS = (
    "subgenome", "K10", "type",
    "baseline_n", "old_n",
    "coverage_numerator", "coverage_denominator", "coverage_pct",
    "baseline_share_pct", "old_share_pct", "share_delta_pp",
    "component_baseline_n", "component_old_n", "component_sample_coverage_pct",
    "components_baseline", "components_old", "component_coverage_pct",
)
INFO_COLUMNS = ("field", "scope", "n", "match", "conflict",
                "info_missing", "canonical_missing")

Q_NOTE = (
    "20run archive Q matrices remain usable; R85B's per-subgenome K10 label check "
    "was bijective with 0 sample conflicts. The 20run info metadata labels were not "
    "used as canonical labels."
)


def _require_columns(rows, required, label):
    if not rows:
        raise ValueError(f"empty {label}")
    missing = [col for col in required if col not in rows[0]]
    if missing:
        raise ValueError(f"missing columns in {label}: {missing}")


def _parse_bool(value, label):
    if value not in ("true", "false"):
        raise ValueError(f"invalid boolean {value!r} in {label}")
    return value == "true"


def _unique(rows, label, required):
    _require_columns(rows, required, label)
    out = {}
    for row in rows:
        sample = row.get("sample", "")
        if not sample:
            raise ValueError(f"empty sample in {label}")
        if sample in out:
            raise ValueError(f"duplicate sample in {label}: {sample}")
        out[sample] = row
    return out


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def validate_baseline(rows):
    required = ("sample", "type", "area_coarse", "evolution_classified",
                "in_A", "in_B", "in_D", "K10_A", "K10_B", "K10_D")
    out = _unique(rows, "coverage_v1 baseline", required)
    for sample, row in out.items():
        if row["type"] not in ("LR", "CL", "Other"):
            raise ValueError(f"invalid baseline type for {sample}: {row['type']}")
        if not row["area_coarse"]:
            raise ValueError(f"empty baseline area for {sample}")
        for sg in SUBGENOMES:
            inside = _parse_bool(row[f"in_{sg}"], f"in_{sg} for {sample}")
            if inside and row[f"K10_{sg}"] not in K10_LABELS:
                raise ValueError(f"invalid or empty K10_{sg} for {sample}")
    return out


def validate_old_targets(rows, baseline):
    required = ("sample", "in_baseline", "new_type", "new_area_coarse")
    _require_columns(rows, required, "coverage_v1 old targets")
    seen = set()
    out = []
    for row in rows:
        sample = row.get("sample", "")
        if not sample:
            raise ValueError("empty old target sample")
        if sample in seen:
            raise ValueError(f"duplicate old target: {sample}")
        seen.add(sample)
        if row["in_baseline"] != "true":
            raise ValueError(f"old target not in baseline: {sample}")
        if sample not in baseline:
            raise ValueError(f"old target missing from baseline: {sample}")
        if row["new_type"] != baseline[sample]["type"]:
            raise ValueError(f"old target type mismatch: {sample}")
        if row["new_area_coarse"] != baseline[sample]["area_coarse"]:
            raise ValueError(f"old target area mismatch: {sample}")
        out.append(row)
    return out


def validate_ledger(rows):
    required = ("sample", "type", "area", "component_05", "prior_1A_projected")
    out = _unique(rows, "52run usage_ledger", required)
    for sample, row in out.items():
        if row["type"] not in ("LR", "CL", "Other"):
            raise ValueError(f"invalid ledger type for {sample}: {row['type']}")
        if not row["area"]:
            raise ValueError(f"empty ledger area for {sample}")
        _parse_bool(row["prior_1A_projected"], f"prior_1A_projected for {sample}")
    return out


def validate_metadata(rows):
    required = ("sample", "area_coarse", "evolution_classified")
    return _unique(rows, "16run metadata", required)


def validate_info(rows):
    required = ("sample", "area_coarse", "evolution_classified", "admix_cluster")
    return _unique(rows, "20run info", required)


def verify_identity(baseline, old_targets, ledger, meta16, info_by_sg):
    baseline_ids = set(baseline)
    old_ids = {row["sample"] for row in old_targets}
    ledger_ids = set(ledger)

    missing = baseline_ids - ledger_ids
    extra = ledger_ids - baseline_ids
    if missing or extra:
        raise ValueError(
            f"usage_ledger/baseline sample mismatch: missing={len(missing)} extra={len(extra)}")

    ledger_old = {sample for sample, row in ledger.items()
                  if row["prior_1A_projected"] == "true"}
    old_set_matches = ledger_old == old_ids
    if not old_set_matches:
        raise ValueError(
            f"old target set does not match prior_1A_projected: "
            f"coverage_only={len(old_ids - ledger_old)} ledger_only={len(ledger_old - old_ids)}")

    ledger_type_mismatches = sum(
        ledger[sample]["type"] != baseline[sample]["type"] for sample in baseline)
    ledger_area_mismatches = sum(
        ledger[sample]["area"] != baseline[sample]["area_coarse"] for sample in baseline)
    if ledger_type_mismatches or ledger_area_mismatches:
        raise ValueError(
            f"ledger/baseline label mismatch: type={ledger_type_mismatches} "
            f"area={ledger_area_mismatches}")

    old_type_mismatches = sum(
        ledger[sample]["type"] != baseline[sample]["type"] for sample in old_ids)
    old_area_mismatches = sum(
        ledger[sample]["area"] != baseline[sample]["area_coarse"] for sample in old_ids)

    missing_meta = old_ids - set(meta16)
    if missing_meta:
        raise ValueError(f"old targets missing from 16run metadata: {len(missing_meta)}")
    meta16_area_mismatches = sum(
        meta16[sample]["area_coarse"] != baseline[sample]["area_coarse"] for sample in old_ids)
    if meta16_area_mismatches:
        raise ValueError(f"old targets with different 16run area: {meta16_area_mismatches}")

    info_sets = {sg: set(info_by_sg[sg]) for sg in SUBGENOMES}
    if not (info_sets["A"] == info_sets["B"] == info_sets["D"]):
        raise ValueError("20run info files have different sample sets")
    missing_info = old_ids - info_sets["A"]
    if missing_info:
        raise ValueError(f"old targets missing from 20run info: {len(missing_info)}")
    # The A/B/D metadata fields agree in the source; verify only baseline samples here.
    for sg in ("B", "D"):
        for sample in baseline:
            if (info_by_sg[sg][sample]["area_coarse"] != info_by_sg["A"][sample]["area_coarse"]
                    or info_by_sg[sg][sample]["evolution_classified"]
                    != info_by_sg["A"][sample]["evolution_classified"]):
                raise ValueError(f"20run info metadata differs across subgenome files: {sample}")

    return {
        "baseline_samples": len(baseline),
        "old_targets": len(old_ids),
        "ledger_rows": len(ledger),
        "ledger_prior_1A_projected": len(ledger_old),
        "old_set_matches_ledger": old_set_matches,
        "ledger_type_mismatches": ledger_type_mismatches,
        "ledger_area_mismatches": ledger_area_mismatches,
        "old_type_mismatches": old_type_mismatches,
        "old_area_mismatches": old_area_mismatches,
        "old_in_baseline": len(old_ids & baseline_ids),
        "old_in_16run": len(old_ids & set(meta16)),
        "old_in_20run_info": len(old_ids & info_sets["A"]),
        "meta16_area_mismatches": meta16_area_mismatches,
        "info_metadata_consistent": True,
    }


def ratio_pct(n, d):
    if d == 0:
        return ""
    return f"{100.0 * n / d:.2f}"


def _share_delta(old_n, old_total, baseline_n, baseline_total):
    if old_total == 0 or baseline_total == 0:
        return ""
    old_share = 100.0 * old_n / old_total
    baseline_share = 100.0 * baseline_n / baseline_total
    return f"{old_share - baseline_share:.2f}"


def _match_type(value, group):
    if group == "LR+CL":
        return value in ("LR", "CL")
    return value == group


def _component_values(samples, ledger):
    component_samples = set()
    components = set()
    for sample in samples:
        component = ledger[sample]["component_05"].strip()
        if component:
            component_samples.add(sample)
            components.add(component)
    return component_samples, components


def _group_values(typ, baseline_ids, old_ids, ledger):
    baseline_n = len(baseline_ids)
    old_n = len(old_ids)
    applicable = typ in ("LR", "CL", "LR+CL")
    base_comp_samples, base_components = _component_values(baseline_ids, ledger)
    old_comp_samples, old_components = _component_values(old_ids, ledger)
    if applicable:
        coverage_numerator = str(old_n)
        coverage_denominator = str(baseline_n)
        coverage_pct = ratio_pct(old_n, baseline_n)
        component_sample_coverage_pct = ratio_pct(
            len(old_comp_samples), len(base_comp_samples))
        component_coverage_pct = ratio_pct(
            len(old_components), len(base_components))
    else:
        coverage_numerator = ""
        coverage_denominator = ""
        coverage_pct = ""
        component_sample_coverage_pct = ""
        component_coverage_pct = ""
    return {
        "baseline_n": baseline_n,
        "old_n": old_n,
        "coverage_numerator": coverage_numerator,
        "coverage_denominator": coverage_denominator,
        "coverage_pct": coverage_pct,
        "component_baseline_n": len(base_comp_samples),
        "component_old_n": len(old_comp_samples),
        "component_sample_coverage_pct": component_sample_coverage_pct,
        "components_baseline": len(base_components),
        "components_old": len(old_components),
        "component_coverage_pct": component_coverage_pct,
    }


def build_area_table(baseline, old_targets, ledger):
    old_ids = {row["sample"] for row in old_targets}
    old_all = old_ids & set(baseline)
    areas = sorted({row["area_coarse"] for row in baseline.values()})
    rows = []
    for typ in TYPES:
        type_ids = [sample for sample, row in baseline.items()
                    if _match_type(row["type"], typ)]
        type_old = [sample for sample in type_ids if sample in old_all]
        baseline_total = len(type_ids)
        old_total = len(type_old)
        for area in areas + [AREA_ALL]:
            if area == AREA_ALL:
                base_group = type_ids
                old_group = type_old
            else:
                base_group = [sample for sample in type_ids
                              if baseline[sample]["area_coarse"] == area]
                old_group = [sample for sample in type_old
                             if baseline[sample]["area_coarse"] == area]
            row = {"type": typ, "area_coarse": area,
                   **_group_values(typ, base_group, old_group, ledger)}
            if typ != "Other" and area != AREA_ALL:
                row["baseline_share_pct"] = ratio_pct(len(base_group), baseline_total)
                row["old_share_pct"] = ratio_pct(len(old_group), old_total)
                row["share_delta_pp"] = _share_delta(
                    len(old_group), old_total, len(base_group), baseline_total)
            else:
                row["baseline_share_pct"] = ""
                row["old_share_pct"] = ""
                row["share_delta_pp"] = ""
            rows.append(row)
    return rows


def build_k10_table(baseline, old_targets, ledger):
    old_ids = {row["sample"] for row in old_targets}
    old_all = old_ids & set(baseline)
    rows = []
    for sg in SUBGENOMES:
        in_sg_ids = [sample for sample, row in baseline.items()
                     if row[f"in_{sg}"] == "true"]
        for typ in TYPES:
            type_ids = [sample for sample in in_sg_ids
                        if _match_type(baseline[sample]["type"], typ)]
            type_old = [sample for sample in type_ids if sample in old_all]
            baseline_total = len(type_ids)
            old_total = len(type_old)
            for label in K10_LABELS + (AREA_ALL,):
                if label == AREA_ALL:
                    base_group = type_ids
                    old_group = type_old
                else:
                    base_group = [sample for sample in type_ids
                                  if baseline[sample][f"K10_{sg}"] == label]
                    old_group = [sample for sample in type_old
                                 if baseline[sample][f"K10_{sg}"] == label]
                row = {"subgenome": sg, "K10": label, "type": typ,
                       **_group_values(typ, base_group, old_group, ledger)}
                if typ != "Other" and label != AREA_ALL:
                    row["baseline_share_pct"] = ratio_pct(
                        len(base_group), baseline_total)
                    row["old_share_pct"] = ratio_pct(len(old_group), old_total)
                    row["share_delta_pp"] = _share_delta(
                        len(old_group), old_total, len(base_group), baseline_total)
                else:
                    row["baseline_share_pct"] = ""
                    row["old_share_pct"] = ""
                    row["share_delta_pp"] = ""
                rows.append(row)
    return rows


def _is_missing_label(value):
    text = value.strip().lower()
    return text in ("", "na", "nan", "no data")


def _conflict_row(field, scope, ids, left, right):
    n = len(ids)
    match = 0
    conflict = 0
    info_missing = 0
    canonical_missing = 0
    for sample in ids:
        a = left(sample)
        b = right(sample)
        if a == b:
            match += 1
        else:
            conflict += 1
        if _is_missing_label(a):
            info_missing += 1
        if _is_missing_label(b):
            canonical_missing += 1
    return {
        "field": field, "scope": scope, "n": n, "match": match,
        "conflict": conflict, "info_missing": info_missing,
        "canonical_missing": canonical_missing,
    }


def info_conflicts(baseline, old_targets, info_by_sg):
    old_ids = {row["sample"] for row in old_targets} & set(baseline)
    info_a = info_by_sg["A"]
    rows = []
    for field in ("area_coarse", "evolution_classified"):
        rows.append(_conflict_row(
            field, "all_v4", list(baseline),
            lambda sample, field=field: info_a[sample][field],
            lambda sample, field=field: baseline[sample][field]))
        rows.append(_conflict_row(
            field, "old_2555", sorted(old_ids),
            lambda sample, field=field: info_a[sample][field],
            lambda sample, field=field: baseline[sample][field]))
    for sg in SUBGENOMES:
        all_sg_ids = [sample for sample, row in baseline.items()
                      if row[f"in_{sg}"] == "true"]
        old_sg_ids = [sample for sample in old_ids
                      if baseline[sample][f"in_{sg}"] == "true"]
        info = info_by_sg[sg]
        rows.append(_conflict_row(
            f"admix_cluster_{sg}", f"all_v4_in_{sg}", all_sg_ids,
            lambda sample, info=info: info[sample]["admix_cluster"],
            lambda sample, sg=sg: baseline[sample][f"K10_{sg}"]))
        rows.append(_conflict_row(
            f"admix_cluster_{sg}", f"old_2555_in_{sg}", sorted(old_sg_ids),
            lambda sample, info=info: info[sample]["admix_cluster"],
            lambda sample, sg=sg: baseline[sample][f"K10_{sg}"]))
    return rows


def prepare_output_dir(path):
    path = Path(path)
    if path.is_symlink():
        raise FileExistsError(f"output is a symlink: {path}")
    if path.exists():
        raise FileExistsError(f"output already exists: {path}")
    if not path.parent.is_dir():
        raise FileNotFoundError(f"output parent does not exist: {path.parent}")
    path.mkdir(parents=False, exist_ok=False)
    return path


def sha256_bytes(payload):
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv_exclusive(path, columns, rows):
    if path.is_symlink() or path.exists():
        raise FileExistsError(path)
    with open(path, "x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_text_exclusive(path, text):
    if path.is_symlink() or path.exists():
        raise FileExistsError(path)
    with open(path, "x", encoding="utf-8") as handle:
        handle.write(text)


def write_sha256sums(directory, names):
    lines = []
    for name in sorted(names):
        lines.append(f"{sha256_file(directory / name)}  {name}")
    write_text_exclusive(directory / "SHA256SUMS", "\n".join(lines) + "\n")


def acceptance_view(area_rows, identity):
    def row(typ, area):
        for item in area_rows:
            if item["type"] == typ and item["area_coarse"] == area:
                return item
        raise ValueError(f"missing area row: {typ}/{area}")

    def pair(typ, area):
        item = row(typ, area)
        return {"old": int(item["old_n"]), "baseline": int(item["baseline_n"])}

    return {
        "East Asia CL": pair("CL", "East Asia"),
        "Europe CL": pair("CL", "Europe"),
        "LR": pair("LR", AREA_ALL),
        "CL": pair("CL", AREA_ALL),
        "LR+CL": pair("LR+CL", AREA_ALL),
    }


def check_acceptance(summary):
    expected = {
        "East Asia CL": {"old": 379, "baseline": 768},
        "Europe CL": {"old": 352, "baseline": 423},
        "LR": {"old": 1539, "baseline": 1964},
        "CL": {"old": 1016, "baseline": 1576},
        "LR+CL": {"old": 2555, "baseline": 3540},
    }
    acceptance = summary.get("acceptance", {})
    for label, want in expected.items():
        got = acceptance.get(label)
        if got != want:
            raise ValueError(f"acceptance mismatch for {label}: expected {want}, got {got}")
    identity = summary.get("identity", {})
    if identity.get("old_targets") != 2555:
        raise ValueError(f"old target count mismatch: {identity.get('old_targets')}")
    if not identity.get("old_set_matches_ledger"):
        raise ValueError("old target set does not match usage_ledger prior_1A_projected")
    if identity.get("ledger_type_mismatches") != 0:
        raise ValueError(f"ledger type mismatches: {identity.get('ledger_type_mismatches')}")
    if identity.get("ledger_area_mismatches") != 0:
        raise ValueError(f"ledger area mismatches: {identity.get('ledger_area_mismatches')}")
    if summary.get("baseline", {}).get("total") != 5704:
        raise ValueError(f"baseline total mismatch: {summary.get('baseline', {}).get('total')}")


def _summary_row(area_rows, typ, area):
    for row in area_rows:
        if row["type"] == typ and row["area_coarse"] == area:
            return row
    raise ValueError(f"missing area row: {typ}/{area}")


def _info_row(rows, field_name, scope):
    for row in rows:
        if row["field"] == field_name and row["scope"] == scope:
            return row
    raise ValueError(f"missing info conflict row: {field_name}/{scope}")


def summarize(baseline, old_targets, area_rows, k10_rows, conflict_rows, identity):
    lr = _summary_row(area_rows, "LR", AREA_ALL)
    cl = _summary_row(area_rows, "CL", AREA_ALL)
    other = _summary_row(area_rows, "Other", AREA_ALL)
    combo = _summary_row(area_rows, "LR+CL", AREA_ALL)
    lr_ea = _summary_row(area_rows, "LR", "East Asia")
    lr_eu = _summary_row(area_rows, "LR", "Europe")
    cl_ea = _summary_row(area_rows, "CL", "East Asia")
    cl_eu = _summary_row(area_rows, "CL", "Europe")
    combo_ea = _summary_row(area_rows, "LR+CL", "East Asia")
    combo_eu = _summary_row(area_rows, "LR+CL", "Europe")
    info_area_old = _info_row(conflict_rows, "area_coarse", "old_2555")
    info_evo_old = _info_row(conflict_rows, "evolution_classified", "old_2555")
    info_area_all = _info_row(conflict_rows, "area_coarse", "all_v4")
    info_evo_all = _info_row(conflict_rows, "evolution_classified", "all_v4")
    admix_rows = [row for row in conflict_rows if row["field"].startswith("admix_cluster_")]

    return {
        "run": "R85D",
        "baseline": {
            "total": len(baseline),
            "LR": lr["baseline_n"], "CL": cl["baseline_n"],
            "Other": other["baseline_n"], "LR+CL": combo["baseline_n"],
            "old_total": len(old_targets),
            "old_LR": lr["old_n"], "old_CL": cl["old_n"],
            "old_Other": other["old_n"], "old_LR+CL": combo["old_n"],
        },
        "identity": identity,
        "acceptance": acceptance_view(area_rows, identity),
        "coverage": {
            "component_totals": {
                "LR+CL": {"baseline": combo["components_baseline"],
                          "old": combo["components_old"],
                          "coverage_pct": combo["component_coverage_pct"]},
                "East Asia CL": {"baseline": cl_ea["components_baseline"],
                                 "old": cl_ea["components_old"],
                                 "coverage_pct": cl_ea["component_coverage_pct"]},
                "Europe CL": {"baseline": cl_eu["components_baseline"],
                              "old": cl_eu["components_old"],
                              "coverage_pct": cl_eu["component_coverage_pct"]},
            },
            "LR_area": {
                "East Asia": {"baseline": lr_ea["baseline_n"], "old": lr_ea["old_n"],
                              "coverage_pct": lr_ea["coverage_pct"]},
                "Europe": {"baseline": lr_eu["baseline_n"], "old": lr_eu["old_n"],
                           "coverage_pct": lr_eu["coverage_pct"]},
            },
            "LR+CL_area": {
                "East Asia": {"baseline": combo_ea["baseline_n"], "old": combo_ea["old_n"],
                              "baseline_share_pct": combo_ea["baseline_share_pct"],
                              "old_share_pct": combo_ea["old_share_pct"],
                              "delta_pp": combo_ea["share_delta_pp"]},
                "Europe": {"baseline": combo_eu["baseline_n"], "old": combo_eu["old_n"],
                           "baseline_share_pct": combo_eu["baseline_share_pct"],
                           "old_share_pct": combo_eu["old_share_pct"],
                           "delta_pp": combo_eu["share_delta_pp"]},
            },
        },
        "info_label_conflicts": {
            "area_coarse": {"all_v4": info_area_all, "old_2555": info_area_old},
            "evolution_classified": {"all_v4": info_evo_all, "old_2555": info_evo_old},
            "admix_cluster_conflicts_in_sg_all": sum(
                row["conflict"] for row in admix_rows if row["scope"].startswith("all_v4")),
            "admix_cluster_conflicts_in_sg_old": sum(
                row["conflict"] for row in admix_rows if row["scope"].startswith("old_2555")),
            "q_note": Q_NOTE,
        },
        "definitions": {
            "old_n": "old target count (numerator); coverage denominator is baseline_n",
            "coverage_pct": "100 * old_n / baseline_n; blank when denominator is zero",
            "share_delta_pp": "old area/K10 share within type minus baseline share, pp",
            "components": "distinct component_05 values per cell; never sum across cells",
            "other": "Other is independent and excluded from LR+CL",
            "missing_area": "No data and Unassigned are separate labels; No data is missing, Unassigned is not",
        },
        "outputs": {
            "files": ["area_inclusion.tsv", "k10_inclusion.tsv",
                      "info_label_conflicts.tsv", "summary.json", "README.md"],
            "hash_manifest": "SHA256SUMS",
        },
        "limits": (
            "Descriptive coverage only: old targets were previously exposed and are not an "
            "independent validation cohort; this is not a causal analysis, not an individual "
            "evaluation, and not a CP or IBD result. Component counts are non-additive."
        ),
    }


def build_readme(summary):
    base = summary["baseline"]
    acc = summary["acceptance"]
    cov = summary["coverage"]
    info = summary["info_label_conflicts"]
    comp = cov["component_totals"]["LR+CL"]
    lr_ea = cov["LR_area"]["East Asia"]
    lr_eu = cov["LR_area"]["Europe"]
    combo_ea = cov["LR+CL_area"]["East Asia"]
    combo_eu = cov["LR+CL_area"]["Europe"]
    area_old = info["area_coarse"]["old_2555"]
    evo_old = info["evolution_classified"]["old_2555"]
    area_all = info["area_coarse"]["all_v4"]
    evo_all = info["evolution_classified"]["all_v4"]
    lines = [
        "# R85D inclusion coverage (inclusion_v1)",
        "",
        "Aggregate descriptive table for the old 2,555 projection targets against the full",
        "v4 baseline. It is independent of CP: no genotype, protected individual analysis,",
        "CP or IBD caller was read or run, and the R85B coverage_v1 baseline is unchanged.",
        "",
        "## Definitions",
        "",
        "- `baseline_n` is the full-v4 denominator; `old_n` is the old 2555 numerator.",
        "  Coverage is old/baseline; blank means an empty denominator. The old set equals",
        "  `prior_1A_projected=true` in the 52run design_v2 usage_ledger.",
        "- Share deltas compare old and baseline area or K10 composition within type, in",
        "  percentage points. `Other` is retained independently and is excluded from `LR+CL`.",
        "- `No data` and `Unassigned` are separate area labels. K10 stays per subgenome; C",
        "  labels are never merged. Components use `component_05` and are distinct per cell;",
        "  never sum component counts across cells because components can span cells.",
        "- A/B/D `admix_cluster` is compared only for samples present in that subgenome;",
        "  `not_clustered` is the absent-from-subgenome marker.",
        "",
        "## Main result",
        "",
        f"- LR coverage: {acc['LR']['old']:,}/{acc['LR']['baseline']:,}; "
        f"CL coverage: {acc['CL']['old']:,}/{acc['CL']['baseline']:,}; "
        f"LR+CL: {acc['LR+CL']['old']:,}/{acc['LR+CL']['baseline']:,}.",
        f"- East Asia CL: {acc['East Asia CL']['old']}/{acc['East Asia CL']['baseline']} "
        f"({ratio_pct(acc['East Asia CL']['old'], acc['East Asia CL']['baseline'])}%); "
        f"Europe CL: {acc['Europe CL']['old']}/{acc['Europe CL']['baseline']} "
        f"({ratio_pct(acc['Europe CL']['old'], acc['Europe CL']['baseline'])}%).",
        f"- East Asia LR: {lr_ea['old']}/{lr_ea['baseline']} ({lr_ea['coverage_pct']}%); "
        f"Europe LR: {lr_eu['old']}/{lr_eu['baseline']} ({lr_eu['coverage_pct']}%).",
        f"- In LR+CL, East Asia is {combo_ea['old']:,}/{base['old_LR+CL']:,} of old targets "
        f"({combo_ea['old_share_pct']}%) vs {combo_ea['baseline']:,}/{base['LR+CL']:,} of "
        f"baseline ({combo_ea['baseline_share_pct']}%); Europe is {combo_eu['old']:,}/"
        f"{base['old_LR+CL']:,} ({combo_eu['old_share_pct']}%) vs {combo_eu['baseline']:,}/"
        f"{base['LR+CL']:,} ({combo_eu['baseline_share_pct']}%).",
        f"- 0.05 component coverage (distinct): LR+CL {comp['old']:,}/{comp['baseline']:,} "
        f"({comp['coverage_pct']}%); East Asia CL "
        f"{cov['component_totals']['East Asia CL']['old']}/"
        f"{cov['component_totals']['East Asia CL']['baseline']} "
        f"({cov['component_totals']['East Asia CL']['coverage_pct']}%), Europe CL "
        f"{cov['component_totals']['Europe CL']['old']}/"
        f"{cov['component_totals']['Europe CL']['baseline']} "
        f"({cov['component_totals']['Europe CL']['coverage_pct']}%).",
        "",
        "The main gap is CL: East Asia CL coverage is about 34 percentage points lower than",
        "Europe CL, while LR differs by about 12 points. Old targets also underrepresent",
        "East Asia and overrepresent Europe within LR+CL. These are descriptive inclusion",
        "gaps in a previously exposed set; they do not establish cause and are not an",
        "independent validation cohort.",
        "",
        "## 20run info labels and Q",
        "",
        f"- 20run info `area_coarse` conflicts: all v4 {area_all['conflict']:,}/"
        f"{area_all['n']:,} (info missing {area_all['info_missing']:,}); old 2555 "
        f"{area_old['conflict']:,}/{area_old['n']:,} (info missing {area_old['info_missing']:,}).",
        f"- 20run info `evolution_classified` conflicts: all v4 {evo_all['conflict']:,}/"
        f"{evo_all['n']:,}; old 2555 {evo_old['conflict']:,}/{evo_old['n']:,}.",
        f"- `admix_cluster` conflicts with canonical K10 (in-subgenome samples): "
        f"{info['admix_cluster_conflicts_in_sg_all']}. {info['q_note']}",
        "",
        "## Existing regional results and limits",
        "",
        "- Existing regional effect/balance analyses are in [39run conditional.tsv]"
        "(../../39run_global_history/conditional.tsv) and [balance_valid.tsv]"
        "(../../39run_global_history/balance_valid.tsv); this run does not recompute them.",
        "- Limits: aggregate only; no individual or protected-sample result; no genotype;",
        "  no CP/IBD call; No data/Unassigned separated; Other independent; K10 not merged;",
        "  component counts non-additive. Output hashes are in SHA256SUMS.",
        "",
    ]
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(DEFAULT_OUT),
                        help="new output directory (must not already exist)")
    args = parser.parse_args(argv)

    baseline = validate_baseline(read_tsv(BASELINE))
    old_targets = validate_old_targets(read_tsv(OLD_TARGETS), baseline)
    ledger = validate_ledger(read_tsv(LEDGER))
    meta16 = validate_metadata(read_tsv(META16))
    info_by_sg = {sg: validate_info(read_tsv(INFO[sg])) for sg in SUBGENOMES}
    identity = verify_identity(baseline, old_targets, ledger, meta16, info_by_sg)

    area_rows = build_area_table(baseline, old_targets, ledger)
    k10_rows = build_k10_table(baseline, old_targets, ledger)
    conflict_rows = info_conflicts(baseline, old_targets, info_by_sg)
    summary = summarize(baseline, old_targets, area_rows, k10_rows, conflict_rows, identity)
    check_acceptance(summary)

    out = prepare_output_dir(args.out)
    write_tsv_exclusive(out / "area_inclusion.tsv", AREA_COLUMNS, area_rows)
    write_tsv_exclusive(out / "k10_inclusion.tsv", K10_COLUMNS, k10_rows)
    write_tsv_exclusive(out / "info_label_conflicts.tsv", INFO_COLUMNS, conflict_rows)
    write_text_exclusive(out / "summary.json",
                         json.dumps(summary, indent=2, sort_keys=True) + "\n")
    write_text_exclusive(out / "README.md", build_readme(summary))
    output_names = ["area_inclusion.tsv", "k10_inclusion.tsv",
                    "info_label_conflicts.tsv", "summary.json", "README.md"]
    write_sha256sums(out, output_names)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
