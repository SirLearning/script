#!/usr/bin/env python3
"""R4 closeout corrections for the chr001 67run pilot.

Reads only existing 67run TSV/JSON tables.  It does not read or write
VCF/BAM/PGEN/PVAR/PSAM/BED sources, does not rerun PLINK/extraction/site tests,
does not refit models, and never touches another chromosome/arm.  It performs
small aggregation, naming corrections, duplicate-metric removal and BH
recomputation, writing only new files below a new output directory.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mac_st_batch import _bh, _norm_platform  # noqa: E402
from mac_st_guard import (  # noqa: E402
    RUN_ROOT,
    require_new_directory,
    require_single_chr001,
)

DUP_METRIC = "bed_gt_missing_rate"
REP_METRIC = "ad_missing_rate"


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def assert_eq_pairs(f: pd.DataFrame, fa: str, fb: str, label: str) -> bool:
    if len(f) != 2:
        raise ValueError(f"{label}: expected exactly one {fa}/{fb} pair")
    return bool(
        np.isclose(float(f.iloc[0]["F"]), float(f.iloc[1]["F"]), rtol=0, atol=1e-12)
        and np.isclose(float(f.iloc[0]["p"]), float(f.iloc[1]["p"]), rtol=0, atol=1e-15)
    )


def dedupe_tests(tests: pd.DataFrame, family: str) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Drop the GT alias from BH while retaining the representative AD metric."""
    before = tests.copy()
    if set(before["metric"]) - {DUP_METRIC} == set():
        raise ValueError("test table missing representative metrics")
    dropped = before.loc[before["metric"] == DUP_METRIC].copy()
    if dropped.empty:
        raise ValueError(f"{family}: no {DUP_METRIC} row to drop")
    kept = before.loc[before["metric"] != DUP_METRIC].copy()
    if len(kept) != len(before) - len(dropped):
        raise ValueError("dedupe lost unexpected rows")
    n_attempted = int(len(before))
    n_finite_before = int(before["p"].notna().sum())
    n_dropped_finite = int(dropped["p"].notna().sum())
    n_finite_after = int(kept["p"].notna().sum())
    if n_finite_after != n_finite_before - n_dropped_finite:
        raise ValueError("finite-test accounting mismatch")

    kept["q_bh_family_new"] = np.nan
    kept["q_bh_within_platform_new"] = np.nan
    fin = kept["p"].notna()
    if fin.any():
        kept.loc[fin, "q_bh_family_new"] = _bh(kept.loc[fin, "p"].to_numpy(dtype=float))
    if "platform" in kept.columns:
        for platform, grp in kept.groupby("platform", sort=False):
            idx = grp.index[grp["p"].notna()]
            if len(idx):
                kept.loc[idx, "q_bh_within_platform_new"] = _bh(
                    kept.loc[idx, "p"].to_numpy(dtype=float)
                )
    kept["q_bh_family_old_deprecated"] = (
        kept["q_bh_family"] if "q_bh_family" in kept.columns else np.nan
    )
    kept["q_bh_within_platform_old_deprecated"] = (
        kept["q_bh_within_platform"] if "q_bh_within_platform" in kept.columns else np.nan
    )
    kept = kept.drop(columns=[
        c for c in ("q_bh_family", "q_bh_within_platform") if c in kept.columns
    ])
    kept["q_scope_family"] = "BH over unique finite metric tests across platforms"
    kept["q_scope_within_platform"] = "BH over unique finite metric tests within platform"
    kept["deprecated_duplicate_metric_removed"] = DUP_METRIC
    dropped["removal_reason"] = (
        "exact value duplicate of ad_missing_rate; removed from BH as GT alias"
    )
    dropped = dropped.rename(columns={
        "q_bh_family": "q_bh_family_old_deprecated",
        "q_bh_within_platform": "q_bh_within_platform_old_deprecated",
    })

    within_m = (
        {str(k): int(v) for k, v in
         kept.loc[kept["p"].notna()].groupby("platform").size().to_dict().items()}
        if "platform" in kept.columns else {}
    )
    summary = {
        "family": family,
        "n_tests_attempted_before": n_attempted,
        "n_finite_before": n_finite_before,
        "n_duplicate_finite_dropped": n_dropped_finite,
        "n_finite_after_unique": n_finite_after,
        "bh_family_m": int(n_finite_after),
        "bh_within_platform_m_by_platform": within_m,
        "n_q_family_le_0_05": int((kept["q_bh_family_new"] <= 0.05).sum()),
        "n_q_within_platform_le_0_05": int((kept["q_bh_within_platform_new"] <= 0.05).sum()),
        "min_q_family_new": float(kept["q_bh_family_new"].min()) if fin.any() else math.nan,
        "min_q_within_platform_new": float(
            kept["q_bh_within_platform_new"].min()
        ) if fin.any() else math.nan,
        "n_p_le_0_05": int((kept["p"] <= 0.05).sum()),
        "dropped_metric": DUP_METRIC,
        "retained_representative": REP_METRIC,
    }
    return kept, dropped, summary


def platform_name_audit(sample: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    """Rebuild lane-audit and run groups using platform *names* per group."""
    src = sample["study_source"].fillna("").astype(str)
    plat = sample["platform_norm"].fillna("").astype(str)
    has_context = (src.str.len() > 0) & (plat.str.len() > 0)
    combo_ok = sample["run_combo_eligible"].fillna(False).astype(bool)
    mixed = sample["mixed_run"].fillna(False).astype(bool)
    primary_ok = combo_ok & ~mixed & has_context
    sens_ok = combo_ok & has_context
    lane_ok = sample["run_lane_primary_eligible"].fillna(False).astype(bool) & has_context

    def build(level: str, elig: pd.Series, combo_col: str, legacy_type: str,
              is_primary: bool) -> pd.DataFrame:
        sub = sample.loc[elig].copy()
        sub["source_platform"] = (
            sub["study_source"].fillna("").astype(str) + "|"
            + sub["platform_norm"].fillna("").astype(str)
        )
        sub["combo_value"] = sub[combo_col].fillna("").astype(str)
        sub["group_id"] = sub["source_platform"] + "|" + sub["combo_value"]
        rows = []
        for key, g in sub.groupby("group_id", sort=True):
            platform_names = sorted(
                {str(v) for v in g["platform_norm"].dropna().astype(str) if str(v)}
            )
            rows.append({
                "audit_level": level,
                "group_id": key,
                "study_source": sorted({str(v) for v in g["study_source"].dropna()})[0],
                "combo_type": combo_col,
                "combo": str(g["combo_value"].iloc[0]),
                "n_samples": int(len(g)),
                "n_bams": int(g["bam"].nunique()),
                "n_platform_names_in_group": int(len(platform_names)),
                "platform_names_in_group": ";".join(platform_names),
                "comparable_n_ge_2": bool(len(g) >= 2),
                "is_final_primary": bool(is_primary),
                "legacy_group_type": legacy_type,
                "deprecated_old_fields": (
                    "run_lane_primary_eligible;run_lane_primary_group;"
                    "primary_group_count_ge_2;primary_group_sizes;n_platforms_in_group"
                    if level == "lane_audit"
                    else "n_platforms_in_group"
                ),
            })
        return pd.DataFrame(rows)

    lane = build(
        "lane_audit", lane_ok, "run_lane_combo",
        "run_lane_combo_excluding_mixed_run", False,
    )
    primary = build(
        "run_primary", primary_ok, "run_combo",
        "primary_single_run_excluding_mixed_run", True,
    )
    sens = build(
        "run_sensitivity", sens_ok, "run_combo",
        "complete_run_set_including_same_complete_set", False,
    )
    groups = pd.concat([lane, primary, sens], ignore_index=True)
    # Explicitly verify the method: distinct names, not distinct numeric counts.
    if (groups["n_platform_names_in_group"] < 1).any():
        raise ValueError("a group has no platform name")
    if (groups["n_platform_names_in_group"] > 1).any():
        raise ValueError("mixed-platform group unexpectedly present")
    if not (groups["platform_names_in_group"].str.len() > 0).all():
        raise ValueError("empty platform_names_in_group")

    old = pd.read_csv(RUN_ROOT / "batch_pilot/scan_full_r2b/comparable_run_groups_r2.tsv", sep="\t")
    old_lane = old.loc[old["group_type"] == "run_lane_combo_excluding_mixed_run"]
    old_run = old.loc[old["group_type"] == "run_combo_complete_including_same_complete_set"]
    if len(lane) != len(old_lane) or len(sens) != len(old_run):
        raise ValueError("lane/run group counts do not match the prior scan audit tables")
    if not (old_lane["n_platforms_in_group"].eq(1).all() and old_run["n_platforms_in_group"].eq(1).all()):
        raise ValueError("prior n_platforms_in_group was not uniformly 1")

    summary = {
        "lane_audit_groups": int(len(lane)),
        "lane_audit_groups_n_ge_2": int(lane["comparable_n_ge_2"].sum()),
        "lane_audit_samples": int(lane["n_samples"].sum()),
        "run_primary_groups_total": int(len(primary)),
        "run_primary_groups_n_ge_2": int(primary["comparable_n_ge_2"].sum()),
        "run_primary_samples": int(primary["n_samples"].sum()),
        "run_sensitivity_groups_total": int(len(sens)),
        "run_sensitivity_groups_n_ge_2": int(sens["comparable_n_ge_2"].sum()),
        "run_sensitivity_samples": int(sens["n_samples"].sum()),
        "all_groups_single_platform_name": bool(
            groups["n_platform_names_in_group"].eq(1).all()
        ),
        "old_n_platforms_in_group_all_ones": bool(
            old_lane["n_platforms_in_group"].eq(1).all()
            and old_run["n_platforms_in_group"].eq(1).all()
        ),
        "platform_aggregation_note": (
            "new n_platform_names_in_group counts distinct platform name strings "
            "inside each group; old n_platforms_in_group counted distinct numeric "
            "n_platforms values.  All current groups are single-platform, so both "
            "values are 1, but the old method is deprecated."
        ),
    }
    return groups, lane, primary, summary


def fallback_tables(run_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    tests = pd.read_csv(run_root / "final_delta_r3/within_abd_platform_fallback_tests.tsv", sep="\t")
    means = pd.read_csv(run_root / "final_delta_r3/within_abd_platform_fallback_group_means.tsv", sep="\t")
    kept, dropped, summary = dedupe_tests(tests, "within_abd_platform_fallback")
    # The compact fallback test table has a single q field; preserve its old value.
    if "old_q_deprecated" not in kept.columns:
        pass
    kept = kept.rename(columns={"q_bh_family_new": "q_bh_m5_new"})
    if "q" in kept.columns:
        kept = kept.rename(columns={"q": "q_old_deprecated"})
    kept = kept.drop(columns=["q_bh_within_platform_new", "q_bh_family_old_deprecated",
                              "q_bh_within_platform_old_deprecated", "q_scope_family",
                              "q_scope_within_platform", "deprecated_duplicate_metric_removed"],
                     errors="ignore")
    kept["q_scope"] = "BH over 5 unique finite metric tests"
    if "q" in dropped.columns:
        dropped = dropped.rename(columns={"q": "q_old_deprecated"})
    # Group means: drop the duplicate metric, then attach the new BH q.
    mean_kept = means.loc[means["metric"] != DUP_METRIC].copy()
    qmap = kept.set_index("metric")["q_bh_m5_new"].to_dict()
    mean_kept["q_bh_m5"] = mean_kept["metric"].map(qmap)
    mean_kept["raw_group_mean_unadjusted"] = True
    mean_kept["metric_role"] = np.where(
        mean_kept["metric"] == REP_METRIC,
        "representative; duplicate of bed_gt_missing_rate removed",
        "unique metric",
    )
    mean_kept["deprecated_duplicate_metric"] = DUP_METRIC
    summary["n_tests_after_unique"] = int(summary["n_finite_after_unique"])
    summary["n_q_le_0_05_unique"] = int((kept["q_bh_m5_new"] <= 0.05).sum())
    summary["n_group_rows"] = int(len(mean_kept))
    summary["n_platforms"] = int(means["group"].nunique())
    return kept, dropped, mean_kept, tests, summary


def build_denominator_summary(sample: pd.DataFrame, lane: pd.DataFrame,
                              primary: pd.DataFrame, sens: pd.DataFrame,
                              run_summary: dict) -> pd.DataFrame:
    steps = {
        r["step"]: r for r in pd.read_csv(
            RUN_ROOT / "batch_pilot/run_groups_r2b/run_group_denominators_r2.tsv", sep="\t"
        ).to_dict("records")
    }
    def add(layer, item, n, denominator, definition, old=""):
        return {
            "audit_layer": layer,
            "item": item,
            "n": int(n),
            "denominator": denominator,
            "definition": definition,
            "deprecated_old_names": old,
        }
    rows = [
        add("inventory", "single_bam_common_scanned", len(sample), "all scanned single-BAM common AABBDD",
            "existing 3,708-row scan; no new scan"),
        add("inventory", "has_any_pu", int(sample["has_pu"].fillna(False).sum()), "scanned 3,708",
            "at least one RG PU token"),
        add("inventory", "has_parsed_run_lane", int(sample["has_run_lane"].fillna(False).sum()), "scanned 3,708",
            "at least one parsed _L<n> token"),
        add("inventory", "has_unparsed_pu", int(sample["has_unparsed_pu"].fillna(False).sum()), "scanned 3,708",
            "PU present but no parsed run-lane"),
        add("run", "run_combo_eligible", int(sample["run_combo_eligible"].fillna(False).sum()), "scanned 3,708",
            "parsed, single platform/SM; no unparsed PU"),
        add("run", "mixed_run", int(sample["mixed_run"].fillna(False).sum()), "parsed 333",
            "more than one distinct run"),
        add("run_primary", "eligible", int(primary["n_samples"].sum()), "single-run eligible samples",
            "single run, mixed excluded, same source/platform", old="primary_eligible in scan was lane-level; this final primary is run-level"),
        add("run_primary", "comparable_samples", int(primary.loc[primary["comparable_n_ge_2"], "n_samples"].sum()),
            "273 run-primary eligible; 218 in groups n>=2", "run-primary model samples"),
        add("run_primary", "eligible_groups", len(primary), "all primary run groups",
            "includes singleton run-primary groups"),
        add("run_primary", "comparable_groups", int(primary["comparable_n_ge_2"].sum()), "146 eligible run groups",
            "run-primary model groups n>=2"),
        add("run_sensitivity", "eligible", int(sens["n_samples"].sum()), "run-combo eligible samples",
            "complete run set; mixed retained in exact set"),
        add("run_sensitivity", "comparable_samples", int(sens.loc[sens["comparable_n_ge_2"], "n_samples"].sum()),
            "333 sensitivity eligible; 235 in groups n>=2", "complete-run-set model samples"),
        add("run_sensitivity", "eligible_groups", len(sens), "all sensitivity groups",
            "includes singleton sensitivity groups"),
        add("run_sensitivity", "comparable_groups", int(sens["comparable_n_ge_2"].sum()), "197 eligible sensitivity groups",
            "sensitivity model groups n>=2"),
        add("lane_audit", "eligible", int(lane["n_samples"].sum()), "single-run lane-eligible samples",
            "exact complete lane set; audit only, not primary",
            old="run_lane_primary_eligible;run_lane_primary_group"),
        add("lane_audit", "comparable_samples", int(lane.loc[lane["comparable_n_ge_2"], "n_samples"].sum()),
            "273 lane-audit eligible; 0 in groups n>=2", "exact shared lane-set groups",
            old="primary_group_count_ge_2 in scan availability"),
        add("lane_audit", "eligible_groups", len(lane), "all exact lane-audit groups",
            "exact run-lane-combo groups, audit only"),
        add("lane_audit", "comparable_groups", int(lane["comparable_n_ge_2"].sum()), "all 273 lane-audit groups",
            "exact lane-audit groups n>=2", old="primary_group_count_ge_2"),
        add("lane_audit", "single_lane_parsed", int(sample["n_run_lanes"].fillna(0).astype(int).eq(1).sum()) if False else int(steps["single_lane_parsed"]["n"]),
            "parsed 333", "single-lane samples, diagnostic only"),
        add("lane_audit", "single_lane_comparable", int(steps["single_lane_comparable"]["n"]), "single-lane 160",
            "shared single-lane groups n>=2"),
        add("tokens", "run_lane_tokens_total", 695, "all unique run-lane tokens", "prior token sharing audit"),
        add("tokens", "run_lane_tokens_shared", 18, "695 unique tokens", "n>=2 samples per token"),
    ]
    denom_list = run_summary["denominators"]
    if isinstance(denom_list, list):
        by_step = {str(d["step"]): d for d in denom_list}
    else:
        by_step = denom_list
    if rows[1]["n"] != int(by_step["has_any_pu"]["n"]):
        raise ValueError("scan denominator mismatch for any PU")
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", default="chr001")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    if args.arm != "chr001":
        raise ValueError("chr001 only")
    out = require_new_directory(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)

    sample = pd.read_csv(
        RUN_ROOT / "batch_pilot/scan_full_r2b/sample_batch_map_r2.tsv", sep="\t"
    )
    if sample["sample"].duplicated().any():
        raise ValueError("duplicate sample in existing scan")
    sample["platform_norm"] = sample["platform"].map(_norm_platform)
    run_summary = read_json(
        RUN_ROOT / "batch_pilot/run_groups_r2b/run_group_analysis_summary_r2.json"
    )

    groups, lane, primary, group_summary = platform_name_audit(sample)
    groups.to_csv(out / "r4_group_platform_audit.tsv", sep="\t", index=False)

    den = build_denominator_summary(sample, lane, primary, groups.loc[groups["audit_level"] == "run_sensitivity"], run_summary)
    # The helper above was given the group frame in place of the sample-level
    # sensitivity frame for counts; recompute the sample totals directly.
    sens = groups.loc[groups["audit_level"] == "run_sensitivity"]
    den.loc[den["audit_layer"].eq("run_sensitivity") & den["item"].eq("eligible"), "n"] = int(sens["n_samples"].sum())
    den.loc[den["audit_layer"].eq("run_sensitivity") & den["item"].eq("comparable_samples"), "n"] = int(
        sens.loc[sens["comparable_n_ge_2"], "n_samples"].sum()
    )
    den.loc[den["audit_layer"].eq("run_sensitivity") & den["item"].eq("eligible_groups"), "n"] = len(sens)
    den.loc[den["audit_layer"].eq("run_sensitivity") & den["item"].eq("comparable_groups"), "n"] = int(
        sens["comparable_n_ge_2"].sum()
    )
    den.to_csv(out / "r4_authoritative_audit.tsv", sep="\t", index=False)

    # Platform denominator table: make the ILLUMINA 16/0/0 sensitivity cells explicit.
    plat = pd.read_csv(
        RUN_ROOT / "batch_pilot/run_groups_r2b/run_group_source_platform_denominators_r2.tsv",
        sep="\t",
    )
    plat["sensitivity_eligible_comparable_exact_lane"] = (
        plat["n_sensitivity_eligible"].astype(str) + "/"
        + plat["n_sensitivity_comparable"].astype(str) + "/"
        + plat["n_exact_lane_comparable"].astype(str)
    )
    plat["included_in_sensitivity_model"] = plat["platform"].isin(["BGISEQ500", "MGISEQ2000"])
    plat.to_csv(out / "r4_sensitivity_platform_denominators.tsv", sep="\t", index=False)

    deprecated = pd.DataFrame([
        {"old_field": "run_lane_primary_eligible", "old_scope": "scan_r2 sample_batch_map_r2.tsv",
         "replacement": "lane_audit eligibility (groups with exact run_lane_combo)", "status": "deprecated; lane audit only"},
        {"old_field": "run_lane_primary_group", "old_scope": "scan_r2 sample_batch_map_r2.tsv",
         "replacement": "lane audit group / r4 group_id for audit_level=lane_audit", "status": "deprecated; not primary"},
        {"old_field": "run_lane_combo_excluding_mixed_run", "old_scope": "scan_r2 group_type",
         "replacement": "audit_level=lane_audit", "status": "deprecated group label"},
        {"old_field": "primary_group_count_ge_2", "old_scope": "scan_r2 batch_availability_r2.json",
         "replacement": "lane_audit group n_ge_2 count (currently 0)", "status": "deprecated; it counted lane groups"},
        {"old_field": "primary_group_sizes", "old_scope": "scan_r2 batch_availability_r2.json",
         "replacement": "lane_audit group sizes", "status": "deprecated; it was lane-level"},
        {"old_field": "run_lane_primary_group_n_ge_2_samples", "old_scope": "scan_r2 batch_availability_r2.json",
         "replacement": "lane_audit samples in n_ge_2 groups (currently 0)", "status": "deprecated; lane-level"},
        {"old_field": "n_platforms_in_group", "old_scope": "scan_r2 comparable_run_groups_r2.tsv",
         "replacement": "n_platform_names_in_group + platform_names_in_group", "status": "deprecated aggregation: distinct platform names, not distinct numeric n_platforms"},
    ])
    deprecated.to_csv(out / "r4_deprecated_fields.tsv", sep="\t", index=False)

    # Deduplicate the two run model test families.
    primary_tests = pd.read_csv(
        RUN_ROOT / "batch_pilot/run_groups_r2b/primary_run_model_tests.tsv", sep="\t"
    )
    sens_tests = pd.read_csv(
        RUN_ROOT / "batch_pilot/run_groups_r2b/sensitivity_complete_run_model_tests.tsv", sep="\t"
    )
    kept_p, dropped_p, sum_p = dedupe_tests(primary_tests, "run_primary")
    kept_s, dropped_s, sum_s = dedupe_tests(sens_tests, "run_sensitivity")
    pd.concat([
        kept_p.assign(family="run_primary"),
        kept_s.assign(family="run_sensitivity"),
    ], ignore_index=True).to_csv(out / "r4_run_model_tests_dedup.tsv", sep="\t", index=False)
    pd.concat([dropped_p.assign(family="run_primary"), dropped_s.assign(family="run_sensitivity")], ignore_index=True).to_csv(
        out / "r4_run_model_tests_dropped_duplicates.tsv", sep="\t", index=False
    )
    run_bh = pd.DataFrame([sum_p, sum_s])
    run_bh.to_csv(out / "r4_run_model_bh_summary.tsv", sep="\t", index=False)

    # Fallback deduplication and fallback raw means with new q.
    fb_tests, fb_dropped, fb_means, fb_old, fb_sum = fallback_tables(RUN_ROOT)
    fb_tests.to_csv(out / "r4_within_abd_platform_tests_dedup.tsv", sep="\t", index=False)
    fb_dropped.to_csv(out / "r4_within_abd_platform_dropped_duplicates.tsv", sep="\t", index=False)
    fb_means.to_csv(out / "r4_within_abd_platform_group_means_with_q.tsv", sep="\t", index=False)

    # Exact equality audit for the AD/GT alias.
    metrics = pd.read_csv(
        RUN_ROOT / "pilot_r1_final/chr001_sample_metrics_macge3_r1.tsv", sep="\t"
    )
    mb = metrics[["ad_missing_rate", "bed_gt_missing_rate"]]
    alias_rows = [
        {"scope": "R1 sample metrics common MAC>=3", "metric_a": REP_METRIC, "metric_b": DUP_METRIC,
         "n_units": int(len(metrics)), "values_identical": bool(
             np.allclose(mb[REP_METRIC], mb[DUP_METRIC], rtol=0, atol=0)
         ),
         "F_p_identical": "not applicable", "r4_action": "descriptive alias; not a model BH test"},
    ]
    for family, df in (("primary", primary_tests), ("sensitivity", sens_tests)):
        pairs = []
        for platform, g in df.groupby("platform"):
            ga = g.loc[g["metric"] == REP_METRIC]
            gb = g.loc[g["metric"] == DUP_METRIC]
            if len(ga) or len(gb):
                pairs.append(assert_eq_pairs(pd.concat([ga, gb]), REP_METRIC, DUP_METRIC, f"{family}/{platform}"))
        alias_rows.append({
            "scope": f"run {family} tests", "metric_a": REP_METRIC, "metric_b": DUP_METRIC,
            "n_units": 2, "values_identical": bool(all(pairs)),
            "F_p_identical": bool(all(pairs)), "r4_action": "dropped from BH; unique finite 11 -> 9"},
        )
    fb_pair = assert_eq_pairs(
        fb_old.loc[fb_old["metric"].isin([REP_METRIC, DUP_METRIC])],
        REP_METRIC, DUP_METRIC, "fallback",
    )
    alias_rows.append({
        "scope": "fallback within ABD platform tests", "metric_a": REP_METRIC, "metric_b": DUP_METRIC,
        "n_units": 1, "values_identical": bool(fb_pair), "F_p_identical": bool(fb_pair),
        "r4_action": "dropped from BH; unique finite 6 -> 5",
    })
    batch_tests = pd.read_csv(
        RUN_ROOT / "batch_pilot/fit_platform_norm_r1/batch_model_tests.tsv", sep="\t"
    )
    bpair = assert_eq_pairs(
        batch_tests.loc[batch_tests["metric"].isin([REP_METRIC, DUP_METRIC])],
        REP_METRIC, DUP_METRIC, "R1 batch",
    )
    alias_rows.append({
        "scope": "R1 batch model tests", "metric_a": REP_METRIC, "metric_b": DUP_METRIC,
        "n_units": 1, "values_identical": bool(bpair), "F_p_identical": bool(bpair),
        "r4_action": "historical; duplicate already documented; no R1 batch BH recomputation",
    })
    pd.DataFrame(alias_rows).to_csv(out / "r4_duplicate_alias_audit.tsv", sep="\t", index=False)

    # R1 power cutpoint and B=999 BH-boundary approximation notes; no rerun.
    bh = read_json(RUN_ROOT / "final_delta_r3/chr001_bh_boundary_summary_r3.json")
    qb = bh["q_boundary"]
    notes = pd.DataFrame([
        {"item": "r1_power_cut_index_used", "value": "9", "detail": "floor(alpha*(B+1)-1), alpha=.01, B=999"},
        {"item": "r1_power_cut_index_exact_for_p_le_alpha", "value": "8",
         "detail": "p=(1+count)/(B+1); p<=.01 allows count<=9, so L_cut is the 9th smallest (0-based index 8)"},
        {"item": "r1_power_cutpoint_status", "value": "one 0.001 p-grid cell too high/permissive",
         "detail": "current index 9 corresponds to p=.011 under no ties; R1 power is approximate, not primary; not recomputed"},
        {"item": "r1_power_possible_common", "value": "68/74", "detail": "R1 power possible sites; descriptive only"},
        {"item": "r1_power_mean_common", "value": "0.9838367779544249", "detail": "R1 power mean; approximate, not primary"},
        {"item": "b999_bh_max_q_le_0.05", "value": str(qb["max_q_le_0.05"]), "detail": "boundary identity; approximate, not primary"},
        {"item": "b999_bh_min_q_gt_0.05", "value": str(qb["min_q_gt_0.05"]), "detail": "boundary identity; approximate, not primary"},
        {"item": "b999_bh_boundary_note", "value": "no q in (0.05,0.06); B=999", "detail": "q classification is locally sensitive; not a primary result"},
    ])
    notes.to_csv(out / "r4_r1_power_bh_notes.tsv", sep="\t", index=False)

    pd.read_csv(RUN_ROOT / "final_delta_r3/chr001_common_mac_bin_summary_r3.tsv", sep="\t").to_csv(
        out / "r4_mac_bin_summary.tsv", sep="\t", index=False
    )

    provenance = pd.DataFrame([
        {"record": "historical_plink_cwd", "value": "20stats.genome/58run_mac_null",
         "detail": "PLINK2 was previously run with this working directory; R4 did not invoke PLINK"},
        {"record": "plink_products_confirmed_under", "value": "20stats.genome/67run_mac_segregation_batch",
         "detail": "pfile/PVAR/PSAM verification products and R1/R2/R3 outputs are in 67run (work/pfile_verify, pilot_r1_final)"},
        {"record": "r4_source_access", "value": "existing 67run TSV/JSON only",
         "detail": "no VCF/BAM/PGEN/PVAR/PSAM/BED read or write"},
        {"record": "r4_reruns", "value": "none",
         "detail": "no PLINK/PVAR/VCF/site test/BAM-header/run-model rerun"},
    ])
    provenance.to_csv(out / "r4_provenance.tsv", sep="\t", index=False)

    final = {
        "scope": "chr001 only; current 90 sites/74 common; R4 table corrections from existing 67run",
        "no_reruns": True,
        "group_summary": group_summary,
        "run_bh": [sum_p, sum_s],
        "fallback": {
            "n_model": int(fb_old.iloc[0]["n"]),
            "before_finite": int(fb_sum["n_finite_before"]),
            "after_finite": int(fb_sum["n_finite_after_unique"]),
            "duplicate_dropped": fb_sum["n_duplicate_finite_dropped"],
            "n_q_le_0_05_unique": fb_sum["n_q_le_0_05_unique"],
            "n_group_rows": fb_sum["n_group_rows"],
            "platforms": int(fb_sum["n_platforms"]),
        },
        "r1_power_note": "cut index off by one 0.001 grid cell; approximate, not primary; no rerun",
        "bh_boundary_note": "B=999 q boundary locally sensitive; approximate, not primary",
        "mac_bins": "unchanged R3 separated bins copied",
    }
    (out / "r4_audit_summary.json").write_text(
        json.dumps(final, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(final, indent=2, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
