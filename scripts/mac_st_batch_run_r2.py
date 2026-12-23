#!/usr/bin/env python3
"""Same-source/same-ploidy PU run-group pilot for chr001.

Only the completed 3,708-sample single-BAM common AABBDD scan (400 reused plus
3,308 newly scanned BAM headers) and the R1 74-site sample metrics are used.
No PLINK, VCF, BAM header or site-test step is repeated in this analysis.

Primary run groups:
  same study source, same ploidy, same RG platform, samples with a parsed PU
  run-lane, one complete run (mixed-run excluded), group size >=2.

Sensitivity groups:
  same study source, same ploidy, same RG platform, parsed PU run-lane,
  stratified by the complete set of runs (multi-run samples retained only in
  their exact complete run-set stratum), group size >=2.

Exact shared run-lane-set groups are reported but all are singletons; run is
therefore the only comparable actual-batch level available in this pilot.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mac_st_batch import (  # noqa: E402
    DEFAULT_PCA_A,
    DEFAULT_PCA_D,
    DEFAULT_V3,
    _bh,
    _norm_platform,
    _tci,
)
from mac_st_guard import (  # noqa: E402
    require_new_directory,
    require_single_chr001,
)

METRICS = [
    "ad_missing_rate", "depth_mean_valid", "single_alt_support_rate",
    "heterozygosity", "low_mac_carrier_rate", "bed_gt_missing_rate",
]


def load_model_data(scan_file: Path, metrics_file: Path, v3_file: Path,
                    pca_a: Path, pca_d: Path) -> pd.DataFrame:
    scan = pd.read_csv(scan_file, sep="\t")
    metrics = pd.read_csv(metrics_file, sep="\t")
    v3 = pd.read_csv(v3_file, sep="\t")
    df = scan.merge(metrics, on="sample", how="inner", suffixes=("_scan", ""))
    if len(df) != len(scan):
        raise ValueError("scan/metrics sample overlap is not complete")
    df = df.merge(v3[["sample", "ploidy", "area_coarse"]], on="sample", how="left")
    for path, prefix in ((pca_a, "A"), (pca_d, "D")):
        pca = pd.read_csv(path, sep="\t")
        df = df.merge(
            pca[["sample"] + [f"PC{i}" for i in range(1, 6)]].rename(
                columns={f"PC{i}": f"{prefix}_PC{i}" for i in range(1, 6)}
            ),
            on="sample", how="left",
        )
    df = df[df["ploidy"] == "AABBDD"].copy()
    if df.empty:
        raise ValueError("no AABBDD samples after merge")
    if df["sample"].duplicated().any():
        raise ValueError("duplicated samples after merge")
    df["platform_norm"] = df["platform"].map(_norm_platform)
    return df


def add_group_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    src = out["study_source"].fillna("").astype(str)
    plat = out["platform_norm"].fillna("").astype(str)
    out["source_platform"] = src + "|" + plat
    has_context = (src.str.len() > 0) & (plat.str.len() > 0)
    combo_ok = out["run_combo_eligible"].fillna(False).astype(bool)
    mixed = out["mixed_run"].fillna(False).astype(bool)
    primary_ok = combo_ok & ~mixed & has_context
    sens_ok = combo_ok & has_context
    out["primary_eligible"] = primary_ok
    out["sensitivity_eligible"] = sens_ok
    out["exact_lane_eligible"] = (
        out["run_lane_primary_eligible"].fillna(False).astype(bool)
        & has_context
    )
    out["primary_group"] = np.where(
        primary_ok, out["source_platform"] + "|" + out["run_combo"].fillna(""), ""
    )
    out["sensitivity_group"] = np.where(
        sens_ok, out["source_platform"] + "|" + out["run_combo"].fillna(""), ""
    )
    out["exact_lane_group"] = np.where(
        out["exact_lane_eligible"],
        out["source_platform"] + "|" + out["run_lane_combo"].fillna(""), ""
    )
    out["single_lane_eligible"] = (
        sens_ok & (out["n_run_lanes"].fillna(0).astype(int) == 1)
    )
    out["single_lane_group"] = np.where(
        out["single_lane_eligible"],
        out["source_platform"] + "|" + out["run_lane_combo"].fillna(""), ""
    )
    for col, size_col, comp_col in (
        ("primary_group", "primary_group_size", "primary_comparable"),
        ("sensitivity_group", "sensitivity_group_size", "sensitivity_comparable"),
        ("exact_lane_group", "exact_lane_group_size", "exact_lane_comparable"),
        ("single_lane_group", "single_lane_group_size", "single_lane_comparable"),
    ):
        valid = out[col].fillna("").astype(str).str.len() > 0
        counts = out.loc[valid, col].value_counts()
        out[size_col] = out[col].map(counts).fillna(0).astype(int)
        out[comp_col] = valid & (out[size_col] >= 2)
    return out


def denominator_rows(df: pd.DataFrame) -> list[dict]:
    rows: list[tuple[str, object, str]] = [
        ("scan_single_bam_common", len(df), "single-BAM common AABBDD scan rows"),
        ("metrics_overlap", len(df), "R1 common-MAC>=3 metrics present"),
        ("has_any_pu", int(df["has_pu"].fillna(False).sum()), "at least one RG PU"),
        ("has_parsed_run_lane", int(df["has_run_lane"].fillna(False).sum()), "at least one parsed PU run-lane"),
        ("has_unparsed_pu", int(df["has_unparsed_pu"].fillna(False).sum()), "PU present without parsed run-lane"),
        ("run_combo_eligible", int(df["run_combo_eligible"].fillna(False).sum()), "parsed, no unparsed PU, single platform/SM"),
        ("mixed_run", int(df["mixed_run"].fillna(False).sum()), "more than one distinct parsed run"),
        ("single_run_combo_eligible", int(((df["run_combo_eligible"].fillna(False)) & (~df["mixed_run"].fillna(False))).sum()), "parsed and exactly one run"),
        ("primary_eligible", int(df["primary_eligible"].sum()), "single run, same source and platform"),
        ("primary_comparable", int(df["primary_comparable"].sum()), "primary groups with n>=2"),
        ("sensitivity_eligible", int(df["sensitivity_eligible"].sum()), "complete run-set eligible, same source and platform"),
        ("sensitivity_comparable", int(df["sensitivity_comparable"].sum()), "complete run-set groups with n>=2"),
        ("mixed_run_in_sensitivity_comparable", int((df["sensitivity_comparable"] & df["mixed_run"]).sum()), "mixed-run samples retained in an exact complete-run-set group with n>=2"),
        ("exact_lane_eligible", int(df["exact_lane_eligible"].sum()), "single complete run (mixed excluded), exact run-lane set eligible"),
        ("exact_lane_comparable", int(df["exact_lane_comparable"].sum()), "exact run-lane-set groups with n>=2"),
        ("single_lane_parsed", int(df["single_lane_eligible"].sum()), "parsed samples with exactly one run-lane token"),
        ("single_lane_comparable", int(df["single_lane_comparable"].sum()), "exact single-lane groups with n>=2"),
        ("primary_model_n", int(df["primary_comparable"].sum()), "primary comparable samples (all covariates complete)"),
        ("sensitivity_model_n", int(df["sensitivity_comparable"].sum()), "sensitivity comparable samples (all covariates complete)"),
    ]
    return [{"step": s, "n": n, "definition": d} for s, n, d in rows]


def source_platform_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    work = df.assign(
        platform_label=df["platform_norm"].fillna("").replace("", "missing"),
    )
    for (source, platform), sub in work.groupby(["study_source", "platform_label"], dropna=False):
        rows.append({
            "study_source": source,
            "platform": platform,
            "n_single_bam_common": len(sub),
            "n_any_pu": int(sub["has_pu"].fillna(False).sum()),
            "n_parsed_pu": int(sub["has_run_lane"].fillna(False).sum()),
            "n_primary_eligible": int(sub["primary_eligible"].sum()),
            "n_primary_comparable": int(sub["primary_comparable"].sum()),
            "n_sensitivity_eligible": int(sub["sensitivity_eligible"].sum()),
            "n_sensitivity_comparable": int(sub["sensitivity_comparable"].sum()),
            "n_exact_lane_comparable": int(sub["exact_lane_comparable"].sum()),
        })
    return pd.DataFrame(rows).sort_values(["study_source", "platform"], kind="mergesort")


def group_table(df: pd.DataFrame, family: str, group_col: str) -> pd.DataFrame:
    eligible_col = "primary_eligible" if family == "primary" else "sensitivity_eligible"
    sub = df[df[eligible_col]].copy()
    # Group key is source/platform/run-combo; the model also uses source|platform|run-combo.
    keys = ["study_source", "platform_norm", "run_combo", group_col]
    rows = []
    for key, g in sub.groupby(keys, dropna=False, sort=True):
        source, platform, run_combo, group = key
        rows.append({
            "family": family,
            "study_source": source,
            "platform": platform,
            "run_combo": run_combo,
            "group": group,
            "n_samples": int(len(g)),
            "n_mixed_run": int(g["mixed_run"].fillna(False).sum()),
            "n_single_run": int((~g["mixed_run"].fillna(False)).sum()),
            "n_multi_run": int(g["mixed_run"].fillna(False).sum()),
            "n_multi_lane_samples": int((g["n_run_lanes"].fillna(0).astype(int) > 1).sum()),
            "min_run_lanes": int(g["n_run_lanes"].min()),
            "max_run_lanes": int(g["n_run_lanes"].max()),
            "comparable_n_ge_2": bool(len(g) >= 2),
        })
    return (
        pd.DataFrame(rows)
        .sort_values(["family", "study_source", "platform", "n_samples", "run_combo"],
                     ascending=[True, True, True, False, True], kind="mergesort")
    )


def exact_lane_group_table(df: pd.DataFrame) -> pd.DataFrame:
    sub = df[df["exact_lane_eligible"]].copy()
    rows = []
    for (source, platform, tokens), g in sub.groupby(
        ["study_source", "platform_norm", "run_lane_combo"], dropna=False, sort=True
    ):
        rows.append({
            "study_source": source,
            "platform": platform,
            "run_lane_combo": tokens,
            "n_samples": int(len(g)),
            "n_multi_lane_samples": int((g["n_run_lanes"].fillna(0).astype(int) > 1).sum()),
            "comparable_n_ge_2": bool(len(g) >= 2),
        })
    return pd.DataFrame(rows)


def token_sharing_table(df: pd.DataFrame) -> pd.DataFrame:
    counts: dict[str, int] = {}
    for row in df.loc[df["has_run_lane"].fillna(False).astype(bool)].itertuples(index=False):
        if pd.isna(row.run_lane_combo):
            continue
        for token in str(row.run_lane_combo).split(";"):
            if token and token != "nan":
                counts[token] = counts.get(token, 0) + 1
    return pd.DataFrame(
        [{"run_lane_token": t, "n_samples": int(n), "shared_n_ge_2": bool(n >= 2)}
         for t, n in sorted(counts.items())]
    )


def _fit_family(
    df: pd.DataFrame, family: str, group_col: str, out_prefix: str,
    out_dir: Path, min_group: int, metrics: list[str],
) -> tuple[list[dict], dict]:
    eligible_col = "primary_eligible" if family == "primary" else "sensitivity_eligible"
    comparable_col = "primary_comparable" if family == "primary" else "sensitivity_comparable"
    fam = df[df[comparable_col]].copy()
    pc_cols = [f"A_PC{i}" for i in range(1, 6)] + [f"D_PC{i}" for i in range(1, 6)]
    cov_cols = pc_cols + ["coverage", "area_coarse"]
    excluded = {
        "n_eligible": int(df[eligible_col].sum()),
        "n_comparable_groups_ge_2": int(fam.shape[0]),
        "missing_covariates": int(fam[cov_cols].isna().any(axis=1).sum()),
    }
    fam = fam[fam[cov_cols].notna().all(axis=1)].copy()
    if fam.empty:
        raise ValueError("no model-complete samples for {}".format(family))
    area_counts = fam["area_coarse"].value_counts()
    rare_area = sorted(area_counts[area_counts < min_group].index.astype(str))
    fam["area_model"] = np.where(
        fam["area_coarse"].astype(str).isin(rare_area), "Other",
        fam["area_coarse"].astype(str),
    )
    base_terms = " + ".join(pc_cols) + " + coverage + C(area_model)"
    tests: list[dict] = []
    coefs: list[dict] = []
    summaries: list[dict] = []
    platform_meta = []
    for platform, sub0 in fam.groupby("platform_norm", dropna=False, sort=True):
        sub = sub0.copy()
        group_levels = int(sub[group_col].nunique())
        n = int(len(sub))
        platform_meta.append({
            "platform": platform,
            "n": n,
            "group_levels": group_levels,
            "group_size_min": int(sub[group_col].value_counts().min()) if n else 0,
            "group_size_max": int(sub[group_col].value_counts().max()) if n else 0,
            "model_status": "ok",
        })
        for metric in metrics:
            work = sub[[group_col, "area_model", "coverage"] + pc_cols + [metric]].dropna().copy()
            work = work.rename(columns={group_col: "batch"})
            if len(work) < 20 or work["batch"].nunique() < 2:
                tests.append({
                    "family": family,
                    "platform": platform,
                    "metric": metric,
                    "n": int(len(work)),
                    "batch_levels": int(work["batch"].nunique()),
                    "F": math.nan, "p": math.nan,
                    "df_num": math.nan, "df_denom": math.nan,
                    "status": "skipped_small_or_one_group",
                })
                continue
            if work[metric].nunique(dropna=True) <= 1:
                tests.append({
                    "family": family,
                    "platform": platform,
                    "metric": metric,
                    "n": int(len(work)),
                    "batch_levels": int(work["batch"].nunique()),
                    "F": math.nan, "p": math.nan,
                    "df_num": math.nan, "df_denom": math.nan,
                    "status": "degenerate_zero_variance",
                })
                continue
            for group, g in work.groupby("batch", sort=True):
                n_g, mean_g, lo_g, hi_g = _tci(g[metric].to_numpy())
                summaries.append({
                    "family": family,
                    "platform": platform,
                    "group": group,
                    "metric": metric,
                    "n": n_g,
                    "mean": mean_g,
                    "ci_low": lo_g,
                    "ci_high": hi_g,
                })
            formula_full = f"{metric} ~ C(batch) + {base_terms}"
            formula_red = f"{metric} ~ {base_terms}"
            try:
                full = smf.ols(formula_full, data=work).fit()
                red = smf.ols(formula_red, data=work).fit()
                fval, pval, df_diff = full.compare_f_test(red)
                if not (math.isfinite(float(fval)) and math.isfinite(float(pval))):
                    tests.append({
                        "family": family,
                        "platform": platform,
                        "metric": metric,
                        "n": int(full.nobs),
                        "batch_levels": int(work["batch"].nunique()),
                        "F": math.nan, "p": math.nan,
                        "df_num": math.nan, "df_denom": math.nan,
                        "status": "degenerate_nonfinite_F",
                    })
                    continue
                tests.append({
                    "family": family,
                    "platform": platform,
                    "metric": metric,
                    "n": int(full.nobs),
                    "batch_levels": int(work["batch"].nunique()),
                    "F": float(fval),
                    "p": float(pval),
                    "df_num": float(df_diff),
                    "df_denom": float(full.df_resid),
                    "status": "ok",
                })
                for term, coef in full.params.items():
                    if "batch" not in str(term):
                        continue
                    ci = full.conf_int().loc[term]
                    coefs.append({
                        "family": family,
                        "platform": platform,
                        "metric": metric,
                        "term": str(term),
                        "coef": float(coef),
                        "ci_low": float(ci.iloc[0]),
                        "ci_high": float(ci.iloc[1]),
                        "p": float(full.pvalues[term]),
                    })
            except Exception as exc:  # noqa: BLE001
                tests.append({
                    "family": family,
                    "platform": platform,
                    "metric": metric,
                    "n": int(len(work)),
                    "batch_levels": int(work["batch"].nunique()),
                    "F": math.nan, "p": math.nan,
                    "df_num": math.nan, "df_denom": math.nan,
                    "status": "error:{}:{}".format(type(exc).__name__, exc),
                })
    tests_df = pd.DataFrame(tests)
    tests_df["q_bh_family"] = np.nan
    valid = np.isfinite(tests_df["p"].to_numpy())
    if valid.any():
        tests_df.loc[valid, "q_bh_family"] = _bh(
            tests_df.loc[valid, "p"].to_numpy()
        )
    tests_df["q_bh_within_platform"] = np.nan
    for _, idx in tests_df.groupby("platform").groups.items():
        valid_idx = np.isfinite(tests_df.loc[idx, "p"].to_numpy())
        if valid_idx.any():
            selected = list(idx[valid_idx])
            tests_df.loc[selected, "q_bh_within_platform"] = _bh(
                tests_df.loc[selected, "p"].to_numpy()
            )
    tests_df.to_csv(out_dir / f"{out_prefix}_model_tests.tsv", sep="\t", index=False)
    pd.DataFrame(coefs).to_csv(
        out_dir / f"{out_prefix}_model_coefficients.tsv", sep="\t", index=False
    )
    pd.DataFrame(summaries).to_csv(
        out_dir / f"{out_prefix}_group_metric_summary.tsv", sep="\t", index=False
    )
    meta = {
        "family": family,
        "group_type": (
            "single_run_excluding_mixed_run" if family == "primary"
            else "complete_run_set_including_same_set_mixed_run"
        ),
        "excluded": excluded,
        "n_model": int(len(fam)),
        "n_groups": int(fam[group_col].nunique()),
        "group_size_min": int(fam[group_col].value_counts().min()),
        "group_size_max": int(fam[group_col].value_counts().max()),
        "rare_area_collapsed": rare_area,
        "covariates": pc_cols + ["coverage", "area_model"],
        "platform_models": platform_meta,
    }
    return tests_df, meta


def analysis_main(args) -> int:
    require_single_chr001([args.arm])
    out = require_new_directory(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    df = load_model_data(
        args.scan_dir / "sample_batch_map_r2.tsv", args.metrics,
        args.v3_meta, args.pca_a, args.pca_d,
    )
    df = add_group_columns(df)
    df.to_csv(out / "sample_run_groups_r2.tsv", sep="\t", index=False)
    pd.DataFrame(denominator_rows(df)).to_csv(
        out / "run_group_denominators_r2.tsv", sep="\t", index=False
    )
    source_platform_table(df).to_csv(
        out / "run_group_source_platform_denominators_r2.tsv", sep="\t", index=False
    )
    primary_groups = group_table(df, "primary", "primary_group")
    sensitivity_groups = group_table(df, "sensitivity", "sensitivity_group")
    primary_groups.to_csv(out / "primary_run_groups_r2.tsv", sep="\t", index=False)
    sensitivity_groups.to_csv(
        out / "sensitivity_complete_run_groups_r2.tsv", sep="\t", index=False
    )
    exact_lane_group_table(df).to_csv(
        out / "exact_run_lane_groups_r2.tsv", sep="\t", index=False
    )
    token_sharing_table(df).to_csv(
        out / "run_lane_token_sharing_corrected_r2.tsv", sep="\t", index=False
    )

    primary_tests, primary_meta = _fit_family(
        df, "primary", "primary_group", "primary_run", out, args.min_group, METRICS
    )
    sens_tests, sens_meta = _fit_family(
        df, "sensitivity", "sensitivity_group", "sensitivity_complete_run",
        out, args.min_group, METRICS,
    )

    def _test_summary(tests: list[dict]) -> dict:
        td = pd.DataFrame(tests)
        ok = td["status"].eq("ok") if "status" in td else pd.Series(False, index=td.index)
        p = pd.to_numeric(td["p"], errors="coerce")
        qf = pd.to_numeric(td["q_bh_family"], errors="coerce")
        qp = pd.to_numeric(td["q_bh_within_platform"], errors="coerce")
        return {
            "n_tests_attempted": int(len(td)),
            "n_tests_ok": int(ok.sum()),
            "n_p_le_0_05": int((p <= 0.05).sum()),
            "n_q_family_le_0_05": int((qf <= 0.05).sum()),
            "n_q_within_platform_le_0_05": int((qp <= 0.05).sum()),
            "bh_family_tests": int(p.notna().sum()),
            "bh_within_platform_tests": int(p.notna().sum()),
        }

    exact_groups = exact_lane_group_table(df)
    exact_lane_n_ge2 = int(exact_groups.loc[exact_groups["comparable_n_ge_2"]].shape[0])
    summary = {
        "scope": "chr001 only; common AABBDD; single-BAM; actual PU run groups within source and platform",
        "scan_dir": str(args.scan_dir),
        "metrics_file": str(args.metrics),
        "scan_rows": int(len(df)),
        "metrics_n_sites": sorted({int(v) for v in df["n_sites"].dropna().unique()}),
        "denominators": denominator_rows(df),
        "source_platform_denominators": source_platform_table(df).to_dict("records"),
        "primary": {
            **primary_meta,
            "definition": "same study source/ploidy/platform; parsed PU; one complete run; mixed-run excluded; exact complete-lane set no shared group, run level used; group n>=2 required",
            "test_summary": _test_summary(primary_tests),
        },
        "sensitivity": {
            **sens_meta,
            "definition": "same study source/ploidy/platform; parsed PU; complete run set (multi-run retained in its exact complete set); group n>=2 required",
            "test_summary": _test_summary(sens_tests),
        },
        "exact_run_lane_groups": {
            "n_groups_total": int(len(exact_groups)),
            "n_groups_n_ge_2": exact_lane_n_ge2,
            "n_samples_in_groups_n_ge_2": int(exact_groups.loc[exact_groups["comparable_n_ge_2"], "n_samples"].sum()) if exact_lane_n_ge2 else 0,
        },
        "only_source_with_parsed_pu": sorted(
            df.loc[df["has_run_lane"].fillna(False), "study_source"].astype(str).unique()
        ),
        "samples_in_r1_metrics": int(df["n_sites"].notna().sum()),
        "model_note": "OLS within platform; metric ~ run-group + A/D PC1-5 + coverage + C(area_model); run-group F-test full vs reduced; BH reported both across all platform x metric tests in a family and within platform.",
        "limitations": [
            "PU-parsed run-lane groups exist only in study source ABD; HZNU/Nature/203 have no parsed PU in the full single-BAM common set.",
            "Every exact shared run-lane-set group is a singleton, and every single-lane token is unique; only run-level groups are comparable.",
            "Run is nested inside platform in this PU subset; models are therefore fitted within platform and do not test platform effects.",
            "No study-source or platform effect is estimated here; platform/study fits remain the separate R1 output.",
            "Group sizes are 2-4; global run F-tests have limited per-group precision.",
            "Samples with multiple BAMs were not scanned or included in this run-lane pilot.",
        ],
    }
    (out / "run_group_analysis_summary_r2.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "primary": _test_summary(primary_tests),
        "sensitivity": _test_summary(sens_tests),
        "exact_lane_groups_n_ge_2": exact_lane_n_ge2,
        "n_primary": primary_meta["n_model"],
        "n_sensitivity": sens_meta["n_model"],
    }, indent=2), flush=True)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scan-dir", type=Path, required=True)
    ap.add_argument("--metrics", type=Path, required=True)
    ap.add_argument("--arm", default="chr001", help="chr001 only")
    ap.add_argument("--v3-meta", type=Path, default=Path(DEFAULT_V3))
    ap.add_argument("--pca-a", type=Path, default=Path(DEFAULT_PCA_A))
    ap.add_argument("--pca-d", type=Path, default=Path(DEFAULT_PCA_D))
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--min-group", type=int, default=10)
    args = ap.parse_args(argv)
    return analysis_main(args)


if __name__ == "__main__":
    raise SystemExit(main())
