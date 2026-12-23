#!/usr/bin/env python3
"""Final chr001-only delta: 74-site MAC bins, BH audit and batch context.

Uses only the already-authoritative chr001 R1 site table/metrics and existing
BAM-header scans.  It never reads or writes VCF/TBI/PVAR/BED/BAM sources, never
reruns PLINK, PVAR, VCF extraction, GT checks or site tests, and never touches
other chromosomes/arms.

New outputs are confined to a new directory below 67run.  The old R1/R2
outputs are read/reused and not modified.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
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
    RUN_ROOT,
    require_new_directory,
    require_single_chr001,
)

METRICS = [
    "ad_missing_rate", "depth_mean_valid", "single_alt_support_rate",
    "heterozygosity", "low_mac_carrier_rate", "bed_gt_missing_rate",
]
BIN_ORDER = ["3", "4", "5-9", "10-19", "20-49", "50+"]
PC_COLS = [f"A_PC{i}" for i in range(1, 6)] + [f"D_PC{i}" for i in range(1, 6)]
R1_BASE = " + ".join(PC_COLS) + " + coverage + C(area_model) + C(study_source)"
R1_FORMULA_FULL = f"metric ~ C(batch) + {R1_BASE}"
R1_FORMULA_REDUCED = f"metric ~ {R1_BASE}"
FALLBACK_BASE = " + ".join(PC_COLS) + " + coverage + C(area_model)"
FALLBACK_FORMULA_FULL = f"metric ~ C(platform_norm) + {FALLBACK_BASE}"
FALLBACK_FORMULA_REDUCED = f"metric ~ {FALLBACK_BASE}"


def mac_bin(mac: int) -> str:
    if mac == 3:
        return "3"
    if mac == 4:
        return "4"
    if 5 <= mac <= 9:
        return "5-9"
    if 10 <= mac <= 19:
        return "10-19"
    if 20 <= mac <= 49:
        return "20-49"
    if mac >= 50:
        return "50+"
    raise ValueError("MAC below 3 cannot be binned: {}".format(mac))


def load_common_sites(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    sites = pd.read_csv(path, sep="\t")
    require_single_chr001(sorted(sites["arm"].unique()))
    if len(sites) != 90 or sites["id"].nunique() != 90:
        raise ValueError("expected exactly the current 90 chr001 sites")
    common = sites.loc[sites["common_mac_ge3"].astype(bool)].copy()
    if len(common) != 74 or not common["common_testable"].astype(bool).all():
        raise ValueError("expected 74 retained and testable common sites")
    common["mac_bin"] = [mac_bin(int(v)) for v in common["common_mac"]]
    if set(common["mac_bin"]) - set(BIN_ORDER):
        raise ValueError("unexpected MAC bin")
    common["rank"] = np.arange(1, len(common) + 1)
    return sites, common


def bin_summary(common: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for label in BIN_ORDER:
        x = common.loc[common["mac_bin"] == label]
        n = len(x)
        total_cells = int(x["common_n_total"].sum())
        missing = int(x["common_n_ad_missing"].sum())
        rows.append({
            "mac_bin": label,
            "n_sites": n,
            "n_testable": int(x["common_testable"].sum()),
            "n_p_le_0.01": int((x["common_p"] <= 0.01).sum()),
            "n_q_le_0.05": int((x["common_q"] <= 0.05).sum()),
            "n_p_and_q": int(((x["common_p"] <= 0.01) & (x["common_q"] <= 0.05)).sum()),
            "n_sites_p_gt_0.01": int((x["common_p"] > 0.01).sum()),
            "n_sites_q_gt_0.05": int((x["common_q"] > 0.05).sum()),
            "n_total_cells": total_cells,
            "n_valid_ad_cells": int(x["common_n_valid_ad"].sum()),
            "n_positive_depth_cells": int(x["common_n_positive_depth"].sum()),
            "n_ad_missing_cells": missing,
            "ad_missing_rate": (missing / total_cells) if total_cells else math.nan,
            "mean_valid_ad_per_site": float(x["common_n_valid_ad"].mean()) if n else math.nan,
            "mean_positive_depth_per_site": float(x["common_n_positive_depth"].mean()) if n else math.nan,
            "n_gt_missing_ad_present_cells": int(x["common_n_gt_missing_ad_present"].sum()),
            "n_gt_present_ad_missing_cells": int(x["common_n_gt_present_ad_missing"].sum()),
            "n_gt_missing_ad_missing_cells": int(x["common_n_gt_missing_ad_missing"].sum()),
            "n_zero_depth_ad_present_cells": int(x["common_n_zero_depth_ad_present"].sum()),
            "n_gt_code4_cells": int(x["common_n_gt_code4"].sum()),
            "n_carrier_alt_cells": int(x["common_n_carrier_alt"].sum()),
            "n_subgenome_A": int((x["subgenome"] == "A").sum()),
            "n_subgenome_B": int((x["subgenome"] == "B").sum()),
        })
    return pd.DataFrame(rows)


def bh_boundary(common: pd.DataFrame, b_null: int, b_power: int) -> tuple[dict, pd.DataFrame]:
    c = common.sort_values("common_p", kind="mergesort").reset_index(drop=True)
    m = len(c)
    c["rank"] = np.arange(1, m + 1)
    p = c["common_p"].to_numpy(dtype=float)
    q_calc = _bh(p)
    if np.max(np.abs(q_calc - c["common_q"].to_numpy(dtype=float))) > 1e-12:
        raise ValueError("BH q values do not match the stored R1 common_q")
    c["mc_se_p_approx"] = np.sqrt(
        np.clip(p * (1.0 - p), 0.0, None) / (b_null + 1.0)
    )
    c["mc_se_q_approx"] = c["mc_se_p_approx"] * m / c["rank"]
    c["p_critical_at_rank"] = 0.05 * c["rank"] / m
    c["q_margin_to_0.05"] = c["common_q"] - 0.05
    c["near_p_boundary"] = c["common_p"].between(0.006, 0.014)
    c["near_q_boundary"] = c["common_q"].between(0.03, 0.08)
    c["q_le_0.05"] = c["common_q"] <= 0.05
    c["p_le_0.01"] = c["common_p"] <= 0.01

    le = c.loc[c["common_q"] <= 0.05].iloc[-1]
    gt = c.loc[c["common_q"] > 0.05].iloc[0]

    def local_steps(row: pd.Series, direction: str) -> dict:
        p0 = float(row["common_p"])
        rank = int(row["rank"])
        pcrit = float(row["p_critical_at_rank"])
        if direction == "increase":
            steps = max(0, math.floor((pcrit - p0) / 0.001) + 1)
            p_new = p0 + steps * 0.001
            q_new = min(1.0, p_new * m / rank)
            return {
                "direction": "p increase to fail q<=0.05",
                "steps_001": steps,
                "p_new": p_new,
                "q_if_at_same_rank": q_new,
            }
        steps = max(0, math.ceil((p0 - pcrit) / 0.001))
        p_new = p0 - steps * 0.001
        q_new = min(1.0, p_new * m / rank)
        return {
            "direction": "p decrease to pass q<=0.05",
            "steps_001": steps,
            "p_new": p_new,
            "q_if_at_same_rank": q_new,
        }

    p_le = c.loc[c["common_p"] <= 0.01].iloc[-1]
    p_gt = c.loc[c["common_p"] > 0.01].iloc[0]
    summary = {
        "scope": "chr001 current 90 sites; common AABBDD retained MAC>=3, 74 sites",
        "b_null": int(b_null),
        "b_power": int(b_power),
        "p_grid": 0.001,
        "bh_m_tests": int(m),
        "q_target": 0.05,
        "p_target": 0.01,
        "n_p_le_0.01": int((c["common_p"] <= 0.01).sum()),
        "n_q_le_0.05": int((c["common_q"] <= 0.05).sum()),
        "p_boundary": {
            "max_p_le_0.01": float(p_le["common_p"]),
            "site_max_p_le_0.01": str(p_le["id"]),
            "min_p_gt_0.01": float(p_gt["common_p"]),
            "site_min_p_gt_0.01": str(p_gt["id"]),
            "p_gap": float(p_gt["common_p"] - p_le["common_p"]),
        },
        "q_boundary": {
            "max_q_le_0.05": float(le["common_q"]),
            "site_max_q_le_0.05": str(le["id"]),
            "mac_max_q_le_0.05": int(le["common_mac"]),
            "rank_max_q_le_0.05": int(le["rank"]),
            "p_of_max_q_le_0.05": float(le["common_p"]),
            "critical_p_at_rank": float(le["p_critical_at_rank"]),
            "p_distance_to_critical": float(le["p_critical_at_rank"] - le["common_p"]),
            "min_q_gt_0.05": float(gt["common_q"]),
            "site_min_q_gt_0.05": str(gt["id"]),
            "mac_min_q_gt_0.05": int(gt["common_mac"]),
            "rank_min_q_gt_0.05": int(gt["rank"]),
            "p_of_min_q_gt_0.05": float(gt["common_p"]),
            "critical_p_at_next_rank": float(gt["p_critical_at_rank"]),
            "q_gap": float(gt["common_q"] - le["common_q"]),
            "q_between_0.05_and_0.06": int(
                ((c["common_q"] > 0.05) & (c["common_q"] < 0.06)).sum()
            ),
            "local_sensitivity_max_q_le": local_steps(le, "increase"),
            "local_sensitivity_min_q_gt": local_steps(gt, "decrease"),
        },
        "mc_standard_error_approx": {
            "boundary_site_max_q_le_p_se": float(le["mc_se_p_approx"]),
            "boundary_site_max_q_le_q_se": float(le["mc_se_q_approx"]),
            "boundary_site_min_q_gt_p_se": float(gt["mc_se_p_approx"]),
            "boundary_site_min_q_gt_q_se": float(gt["mc_se_q_approx"]),
            "note": "Plug-in binomial MC SE with B=999; not a formal CI; BH ranks can move.",
        },
        "subgenome_counts": {
            "A": int((common["subgenome"] == "A").sum()),
            "B": int((common["subgenome"] == "B").sum()),
        },
        "definition": "BH q computed once over the 74 testable common sites (m=74), then summarized by MAC bin; q is not recomputed within bins.",
        "stability_note": "B=999 gives 0.001 p lattice; the largest q<=0.05 is 0.048186 and the next q is 0.062227. The borderline site requires two more null-exceedance counts to flip; local q sensitivity is within MC noise.",
    }
    cols = [
        "rank", "id", "chrom", "pos", "subgenome", "split", "mac_bin", "common_mac",
        "common_p", "common_q", "p_critical_at_rank", "q_margin_to_0.05",
        "p_le_0.01", "q_le_0.05", "near_p_boundary", "near_q_boundary",
        "mc_se_p_approx", "mc_se_q_approx",
    ]
    return summary, c[cols]


def ad_definition(common: pd.DataFrame) -> dict:
    total = int(common["common_n_total"].sum())
    valid = int(common["common_n_valid_ad"].sum())
    missing = int(common["common_n_ad_missing"].sum())
    pos = int(common["common_n_positive_depth"].sum())
    return {
        "common_panel": "AABBDD common samples, 5,036 per site",
        "n_sites": int(len(common)),
        "n_total_cells": total,
        "n_valid_ad_cells": valid,
        "n_positive_depth_cells": pos,
        "n_ad_missing_cells": missing,
        "ad_missing_rate": missing / total,
        "n_gt_missing_ad_present_cells": int(common["common_n_gt_missing_ad_present"].sum()),
        "n_gt_present_ad_missing_cells": int(common["common_n_gt_present_ad_missing"].sum()),
        "n_gt_missing_ad_missing_cells": int(common["common_n_gt_missing_ad_missing"].sum()),
        "n_zero_depth_ad_present_cells": int(common["common_n_zero_depth_ad_present"].sum()),
        "n_gt_code4_cells": int(common["common_n_gt_code4"].sum()),
        "n_carrier_alt_cells": int(common["common_n_carrier_alt"].sum()),
        "definition": (
            "All AD-present cells are used, regardless of GT, including GT "
            "non-carriers; AD is REF+ALT depth.  AD-absent cells are excluded, "
            "never zero-filled.  Depth=0 with AD present is tracked but not "
            "testable; for these 74 sites it is 0 cells.  GT-missing with AD "
            "present would be retained in AD; for these 74 sites it is 0 cells."
        ),
    }


def load_table(scan_file, metrics_file, v3_file, pca_a, pca_d) -> pd.DataFrame:
    scan = pd.read_csv(scan_file, sep="\t")
    metrics = pd.read_csv(metrics_file, sep="\t")
    v3 = pd.read_csv(v3_file, sep="\t")
    df = scan.merge(metrics, on="sample", how="inner", suffixes=("_scan", ""))
    if len(df) != len(scan) or df["sample"].duplicated().any():
        raise ValueError("scan/metrics overlap or sample duplication")
    df = df.merge(
        v3[["sample", "ploidy", "area_coarse"]], on="sample", how="left"
    )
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
    df["platform_norm"] = df["platform"].map(_norm_platform)
    return df


def r1_final_frame(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    excluded = {}
    base_n = len(df)
    mask = df["platform_norm"].fillna("").astype(str).str.len() > 0
    excluded["missing_platform"] = int((~mask).sum())
    x = df.loc[mask].copy()
    keep = (
        (x["n_bams"] == 1)
        & (~x["multi_platform"].astype(bool))
        & (~x["multi_sm"].astype(bool))
    )
    excluded["multi_source_or_multi_batch"] = int((~keep).sum())
    x = x.loc[keep].copy()
    cov = PC_COLS + ["coverage", "area_coarse"]
    excluded["missing_covariate"] = int(x[cov].isna().any(axis=1).sum())
    x = x.loc[x[cov].notna().all(axis=1)].copy()
    excluded["n_start"] = int(base_n)
    excluded["n_final"] = int(len(x))
    return x, excluded


def add_area_model(df: pd.DataFrame, min_group: int) -> tuple[pd.DataFrame, list[str]]:
    out = df.copy()
    counts = out["area_coarse"].value_counts()
    rare = sorted(counts[counts < min_group].index.tolist())
    out["area_model"] = np.where(out["area_coarse"].isin(rare), "Other", out["area_coarse"])
    return out, rare


def fit_family(df: pd.DataFrame, batch_col: str, labels: list[str],
               out: Path, prefix: str, min_group: int) -> tuple[dict, pd.DataFrame]:
    x, rare = add_area_model(df, min_group)
    rows, means, coef_rows = [], [], []
    for metric in METRICS:
        sub = x[
            [batch_col, "area_model", "coverage"] + PC_COLS + [metric]
        ].dropna().copy()
        if len(sub) < 20 or sub[batch_col].nunique() < 2:
            rows.append({
                "metric": metric, "n": len(sub), "levels": int(sub[batch_col].nunique()),
                "F": math.nan, "p": math.nan, "q": math.nan,
                "df_num": math.nan, "df_denom": math.nan, "status": "insufficient",
            })
            continue
        for b, g in sub.groupby(batch_col):
            n, mean, lo, hi = _tci(g[metric].to_numpy())
            means.append({
                "metric": metric, "group": str(b), "n": int(n),
                "mean": mean, "ci_low": lo, "ci_high": hi,
            })
        full = smf.ols(f"{metric} ~ C({batch_col}) + " + FALLBACK_BASE, data=sub).fit()
        red = smf.ols(f"{metric} ~ " + FALLBACK_BASE, data=sub).fit()
        fval, pval, df_diff = full.compare_f_test(red)
        rows.append({
            "metric": metric, "n": int(full.nobs), "levels": int(sub[batch_col].nunique()),
            "F": float(fval), "p": float(pval), "q": math.nan,
            "df_num": float(df_diff), "df_denom": float(full.df_resid), "status": "ok",
        })
        for term, coef in full.params.items():
            if batch_col not in str(term):
                continue
            ci = full.conf_int().loc[term]
            coef_rows.append({
                "metric": metric, "term": str(term), "coef": float(coef),
                "ci_low": float(ci.iloc[0]), "ci_high": float(ci.iloc[1]),
                "p": float(full.pvalues[term]),
            })
    tests = pd.DataFrame(rows)
    tests["q"] = _bh(tests["p"].to_numpy())
    pd.DataFrame(means).to_csv(out / f"{prefix}_group_means.tsv", sep="\t", index=False)
    pd.DataFrame(coef_rows).to_csv(out / f"{prefix}_coefficients.tsv", sep="\t", index=False)
    tests.to_csv(out / f"{prefix}_tests.tsv", sep="\t", index=False)
    summary = {
        "batch_col": batch_col,
        "formula_full": f"metric ~ C({batch_col}) + {FALLBACK_BASE}",
        "formula_reduced": f"metric ~ {FALLBACK_BASE}",
        "n_model": int(len(x)),
        "group_counts": x[batch_col].value_counts().sort_index().to_dict(),
        "rare_area_collapsed": rare,
        "metrics": METRICS,
        "test_summary": {
            "n_tests_attempted": int(len(tests)),
            "n_tests_ok": int((tests["status"] == "ok").sum()),
            "n_p_le_0_05": int((tests["p"] <= 0.05).sum()),
            "n_q_le_0_05": int((tests["q"] <= 0.05).sum()),
        },
    }
    return summary, tests


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", default="chr001")
    ap.add_argument("--sites", type=Path, default=RUN_ROOT / "pilot_r1_final/chr001_sites_results_r1.tsv")
    ap.add_argument("--metrics", type=Path, default=RUN_ROOT / "pilot_r1_final/chr001_sample_metrics_macge3_r1.tsv")
    ap.add_argument("--scan-r1", type=Path, default=RUN_ROOT / "batch_pilot/scan/sample_batch_map.tsv")
    ap.add_argument("--scan-full", type=Path, default=RUN_ROOT / "batch_pilot/scan_full_r2b/sample_batch_map_r2.tsv")
    ap.add_argument("--r1-summary", type=Path, default=RUN_ROOT / "pilot_r1_final/chr001_summary_r1.json")
    ap.add_argument("--r1-fit-dir", type=Path, default=RUN_ROOT / "batch_pilot/fit_platform_norm_r1")
    ap.add_argument("--r2-summary", type=Path, default=RUN_ROOT / "batch_pilot/run_groups_r2b/run_group_analysis_summary_r2.json")
    ap.add_argument("--v3-meta", type=Path, default=Path(DEFAULT_V3))
    ap.add_argument("--pca-a", type=Path, default=Path(DEFAULT_PCA_A))
    ap.add_argument("--pca-d", type=Path, default=Path(DEFAULT_PCA_D))
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--min-group", type=int, default=10)
    args = ap.parse_args(argv)

    if args.arm != "chr001":
        raise ValueError("chr001 only")
    out = require_new_directory(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)

    sites, common = load_common_sites(args.sites)
    # Site-level audit table.
    site_cols = [
        "arm", "subgenome", "split", "chrom", "pos", "id", "ref", "alt",
        "common_mac", "mac_bin", "common_testable", "common_p", "common_q",
        "common_n_total", "common_n_valid_ad", "common_n_positive_depth",
        "common_n_ad_missing", "common_n_gt_missing_ad_present",
        "common_n_gt_present_ad_missing", "common_n_gt_missing_ad_missing",
        "common_n_zero_depth_ad_present", "common_n_carrier_alt",
    ]
    common[site_cols].to_csv(out / "chr001_common_mac_bin_sites_r3.tsv", sep="\t", index=False)

    bins = bin_summary(common)
    bins.to_csv(out / "chr001_common_mac_bin_summary_r3.tsv", sep="\t", index=False)

    r1_info = json.loads(args.r1_summary.read_text(encoding="utf-8"))
    params = r1_info["parameters"]
    bh_summary, bh_sites = bh_boundary(common, int(params["n_null"]), int(params["n_power"]))
    (out / "chr001_bh_boundary_summary_r3.json").write_text(
        json.dumps(bh_summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    bh_sites.to_csv(out / "chr001_bh_boundary_sites_r3.tsv", sep="\t", index=False)
    ad_info = ad_definition(common)
    (out / "chr001_ad_definition_r3.json").write_text(
        json.dumps(ad_info, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    # R1 final batch frame and crosstab; no model refit.
    r1 = load_table(args.scan_r1, args.metrics, args.v3_meta, args.pca_a, args.pca_d)
    r1, r1_excl = r1_final_frame(r1)
    fit = json.loads((args.r1_fit_dir / "batch_pilot_summary.json").read_text(encoding="utf-8"))
    if len(r1) != int(fit["n_model_samples"]):
        raise ValueError("R1 final frame n does not match fit summary")
    ct = pd.crosstab(r1["platform_norm"], r1["study_source"], margins=True, margins_name="Total")
    ct.index.name = "platform_norm"
    ct.to_csv(out / "r1_batch_platform_source_crosstab_r3.tsv", sep="\t")
    shutil.copyfile(
        args.r1_fit_dir / "batch_metric_summary.tsv",
        out / "r1_batch_group_means_r3.tsv",
    )
    # Full scan platform/source audit (used by the fallback and denominator context).
    full = load_table(args.scan_full, args.metrics, args.v3_meta, args.pca_a, args.pca_d)
    fct = pd.crosstab(
        full["platform_norm"].replace("", "(missing)"),
        full["study_source"], margins=True, margins_name="Total",
    )
    fct.index.name = "platform_norm"
    fct.to_csv(out / "full_scan_platform_source_crosstab_r3.tsv", sep="\t")

    # Within-ABD same-ploidy platform contrast (fallback only, not a batch).
    abd = full[(full["study_source"] == "ABD") & (full["n_bams"] == 1)].copy()
    abd_start = len(abd)
    missing_platform = int((abd["platform_norm"] == "").sum())
    abd = abd.loc[abd["platform_norm"] != ""].copy()
    multi_platform = int(abd["multi_platform"].astype(bool).sum())
    multi_sm = int(abd["multi_sm"].astype(bool).sum())
    abd = abd.loc[(~abd["multi_platform"].astype(bool)) & (~abd["multi_sm"].astype(bool))].copy()
    cov = PC_COLS + ["coverage", "area_coarse"]
    cov_missing = int(abd[cov].isna().any(axis=1).sum())
    abd = abd.loc[abd[cov].notna().all(axis=1)].copy()
    fb_summary, fb_tests = fit_family(
        abd, "platform_norm", ["BGISEQ500", "DNBSEQ", "ILLUMINA", "MGISEQ2000"],
        out, "within_abd_platform_fallback", args.min_group,
    )
    fb_summary.update({
        "scope": "within-ABD only; same study source and AABBDD ploidy; platform proxy, not a batch",
        "exclusions": {
            "single_bam_abd_start": int(abd_start),
            "missing_platform": missing_platform,
            "multi_platform": multi_platform,
            "multi_sm": multi_sm,
            "missing_covariate": cov_missing,
            "n_final": int(len(abd)),
        },
        "study_source_adjust_used": False,
        "study_source_constant": "ABD",
        "note": "This is the requested same-source/same-ploidy platform fallback; it is descriptive platform evidence and does not replace actual-batch run/lane results.",
    })
    (out / "within_abd_platform_fallback_summary_r3.json").write_text(
        json.dumps(fb_summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    fb_ct = pd.crosstab(
        abd["platform_norm"], abd["study_source"], margins=True, margins_name="Total"
    )
    fb_ct.index.name = "platform_norm"
    fb_ct.to_csv(out / "within_abd_platform_source_crosstab_r3.tsv", sep="\t")

    # Final registry of key denominators and reference results.
    r2 = json.loads(args.r2_summary.read_text(encoding="utf-8"))
    final = {
        "scope": "chr001 only; current 90 sites; common AABBDD retained MAC>=3 (74)",
        "n_sites_current": int(len(sites)),
        "n_common_mac_ge3": int(len(common)),
        "mac_bins": {
            "order": BIN_ORDER,
            "n_sites": bins.set_index("mac_bin")["n_sites"].to_dict(),
            "p_le_0.01": bins.set_index("mac_bin")["n_p_le_0.01"].to_dict(),
            "q_le_0.05": bins.set_index("mac_bin")["n_q_le_0.05"].to_dict(),
            "ad_missing_cells": bins.set_index("mac_bin")["n_ad_missing_cells"].to_dict(),
            "ad_missing_rate": bins.set_index("mac_bin")["ad_missing_rate"].to_dict(),
        },
        "bin_total": {
            "n_sites": int(bins["n_sites"].sum()),
            "p_le_0.01": int(bins["n_p_le_0.01"].sum()),
            "q_le_0.05": int(bins["n_q_le_0.05"].sum()),
            "ad_missing_cells": int(bins["n_ad_missing_cells"].sum()),
            "ad_missing_rate": float(bins["n_ad_missing_cells"].sum() / bins["n_total_cells"].sum()),
        },
        "b_and_bh": {
            "b_null": bh_summary["b_null"],
            "b_power": bh_summary["b_power"],
            "bh_m": bh_summary["bh_m_tests"],
            "q_boundary": bh_summary["q_boundary"],
            "subgenome_counts": bh_summary["subgenome_counts"],
        },
        "ad_definition": ad_info,
        "r1_batch": {
            "n_model": int(fit["n_model_samples"]),
            "n_batches": int(fit["n_batches"]),
            "batch_type": fit["batch_type"],
            "formula_full": R1_FORMULA_FULL,
            "formula_reduced": R1_FORMULA_REDUCED,
            "exclusions": r1_excl,
            "platform_source_crosstab": ct.to_dict(),
            "group_means_file": "r1_batch_group_means_r3.tsv",
        },
        "within_abd_platform_fallback": {
            "n_model": fb_summary["n_model"],
            "exclusions": fb_summary["exclusions"],
            "test_summary": fb_summary["test_summary"],
            "formula_full": fb_summary["formula_full"],
            "formula_reduced": fb_summary["formula_reduced"],
        },
        "r2_true_run_lane": {
            "reference_summary": str(args.r2_summary),
            "primary_n": r2["primary"]["n_model"],
            "primary_groups": r2["primary"]["n_groups"],
            "sensitivity_n": r2["sensitivity"]["n_model"],
            "sensitivity_groups": r2["sensitivity"]["n_groups"],
            "primary_test_summary": r2["primary"]["test_summary"],
            "sensitivity_test_summary": r2["sensitivity"]["test_summary"],
            "exact_run_lane_groups_n_ge_2": r2["exact_run_lane_groups"]["n_groups_n_ge_2"],
            "only_source_with_parsed_pu": r2["only_source_with_parsed_pu"],
        },
        "unfinished_or_limits": [
            "Multi-BAM common samples (1,328) were not scanned or included in the run-lane pilot.",
            "Parsed PU run-lane exists only in study source ABD; HZNU/Nature/203 have none.",
            "All exact shared run-lane-set groups are singleton; only run-level groups are comparable.",
            "R1 batch model is the pre-specified 400-sample pilot frame (n=348), platform proxy not a project batch.",
            "The within-ABD platform fallback is platform, not batch, and HZNU/Nature have only ILLUMINA, so no within-source platform contrast is possible there.",
            "B=999 gives 0.001 p lattice; BH q near 0.05 is locally sensitive (reported boundary).",
            "Only chr001 was processed; no other chromosome/arm.",
        ],
    }
    (out / "final_delta_summary_r3.json").write_text(
        json.dumps(final, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "n_sites": final["n_sites_current"],
        "n_common": final["n_common_mac_ge3"],
        "bin_total": final["bin_total"],
        "b_null": bh_summary["b_null"],
        "bh_m": bh_summary["bh_m_tests"],
        "q_boundary": bh_summary["q_boundary"]["max_q_le_0.05"],
        "next_q": bh_summary["q_boundary"]["min_q_gt_0.05"],
        "r1_batch_n": final["r1_batch"]["n_model"],
        "fallback_n": fb_summary["n_model"],
        "fallback_tests": fb_summary["test_summary"],
        "r2_primary": final["r2_true_run_lane"]["primary_n"],
        "r2_sensitivity": final["r2_true_run_lane"]["sensitivity_n"],
    }, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
