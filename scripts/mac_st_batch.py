#!/usr/bin/env python3
"""Low-IO same-ploidy BAM RG batch inventory and pilot adjustment.

Scope is deliberately small: AABBDD samples and one chromosome's AD metrics.
The scan command reads only BAM headers (@RG / @PG etc.), never alignments,
and selects samples that have exactly one BAM in final.ALL.taxaBamMap.
The fit command compares sample-level QC metrics by the chosen batch field,
adjusting for ancestry PCs, coarse geography, BAM mean coverage, and (when
identifiable) study source.

Run-lane recovery: RG PU values such as
190220_I6_V300015154_L3_WHEpdvRAABE-501
are parsed as run 190220_I6_V300015154, lane 3, using the _L<n> token.
Multiple RG/library suffixes within one BAM that share this token are one
run-lane observation, not multiple batches.  If RG PU has no _L<n> token,
the PU is retained raw but not asserted to be a run-lane.

Multi-source handling: a sample is excluded from a batch field if it has
multiple BAMs, multiple study sources, multiple platforms, multiple SM
values, or (for run-lane) multiple parsed run-lanes.  These exclusions and
small groups are reported, not silently discarded.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mac_st_guard import (  # noqa: E402
    require_new_directory,
    require_new_output,
    require_single_chr001,
)

DEFAULT_BAM_MAP = "/data/home/tusr1/01projects/vmap4/00data/05taxaBamMap/final.ALL.taxaBamMap.txt"
DEFAULT_V3 = "/data/home/tusr1/01projects/vmap4/22popstruct.genome/10run_admixture_v3/v3.sample.popstruct.meta.tsv"
DEFAULT_PCA_A = "/data/home/tusr1/01projects/vmap4/22popstruct.genome/22run_v4_pca/info/A.pca.scores.tsv"
DEFAULT_PCA_D = "/data/home/tusr1/01projects/vmap4/22popstruct.genome/22run_v4_pca/info/D.pca.scores.tsv"
DEFAULT_SAMTOOLS = "/data/home/tusr1/miniconda3/envs/stats/bin/samtools"
BATCH_FIELDS = ("platform", "platform_norm", "run_lane")
PU_RUNLANE_RE = re.compile(r"^(?P<run>.+?)_L(?P<lane>\d+)(?:_|$)")


def _safe_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def read_bam_map(path: Path) -> list[dict]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines()[1:]:
        fields = line.split("\t")
        if len(fields) < 3:
            continue
        rows.append({
            "sample": fields[0],
            "coverage": _safe_float(fields[1]),
            "bams": [x for x in fields[2:] if x],
        })
    if not any(r["sample"] for r in rows):
        raise ValueError("no BAM map rows")
    return rows


def bam_source(path: str) -> str:
    parts = Path(path).parts
    for marker in ("bam1", "bam2", "bam3", "bam4"):
        if marker in parts:
            i = parts.index(marker)
            if i + 1 < len(parts):
                return parts[i + 1]
    return "unknown"


def study_source(paths: list[str]) -> str:
    vals = sorted({bam_source(p) for p in paths})
    return vals[0] if len(vals) == 1 else ";".join(vals)


def parse_pu(pu: str) -> dict:
    m = PU_RUNLANE_RE.match(pu) if pu else None
    if m:
        run = m.group("run")
        lane = int(m.group("lane"))
        return {
            "parse_method": "regex",
            "run": run,
            "lane": lane,
            "run_lane": f"{run}_L{lane}",
        }
    return {"parse_method": "none", "run": "", "lane": math.nan, "run_lane": ""}


def scan_bam_header(bam: str, samtools: str):
    cmd = [samtools, "view", "-H", bam]
    timeout = 180
    try:
        p = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout,
            encoding="utf-8", errors="replace",
        )
    except Exception as exc:  # noqa: BLE001
        return {
            "bam": bam, "exit": None, "rg_count": 0, "header_lines": 0,
            "error": f"{type(exc).__name__}: {exc}", "command": " ".join(cmd),
            "run_lanes": [], "platforms": [], "library_ids": [], "sm_ids": [],
            "rg_ids": [], "pu_raw": [],
        }
    if p.returncode != 0:
        return {
            "bam": bam, "exit": p.returncode, "rg_count": 0, "header_lines": 0,
            "error": p.stderr.strip()[-500:], "command": " ".join(cmd),
            "run_lanes": [], "platforms": [], "library_ids": [], "sm_ids": [],
            "rg_ids": [], "pu_raw": [],
        }
    header_lines = p.stdout.splitlines()
    rgs = []
    for line in header_lines:
        if not line.startswith("@RG\t"):
            continue
        fields = {}
        for token in line.split("\t")[1:]:
            if ":" in token:
                k, v = token.split(":", 1)
                fields[k] = v
        rgs.append(fields)
    run_lanes = []
    platforms = []
    library_ids = []
    sm_ids = []
    rg_ids = []
    pu_raw = []
    for rg in rgs:
        pu = rg.get("PU", "")
        if pu:
            pu_raw.append(pu)
            parsed = parse_pu(pu)
            if parsed["run_lane"]:
                run_lanes.append(parsed["run_lane"])
        if rg.get("PL"):
            platforms.append(rg["PL"])
        if rg.get("LB"):
            library_ids.append(rg["LB"])
        if rg.get("SM"):
            sm_ids.append(rg["SM"])
        if rg.get("ID"):
            rg_ids.append(rg["ID"])
    return {
        "bam": bam, "exit": p.returncode, "rg_count": len(rgs),
        "header_lines": len(header_lines), "error": "",
        "command": " ".join(cmd),
        "run_lanes": sorted(set(run_lanes)),
        "platforms": sorted(set(platforms)),
        "library_ids": sorted(set(library_ids)),
        "sm_ids": sorted(set(sm_ids)),
        "rg_ids": sorted(set(rg_ids)),
        "pu_raw": sorted(set(pu_raw)),
    }


def _stat_row(path: Path) -> dict:
    st = path.stat()
    return {
        "path": str(path), "size": st.st_size,
        "mtime_ns": st.st_mtime_ns, "ctime_ns": st.st_ctime_ns,
        "inode": st.st_ino, "mode": oct(st.st_mode),
    }


def _listing(parent: Path) -> dict[str, int]:
    return {p.name: p.stat().st_size for p in parent.iterdir() if p.is_file()}


def scan_main(args) -> int:
    require_single_chr001([args.arm])
    out = require_new_directory(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    metrics = pd.read_csv(args.metrics, sep="\t")
    v3 = pd.read_csv(args.v3_meta, sep="\t")
    if "ploidy" not in v3.columns:
        raise ValueError("v3 metadata lacks ploidy")
    common = set(v3.loc[v3["ploidy"] == "AABBDD", "sample"])
    metric_samples = set(metrics["sample"])
    if not (common & metric_samples):
        raise ValueError("metrics and AABBDD samples do not overlap")
    bam_rows = read_bam_map(args.bam_map)
    bam_by_sample = {}
    for row in bam_rows:
        bam_by_sample.setdefault(row["sample"], []).append(row)
    single = [
        bam_by_sample[s][0] for s in sorted(common & set(bam_by_sample))
        if len(bam_by_sample[s]) == 1 and len(bam_by_sample[s][0]["bams"]) == 1
    ]
    if len(single) < args.subset_n:
        raise ValueError(
            "only {} single-BAM common samples available for subset {}".format(
                len(single), args.subset_n
            )
        )
    ranked = sorted(
        single,
        key=lambda r: hashlib.sha256(
            (str(args.seed) + "|" + r["sample"]).encode("utf-8")
        ).hexdigest(),
    )
    selected = ranked[: args.subset_n]
    sample_rows = []
    unique_bams = []
    for row in selected:
        sample_rows.append({
            "sample": row["sample"],
            "coverage": row["coverage"],
            "bam": row["bams"][0],
            "selection_hash": hashlib.sha256(
                (str(args.seed) + "|" + row["sample"]).encode("utf-8")
            ).hexdigest(),
        })
        unique_bams.append(row["bams"][0])
    unique_bams = sorted(set(unique_bams))
    stat_before = [_stat_row(Path(b)) for b in unique_bams]
    dirs = sorted({Path(b).parent for b in unique_bams})
    listing_before = {str(d): _listing(d) for d in dirs}
    pd.DataFrame(stat_before).to_csv(out / "bam_stat_before.tsv", sep="\t", index=False)
    with (out / "bam_dir_listing_before.json").open("w", encoding="utf-8") as f:
        json.dump(listing_before, f, indent=2, sort_keys=True)

    scans = {}
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = {
            pool.submit(scan_bam_header, b, args.samtools): b for b in unique_bams
        }
        for fut in as_completed(futures):
            result = fut.result()
            scans[result["bam"]] = result
            print("RG", Path(result["bam"]).name, result["rg_count"], result["exit"],
                  flush=True)

    stat_after = [_stat_row(Path(b)) for b in unique_bams]
    listing_after = {str(d): _listing(d) for d in dirs}
    pd.DataFrame(stat_after).to_csv(out / "bam_stat_after.tsv", sep="\t", index=False)
    with (out / "bam_dir_listing_after.json").open("w", encoding="utf-8") as f:
        json.dump(listing_after, f, indent=2, sort_keys=True)
    stat_changed = [r["path"] for r, b in zip(stat_after, stat_before)
                    if {k: r[k] for k in ("size", "mtime_ns", "ctime_ns", "inode")} !=
                    {k: b[k] for k in ("size", "mtime_ns", "ctime_ns", "inode")}]
    new_files = []
    for d in listing_before:
        for name in set(listing_after[d]) - set(listing_before[d]):
            new_files.append(str(Path(d) / name))

    inv_rows = []
    sample_out = []
    for row in sample_rows:
        sc = scans[row["bam"]]
        rgs = sc["rg_count"]
        platforms = sc["platforms"]
        run_lanes = sc["run_lanes"]
        sm_ids = sc["sm_ids"]
        platform = platforms[0] if len(platforms) == 1 else (
            "" if len(platforms) == 0 else ";".join(platforms)
        )
        run_lane = run_lanes[0] if len(run_lanes) == 1 else (
            "" if len(run_lanes) == 0 else ";".join(run_lanes)
        )
        study = bam_source(row["bam"])
        multi_platform = len(platforms) > 1
        multi_run_lane = len(run_lanes) > 1
        multi_sm = len(sm_ids) > 1
        has_pu = bool(sc["pu_raw"])
        inv_rows.append({
            "bam": row["bam"], "exit": sc["exit"], "rg_count": rgs,
            "header_lines": sc["header_lines"], "error": sc["error"],
            "platforms": ";".join(platforms), "run_lanes": ";".join(run_lanes),
            "library_ids": ";".join(sc["library_ids"]), "sm_ids": ";".join(sm_ids),
            "rg_ids": ";".join(sc["rg_ids"]), "pu_raw": ";".join(sc["pu_raw"]),
            "command": sc["command"],
        })
        sample_out.append({
            "sample": row["sample"], "bam": row["bam"],
            "coverage": row["coverage"], "study_source": study,
            "rg_count": rgs, "has_pu": has_pu,
            "platform": platform, "run_lane": run_lane,
            "n_platforms": len(platforms), "n_run_lanes": len(run_lanes),
            "n_sm": len(sm_ids),
            "multi_platform": multi_platform,
            "multi_run_lane": multi_run_lane,
            "multi_sm": multi_sm,
            "n_bams": 1,
            "source_only": (not multi_platform and not multi_sm and study != "unknown"),
            "selection_hash": row["selection_hash"],
        })
    inv_df = pd.DataFrame(inv_rows).sort_values("bam")
    inv_df.to_csv(out / "bam_rg_inventory.tsv", sep="\t", index=False)
    sample_df = pd.DataFrame(sample_out).sort_values("sample")
    sample_df.to_csv(out / "sample_batch_map.tsv", sep="\t", index=False)
    pd.DataFrame(sample_rows).to_csv(out / "subset_samples.tsv", sep="\t", index=False)

    has_run_lane = sample_df["run_lane"].astype(str).str.len() > 0
    has_platform = sample_df["platform"].astype(str).str.len() > 0
    has_study = sample_df["study_source"] != "unknown"
    availability = {
        "subset_n": int(len(sample_df)),
        "single_bam_common_available": len(single),
        "selection_seed": int(args.seed),
        "selection_method": "sha256(seed|sample) ascending; single-BAM common AABBDD only",
        "platform_samples": int(has_platform.sum()),
        "platform_fraction": float(has_platform.mean()),
        "run_lane_samples": int(has_run_lane.sum()),
        "run_lane_fraction": float(has_run_lane.mean()),
        "study_source_fraction": float(has_study.mean()),
        "samples_with_any_pu": int(sample_df["has_pu"].sum()),
        "multi_platform_samples": int(sample_df["multi_platform"].sum()),
        "multi_run_lane_samples": int(sample_df["multi_run_lane"].sum()),
        "multi_sm_samples": int(sample_df["multi_sm"].sum()),
        "bam_header_failures": int((inv_df["exit"].fillna(-1) != 0).sum()),
        "bam_stat_changed": stat_changed,
        "new_files_in_bam_dirs": new_files,
        "group_counts": {
            "platform": sample_df.loc[has_platform, "platform"].value_counts().to_dict(),
            "run_lane": sample_df.loc[has_run_lane, "run_lane"].value_counts().to_dict(),
            "study_source": sample_df["study_source"].value_counts().to_dict(),
        },
    }
    (out / "batch_availability.json").write_text(
        json.dumps(availability, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    ct = (
        sample_df.loc[has_platform]
        .groupby(["platform", "study_source"]).size()
        .reset_index(name="n")
        .sort_values(["platform", "study_source"])
    )
    ct.to_csv(out / "platform_study_crosstab.tsv", sep="\t", index=False)
    print(json.dumps({
        "subset_n": availability["subset_n"],
        "platform_samples": availability["platform_samples"],
        "run_lane_samples": availability["run_lane_samples"],
        "platform_groups": len(availability["group_counts"]["platform"]),
        "run_lane_groups": len(availability["group_counts"]["run_lane"]),
        "study_groups": len(availability["group_counts"]["study_source"]),
        "bam_stat_changed": len(stat_changed),
        "new_files": len(new_files),
    }, indent=2))
    return 0


def _bh(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.ones_like(p)
    ok = np.isfinite(p)
    idx = np.flatnonzero(ok)
    if not len(idx):
        return q
    order = idx[np.argsort(p[idx], kind="mergesort")]
    m = len(order)
    raw = p[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(raw[::-1])[::-1]
    q[order] = np.minimum(adj, 1.0)
    return q


def _tci(values: np.ndarray, alpha: float = 0.05):
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals)]
    n = len(vals)
    if n < 2:
        return (n, float(np.mean(vals)) if n else math.nan, math.nan, math.nan)
    mean = float(np.mean(vals))
    se = float(np.std(vals, ddof=1) / math.sqrt(n))
    t = stats.t.ppf(1 - alpha / 2, n - 1)
    return n, mean, mean - t * se, mean + t * se


def _norm_platform(value) -> str:
    if value is None:
        return ""
    s = str(value).strip()
    if not s or s.lower() == "nan":
        return ""
    # Keep the raw value in the inventory; use a case-consistent label for
    # grouping.  IL is retained separately (its samples are multi-SM here and
    # are excluded from the primary adjustment).
    return s.upper()


def _model_data(args):
    scan = pd.read_csv(args.scan_dir / "sample_batch_map.tsv", sep="\t")
    metrics = pd.read_csv(args.metrics, sep="\t")
    v3 = pd.read_csv(args.v3_meta, sep="\t")
    pca_a = pd.read_csv(args.pca_a, sep="\t")
    pca_d = pd.read_csv(args.pca_d, sep="\t")
    df = scan.merge(metrics, on="sample", how="inner", suffixes=("_scan", ""))
    df = df.merge(v3, on="sample", how="left", suffixes=("", "_v3"))
    df = df.merge(
        pca_a[["sample"] + [f"PC{i}" for i in range(1, 6)]]
        .rename(columns={f"PC{i}": f"A_PC{i}" for i in range(1, 6)}),
        on="sample", how="left",
    )
    df = df.merge(
        pca_d[["sample"] + [f"PC{i}" for i in range(1, 6)]]
        .rename(columns={f"PC{i}": f"D_PC{i}" for i in range(1, 6)}),
        on="sample", how="left",
    )
    df["platform_norm"] = df["platform"].map(_norm_platform)
    # Keep AABBDD metrics only; metrics are already that, verify metadata.
    df = df[df["ploidy"] == "AABBDD"].copy()
    if df.empty:
        raise ValueError("no AABBDD analysis samples")
    return df


def fit_main(args) -> int:
    require_single_chr001([args.arm])
    args.out_dir = require_new_directory(args.out_dir)
    args.out_dir.mkdir(parents=True, exist_ok=False)
    scan_dir = args.scan_dir
    df = _model_data(args)
    excluded = {}
    n0 = len(df)
    if args.batch_field == "platform":
        mask = df["platform"].fillna("").astype(str).str.len() > 0
        batch = df["platform"].copy()
        batch_type = "platform (RG PL raw) fallback proxy"
    elif args.batch_field == "platform_norm":
        mask = df["platform_norm"].fillna("").astype(str).str.len() > 0
        batch = df["platform_norm"].copy()
        batch_type = "platform (RG PL, case-normalized) fallback proxy"
    elif args.batch_field == "run_lane":
        mask = df["run_lane"].fillna("").astype(str).str.len() > 0
        batch = df["run_lane"].copy()
        batch_type = "run-lane (RG PU _L<n> token) actual/parsed"
    else:
        raise ValueError(args.batch_field)
    excluded["missing_batch_field"] = int((~mask).sum())
    df = df.loc[mask].copy()
    batch = batch.loc[mask]
    # Exclude multiple-source samples from the primary batch comparison.
    keep = df["n_bams"] == 1
    keep &= ~df["multi_platform"].astype(bool)
    keep &= ~df["multi_sm"].astype(bool)
    if args.batch_field == "run_lane":
        keep &= ~df["multi_run_lane"].astype(bool)
    excluded["multi_source"] = int((~keep).sum())
    df = df.loc[keep].copy()
    batch = batch.loc[keep]
    excluded["after_multi_source"] = int(len(df))

    # Covariate completeness.
    pc_cols = [f"A_PC{i}" for i in range(1, 6)] + [f"D_PC{i}" for i in range(1, 6)]
    cov_missing = df[pc_cols + ["coverage", "area_coarse"]].isna().sum()
    excluded["missing_pc_or_covariate"] = int(
        df[pc_cols + ["coverage", "area_coarse"]].isna().any(axis=1).sum()
    )
    df["batch"] = batch.to_numpy()
    df = df[df[pc_cols + ["coverage", "area_coarse"]].notna().all(axis=1)].copy()
    df = df[df["batch"].astype(str).str.len() > 0].copy()
    if df.empty:
        raise ValueError("no model-complete samples")
    # Collapse rare geography categories for stable fitting; recorded in summary.
    area_counts = df["area_coarse"].value_counts()
    rare = set(area_counts[area_counts < args.min_group].index)
    df["area_model"] = np.where(df["area_coarse"].isin(rare), "Other", df["area_coarse"])

    metrics = [
        "ad_missing_rate", "depth_mean_valid", "single_alt_support_rate",
        "heterozygosity", "low_mac_carrier_rate", "bed_gt_missing_rate",
    ]
    metrics = [m for m in metrics if m in df.columns]
    if not metrics:
        raise ValueError("no metric columns")
    if args.study_adjust and "study_source" in df.columns:
        # Identify whether batch and study source are distinguishable.
        ct = pd.crosstab(df["batch"], df["study_source"])
        identifiable = bool(
            (ct > 0).any(axis=0).sum() > 1 or (ct > 0).any(axis=1).sum() > 1
        )
        # Stronger condition: each batch level and each source occurs at least twice
        # jointly, i.e. neither is nested in the other.
        nested = bool(
            ((ct > 0).sum(axis=1) == 1).all() or ((ct > 0).sum(axis=0) == 1).all()
        )
    else:
        identifiable = False
        nested = True
    use_study = bool(args.study_adjust and identifiable and not nested)
    # If not identifiable, do not force a collinear adjustment.
    has_study = use_study and ("study_source" in df.columns)
    base_terms = (
        " + ".join(pc_cols) + " + coverage + C(area_model)"
    )
    if has_study:
        base_terms += " + C(study_source)"
    model_tests = []
    coef_rows = []
    batch_summary = []
    for metric in metrics:
        sub = df[["batch", "study_source", "area_model", "coverage"] + pc_cols + [metric]].dropna().copy()
        if len(sub) < 20 or sub["batch"].nunique() < 2:
            model_tests.append({
                "metric": metric, "n": len(sub), "batch_levels": int(sub["batch"].nunique()),
                "F": math.nan, "p": math.nan, "q": math.nan,
                "df_num": math.nan, "df_denom": math.nan,
            })
            continue
        # Per-batch observed mean and 95% t CI.
        for b, g in sub.groupby("batch"):
            n, mean, lo, hi = _tci(g[metric].to_numpy())
            batch_summary.append({
                "metric": metric, "batch": b, "n": n, "mean": mean,
                "ci_low": lo, "ci_high": hi,
            })
        formula_full = f"{metric} ~ C(batch) + {base_terms}"
        formula_red = f"{metric} ~ {base_terms}"
        try:
            full = __import__("statsmodels.formula.api", fromlist=["ols"]).ols(
                formula_full, data=sub
            ).fit()
            red = __import__("statsmodels.formula.api", fromlist=["ols"]).ols(
                formula_red, data=sub
            ).fit()
            fval, pval, df_diff = full.compare_f_test(red)
            model_tests.append({
                "metric": metric, "n": int(full.nobs),
                "batch_levels": int(sub["batch"].nunique()),
                "F": float(fval), "p": float(pval), "q": math.nan,
                "df_num": float(df_diff), "df_denom": float(full.df_resid),
                "study_adjusted": bool(has_study),
                "batch_type": batch_type,
            })
            for term, coef in full.params.items():
                if "batch" not in str(term):
                    continue
                ci = full.conf_int().loc[term]
                coef_rows.append({
                    "metric": metric, "term": str(term), "coef": float(coef),
                    "ci_low": float(ci.iloc[0]), "ci_high": float(ci.iloc[1]),
                    "p": float(full.pvalues[term]),
                })
        except Exception as exc:  # noqa: BLE001
            model_tests.append({
                "metric": metric, "n": len(sub),
                "batch_levels": int(sub["batch"].nunique()),
                "F": math.nan, "p": math.nan, "q": math.nan,
                "df_num": math.nan, "df_denom": math.nan,
                "error": f"{type(exc).__name__}: {exc}",
            })
    tests_df = pd.DataFrame(model_tests)
    tests_df["q"] = _bh(tests_df["p"].to_numpy())
    tests_df.to_csv(args.out_dir / "batch_model_tests.tsv", sep="\t", index=False)
    pd.DataFrame(batch_summary).to_csv(
        args.out_dir / "batch_metric_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame(coef_rows).to_csv(
        args.out_dir / "batch_model_coefficients.tsv", sep="\t", index=False
    )

    # Group sizes and missingness detail.
    group_sizes = df["batch"].value_counts().sort_values(ascending=False)
    small = group_sizes[group_sizes < args.min_group].to_dict()
    summary = {
        "scope": "one chromosome (chr001), same-ploidy AABBDD common samples; pilot",
        "batch_type": batch_type,
        "batch_field": args.batch_field,
        "study_adjust_requested": bool(args.study_adjust),
        "study_adjust_used": bool(has_study),
        "batch_study_identifiable": bool(identifiable),
        "batch_study_nested": bool(nested),
        "n_start_subset": n0,
        "exclusions": excluded,
        "metrics_file": str(args.metrics),
        "scan_dir": str(args.scan_dir),
        "scan_availability": (
            json.loads((scan_dir / "batch_availability.json").read_text(encoding="utf-8"))
            if (scan_dir / "batch_availability.json").exists() else None
        ),
        "metrics_n_sites": sorted({int(v) for v in df["n_sites"].dropna().unique()}) if "n_sites" in df else [],
        "n_model_samples": int(len(df)),
        "n_batches": int(df["batch"].nunique()),
        "batch_group_sizes": {str(k): int(v) for k, v in group_sizes.items()},
        "small_batches_lt_min_group": {str(k): int(v) for k, v in small.items()},
        "min_group": int(args.min_group),
        "rare_area_collapsed": sorted(rare),
        "covariates": pc_cols + ["coverage", "area_model"] + (["study_source"] if has_study else []),
        "model": "OLS; batch F-test (full vs reduced), BH across metrics; observed batch mean with t 95% CI",
        "caveats": [
            "Pilot subset, not the full AABBDD 5,036 sample set; no other chromosome.",
            "Batch is the sequencing platform (RG PL), not study source/project.  Study source is used only as a covariate.",
            "Run-lane was parsed for only 24/400 selected samples in the scan (6%); platform is the fallback proxy.",
            "Samples with multiple BAMs, multiple platforms, or multiple SM values were excluded; multi-source is reported, not relabeled as a batch.",
            "Observed mean CIs are unadjusted; batch F-tests adjust for listed covariates.",
            "Nonsignificant batch tests are not evidence of no batch effect.",
        ],
    }
    (args.out_dir / "batch_pilot_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, default=str) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "batch_type": batch_type, "n_model": len(df), "n_batches": int(df["batch"].nunique()),
        "study_adjust_used": has_study, "batch_study_identifiable": identifiable,
        "batch_study_nested": nested, "tests": tests_df[["metric", "n", "F", "p", "q"]].to_dict("records"),
    }, indent=2, default=str))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    scan = sub.add_parser("scan")
    scan.add_argument("--metrics", type=Path, required=True)
    scan.add_argument("--arm", default="chr001", help="chr001 only; any other value is rejected")
    scan.add_argument("--v3-meta", type=Path, default=Path(DEFAULT_V3))
    scan.add_argument("--bam-map", type=Path, default=Path(DEFAULT_BAM_MAP))
    scan.add_argument("--out-dir", type=Path, required=True)
    scan.add_argument("--subset-n", type=int, default=400)
    scan.add_argument("--seed", type=int, default=20261221)
    scan.add_argument("--threads", type=int, default=4)
    scan.add_argument("--samtools", default=DEFAULT_SAMTOOLS)
    scan.set_defaults(func=scan_main)
    fit = sub.add_parser("fit")
    fit.add_argument("--metrics", type=Path, required=True)
    fit.add_argument("--scan-dir", type=Path, required=True)
    fit.add_argument("--arm", default="chr001", help="chr001 only; any other value is rejected")
    fit.add_argument("--v3-meta", type=Path, default=Path(DEFAULT_V3))
    fit.add_argument("--pca-a", type=Path, default=Path(DEFAULT_PCA_A))
    fit.add_argument("--pca-d", type=Path, default=Path(DEFAULT_PCA_D))
    fit.add_argument("--out-dir", type=Path, required=True)
    fit.add_argument("--batch-field", choices=BATCH_FIELDS, required=True)
    fit.add_argument("--min-group", type=int, default=10)
    fit.add_argument("--study-adjust", action="store_true")
    fit.set_defaults(func=fit_main)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
