#!/usr/bin/env python3
"""Held-out fixed first-carrier AD depth and minor-read support supplement.

This is a read-only follow-up to 21run_mac_reliability and the 58run MAC
count-effect analysis. It uses the already-extracted FORMAT tables only: no VCF
access, no genotype recalc, no 21run writes. The fixed first carrier is the
randomly selected carrier stored in format_sites.carrier; it is not re-selected
against AD. The analysis keeps only valid heterozygous first carriers and
orients the minor allele from the site allele counts, not from REF/ALT labels.

Two questions are addressed:
  1. What is the total AD-depth distribution of the held-out fixed first
     carriers after restricting to valid heterozygotes?
  2. How often is minorAD <= 1, and does that differ by MAC group after
     stratifying on actual total depth and subgenome?

The symmetric truncated-binomial reference P(minorAD=1 | D, both alleles >= 1)
= D / (2**D - 2) is a reference for a true heterozygote conditioned only on
observing both alleles. The observed set is additionally conditioned on the
variant/carrier being called. It is therefore not an error-rate estimate.

All outputs are new; existing tables and figures are never replaced.
"""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

MAC_GROUP_ORDER = ["1", "2-4", "5-10", ">10"]
SUBGENOME_ORDER = ["all", "A", "B", "D"]
THEORY_DEPTHS = [2, 3, 4, 5, 6]
OUTPUT_FILES = [
    "mac_ad_selection_summary.tsv",
    "mac_ad_selection_by_group.tsv",
    "mac_ad_fixed1_audit.tsv",
    "mac_ad_selected_heterozygotes.tsv",
    "mac_ad_depth_distribution.tsv",
    "mac_ad_depth_summary.tsv",
    "mac_ad_minor_by_depth.tsv",
    "mac_ad_truncated_binomial.tsv",
    "mac_ad_standardized.tsv",
    "mac_ad_input_manifest.tsv",
]
FIGURE_FILES = [
    "mac_ad_depth_distribution.png",
    "mac_ad_truncated_binomial.png",
    "mac_ad_standardized.png",
]


def mac_group_series(values: pd.Series) -> pd.Series:
    """Map MAC to the four requested groups."""
    m = pd.to_numeric(values, errors="coerce")
    out = pd.Series(np.nan, index=m.index, dtype=object)
    out[m == 1] = "1"
    out[(m >= 2) & (m <= 4)] = "2-4"
    out[(m >= 5) & (m <= 10)] = "5-10"
    out[m > 10] = ">10"
    return out


def truncated_minor_one_probability(total_depth: int | float) -> float:
    """P(minorAD=1 | D, both alleles >=1) for a symmetric true heterozygote."""
    d = int(total_depth)
    if d < 2:
        raise ValueError("The truncated-binomial reference requires D >= 2")
    return float(d) / (2.0 ** d - 2.0)


def wilson_interval(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if n <= 0:
        return (np.nan, np.nan)
    p = float(k) / float(n)
    den = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / den
    half = z * np.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return (max(0.0, center - half), min(1.0, center + half))


def minor_copy_count(gt: str, alt_is_minor: bool) -> float:
    """Count minor-allele copies in an unphased GT, using the minor orientation."""
    parts = str(gt).split("/")
    if len(parts) != 2:
        return np.nan
    try:
        alleles = [int(x) for x in parts]
    except ValueError:
        return np.nan
    if any(a not in (0, 1) for a in alleles):
        return float("nan")
    if alt_is_minor:
        return float(sum(alleles))
    return float(sum(1 - a for a in alleles))


def minor_copy_class(n: float) -> str:
    if n == 1:
        return "heterozygote"
    if n == 2:
        return "hom_minor"
    if n == 0:
        return "hom_major"
    return "invalid"


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if weights.sum() <= 0:
        return np.nan
    return float(np.sum(values * weights) / np.sum(weights))


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    keep = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not keep.any():
        return np.nan
    v = values[keep]
    w = weights[keep]
    order = np.argsort(v)
    v = v[order]
    w = w[order]
    cutoff = 0.5 * w.sum()
    return float(v[np.searchsorted(np.cumsum(w), cutoff)])


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_ad(value: object) -> tuple[int, int]:
    parts = str(value).split(",")
    if len(parts) != 2:
        raise ValueError(f"Expected two comma-separated AD values, got {value!r}")
    return int(parts[0]), int(parts[1])


def load_heldout_fixed_carriers(
    run: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, object], str]:
    """Load held-out FORMAT sites and validate the fixed first carrier.

    Returns (all first carriers, valid heterozygous first carriers, checks,
    crosscheck status). The all-first-carrier table is the audit table; the
    selected table is the estimand used for the depth analysis.
    """
    format_sites = pd.read_csv(
        run / "format_sites.tsv", sep="\t", dtype={"id": str, "carrier": str}
    )
    held = format_sites[
        (format_sites["split"] == "heldout") & (pd.to_numeric(format_sites["mac"]) >= 1)
    ].copy()
    if held.empty:
        raise ValueError("No held-out MAC>=1 sites found in format_sites.tsv")
    if held["id"].duplicated().any():
        raise ValueError("format_sites.tsv has duplicate held-out site ids")

    carriers_parts = []
    sites_parts = []
    for arm in sorted(held["arm"].unique()):
        carriers = pd.read_csv(
            run / "format_all" / arm / "carriers.tsv.gz", sep="\t", dtype={"id": str, "sample": str}
        )
        carriers["arm_check"] = arm
        carriers_parts.append(carriers)
        sites = pd.read_csv(
            run / "format_all" / arm / "sites.tsv", sep="\t", dtype={"id": str}
        )
        sites["arm_check"] = arm
        sites_parts.append(sites)
    carriers = pd.concat(carriers_parts, ignore_index=True)
    sites = pd.concat(sites_parts, ignore_index=True)

    carrier_cols = [
        "id", "sample", "expected_gt", "vcf_gt", "ad", "minor_reads", "status",
    ]
    carriers = carriers[carrier_cols].rename(
        columns={
            "sample": "carrier_sample",
            "expected_gt": "carrier_expected_gt",
            "vcf_gt": "carrier_vcf_gt",
            "ad": "carrier_ad",
            "minor_reads": "carrier_minor_reads",
            "status": "carrier_status",
        }
    )
    sites = sites[["id", "fixed1_status", "fixed1_minor_reads", "valid_ad"]]

    merged = held.merge(
        carriers,
        left_on=["id", "carrier"],
        right_on=["id", "carrier_sample"],
        how="left",
        validate="one_to_one",
    )
    merged = merged.merge(sites, on="id", how="left", validate="one_to_one")
    if merged["carrier_sample"].isna().any():
        raise ValueError("A fixed first carrier did not match carriers.tsv.gz")
    if merged["fixed1_status"].isna().any():
        raise ValueError("A held-out site did not match sites.tsv")
    if (pd.to_numeric(merged["tie"]) != 0).any():
        raise ValueError("Ambiguous minor-allele direction (tie != 0) in held-out data")

    ad_pairs = merged["carrier_ad"].map(parse_ad)
    merged["ad_ref"] = [pair[0] for pair in ad_pairs]
    merged["ad_alt"] = [pair[1] for pair in ad_pairs]
    merged["ad_total"] = merged["ad_ref"] + merged["ad_alt"]
    merged["alt_is_minor"] = (
        2.0 * pd.to_numeric(merged["ac"]) < pd.to_numeric(merged["an"])
    )
    merged["minor_from_ad"] = np.where(
        merged["alt_is_minor"], merged["ad_alt"], merged["ad_ref"]
    )
    merged["minor_reads"] = pd.to_numeric(
        merged["carrier_minor_reads"], errors="coerce"
    )
    if merged["minor_reads"].isna().any():
        raise ValueError("Missing minor_reads in held-out fixed carriers")
    merged["major_reads"] = merged["ad_total"] - merged["minor_reads"]
    if (merged["minor_from_ad"] != merged["minor_reads"]).any():
        raise ValueError("minor_reads does not match the correctly oriented AD")
    if (pd.to_numeric(merged["fixed1_minor_reads"]) != merged["minor_reads"]).any():
        raise ValueError("fixed1_minor_reads does not match carriers.tsv.gz")
    if (merged["major_reads"] < 0).any():
        raise ValueError("Negative major-read depth")

    merged["minor_copy_count"] = [
        minor_copy_count(gt, alt_minor)
        for gt, alt_minor in zip(merged["carrier_gt"], merged["alt_is_minor"])
    ]
    if merged["minor_copy_count"].isna().any():
        raise ValueError("Unexpected genotype in fixed first carriers")
    merged["minor_copy_class"] = merged["minor_copy_count"].map(minor_copy_class)
    merged["minor_ad_le1"] = (merged["minor_reads"] <= 1).astype(float)
    merged["valid_het"] = (
        (merged["carrier_gt"] == "0/1")
        & (merged["carrier_vcf_gt"] == "0/1")
        & (merged["carrier_expected_gt"] == "0/1")
        & (merged["carrier_status"] == "valid")
        & (merged["fixed1_status"] == "valid")
        & (merged["minor_copy_count"] == 1)
    )
    merged["mac"] = pd.to_numeric(merged["mac"])
    merged["mac_group"] = mac_group_series(merged["mac"])
    merged["site_weight"] = pd.to_numeric(merged["site_weight"], errors="coerce")
    merged["weight"] = merged["site_weight"]
    merged["block"] = (pd.to_numeric(merged["pos"]) - 1) // 10_000_000
    merged["depth_exact"] = merged["ad_total"].astype(str)
    merged["stratum_arm_sg_depth"] = (
        merged["arm"].astype(str)
        + "|"
        + merged["subgenome"].astype(str)
        + "|"
        + merged["depth_exact"]
    )
    merged["stratum_sg_depth"] = (
        merged["subgenome"].astype(str) + "|" + merged["depth_exact"]
    )
    merged["stratum_arm_depth"] = (
        merged["arm"].astype(str) + "|" + merged["depth_exact"]
    )
    merged["stratum_depth"] = merged["depth_exact"]
    if merged["site_weight"].isna().any() or (merged["site_weight"] <= 0).any():
        raise ValueError("Invalid site_weight in held-out format sites")
    if (merged["minor_copy_count"] < 1).any():
        raise ValueError("A fixed first carrier has no minor-allele copy")

    valid = merged[merged["valid_het"]].copy()
    checks = {
        "heldout_format_mac_ge1_sites": int(len(merged)),
        "fixed1_carrier_matched": int(merged["carrier_sample"].notna().sum()),
        "fixed1_status_valid": int((merged["fixed1_status"] == "valid").sum()),
        "carrier_status_valid": int((merged["carrier_status"] == "valid").sum()),
        "tie_ambiguous": int((pd.to_numeric(merged["tie"]) != 0).sum()),
        "minor_direction_mismatch": int(
            (merged["minor_from_ad"] != merged["minor_reads"]).sum()
        ),
        "fixed1_minor_reads_mismatch": int(
            (pd.to_numeric(merged["fixed1_minor_reads"]) != merged["minor_reads"]).sum()
        ),
        "first_carrier_gt_0_0": int((merged["carrier_gt"] == "0/0").sum()),
        "first_carrier_gt_0_1": int((merged["carrier_gt"] == "0/1").sum()),
        "first_carrier_gt_1_1": int((merged["carrier_gt"] == "1/1").sum()),
        "first_carrier_heterozygote": int((merged["minor_copy_class"] == "heterozygote").sum()),
        "first_carrier_hom_minor": int((merged["minor_copy_class"] == "hom_minor").sum()),
        "first_carrier_hom_major": int((merged["minor_copy_class"] == "hom_major").sum()),
        "first_carrier_ad_total_lt2": int((merged["ad_total"] < 2).sum()),
        "valid_het_selected": int(len(valid)),
        "valid_het_ad_total_lt2": int((valid["ad_total"] < 2).sum()),
        "minor_reads_zero": int((valid["minor_reads"] == 0).sum()),
        "minor_reads_one": int((valid["minor_reads"] == 1).sum()),
        "minor_reads_le1": int((valid["minor_reads"] <= 1).sum()),
        "minor_reads_ge2": int((valid["minor_reads"] >= 2).sum()),
        "major_reads_zero": int((valid["major_reads"] == 0).sum()),
        "minor_reads_le1_unweighted_fraction": float(valid["minor_ad_le1"].mean()),
        "minor_reads_le1_weighted_fraction": weighted_mean(
            valid["minor_ad_le1"].to_numpy(), valid["site_weight"].to_numpy()
        ),
        "hom_minor_minor_reads_le1": int(
            (
                (merged["minor_copy_class"] == "hom_minor")
                & (merged["minor_reads"] <= 1)
            ).sum()
        ),
    }

    # Cross-check against the already-published 21run genotype-rule supplement.
    crosscheck_status = "not_available"
    crosscheck_path = run / "analysis_supplement" / "pair_and_gt_rules.tsv"
    if crosscheck_path.exists():
        tab = pd.read_csv(crosscheck_path, sep="\t")
        q = tab[
            (tab["split"] == "heldout")
            & (tab["subgenome"] == "all")
            & (tab["rule"] == "mac_ge_1")
        ]
        het_row = q[q["category"] == "het_low1"]
        hom_row = q[q["category"] == "hom_minor_low1"]
        if len(het_row) == 1 and len(hom_row) == 1:
            het_row = het_row.iloc[0]
            hom_row = hom_row.iloc[0]
            checks.update(
                {
                    "crosscheck_het_known_n": int(het_row["known_n"]),
                    "crosscheck_het_supported_n": int(het_row["supported_n"]),
                    "crosscheck_hom_minor_known_n": int(hom_row["known_n"]),
                    "crosscheck_hom_minor_supported_n": int(hom_row["supported_n"]),
                    "crosscheck_het_weighted_low1": float(
                        het_row["support_fraction_retained"]
                    ),
                    "crosscheck_hom_minor_weighted_low1": float(
                        hom_row["support_fraction_retained"]
                    ),
                }
            )
            crosscheck_status = "match" if (
                int(het_row["known_n"]) == len(valid)
                and int(het_row["supported_n"]) == checks["minor_reads_le1"]
                and int(hom_row["known_n"]) == checks["first_carrier_hom_minor"]
                and int(hom_row["supported_n"]) == checks["hom_minor_minor_reads_le1"]
            ) else "mismatch"
    return merged, valid, checks, crosscheck_status


def selection_summary_table(checks: dict[str, object], crosscheck_status: str) -> pd.DataFrame:
    rows = [{"metric": key, "value": value} for key, value in checks.items()]
    rows.append({"metric": "crosscheck_21run_status", "value": crosscheck_status})
    return pd.DataFrame(rows)


def selection_by_group_table(first: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in MAC_GROUP_ORDER:
        g = first[first["mac_group"] == group]
        v = g[g["valid_het"]]
        h = g[g["minor_copy_class"] == "hom_minor"]
        rows.append(
            {
                "mac_group": group,
                "n_first_carriers": int(len(g)),
                "n_gt_0_0": int((g["carrier_gt"] == "0/0").sum()),
                "n_gt_0_1": int((g["carrier_gt"] == "0/1").sum()),
                "n_gt_1_1": int((g["carrier_gt"] == "1/1").sum()),
                "n_het": int((g["minor_copy_class"] == "heterozygote").sum()),
                "n_hom_minor": int(len(h)),
                "n_hom_major": int((g["minor_copy_class"] == "hom_major").sum()),
                "n_valid_het": int(len(v)),
                "n_hom_minor_minor_le1": int((h["minor_reads"] <= 1).sum()),
                "frac_hom_minor_minor_le1": (
                    float((h["minor_reads"] <= 1).mean()) if len(h) else np.nan
                ),
                "n_valid_het_minor0": int((v["minor_reads"] == 0).sum()),
                "n_valid_het_minor1": int((v["minor_reads"] == 1).sum()),
                "n_valid_het_minor_ge2": int((v["minor_reads"] >= 2).sum()),
                "n_valid_het_minor_le1": int((v["minor_reads"] <= 1).sum()),
                "frac_valid_het_minor_le1_unweighted": (
                    float((v["minor_reads"] <= 1).mean()) if len(v) else np.nan
                ),
                "frac_valid_het_minor_le1_weighted": (
                    weighted_mean(
                        (v["minor_reads"] <= 1).to_numpy(), v["site_weight"].to_numpy()
                    )
                    if len(v)
                    else np.nan
                ),
            }
        )
    return pd.DataFrame(rows)


def depth_tables(valid: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    dist_rows = []
    summary_rows = []
    for subgenome in SUBGENOME_ORDER:
        base = valid if subgenome == "all" else valid[valid["subgenome"] == subgenome]
        for group in MAC_GROUP_ORDER:
            g = base[base["mac_group"] == group]
            if g.empty:
                continue
            for depth, d in g.groupby("ad_total", sort=True):
                dist_rows.append(
                    {
                        "mac_group": group,
                        "subgenome": subgenome,
                        "total_depth": int(depth),
                        "n_sites": int(len(d)),
                        "weight_sum": float(d["site_weight"].sum()),
                        "fraction_unweighted": float(len(d) / len(g)),
                        "fraction_weighted": float(d["site_weight"].sum() / g["site_weight"].sum()),
                    }
                )
            vals = g["ad_total"].to_numpy(dtype=float)
            w = g["site_weight"].to_numpy(dtype=float)
            summary_rows.append(
                {
                    "mac_group": group,
                    "subgenome": subgenome,
                    "n_sites": int(len(g)),
                    "mean_depth": float(np.mean(vals)),
                    "median_depth": float(np.median(vals)),
                    "q1_depth": float(np.quantile(vals, 0.25)),
                    "q3_depth": float(np.quantile(vals, 0.75)),
                    "min_depth": int(np.min(vals)),
                    "max_depth": int(np.max(vals)),
                    "weighted_mean_depth": weighted_mean(vals, w),
                    "weighted_median_depth": weighted_median(vals, w),
                    "frac_D2": float((vals == 2).mean()),
                    "frac_D3": float((vals == 3).mean()),
                    "frac_D4": float((vals == 4).mean()),
                    "frac_D5": float((vals == 5).mean()),
                    "frac_D6": float((vals == 6).mean()),
                    "frac_Dge7": float((vals >= 7).mean()),
                }
            )
    return pd.DataFrame(dist_rows), pd.DataFrame(summary_rows)


def minor_by_depth_table(valid: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for subgenome in SUBGENOME_ORDER:
        base = valid if subgenome == "all" else valid[valid["subgenome"] == subgenome]
        for group in MAC_GROUP_ORDER:
            g = base[base["mac_group"] == group]
            if g.empty:
                continue
            for depth, d in g.groupby("ad_total", sort=True):
                k = int((d["minor_reads"] <= 1).sum())
                n = int(len(d))
                low, high = wilson_interval(k, n)
                rows.append(
                    {
                        "mac_group": group,
                        "subgenome": subgenome,
                        "total_depth": int(depth),
                        "n_valid_het": n,
                        "minor0": int((d["minor_reads"] == 0).sum()),
                        "minor1": int((d["minor_reads"] == 1).sum()),
                        "minor_ge2": int((d["minor_reads"] >= 2).sum()),
                        "minor_le1": k,
                        "fraction_minor1": float(k / n) if n else np.nan,
                        "fraction_minor_le1": float(k / n) if n else np.nan,
                        "wilson_low": low,
                        "wilson_high": high,
                    }
                )
    return pd.DataFrame(rows)


def truncated_table(valid: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in ["all"] + MAC_GROUP_ORDER:
        base = valid if group == "all" else valid[valid["mac_group"] == group]
        for depth in THEORY_DEPTHS:
            g = base[base["ad_total"] == depth]
            both_ge1 = g[(g["minor_reads"] >= 1) & (g["major_reads"] >= 1)]
            n_both = int(len(both_ge1))
            k = int((both_ge1["minor_reads"] == 1).sum())
            low, high = wilson_interval(k, n_both)
            theory = truncated_minor_one_probability(depth)
            rows.append(
                {
                    "mac_group": group,
                    "total_depth": int(depth),
                    "n_valid_het_at_depth": int(len(g)),
                    "n_both_alleles_ge1": n_both,
                    "minor0": int((g["minor_reads"] == 0).sum()),
                    "minor1": k,
                    "minor_ge2": int((g["minor_reads"] >= 2).sum()),
                    "minor_le1": k,
                    "observed_fraction_minor1": float(k / n_both) if n_both else np.nan,
                    "wilson_low": low,
                    "wilson_high": high,
                    "theory_fraction_minor1": theory,
                    "expected_minor1": float(n_both * theory),
                    "observed_minus_expected": float(k - n_both * theory),
                }
            )
    return pd.DataFrame(rows)


def standardized_difference_global(
    data: pd.DataFrame,
    ref_group: str,
    alt_group: str,
    y_col: str = "minor_ad_le1",
    weight_col: str = "weight",
    stratum_col: str = "stratum",
    arm_col: str = "arm",
    block_col: str = "block",
    repetitions: int = 200,
    seed: int = 20261220,
) -> dict[str, float | int | str]:
    """Direct standardization to pooled common support with block bootstrap.

    Strata are aligned globally across arms. The point estimate uses the pooled
    weight of both comparison groups in each common-support stratum as the
    target. Uncertainty is a within-arm 10 Mb block bootstrap, not a site-level
    binomial interval. If all finite bootstrap estimates are constant, the
    interval is not identified and ``ci_status`` is ``degenerate_constant``;
    the interval fields are set missing rather than reporting a spurious
    zero-width interval.
    """
    d = data[data["group"].isin([ref_group, alt_group])].copy()
    if d.empty:
        raise ValueError("No data for the requested comparison")
    if not set([ref_group, alt_group]).issubset(set(d["group"].unique())):
        raise ValueError("Both comparison groups must be present")
    d = d[d[y_col].notna() & d[weight_col].notna() & d[stratum_col].notna()].copy()
    if d.empty:
        raise ValueError("No eligible rows after removing missing values")
    d[weight_col] = pd.to_numeric(d[weight_col], errors="raise")
    if (d[weight_col] <= 0).any():
        raise ValueError("Weights must be positive")
    d[y_col] = pd.to_numeric(d[y_col], errors="raise")

    strata = sorted(d[stratum_col].astype(str).unique())
    stratum_index = {s: i for i, s in enumerate(strata)}
    n_strata = len(strata)
    group_order = [ref_group, alt_group]

    arm_arrays = []
    for arm, arm_df in d.groupby(arm_col, sort=True):
        arm_df = arm_df.copy()
        arm_df[block_col] = pd.to_numeric(arm_df[block_col], errors="raise")
        blocks = sorted(arm_df[block_col].unique())
        block_index = {b: i for i, b in enumerate(blocks)}
        num_arr = np.zeros((len(blocks), 2, n_strata), dtype=float)
        den_arr = np.zeros((len(blocks), 2, n_strata), dtype=float)
        for gi, group in enumerate(group_order):
            g = arm_df[arm_df["group"] == group]
            if g.empty:
                continue
            b_idx = g[block_col].map(block_index).to_numpy(dtype=int)
            s_idx = g[stratum_col].astype(str).map(stratum_index).to_numpy(dtype=int)
            w = g[weight_col].to_numpy(dtype=float)
            y = g[y_col].to_numpy(dtype=float)
            np.add.at(num_arr[:, gi, :], (b_idx, s_idx), w * y)
            np.add.at(den_arr[:, gi, :], (b_idx, s_idx), w)
        arm_arrays.append((num_arr, den_arr))

    point_num = np.zeros((2, n_strata), dtype=float)
    point_den = np.zeros((2, n_strata), dtype=float)
    for num_arr, den_arr in arm_arrays:
        point_num += num_arr.sum(axis=0)
        point_den += den_arr.sum(axis=0)

    common = (point_den[0] > 0) & (point_den[1] > 0)
    target = np.where(common, point_den[0] + point_den[1], 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_ref = np.divide(
            point_num[0], point_den[0], out=np.zeros_like(point_num[0]), where=common
        )
        mean_alt = np.divide(
            point_num[1], point_den[1], out=np.zeros_like(point_num[1]), where=common
        )
    diff = np.where(common, mean_ref - mean_alt, 0.0)
    target_sum = float(target.sum())
    estimate = float(np.sum(target * diff) / target_sum) if target_sum > 0 else np.nan

    w_ref_total = float(point_den[0].sum())
    w_alt_total = float(point_den[1].sum())
    w_ref_common = float(point_den[0][common].sum())
    w_alt_common = float(point_den[1][common].sum())
    coverage_ref = w_ref_common / w_ref_total if w_ref_total > 0 else np.nan
    coverage_alt = w_alt_common / w_alt_total if w_alt_total > 0 else np.nan
    common_share = (
        (w_ref_common + w_alt_common) / (w_ref_total + w_alt_total)
        if (w_ref_total + w_alt_total) > 0
        else np.nan
    )

    common_strata = set(np.asarray(strata)[common].tolist())
    d_ref = d[d["group"] == ref_group]
    d_alt = d[d["group"] == alt_group]
    n_ref_total = int(len(d_ref))
    n_alt_total = int(len(d_alt))
    n_ref_common = int(d_ref[stratum_col].astype(str).isin(common_strata).sum())
    n_alt_common = int(d_alt[stratum_col].astype(str).isin(common_strata).sum())
    count_coverage_ref = n_ref_common / n_ref_total if n_ref_total > 0 else np.nan
    count_coverage_alt = n_alt_common / n_alt_total if n_alt_total > 0 else np.nan

    crude_weighted_ref = weighted_mean(
        d_ref[y_col].to_numpy(dtype=float), d_ref[weight_col].to_numpy(dtype=float)
    )
    crude_weighted_alt = weighted_mean(
        d_alt[y_col].to_numpy(dtype=float), d_alt[weight_col].to_numpy(dtype=float)
    )
    crude_unweighted_ref = float(d_ref[y_col].mean())
    crude_unweighted_alt = float(d_alt[y_col].mean())

    rng = np.random.default_rng(seed)
    boot_num = np.zeros((repetitions, 2, n_strata), dtype=float)
    boot_den = np.zeros((repetitions, 2, n_strata), dtype=float)
    for num_arr, den_arr in arm_arrays:
        n_blocks = num_arr.shape[0]
        idx = rng.integers(0, n_blocks, size=(repetitions, n_blocks))
        boot_num += num_arr[idx].sum(axis=1)
        boot_den += den_arr[idx].sum(axis=1)
    common_boot = (boot_den[:, 0, :] > 0) & (boot_den[:, 1, :] > 0)
    target_boot = np.where(common_boot, boot_den[:, 0, :] + boot_den[:, 1, :], 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_ref_boot = np.divide(
            boot_num[:, 0, :],
            boot_den[:, 0, :],
            out=np.zeros_like(boot_num[:, 0, :]),
            where=boot_den[:, 0, :] > 0,
        )
        mean_alt_boot = np.divide(
            boot_num[:, 1, :],
            boot_den[:, 1, :],
            out=np.zeros_like(boot_num[:, 1, :]),
            where=boot_den[:, 1, :] > 0,
        )
    diff_boot = np.where(common_boot, mean_ref_boot - mean_alt_boot, 0.0)
    target_sums = target_boot.sum(axis=1)
    estimates = np.full(repetitions, np.nan, dtype=float)
    valid_reps = target_sums > 0
    estimates[valid_reps] = (
        target_boot[valid_reps] * diff_boot[valid_reps]
    ).sum(axis=1) / target_sums[valid_reps]
    finite = np.isfinite(estimates)
    finite_estimates = estimates[finite]
    if int(finite.sum()) >= max(20, repetitions // 2):
        if np.ptp(finite_estimates) == 0.0:
            ci_low, ci_high = (np.nan, np.nan)
            ci_status = "degenerate_constant"
        else:
            ci_low, ci_high = np.quantile(finite_estimates, [0.025, 0.975])
            ci_status = "ok"
    else:
        ci_low, ci_high = (np.nan, np.nan)
        ci_status = "insufficient_bootstrap"

    return {
        "diff": estimate,
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "ci_status": ci_status,
        "n_ref_total": n_ref_total,
        "n_alt_total": n_alt_total,
        "n_ref_common": n_ref_common,
        "n_alt_common": n_alt_common,
        "n_all_strata": n_strata,
        "n_common_strata": int(common.sum()),
        "coverage_ref": coverage_ref,
        "coverage_alt": coverage_alt,
        "count_coverage_ref": float(count_coverage_ref),
        "count_coverage_alt": float(count_coverage_alt),
        "common_support_share": common_share,
        "crude_weighted_diff": crude_weighted_ref - crude_weighted_alt,
        "crude_unweighted_diff": crude_unweighted_ref - crude_unweighted_alt,
        "bootstrap_reps": int(repetitions),
    }


def standardized_table(
    valid: pd.DataFrame, repetitions: int, seed: int
) -> pd.DataFrame:
    comparisons = [
        ("1", "2-4"),
        ("1", "5-10"),
        ("1", ">10"),
        ("2-4", "5-10"),
        ("2-4", ">10"),
        ("5-10", ">10"),
    ]
    analysis_sets = [
        ("heldout_all", valid, "all", [
            ("arm|subgenome|depth_exact", "stratum_arm_sg_depth"),
            ("subgenome|depth_exact", "stratum_sg_depth"),
        ]),
        ("heldout_A", valid[valid["subgenome"] == "A"], "A", [
            ("arm|depth_exact", "stratum_arm_depth"),
            ("depth_exact", "stratum_depth"),
        ]),
        ("heldout_B", valid[valid["subgenome"] == "B"], "B", [
            ("arm|depth_exact", "stratum_arm_depth"),
            ("depth_exact", "stratum_depth"),
        ]),
        ("heldout_D", valid[valid["subgenome"] == "D"], "D", [
            ("arm|depth_exact", "stratum_arm_depth"),
            ("depth_exact", "stratum_depth"),
        ]),
    ]
    rows = []
    for analysis_set, subset, subgenome, strata_specs in analysis_sets:
        if subset.empty:
            continue
        for strata_label, stratum_col in strata_specs:
            for ref_group, alt_group in comparisons:
                # Subgenome-specific comparison must retain the subgenome name.
                if subgenome != "all":
                    inside = subset[subset["subgenome"] == subgenome].copy()
                else:
                    inside = subset.copy()
                inside["group"] = inside["mac_group"]
                inside["stratum"] = inside[stratum_col]
                if not {ref_group, alt_group}.issubset(set(inside["group"].unique())):
                    continue
                try:
                    result = standardized_difference_global(
                        inside,
                        ref_group,
                        alt_group,
                        y_col="minor_ad_le1",
                        weight_col="weight",
                        stratum_col="stratum",
                        arm_col="arm",
                        block_col="block",
                        repetitions=repetitions,
                        seed=seed,
                    )
                except ValueError:
                    continue
                row = {
                    "analysis_set": analysis_set,
                    "strata": strata_label,
                    "comparison": f"{ref_group}_vs_{alt_group}",
                    "outcome": "minor_ad_le1",
                    **result,
                }
                rows.append(row)
    out = pd.DataFrame(rows)
    # Add percentage-point columns, keeping raw fractions too.
    for col in [
        "diff",
        "ci_low",
        "ci_high",
        "crude_weighted_diff",
        "crude_unweighted_diff",
    ]:
        out[col + "_pp"] = 100.0 * pd.to_numeric(out[col], errors="coerce")
    return out


def input_manifest(run: Path, heldout_arms: list[str]) -> pd.DataFrame:
    paths = [run / "format_sites.tsv"]
    for arm in heldout_arms:
        paths.append(run / "format_all" / arm / "carriers.tsv.gz")
        paths.append(run / "format_all" / arm / "sites.tsv")
    extra = run / "analysis_supplement" / "pair_and_gt_rules.tsv"
    if extra.exists():
        paths.append(extra)
    rows = []
    for path in paths:
        rows.append(
            {
                "path": str(path),
                "exists": path.exists(),
                "bytes": path.stat().st_size if path.exists() else np.nan,
                "sha256": sha256_file(path) if path.exists() else "",
            }
        )
    return pd.DataFrame(rows)


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def save_figure(fig: plt.Figure, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing figure: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_figures(
    depth_summary: pd.DataFrame,
    truncated: pd.DataFrame,
    standardized: pd.DataFrame,
    figures_dir: Path,
) -> None:
    figures_dir.mkdir(parents=True, exist_ok=True)
    sns.set_style("white")
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "legend.fontsize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
        }
    )

    # Figure 1: total AD depth distribution by MAC group, all subgenomes.
    s = depth_summary[
        (depth_summary["subgenome"] == "all")
        & (depth_summary["mac_group"].isin(MAC_GROUP_ORDER))
    ].copy()
    s["mac_group"] = pd.Categorical(s["mac_group"], categories=MAC_GROUP_ORDER, ordered=True)
    s = s.sort_values("mac_group")
    depth_cols = ["frac_D2", "frac_D3", "frac_D4", "frac_D5", "frac_D6", "frac_Dge7"]
    depth_labels = ["D=2", "D=3", "D=4", "D=5", "D=6", "D≥7"]
    colors = ["#4c78a8", "#72b7b2", "#54a24b", "#f58518", "#e45756", "#b279a2"]
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    bottom = np.zeros(len(s))
    for col, label, color in zip(depth_cols, depth_labels, colors):
        vals = s[col].to_numpy(dtype=float)
        ax.bar(s["mac_group"], vals, bottom=bottom, color=color, label=label, width=0.68)
        bottom += vals
    labels = [
        f"MAC {row.mac_group}\n(n={int(row.n_sites)})" for row in s.itertuples()
    ]
    ax.set_xticks(range(len(s)))
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("Fraction of valid heterozygous first carriers")
    ax.set_title("Held-out fixed first carrier: total AD depth by MAC group")
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1.0), loc="upper left")
    ax.text(
        0.0, -0.19,
        "Unweighted fractions; all subgenomes. D=7+ pools depths 7–36. "
        "Only valid heterozygous first carriers are shown.",
        transform=ax.transAxes, fontsize=7.5, color="#333333",
    )
    save_figure(fig, figures_dir / "mac_ad_depth_distribution.png")

    # Figure 2: observed minorAD=1 versus symmetric truncated-binomial reference.
    t = truncated[
        (truncated["mac_group"] == "all")
        & (truncated["total_depth"].isin(THEORY_DEPTHS))
    ].sort_values("total_depth")
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    ax.plot(
        t["total_depth"],
        t["theory_fraction_minor1"],
        "--o",
        color="#555555",
        label="Truncated binomial, true heterozygote",
    )
    yerr = np.vstack(
        [
            t["observed_fraction_minor1"] - t["wilson_low"],
            t["wilson_high"] - t["observed_fraction_minor1"],
        ]
    )
    ax.errorbar(
        t["total_depth"],
        t["observed_fraction_minor1"],
        yerr=yerr,
        fmt="o",
        color="#1b9e77",
        ecolor="#1b9e77",
        capsize=3,
        label="Observed (95% Wilson CI)",
    )
    ax.set_xticks(THEORY_DEPTHS)
    ax.set_ylim(-0.02, 1.06)
    ax.set_xlabel("Total AD depth (D)")
    ax.set_ylabel("P(minorAD = 1 | both alleles ≥ 1)")
    ax.set_title("Observed minorAD=1 versus truncated-binomial reference")
    ax.legend(frameon=False, loc="lower left")
    ax.text(
        0.0, -0.20,
        "Observed: valid heterozygous first carriers. The reference conditions on a true heterozygote and both alleles observed; "
        "the observed set is additionally conditioned on the caller retaining the site/carrier. D=2 matches exactly; D≥3 is not an error rate.",
        transform=ax.transAxes, fontsize=7.2, color="#333333",
    )
    save_figure(fig, figures_dir / "mac_ad_truncated_binomial.png")

    # Figure 3: standardized MAC1 differences, primary and sensitivity strata.
    primary_label = "arm|subgenome|depth_exact"
    sensitivity_label = "subgenome|depth_exact"
    comps = ["1_vs_2-4", "1_vs_5-10", "1_vs_>10"]
    labels = ["MAC 1 vs 2-4", "MAC 1 vs 5-10", "MAC 1 vs >10"]
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    y = np.arange(len(comps))
    for label, strata, color, marker, offset in [
        (primary_label, primary_label, "#1b9e77", "o", 0.10),
        (sensitivity_label, sensitivity_label, "#d95f02", "s", -0.10),
    ]:
        q = standardized[
            (standardized["analysis_set"] == "heldout_all")
            & (standardized["strata"] == strata)
            & (standardized["analysis_set"] == "heldout_all")
        ]
        xs, lows, highs = [], [], []
        for comp in comps:
            row = q[q["comparison"] == comp]
            if row.empty:
                xs.append(np.nan)
                lows.append(np.nan)
                highs.append(np.nan)
            else:
                r = row.iloc[0]
                xs.append(float(r["diff_pp"]))
                lows.append(float(r["ci_low_pp"]))
                highs.append(float(r["ci_high_pp"]))
        ax.errorbar(
            xs,
            y + offset,
            xerr=[np.asarray(xs) - np.asarray(lows), np.asarray(highs) - np.asarray(xs)],
            fmt=marker,
            color=color,
            ecolor=color,
            capsize=3,
            markersize=5,
            label=strata,
        )
    ax.axvline(0.0, color="#888888", linestyle="--", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Standardized difference in minorAD≤1 (percentage points, MAC 1 minus comparison)")
    ax.set_title("Held-out, all subgenomes: depth- and subgenome-standardized differences")
    ax.legend(frameon=False, loc="lower right")
    ax.text(
        0.0, -0.20,
        "Weighted direct standardization to pooled common support; 95% CI from within-arm 10 Mb block bootstrap. "
        "The arm|subgenome|depth model has lower common support for MAC >10.",
        transform=ax.transAxes, fontsize=7.2, color="#333333",
    )
    save_figure(fig, figures_dir / "mac_ad_standardized.png")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--figures", type=Path, default=None)
    parser.add_argument("--repetitions", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261220)
    args = parser.parse_args()

    run = args.run.resolve()
    output = args.output.resolve()
    figures = args.figures.resolve() if args.figures is not None else None
    if output.is_relative_to(run):
        raise SystemExit("Refusing to write outputs under the read-only 21run input")
    if figures is not None and figures.is_relative_to(run):
        raise SystemExit("Refusing to write figures under the read-only 21run input")
    if args.repetitions < 20:
        raise SystemExit("--repetitions must be at least 20")

    existing = [output / name for name in OUTPUT_FILES if (output / name).exists()]
    if figures is not None:
        existing += [figures / name for name in FIGURE_FILES if (figures / name).exists()]
    if existing:
        raise SystemExit(
            "Refusing to replace existing outputs: " + ", ".join(str(p) for p in existing)
        )

    first, valid, checks, crosscheck_status = load_heldout_fixed_carriers(run)
    selection_summary = selection_summary_table(checks, crosscheck_status)
    selection_by_group = selection_by_group_table(first)
    depth_distribution, depth_summary = depth_tables(valid)
    minor_by_depth = minor_by_depth_table(valid)
    truncated = truncated_table(valid)
    standardized = standardized_table(valid, args.repetitions, args.seed)
    manifest = input_manifest(run, sorted(first["arm"].unique().tolist()))

    output.mkdir(parents=True, exist_ok=True)
    write_tsv(selection_summary, output / "mac_ad_selection_summary.tsv")
    write_tsv(selection_by_group, output / "mac_ad_selection_by_group.tsv")
    write_tsv(first, output / "mac_ad_fixed1_audit.tsv")
    write_tsv(valid, output / "mac_ad_selected_heterozygotes.tsv")
    write_tsv(depth_distribution, output / "mac_ad_depth_distribution.tsv")
    write_tsv(depth_summary, output / "mac_ad_depth_summary.tsv")
    write_tsv(minor_by_depth, output / "mac_ad_minor_by_depth.tsv")
    write_tsv(truncated, output / "mac_ad_truncated_binomial.tsv")
    write_tsv(standardized, output / "mac_ad_standardized.tsv")
    write_tsv(manifest, output / "mac_ad_input_manifest.tsv")

    if figures is not None:
        make_figures(depth_summary, truncated, standardized, figures)

    print(
        f"Held-out first carriers: {checks['heldout_format_mac_ge1_sites']} sites; "
        f"valid heterozygotes: {checks['valid_het_selected']}; "
        f"minorAD<=1: {checks['minor_reads_le1']} "
        f"({checks['minor_reads_le1_unweighted_fraction']:.2%} unweighted, "
        f"{checks['minor_reads_le1_weighted_fraction']:.2%} weighted); "
        f"21run cross-check: {crosscheck_status}."
    )
    print(f"Wrote tables to {output}")
    if figures is not None:
        print(f"Wrote figures to {figures}")


if __name__ == "__main__":
    main()
