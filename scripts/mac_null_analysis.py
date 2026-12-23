#!/usr/bin/env python3
"""MAC-count effects versus genotype structure and technical proxies.

Reads the representative 105k GT frame and the equal-frequency FORMAT subset
from the read-only 21run_mac_reliability run, and writes run-local tables.
The analysis treats MAC as the minor-allele count without REF/ALT orientation.
Genotype denominators use called individuals (N_called = an / 2 = samples -
missing), never total panel samples. Random pairing of k minor alleles among
2N gene copies is only a reference, not a truth model for wheat selfing or
population structure.
"""

from __future__ import annotations

import argparse
import hashlib
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

MAC_BIN_ORDER = [str(k) for k in range(1, 11)] + ["11-19", "20-49", "50+"]
DISTRIBUTION_BINS = [str(k) for k in range(1, 11)] + ["11-19", "20-49"]
MAC_GROUP_ORDER = ["1", "2-4", "5-10"]
CALL_BIN_ORDER = ["<0.80", "0.80-0.90", "0.90-0.95", ">=0.95"]
MQ_KNOWN_STATUSES = {"numeric", "numeric_duplicate_identical"}


def mac_bin_series(values: pd.Series) -> pd.Series:
    """Map integer minor-allele counts to the requested final bins."""
    m = pd.to_numeric(values, errors="coerce")
    out = pd.Series("invalid", index=m.index, dtype=object)
    out[m == 0] = "0"
    for k in range(1, 11):
        out[m == k] = str(k)
    out[(m >= 11) & (m <= 19)] = "11-19"
    out[(m >= 20) & (m <= 49)] = "20-49"
    out[m >= 50] = "50+"
    out[m.isna()] = "invalid"
    return out


def mac_group_series(values: pd.Series) -> pd.Series:
    """Map MAC to the three comparison groups used for technical proxies."""
    m = pd.to_numeric(values, errors="coerce")
    out = pd.Series(np.nan, index=m.index, dtype=object)
    out[m == 1] = "1"
    out[(m >= 2) & (m <= 4)] = "2-4"
    out[(m >= 5) & (m <= 10)] = "5-10"
    return out


def call_bin_series(values: pd.Series) -> pd.Series:
    c = pd.to_numeric(values, errors="coerce")
    out = pd.Series("invalid", index=c.index, dtype=object)
    out[c < 0.80] = "<0.80"
    out[(c >= 0.80) & (c < 0.90)] = "0.80-0.90"
    out[(c >= 0.90) & (c < 0.95)] = "0.90-0.95"
    out[c >= 0.95] = ">=0.95"
    out[c.isna()] = "invalid"
    return out


def log_comb(n, k):
    return gammaln(np.asarray(n, dtype=float) + 1) - gammaln(
        np.asarray(k, dtype=float) + 1
    ) - gammaln(np.asarray(n, dtype=float) - np.asarray(k, dtype=float) + 1)


def expected_heterozygotes(k, n):
    """E(H) under uniform random pairing of k minor copies among 2N copies."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    return k * (2.0 * n - k) / (2.0 * n - 1.0)


def probability_all_heterozygous(k, n):
    """P(R = 0), i.e. all k minor copies occur in distinct heterozygotes."""
    k, n = np.broadcast_arrays(
        np.asarray(k, dtype=float), np.asarray(n, dtype=float)
    )
    out = np.zeros(k.shape, dtype=float)
    ok = (k >= 1) & (k <= n) & (n >= 1)
    logp = np.full(k.shape, -np.inf, dtype=float)
    if np.any(ok):
        logp[ok] = (
            log_comb(n[ok], k[ok])
            + k[ok] * math.log(2.0)
            - log_comb(2.0 * n[ok], k[ok])
        )
    out[ok] = np.exp(logp[ok])
    return out


def probability_h(k, n, h):
    """P(H = h | fixed k, N) under uniform random pairing."""
    k, n, h = np.broadcast_arrays(
        np.asarray(k, dtype=float),
        np.asarray(n, dtype=float),
        np.asarray(h, dtype=float),
    )
    out = np.zeros(k.shape, dtype=float)
    valid = (
        (k >= 1)
        & (n >= 1)
        & (h >= 0)
        & (h == np.floor(h))
        & (h <= k)
        & (h <= n)
        & (h <= 2.0 * n - k)
        & ((h.astype(int) - k.astype(int)) % 2 == 0)
    )
    if np.any(valid):
        r = (k[valid] - h[valid]) / 2.0
        logp = (
            log_comb(n[valid], h[valid])
            + h[valid] * math.log(2.0)
            + log_comb(n[valid] - h[valid], r)
            - log_comb(2.0 * n[valid], k[valid])
        )
        out[valid] = np.exp(logp)
    return out


def theory_h_distribution(k: int, n: int) -> pd.DataFrame:
    """Exact fixed-k H distribution for scalar k and N (used in tests)."""
    rows = []
    h_allowed = np.arange(0, k + 1)
    h_allowed = h_allowed[(h_allowed.astype(int) - k) % 2 == 0]
    for h in h_allowed:
        rows.append((int(h), float(probability_h(k, n, h))))
    dist = pd.DataFrame(rows, columns=["h", "probability"])
    dist["r"] = (k - dist["h"]) // 2
    return dist


def conditional_inbreeding(k: int, n: int, f: float):
    """Illustrative inbreeding-F genotype model conditioned on total minor count.

    The model uses multinomial genotype probabilities with inbreeding
    coefficient F and plug-in minor frequency p = k / (2N). At F = 0 it is
    equivalent to uniform random pairing of k minor copies. This is a
    sensitivity reference, not a fitted demographic model.
    """
    if not (0.0 <= f < 1.0):
        raise ValueError("F must satisfy 0 <= F < 1")
    if k < 1 or n < 1 or k > n:
        raise ValueError("Require 1 <= k <= N")
    p = k / (2.0 * n)
    q = 1.0 - p
    p2 = p * p + f * p * q  # minor homozygote
    p1 = 2.0 * p * q * (1.0 - f)  # heterozygote
    p0 = q * q + f * p * q  # major homozygote
    h = np.arange(0, k + 1)
    h = h[(h.astype(int) - k) % 2 == 0]
    r = ((k - h) // 2).astype(int)
    valid = r <= (n - h)
    h = h[valid]
    r = r[valid]
    logp = (
        log_comb(n, h)
        + log_comb(n - h, r)
        + np.where(h > 0, h * math.log(p1) if p1 > 0 else -np.inf, 0.0)
        + np.where(r > 0, r * math.log(p2) if p2 > 0 else -np.inf, 0.0)
        + np.where(
            (n - h - r) > 0,
            (n - h - r) * math.log(p0) if p0 > 0 else -np.inf,
            0.0,
        )
    )
    logp = np.asarray(logp, dtype=float)
    if not np.isfinite(logp).any():
        return np.nan, np.nan, pd.DataFrame()
    lse = logsumexp(logp)
    prob = np.exp(logp - lse)
    prob = prob / prob.sum()
    mean_h = float(np.sum(h * prob))
    all_het = float(prob[h == k].sum()) if np.any(h == k) else 0.0
    dist = pd.DataFrame({"h": h.astype(int), "r": r, "probability": prob})
    return mean_h, all_het, dist


def weighted_median(values, weights):
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    ok = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not np.any(ok):
        return np.nan
    v = values[ok]
    w = weights[ok]
    order = np.argsort(v)
    v, w = v[order], w[order]
    cut = 0.5 * w.sum()
    idx = int(np.searchsorted(np.cumsum(w), cut, side="left"))
    return float(v[min(idx, len(v) - 1)])


GENOTYPE_NUMERIC_FIELDS = (
    "an", "ac", "mac", "h", "r", "c", "samples", "missing",
)

STRICT_CHECK_DESCRIPTIONS = {
    "nonfinite_required": "at least one required count field is NaN or infinite",
    "negative_count": "a required count field is negative",
    "noninteger_count": "H, R, or C is not integer-valued",
    "n_called_nonpositive": "samples - missing <= 0",
    "an_not_2N": "an != 2*N_called",
    "ac_out_of_range": "ac < 0 or ac > an",
    "mac_not_min": "mac != min(ac, an-ac)",
    "mac_negative": "mac < 0",
    "mac_gt_N": "mac > N_called",
    "dosage_mismatch": "mac != H + 2R",
    "carrier_mismatch": "C != H + R",
    "c_gt_N": "C > N_called",
    "parity_mismatch": "(H - mac) is odd",
}


def strict_genotype_checks(df: pd.DataFrame) -> tuple[pd.Series, pd.DataFrame]:
    """Return count-validity and per-criterion failure flags.

    A row is count-valid when all required fields are finite and nonnegative,
    H/R/C are integer-valued, N_called is positive, an == 2*N_called,
    ac is within [0, an], mac == min(ac, an-ac), the dosage equations
    mac == H + 2R and C == H + R hold, C <= N_called, and H has the same
    parity as mac. MAC==0 is count-valid but is excluded by the analysis
    eligibility rule mac>=1. The same checks are used for frame and FORMAT.
    """
    vals = {
        col: pd.to_numeric(df[col], errors="coerce")
        for col in GENOTYPE_NUMERIC_FIELDS
    }
    an = vals["an"]
    ac = vals["ac"]
    mac = vals["mac"]
    h = vals["h"]
    r = vals["r"]
    c = vals["c"]
    n_called = vals["samples"] - vals["missing"]
    required = [vals[col] for col in GENOTYPE_NUMERIC_FIELDS]

    flags = pd.DataFrame(index=df.index)
    flags["nonfinite_required"] = ~np.logical_and.reduce(
        [np.isfinite(x) for x in required]
    )
    flags["negative_count"] = np.logical_or.reduce([x < 0 for x in required])
    flags["noninteger_count"] = np.logical_or.reduce(
        [
            np.isfinite(x) & (x != np.floor(x))
            for x in (h, r, c)
        ]
    )
    flags["n_called_nonpositive"] = ~(n_called > 0)
    flags["an_not_2N"] = ~(an == 2.0 * n_called)
    flags["ac_out_of_range"] = ~((ac >= 0) & (ac <= an))
    flags["mac_not_min"] = ~(mac == np.minimum(ac, an - ac))
    flags["mac_negative"] = ~(mac >= 0)
    flags["mac_gt_N"] = ~(mac <= n_called)
    flags["dosage_mismatch"] = ~(mac == h + 2.0 * r)
    flags["carrier_mismatch"] = ~(c == h + r)
    flags["c_gt_N"] = ~(c <= n_called)
    flags["parity_mismatch"] = ~(((h - mac) % 2) == 0)
    count_valid = ~flags.any(axis=1)
    return count_valid, flags


def _load_mq(run: Path, arms: list[str]) -> pd.DataFrame:
    status = pd.read_csv(run / "mq_frame_v2" / "status.tsv", sep="\t", dtype={"arm": str})
    if set(status["arm"]) != set(arms):
        raise ValueError("MQ status arms do not match the frame")
    tables = [
        pd.read_csv(run / "mq_frame_v2" / arm / "mq.tsv", sep="\t", dtype={"id": str})
        for arm in arms
    ]
    data = pd.concat(tables, ignore_index=True)
    if data["id"].duplicated().any():
        raise ValueError("Duplicate MQ site IDs")
    return data


def _load_format_all(run: Path, arms: list[str]) -> pd.DataFrame:
    status = pd.read_csv(run / "format_all" / "status.tsv", sep="\t", dtype={"arm": str})
    if set(status["arm"]) != set(arms):
        raise ValueError("FORMAT status arms do not match the frame")
    tables = []
    for arm in arms:
        table = pd.read_csv(
            run / "format_all" / arm / "sites.tsv", sep="\t", dtype={"id": str}
        )
        tables.append(table)
    data = pd.concat(tables, ignore_index=True)
    if data["id"].duplicated().any():
        raise ValueError("Duplicate FORMAT site IDs")
    return data


def load_inputs(run: Path):
    """Load and validate the frame and FORMAT subset; return prepared data."""
    frame = pd.read_csv(
        run / "site_frame_final_v2.tsv",
        sep="\t",
        dtype={
            "id": str,
            "arm": str,
            "subgenome": str,
            "split": str,
            "chrom": str,
        },
    )
    if len(frame) != 105000 or frame["id"].duplicated().any():
        raise ValueError("Expected 105,000 unique frame rows")
    required = {
        "id", "arm", "subgenome", "split", "chrom", "pos", "an", "ac", "mac",
        "h", "r", "c", "missing", "samples", "site_probability",
    }
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"Frame lacks columns: {sorted(missing)}")

    arms = sorted(frame["arm"].unique())
    mq = _load_mq(run, arms)
    para = pd.read_csv(run / "paramask_annotations.tsv", sep="\t", dtype={"id": str})
    if len(para) != len(frame) or para["id"].duplicated().any():
        raise ValueError("Unexpected ParaMask annotation table")
    if set(mq["id"]) != set(frame["id"]) or set(para["id"]) != set(frame["id"]):
        raise ValueError("Incomplete MQ or ParaMask join")

    frame = frame.merge(
        mq[["id", "mq", "status"]], on="id", validate="one_to_one"
    )
    frame = frame.merge(
        para[["id", "paramask_region"]], on="id", validate="one_to_one"
    )
    if len(frame) != 105000:
        raise ValueError("Frame join changed row count")

    for col in ("an", "ac", "mac", "h", "r", "c", "missing", "samples",
                "site_probability", "pos", "mq"):
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    frame["N_called"] = frame["samples"] - frame["missing"]
    frame["MAF"] = frame["mac"] / (2.0 * frame["N_called"])
    frame["all_het"] = frame["r"] == 0
    frame["call_rate"] = frame["N_called"] / frame["samples"]
    frame["block"] = ((frame["pos"].astype("int64") - 1) // 10_000_000).astype("int64")
    frame["mac_bin"] = mac_bin_series(frame["mac"])
    frame["mac_group"] = mac_group_series(frame["mac"])
    frame["call_bin"] = call_bin_series(frame["call_rate"])
    frame["weight"] = 1.0 / frame["site_probability"]

    frame["mq_known"] = frame["status"].isin(MQ_KNOWN_STATUSES)
    frame["mq_unknown"] = ~frame["mq_known"]
    frame["mq_low30"] = frame["mq_known"] & (frame["mq"] < 30.0)
    frame["paramask_classified"] = frame["paramask_region"].isin(
        ["single_region", "multi_region"]
    )
    frame["paramask_multi"] = frame["paramask_region"] == "multi_region"
    frame["call_fail80"] = frame["call_rate"] < 0.80

    frame_count_valid, _ = strict_genotype_checks(frame)
    valid = frame_count_valid & (frame["mac"] >= 1)
    frame["valid_mac_ge1"] = valid
    frame_valid = frame.loc[valid].copy()
    for col in ("mac", "h", "r", "c", "N_called", "an", "ac", "samples", "missing"):
        frame_valid[col] = frame_valid[col].astype("int64")
    frame_valid["mac_bin"] = pd.Categorical(
        frame_valid["mac_bin"], categories=MAC_BIN_ORDER, ordered=True
    )
    frame_valid["mac_group"] = pd.Categorical(
        frame_valid["mac_group"], categories=MAC_GROUP_ORDER, ordered=True
    )
    frame_valid["call_bin"] = pd.Categorical(
        frame_valid["call_bin"], categories=CALL_BIN_ORDER, ordered=True
    )
    frame_valid["theory_E_H"] = expected_heterozygotes(
        frame_valid["mac"].to_numpy(), frame_valid["N_called"].to_numpy()
    )
    frame_valid["theory_all_het"] = probability_all_heterozygous(
        frame_valid["mac"].to_numpy(), frame_valid["N_called"].to_numpy()
    )
    frame_valid["diff_H"] = frame_valid["h"] - frame_valid["theory_E_H"]
    frame_valid["diff_all_het"] = (
        frame_valid["all_het"].astype(float) - frame_valid["theory_all_het"]
    )

    selected = pd.read_csv(run / "format_sites.tsv", sep="\t", dtype={"id": str})
    fmt_all = _load_format_all(run, arms)
    if len(selected) != 2520 or selected["id"].duplicated().any():
        raise ValueError("Expected 2,520 unique FORMAT subset rows")
    selected = selected.merge(
        fmt_all[
            [
                "id", "fixed1_status", "fixed1_minor_reads", "valid_ad",
                "gt_agree", "two_carriers_ge2",
            ]
        ],
        on="id",
        validate="one_to_one",
    )
    if len(selected) != 2520:
        raise ValueError("FORMAT subset join changed row count")
    for col in (
        "an", "ac", "mac", "h", "r", "c", "missing", "samples", "pos",
        "site_weight", "fixed1_minor_reads",
    ):
        selected[col] = pd.to_numeric(selected[col], errors="coerce")
    selected["N_called"] = selected["samples"] - selected["missing"]
    selected["call_rate"] = selected["N_called"] / selected["samples"]
    selected["block"] = ((selected["pos"].astype("int64") - 1) // 10_000_000).astype("int64")
    selected["mac_bin"] = mac_bin_series(selected["mac"])
    selected["mac_group"] = mac_group_series(selected["mac"])
    selected["call_bin"] = call_bin_series(selected["call_rate"])
    selected["weight"] = selected["site_weight"]
    selected["fixed1_valid"] = selected["fixed1_status"] == "valid"
    selected["ad_fixed1_ge2"] = selected["fixed1_valid"] & (
        selected["fixed1_minor_reads"] >= 2
    )
    selected_count_valid, _ = strict_genotype_checks(selected)
    selected["valid_mac_ge1"] = selected_count_valid & (selected["mac"] >= 1)
    fmt_valid = selected.loc[selected["valid_mac_ge1"]].copy()
    for col in ("mac", "h", "r", "c", "N_called", "an", "ac", "samples", "missing"):
        fmt_valid[col] = fmt_valid[col].astype("int64")
    fmt_valid["mac_bin"] = pd.Categorical(
        fmt_valid["mac_bin"], categories=MAC_BIN_ORDER, ordered=True
    )
    fmt_valid["mac_group"] = pd.Categorical(
        fmt_valid["mac_group"], categories=MAC_GROUP_ORDER, ordered=True
    )
    fmt_valid["call_bin"] = pd.Categorical(
        fmt_valid["call_bin"], categories=CALL_BIN_ORDER, ordered=True
    )

    diagnostics = {
        "frame_rows": int(len(frame)),
        "frame_mac_zero_rows": int((pd.to_numeric(frame["mac"], errors="coerce") == 0).sum()),
        "frame_invalid_mac_rows": int(
            ((~valid) & (pd.to_numeric(frame["mac"], errors="coerce") != 0)).sum()
        ),
        "frame_not_eligible_rows": int((~valid).sum()),
        "frame_valid_mac_ge1_rows": int(len(frame_valid)),
        "frame_count_valid_rows": int(frame_count_valid.sum()),
        "frame_strict_invalid_rows": int((~frame_count_valid).sum()),
        "frame_k_gt_half_n_rows": int((frame["mac"] > frame["N_called"] / 2.0).sum()),
        "frame_k_ge_n_rows": int((frame["mac"] >= frame["N_called"]).sum()),
        "frame_max_k_over_n": float(
            (frame.loc[frame["N_called"] > 0, "mac"]
             / frame.loc[frame["N_called"] > 0, "N_called"]).max()
        ),
        "frame_no_missing_genotype_rows": int((frame["missing"] == 0).sum()),
        "frame_zero_N_called_rows": int((frame["N_called"] == 0).sum()),
        "frame_min_missing": int(frame["missing"].min()),
        "frame_max_missing": int(frame["missing"].max()),
        "frame_min_N_called": int(frame["N_called"].min()),
        "frame_max_N_called": int(frame["N_called"].max()),
        "frame_valid_min_N_called": int(frame_valid["N_called"].min()),
        "frame_mq_known": int(frame["mq_known"].sum()),
        "frame_mq_unknown": int(frame["mq_unknown"].sum()),
        "frame_paramask_classified": int(frame["paramask_classified"].sum()),
        "frame_paramask_multi": int(frame["paramask_multi"].sum()),
        "format_rows": int(len(selected)),
        "format_valid_mac_ge1_rows": int(len(fmt_valid)),
        "format_count_valid_rows": int(selected_count_valid.sum()),
        "format_strict_invalid_rows": int((~selected_count_valid).sum()),
        "format_mac_zero_rows": int((selected["mac"] == 0).sum()),
        "format_k_gt_half_n_rows": int((selected["mac"] > selected["N_called"] / 2.0).sum()),
        "format_k_ge_n_rows": int((selected["mac"] >= selected["N_called"]).sum()),
        "format_fixed1_valid": int(fmt_valid["fixed1_valid"].sum()),
        "format_ad_ge2": int(fmt_valid["ad_fixed1_ge2"].sum()),
    }
    mac1 = frame_valid[frame_valid["mac"] == 1]
    diagnostics["mac1_sites"] = int(len(mac1))
    diagnostics["mac1_h_ne_1"] = int((mac1["h"] != 1).sum())
    diagnostics["mac1_r_ne_0"] = int((mac1["r"] != 0).sum())
    diagnostics["h_parity_violations"] = int(
        (((frame_valid["h"] - frame_valid["mac"]) % 2) != 0).sum()
    )
    return frame_valid, fmt_valid, diagnostics


def _weighted_values(df: pd.DataFrame, col: str, weight_col: str = "weight"):
    w = df[weight_col].to_numpy(dtype=float)
    x = df[col].to_numpy(dtype=float)
    return w, x


def _weighted_mean(df: pd.DataFrame, col: str, weight_col: str = "weight") -> float:
    w, x = _weighted_values(df, col, weight_col)
    den = float(w.sum())
    return float(np.sum(w * x) / den) if den > 0 else np.nan


def _weighted_ratio_sums(df: pd.DataFrame, num: str, den: str, weight_col: str = "weight") -> float:
    w = df[weight_col].to_numpy(dtype=float)
    n = df[num].to_numpy(dtype=float)
    d = df[den].to_numpy(dtype=float)
    total_den = float(np.sum(w * d))
    return float(np.sum(w * n) / total_den) if total_den > 0 else np.nan


def _block_sums(df: pd.DataFrame, cols: dict[str, str], weight_col: str = "weight"):
    """Return block-level sums for weight and named weight*value columns."""
    tmp = df[["arm", "block", weight_col]].copy()
    for out_name, source in cols.items():
        tmp[f"wd_{out_name}"] = tmp[weight_col] * df[source].to_numpy(dtype=float)
    grouped = tmp.groupby(["arm", "block"], sort=True)[
        [weight_col] + [f"wd_{out_name}" for out_name in cols]
    ].sum()
    return grouped


def block_bootstrap_weighted_diffs(
    df: pd.DataFrame,
    diff_columns: list[str],
    weight_col: str = "weight",
    repetitions: int = 200,
    seed: int = 20261220,
) -> dict[str, tuple[float, float]]:
    """Stratified 10 Mb block bootstrap for weighted mean differences."""
    tmp = df[["arm", "block", weight_col]].copy()
    cols = {}
    for name in diff_columns:
        cols[name] = f"wd_{name}"
        tmp[cols[name]] = tmp[weight_col] * df[name].to_numpy(dtype=float)
    blocks = tmp.groupby(["arm", "block"], sort=True)[[weight_col] + list(cols.values())].sum()
    rng = np.random.default_rng(seed)
    n_reps = repetitions
    den = np.zeros(n_reps, dtype=float)
    num = {name: np.zeros(n_reps, dtype=float) for name in diff_columns}
    for _, subset in blocks.groupby(level=0, sort=True):
        values = subset.to_numpy(dtype=float)
        idx = rng.integers(0, len(values), size=(n_reps, len(values)))
        sampled = values[idx].sum(axis=1)
        den += sampled[:, 0]
        for col_idx, name in enumerate(diff_columns, start=1):
            num[name] += sampled[:, col_idx]
    out = {}
    valid = den > 0
    if int(valid.sum()) < max(20, n_reps // 2):
        return {name: (np.nan, np.nan) for name in diff_columns}
    for name in diff_columns:
        estimates = np.full(n_reps, np.nan, dtype=float)
        estimates[valid] = num[name][valid] / den[valid]
        out[name] = tuple(np.quantile(estimates[valid], [0.025, 0.975]))
    return out


def genotype_summary(frame: pd.DataFrame, repetitions: int, seed: int) -> pd.DataFrame:
    rows = []
    for split in ("discovery", "heldout", "exploratory"):
        for sg in ("all", "A", "B", "D"):
            base = frame[frame["split"] == split]
            if sg != "all":
                base = base[base["subgenome"] == sg]
            for bin_name in MAC_BIN_ORDER:
                g = base[base["mac_bin"] == bin_name]
                if g.empty:
                    continue
                w = g["weight"].to_numpy(dtype=float)
                W = float(w.sum())
                mac = g["mac"].to_numpy(dtype=float)
                n = g["N_called"].to_numpy(dtype=float)
                h = g["h"].to_numpy(dtype=float)
                r = g["r"].to_numpy(dtype=float)
                c = g["c"].to_numpy(dtype=float)
                all_het = g["all_het"].to_numpy(dtype=float)
                theory_eh = g["theory_E_H"].to_numpy(dtype=float)
                theory_het = g["theory_all_het"].to_numpy(dtype=float)
                diff_h = h - theory_eh
                diff_het = all_het - theory_het
                cis = block_bootstrap_weighted_diffs(
                    g, ["diff_H", "diff_all_het"], repetitions=repetitions, seed=seed
                )
                parity = "mixed"
                if bin_name in [str(k) for k in range(1, 11)]:
                    parity = "even" if int(bin_name) % 2 == 0 else "odd"
                rows.append(
                    {
                        "split": split,
                        "subgenome": sg,
                        "mac_bin": bin_name,
                        "H_parity": parity,
                        "n_sites": int(len(g)),
                        "weight_sum": W,
                        "N_called_mean": float(np.sum(w * n) / W),
                        "MAF": float(np.sum(w * mac) / np.sum(w * 2.0 * n)),
                        "H_mean": float(np.sum(w * h) / W),
                        "Ho": float(np.sum(w * h) / np.sum(w * n)),
                        "H_C": float(np.sum(w * h) / np.sum(w * c)),
                        "H_MAC": float(np.sum(w * h) / np.sum(w * mac)),
                        "R_mean": float(np.sum(w * r) / W),
                        "C_mean": float(np.sum(w * c) / W),
                        "all_het_obs": float(np.sum(w * all_het) / W),
                        "E_H_theory": float(np.sum(w * theory_eh) / W),
                        "all_het_theory": float(np.sum(w * theory_het) / W),
                        "Ho_theory": float(np.sum(w * theory_eh) / np.sum(w * n)),
                        "diff_H": float(np.sum(w * diff_h) / W),
                        "diff_H_ci_low": cis["diff_H"][0],
                        "diff_H_ci_high": cis["diff_H"][1],
                        "diff_all_het": float(np.sum(w * diff_het) / W),
                        "diff_all_het_ci_low": cis["diff_all_het"][0],
                        "diff_all_het_ci_high": cis["diff_all_het"][1],
                    }
                )
    out = pd.DataFrame(rows)
    order = {name: i for i, name in enumerate(MAC_BIN_ORDER)}
    out["_bin_order"] = out["mac_bin"].map(order)
    out = out.sort_values(["split", "subgenome", "_bin_order"]).drop(columns="_bin_order")
    return out.reset_index(drop=True)


def h_distribution(frame: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for split in ("discovery", "heldout", "exploratory"):
        for sg in ("all", "A", "B", "D"):
            base = frame[frame["split"] == split]
            if sg != "all":
                base = base[base["subgenome"] == sg]
            for bin_name in DISTRIBUTION_BINS:
                g = base[base["mac_bin"] == bin_name]
                if g.empty:
                    continue
                w = g["weight"].to_numpy(dtype=float)
                W = float(w.sum())
                k = g["mac"].to_numpy(dtype=float)
                n = g["N_called"].to_numpy(dtype=float)
                obs_h = g["h"].to_numpy(dtype=int)
                n_median = weighted_median(n, w)
                k_mean = float(np.sum(w * k) / W)
                max_k = int(k.max())
                for h in range(0, max_k + 1):
                    observed = float(w[obs_h == h].sum() / W)
                    # Exact per-site probability of H = h, then weighted average.
                    # The formula is zero for parity-incompatible h and h > k.
                    theory = float(
                        np.sum(w * probability_h(k, n, np.full_like(k, h))) / W
                    )
                    if observed == 0.0 and theory == 0.0:
                        continue
                    rows.append(
                        {
                            "split": split,
                            "subgenome": sg,
                            "mac_bin": bin_name,
                            "h": h,
                            "H_parity": "even" if h % 2 == 0 else "odd",
                            "observed_fraction": observed,
                            "theory_fraction": theory,
                            "n_sites": int(len(g)),
                            "N_called_median": n_median,
                            "k_weighted_mean": k_mean,
                        }
                    )
    out = pd.DataFrame(rows)
    order = {name: i for i, name in enumerate(DISTRIBUTION_BINS)}
    out["_bin_order"] = out["mac_bin"].map(order)
    out = out.sort_values(["split", "subgenome", "_bin_order", "h"]).drop(columns="_bin_order")
    return out.reset_index(drop=True)


def inbreeding_sensitivity(frame: pd.DataFrame) -> pd.DataFrame:
    rows = []
    f_values = (0.0, 0.5, 0.9, 0.95)
    for split in ("discovery", "heldout"):
        for sg in ("all", "A", "B", "D"):
            base = frame[frame["split"] == split]
            if sg != "all":
                base = base[base["subgenome"] == sg]
            for bin_name in DISTRIBUTION_BINS:
                g = base[base["mac_bin"] == bin_name]
                if g.empty:
                    continue
                w = g["weight"].to_numpy(dtype=float)
                W = float(w.sum())
                n_rep = weighted_median(g["N_called"].to_numpy(), w)
                k_weights = g.groupby("mac", observed=True)["weight"].sum()
                k_weights = k_weights / k_weights.sum()
                obs_h = float(np.sum(w * g["h"].to_numpy(dtype=float)) / W)
                obs_all_het = float(np.sum(w * g["all_het"].to_numpy(dtype=float)) / W)
                for f in f_values:
                    e_h = 0.0
                    p_het = 0.0
                    for k_val, k_weight in k_weights.items():
                        eh, ph, _ = conditional_inbreeding(int(k_val), int(n_rep), f)
                        e_h += float(k_weight) * eh
                        p_het += float(k_weight) * ph
                    rows.append(
                        {
                            "split": split,
                            "subgenome": sg,
                            "mac_bin": bin_name,
                            "n_sites": int(len(g)),
                            "N_called_median": n_rep,
                            "k_weighted_mean": float(np.sum(k_weights.index.to_numpy(dtype=float) * k_weights.to_numpy())),
                            "F": f,
                            "E_H_F": e_h,
                            "Ho_F": e_h / n_rep,
                            "all_het_F": p_het,
                            "H_mean_obs": obs_h,
                            "all_het_obs": obs_all_het,
                        }
                    )
    out = pd.DataFrame(rows)
    order = {name: i for i, name in enumerate(DISTRIBUTION_BINS)}
    out["_bin_order"] = out["mac_bin"].map(order)
    out = out.sort_values(["split", "subgenome", "_bin_order", "F"]).drop(columns="_bin_order")
    return out.reset_index(drop=True)


def _prepare_standardized_frame(df: pd.DataFrame) -> pd.DataFrame:
    return df.copy()


def standardized_difference(
    df: pd.DataFrame,
    ref_group: str,
    alt_group: str,
    y_col: str,
    eligible_col: str | None,
    weight_col: str,
    stratum_col: str,
    repetitions: int,
    seed: int,
) -> dict:
    """Directly standardized difference (ref - alt) on common support.

    Strata are arm-crossed with call-rate bins (or arm alone for call-rate
    outcomes). The target distribution is the pooled eligible weight within
    strata containing both groups. Blocks are 10 Mb arm-internal units.
    """
    d = df[df["group"].isin([ref_group, alt_group])].copy()
    if eligible_col is None:
        d["eligible_value"] = 1.0
    else:
        d["eligible_value"] = pd.to_numeric(d[eligible_col], errors="coerce").fillna(0.0).astype(float)
    d["y_value"] = pd.to_numeric(d[y_col], errors="coerce").fillna(0.0).astype(float)
    d["num_value"] = d[weight_col].to_numpy(dtype=float) * d["y_value"].to_numpy() * d["eligible_value"].to_numpy()
    d["den_value"] = d[weight_col].to_numpy(dtype=float) * d["eligible_value"].to_numpy()

    site_counts = (
        d.groupby([stratum_col, "group"])["eligible_value"].sum().unstack(fill_value=0)
    )
    for col in (ref_group, alt_group):
        if col not in site_counts.columns:
            site_counts[col] = 0.0
    common_site = (site_counts[ref_group] > 0) & (site_counts[alt_group] > 0)
    n_ref_total = int(site_counts[ref_group].sum())
    n_alt_total = int(site_counts[alt_group].sum())
    n_ref_common = int(site_counts.loc[common_site, ref_group].sum())
    n_alt_common = int(site_counts.loc[common_site, alt_group].sum())
    n_common_strata = int(common_site.sum())
    n_all_strata = int(len(site_counts))

    agg = (
        d.groupby(["arm", "block", "group", stratum_col], sort=True)[["num_value", "den_value"]]
        .sum()
        .reset_index()
    )
    arms = []
    for arm, arm_df in agg.groupby("arm", sort=True):
        strata = sorted(arm_df[stratum_col].unique())
        blocks = sorted(arm_df["block"].unique())
        s_index = {s: i for i, s in enumerate(strata)}
        b_index = {b: i for i, b in enumerate(blocks)}
        g_index = {ref_group: 0, alt_group: 1}
        num_arr = np.zeros((len(blocks), 2, len(strata)), dtype=float)
        den_arr = np.zeros((len(blocks), 2, len(strata)), dtype=float)
        for row in arm_df.itertuples(index=False):
            b = b_index[getattr(row, "block")]
            gi = g_index[getattr(row, "group")]
            si = s_index[getattr(row, stratum_col)]
            num_arr[b, gi, si] = float(row.num_value)
            den_arr[b, gi, si] = float(row.den_value)
        arms.append((num_arr, den_arr))
    if not arms:
        return {
            "diff": np.nan, "ci_low": np.nan, "ci_high": np.nan,
            "coverage_ref": np.nan, "coverage_alt": np.nan,
            "common_support_share": np.nan, "n_ref_total": n_ref_total,
            "n_alt_total": n_alt_total, "n_ref_common": n_ref_common,
            "n_alt_common": n_alt_common, "n_common_strata": n_common_strata,
            "n_all_strata": n_all_strata, "bootstrap_reps": repetitions,
        }

    point_num = np.concatenate([a[0].sum(axis=0) for a in arms], axis=1)
    point_den = np.concatenate([a[1].sum(axis=0) for a in arms], axis=1)
    common = (point_den[0] > 0) & (point_den[1] > 0)
    target = np.where(common, point_den[0] + point_den[1], 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean0 = np.divide(point_num[0], point_den[0], out=np.zeros_like(point_num[0]), where=common)
        mean1 = np.divide(point_num[1], point_den[1], out=np.zeros_like(point_num[1]), where=common)
    diff = np.where(common, mean0 - mean1, 0.0)
    target_sum = float(target.sum())
    estimate = float(np.sum(target * diff) / target_sum) if target_sum > 0 else np.nan
    total_ref = float(point_den[0].sum())
    total_alt = float(point_den[1].sum())
    coverage_ref = float(point_den[0][common].sum() / total_ref) if total_ref > 0 else np.nan
    coverage_alt = float(point_den[1][common].sum() / total_alt) if total_alt > 0 else np.nan
    common_share = (
        float(target.sum() / (total_ref + total_alt))
        if (total_ref + total_alt) > 0
        else np.nan
    )

    total_strata = point_den.shape[1]
    rng = np.random.default_rng(seed)
    boot_num = np.zeros((repetitions, 2, total_strata), dtype=float)
    boot_den = np.zeros((repetitions, 2, total_strata), dtype=float)
    offset = 0
    for num_arr, den_arr in arms:
        n_blocks = num_arr.shape[0]
        n_strata = num_arr.shape[2]
        idx = rng.integers(0, n_blocks, size=(repetitions, n_blocks))
        boot_num[:, :, offset:offset + n_strata] = num_arr[idx].sum(axis=1)
        boot_den[:, :, offset:offset + n_strata] = den_arr[idx].sum(axis=1)
        offset += n_strata
    common_boot = (boot_den[:, 0, :] > 0) & (boot_den[:, 1, :] > 0)
    target_boot = np.where(common_boot, boot_den[:, 0, :] + boot_den[:, 1, :], 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean0_boot = np.divide(
            boot_num[:, 0, :], boot_den[:, 0, :],
            out=np.zeros_like(boot_num[:, 0, :]), where=boot_den[:, 0, :] > 0,
        )
        mean1_boot = np.divide(
            boot_num[:, 1, :], boot_den[:, 1, :],
            out=np.zeros_like(boot_num[:, 1, :]), where=boot_den[:, 1, :] > 0,
        )
    diff_boot = np.where(common_boot, mean0_boot - mean1_boot, 0.0)
    target_sums = target_boot.sum(axis=1)
    estimates = np.full(repetitions, np.nan, dtype=float)
    valid = target_sums > 0
    estimates[valid] = (target_boot[valid] * diff_boot[valid]).sum(axis=1) / target_sums[valid]
    valid_est = np.isfinite(estimates)
    if int(valid_est.sum()) >= max(20, repetitions // 2):
        ci_low, ci_high = np.quantile(estimates[valid_est], [0.025, 0.975])
    else:
        ci_low, ci_high = np.nan, np.nan
    return {
        "diff": estimate, "ci_low": ci_low, "ci_high": ci_high,
        "coverage_ref": coverage_ref, "coverage_alt": coverage_alt,
        "common_support_share": common_share, "n_ref_total": n_ref_total,
        "n_alt_total": n_alt_total, "n_ref_common": n_ref_common,
        "n_alt_common": n_alt_common, "n_common_strata": n_common_strata,
        "n_all_strata": n_all_strata, "bootstrap_reps": repetitions,
    }


def technical_standardized(
    frame: pd.DataFrame,
    fmt: pd.DataFrame,
    repetitions: int,
    seed: int,
) -> pd.DataFrame:
    rows = []
    frame_outcomes = [
        ("mq_low30", "mq_low30", "mq_known", True, "frame"),
        ("mq_unknown", "mq_unknown", None, True, "frame"),
        ("paramask_multi", "paramask_multi", "paramask_classified", True, "frame"),
        ("call_fail80", "call_fail80", None, False, "frame"),
        ("call_rate_mean", "call_rate", None, False, "frame"),
    ]
    ad_outcomes = [
        ("ad_fixed1_ge2", "ad_fixed1_ge2", "fixed1_valid", True, "format"),
    ]
    splits = ("discovery", "heldout")
    subgenomes = ("all", "A", "B", "D")
    comparisons = (("1", "2-4", "1_vs_2-4"), ("1", "5-10", "1_vs_5-10"))
    for source, data, outcomes in (
        ("frame", frame, frame_outcomes),
        ("format", fmt, ad_outcomes),
    ):
        for split in splits:
            for sg in subgenomes:
                base = data[data["split"] == split]
                if sg != "all":
                    base = base[base["subgenome"] == sg]
                for ref, alt, comparison in comparisons:
                    cmp = base[base["mac_group"].isin([ref, alt])].copy()
                    if cmp.empty:
                        continue
                    cmp["group"] = cmp["mac_group"].astype(str)
                    for outcome_name, y_col, eligible_col, use_call_bin, source_label in outcomes:
                        cmp["stratum"] = (
                            cmp["arm"].astype(str) + "|" + cmp["call_bin"].astype(str)
                            if use_call_bin
                            else cmp["arm"].astype(str)
                        )
                        result = standardized_difference(
                            cmp, ref_group=ref, alt_group=alt, y_col=y_col,
                            eligible_col=eligible_col, weight_col="weight",
                            stratum_col="stratum", repetitions=repetitions,
                            seed=seed,
                        )
                        rows.append(
                            {
                                "source": source_label,
                                "split": split,
                                "subgenome": sg,
                                "comparison": comparison,
                                "outcome": outcome_name,
                                "ref_group": ref,
                                "alt_group": alt,
                                "diff_pp": 100.0 * result["diff"],
                                "ci_low_pp": 100.0 * result["ci_low"],
                                "ci_high_pp": 100.0 * result["ci_high"],
                                "coverage_ref": result["coverage_ref"],
                                "coverage_alt": result["coverage_alt"],
                                "common_support_share": result["common_support_share"],
                                "n_ref_total": result["n_ref_total"],
                                "n_alt_total": result["n_alt_total"],
                                "n_ref_common": result["n_ref_common"],
                                "n_alt_common": result["n_alt_common"],
                                "n_common_strata": result["n_common_strata"],
                                "n_all_strata": result["n_all_strata"],
                                "bootstrap_reps": result["bootstrap_reps"],
                                "call_bin_adjusted": use_call_bin,
                                "standardization": (
                                    "arm+call_bin; pooled common-support eligible weight"
                                    if use_call_bin
                                    else "arm only (call rate is the outcome); pooled common-support weight"
                                ),
                            }
                        )
    out = pd.DataFrame(rows)
    out["comparison_order"] = out["comparison"].map({"1_vs_2-4": 0, "1_vs_5-10": 1})
    out["outcome_order"] = out["outcome"].map(
        {"mq_low30": 0, "mq_unknown": 1, "paramask_multi": 2, "call_fail80": 3,
         "call_rate_mean": 4, "ad_fixed1_ge2": 5}
    )
    out["split_order"] = out["split"].map({"discovery": 0, "heldout": 1})
    out["subgenome_order"] = out["subgenome"].map({"all": 0, "A": 1, "B": 2, "D": 3})
    out = out.sort_values(
        ["source", "split_order", "subgenome_order", "comparison_order", "outcome_order"]
    ).drop(columns=["comparison_order", "outcome_order", "split_order", "subgenome_order"])
    return out.reset_index(drop=True)


def make_figures(
    summary: pd.DataFrame,
    inbreeding: pd.DataFrame,
    technical: pd.DataFrame,
    figures_dir: Path,
) -> None:
    """Write two run-local review figures; no publish-tree outputs."""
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
    mac_order = [str(k) for k in range(1, 11)]
    s = summary[
        (summary["split"] == "heldout")
        & (summary["subgenome"] == "all")
        & (summary["mac_bin"].isin(mac_order))
    ].copy()
    s["mac_int"] = s["mac_bin"].astype(int)
    f05 = inbreeding[
        (inbreeding["split"] == "heldout")
        & (inbreeding["subgenome"] == "all")
        & (inbreeding["F"] == 0.5)
        & (inbreeding["mac_bin"].isin(mac_order))
    ].copy()
    f95 = inbreeding[
        (inbreeding["split"] == "heldout")
        & (inbreeding["subgenome"] == "all")
        & (inbreeding["F"] == 0.95)
        & (inbreeding["mac_bin"].isin(mac_order))
    ].copy()
    m = s.merge(
        f05[["mac_bin", "E_H_F", "all_het_F"]], on="mac_bin", how="left"
    ).rename(columns={"E_H_F": "E_H_F05", "all_het_F": "all_het_F05"})
    m = m.merge(
        f95[["mac_bin", "E_H_F", "all_het_F"]], on="mac_bin", how="left"
    ).rename(columns={"E_H_F": "E_H_F95", "all_het_F": "all_het_F95"})
    m = m.sort_values("mac_int")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    ax.plot(m["mac_int"], m["all_het_obs"], "o-", color="#1b9e77", label="Observed")
    ax.plot(m["mac_int"], m["all_het_theory"], "--", color="#555555", label="Random pairing")
    ax.plot(m["mac_int"], m["all_het_F05"], "-.", color="#d95f02", label="Inbreeding F=0.50")
    ax.plot(m["mac_int"], m["all_het_F95"], ":", color="#7570b3", label="Inbreeding F=0.95")
    ax.set_xlabel("MAC (minor-allele count)")
    ax.set_ylabel("Fraction of sites with all minor copies heterozygous")
    ax.set_xticks(range(1, 11))
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("All-heterozygote site fraction")
    ax.legend(frameon=False)
    ax = axes[1]
    ax.plot(m["mac_int"], m["H_mean"], "o-", color="#1b9e77", label="Observed")
    ax.plot(m["mac_int"], m["E_H_theory"], "--", color="#555555", label="Random pairing")
    ax.plot(m["mac_int"], m["E_H_F05"], "-.", color="#d95f02", label="Inbreeding F=0.50")
    ax.plot(m["mac_int"], m["E_H_F95"], ":", color="#7570b3", label="Inbreeding F=0.95")
    ax.set_xlabel("MAC (minor-allele count)")
    ax.set_ylabel("Mean heterozygotes per site (H)")
    ax.set_xticks(range(1, 11))
    ax.set_title("Mean heterozygote count")
    ax.legend(frameon=False)
    fig.suptitle(
        "Held-out, all subgenomes: observed genotype structure versus fixed-k references",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.text(
        0.5, -0.01,
        "MAC=1 is structurally H=1, R=0; random pairing and inbreeding-F are references, not truth models.",
        ha="center", fontsize=8, color="#333333",
    )
    out_path = figures_dir / "mac_heterozygosity_theory.png"
    if out_path.exists():
        raise FileExistsError(f"Refusing to replace existing figure: {out_path}")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    t = technical[
        (technical["split"] == "heldout") & (technical["subgenome"] == "all")
    ].copy()
    outcome_order = [
        "mq_low30", "mq_unknown", "paramask_multi", "call_fail80",
        "call_rate_mean", "ad_fixed1_ge2",
    ]
    outcome_labels = {
        "mq_low30": "MQ < 30",
        "mq_unknown": "MQ unknown",
        "paramask_multi": "ParaMask multi",
        "call_fail80": "Call rate < 0.80",
        "call_rate_mean": "Mean call rate",
        "ad_fixed1_ge2": "AD support (fixed1)",
    }
    comparison_style = {
        "1_vs_2-4": ("#1b9e77", -0.12, "o", "MAC 1 - MAC 2-4"),
        "1_vs_5-10": ("#d95f02", 0.12, "s", "MAC 1 - MAC 5-10"),
    }
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    y_pos = {outcome: len(outcome_order) - 1 - i for i, outcome in enumerate(outcome_order)}
    for comparison, (color, offset, marker, label) in comparison_style.items():
        sub = t[t["comparison"] == comparison].set_index("outcome")
        xs, ys, lows, highs = [], [], [], []
        for outcome in outcome_order:
            if outcome not in sub.index:
                continue
            row = sub.loc[outcome]
            xs.append(float(row["diff_pp"]))
            ys.append(y_pos[outcome] + offset)
            lows.append(float(row["ci_low_pp"]))
            highs.append(float(row["ci_high_pp"]))
        ax.errorbar(
            xs, ys,
            xerr=[np.asarray(xs) - np.asarray(lows), np.asarray(highs) - np.asarray(xs)],
            fmt=marker, color=color, ecolor=color, elinewidth=1.2, capsize=3,
            markersize=5, label=label,
        )
    ax.axvline(0.0, color="#888888", linewidth=0.8, linestyle="--")
    ax.set_yticks([y_pos[o] for o in outcome_order])
    ax.set_yticklabels([outcome_labels[o] for o in outcome_order])
    ax.set_xlabel("Standardized difference (percentage points, MAC 1 minus comparison)")
    ax.set_title("Held-out technical-proxy differences, all subgenomes")
    ax.legend(frameon=False, loc="lower right")
    ax.set_xlim(-30, 17)
    fig.text(
        0.5, -0.02,
        "Arm and call-rate-bin standardized to pooled common support; 95% CI from 10 Mb arm-internal block bootstrap. "
        "AD from FORMAT subset; MQ/ParaMask/call from 105k frame.",
        ha="center", fontsize=7.5, color="#333333",
    )
    fig.tight_layout(rect=(0, 0, 1, 1))
    out_path = figures_dir / "mac_technical_standardized.png"
    if out_path.exists():
        raise FileExistsError(f"Refusing to replace existing figure: {out_path}")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def input_manifest(run: Path, diagnostics: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    mq_status = pd.read_csv(
        run / "mq_frame_v2" / "status.tsv", sep="\t", dtype={"arm": str}
    )
    format_status = pd.read_csv(
        run / "format_all" / "status.tsv", sep="\t", dtype={"arm": str}
    )
    if set(mq_status["arm"]) != set(format_status["arm"]):
        raise ValueError("MQ and FORMAT status arms do not match")
    arms = sorted(mq_status["arm"].unique())
    paths = [
        run / "site_frame_final_v2.tsv",
        run / "format_sites.tsv",
        run / "paramask_annotations.tsv",
        run / "mq_frame_v2" / "status.tsv",
        run / "format_all" / "status.tsv",
    ]
    paths.extend(run / "mq_frame_v2" / arm / "mq.tsv" for arm in arms)
    paths.extend(run / "format_all" / arm / "sites.tsv" for arm in arms)
    rows = []
    for path in paths:
        if not path.exists():
            rows.append({"path": str(path), "exists": False, "bytes": np.nan, "sha256": ""})
            continue
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                digest.update(chunk)
        rows.append(
            {
                "path": str(path), "exists": True, "bytes": int(path.stat().st_size),
                "sha256": digest.hexdigest(),
            }
        )
    manifest = pd.DataFrame(rows)
    diag = pd.DataFrame(
        {
            "metric": list(diagnostics.keys()),
            "value": pd.Series(list(diagnostics.values()), dtype=object),
        }
    )
    return manifest, diag


def write_tsv(new_df: pd.DataFrame, path: Path):
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing output: {path}")
    new_df.to_csv(path, sep="\t", index=False)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--figures", type=Path, default=None)
    parser.add_argument("--repetitions", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261220)
    return parser.parse_args()


def main():
    args = parse_args()
    if args.repetitions < 20:
        raise ValueError("At least 20 bootstrap repetitions are required")
    if args.output.resolve().is_relative_to(args.run.resolve()):
        raise ValueError("Output must not be inside the read-only source run")
    frame, fmt, diagnostics = load_inputs(args.run)
    args.output.mkdir(parents=True, exist_ok=True)
    summary = genotype_summary(frame, args.repetitions, args.seed)
    distribution = h_distribution(frame)
    inbreeding = inbreeding_sensitivity(frame)
    technical = technical_standardized(frame, fmt, args.repetitions, args.seed)
    manifest, diag = input_manifest(args.run, diagnostics)
    outputs = [
        ("mac_genotype_summary.tsv", summary),
        ("mac_h_distribution.tsv", distribution),
        ("mac_inbreeding_sensitivity.tsv", inbreeding),
        ("mac_technical_standardized.tsv", technical),
        ("mac_input_manifest.tsv", manifest),
        ("mac_diagnostics.tsv", diag),
    ]
    for filename, table in outputs:
        write_tsv(table, args.output / filename)
    if args.figures is not None:
        if args.figures.resolve().is_relative_to(args.run.resolve()):
            raise ValueError("Figures must not be inside the read-only source run")
        make_figures(summary, inbreeding, technical, args.figures)
        print(f"Wrote figures to {args.figures}")
    print(f"Wrote {len(outputs)} tables to {args.output}")
    print(f"Summary rows: {len(summary)}; distribution rows: {len(distribution)}; "
          f"inbreeding rows: {len(inbreeding)}; technical rows: {len(technical)}")
    print("Validity diagnostics: " + ", ".join(f"{k}={v}" for k, v in diagnostics.items()))


if __name__ == "__main__":
    main()
