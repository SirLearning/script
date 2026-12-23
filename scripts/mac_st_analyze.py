#!/usr/bin/env python3
"""Per-site segregation tests, MAC/AN recount, weighted summaries, sample QC.

Scope is chr001 only.  Primary result for each site is the two-sided
probability-ordered FFH test of the 2 x N allele-by-sample AD table, using all
positive-depth AD samples in either (i) the full chr001 keep panel or (ii)
common AABBDD 5,036 samples.  H0 is exchangeability/homogeneity of the
per-sample ALT read rates after conditioning on per-sample depth and total
ALT; it is not a genotype-dosage or Mendelian-transmission test.

Each panel first recounts AC/AN/MAC from its own BED GT and only MAC>=3 sites
enter that panel's test and BH; sites removed for MAC<3 are reported
separately.  Noncarriers are retained.  AD-missing cells are excluded
explicitly; they are never zero-filled.  GT-missing-with-AD samples participate
in the AD table and are counted separately.  GT used for MAC/AN and
carrier/power status is the 21run BED genotype; VCF GT is used only for the
explicit missingness flag and is cross-checked against BED GT.  The reported
power is under a carrier-concentrated ALT-read alternative, not dosage power.

Site weights are the original 21run site-stage inverse-probability weights;
the summaries report both unweighted and weight sums.  This is a site-average
estimand; weights are not multiplied by carrier count.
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
from mac_st_core import derive_seed, site_test  # noqa: E402
from mac_st_guard import require_new_output, require_single_chr001  # noqa: E402

DEFAULT_AD_NPZ = None
DEFAULT_BED_ROOT = "/data/home/tusr1/01projects/vmap4/20stats.genome/21run_mac_reliability"
DEFAULT_COMMON_META = (
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/10run_admixture_v3/"
    "v3.sample.popstruct.meta.tsv"
)
LOW_MAC_MAX = 10
SEED_BASE = 20261221


def _arm_number(arm: str) -> int:
    return int(arm[3:])


def bed_prefix(root: Path, arm: str) -> Path:
    num = _arm_number(arm)
    if num <= 11:
        return root / arm
    if num >= 37:
        return root / "holdout7" / arm
    return root / "expanded" / arm


def _norm_chrom(value) -> str:
    s = str(value).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    try:
        return str(int(s))
    except ValueError:
        return s


def load_bed_selected(prefix: Path, sites: pd.DataFrame):
    """Return BED GT (sites x samples) for exactly the requested site keys.

    The 21run BED is variant-major; codes are 0=hom ALT, 1=missing, 2=het,
    3=hom REF with A1=ALT and A2=REF.  Only requested rows are read.
    """
    fam = [line.split()[1] for line in prefix.with_suffix(".fam").open() if line.strip()]
    variants = [line.split() for line in prefix.with_suffix(".bim").open() if line.strip()]
    if not fam or not variants:
        raise ValueError("empty BED prefix: {}".format(prefix))
    if len(set(fam)) != len(fam):
        raise ValueError("duplicate BED samples: {}".format(prefix))
    n = len(fam)
    width = (n + 3) // 4
    bed = prefix.with_suffix(".bed")
    with bed.open("rb") as f:
        if f.read(3) != b"\x6c\x1b\x01":
            raise ValueError("expected variant-major PLINK BED: {}".format(bed))
    expected_size = 3 + len(variants) * width
    if bed.stat().st_size != expected_size:
        raise ValueError(
            "BED size mismatch {}: {} != {}".format(bed, bed.stat().st_size, expected_size)
        )
    site_keys = [
        (_norm_chrom(r["chrom"]), int(r["pos"]), str(r["ref"]), str(r["alt"]))
        for _, r in sites.iterrows()
    ]
    variant_map: dict[tuple[str, int, str, str], int] = {}
    for idx, v in enumerate(variants):
        if len(v) < 6:
            raise ValueError("malformed BIM row in {}".format(prefix))
        key = (_norm_chrom(v[0]), int(v[3]), v[5], v[4])
        if key in variant_map:
            raise ValueError("duplicate BIM key {} in {}".format(key, prefix))
        variant_map[key] = idx
    missing = [k for k in site_keys if k not in variant_map]
    if missing:
        raise ValueError("site keys absent from BED {}: {}".format(prefix, missing[:5]))
    gt = np.full((len(site_keys), n), 1, dtype=np.uint8)
    with bed.open("rb") as f:
        for row_i, key in enumerate(site_keys):
            row = variant_map[key]
            f.seek(3 + row * width)
            buf = f.read(width)
            if len(buf) != width:
                raise ValueError("short BED row {}/{}, {}: {}".format(row, len(variants), prefix, key))
            packed = np.frombuffer(buf, dtype=np.uint8)
            calls = np.stack([(packed >> shift) & 3 for shift in (0, 2, 4, 6)], axis=1)
            calls = calls.reshape(-1)[:n]
            if calls.size != n:
                raise ValueError("BED decode length mismatch: {}".format(prefix))
            gt[row_i, :] = calls
    return fam, variants, gt


def panel_genotypes(gt: np.ndarray):
    """Return AN, AC, MAC and missing count for each BED GT row."""
    n = gt.shape[1]
    called = gt != 1
    an = 2 * called.sum(axis=1).astype(np.int64)
    ac = (2 * (gt == 0).sum(axis=1) + (gt == 2).sum(axis=1)).astype(np.int64)
    mac = np.where(an > 0, np.minimum(ac, an - ac), -1)
    return an, ac, mac


def _empty_sample_accum(n: int) -> dict[str, np.ndarray]:
    return {
        "n_ad_valid": np.zeros(n, dtype=np.int64),
        "n_ad_missing": np.zeros(n, dtype=np.int64),
        "n_gt_missing_ad_present": np.zeros(n, dtype=np.int64),
        "n_vcf_gt_missing": np.zeros(n, dtype=np.int64),
        "n_bed_gt_missing": np.zeros(n, dtype=np.int64),
        "n_depth_valid": np.zeros(n, dtype=np.int64),
        "depth_sum": np.zeros(n, dtype=np.float64),
        "n_alt_reads": np.zeros(n, dtype=np.float64),
        "n_single_alt": np.zeros(n, dtype=np.int64),
        "n_gt_called": np.zeros(n, dtype=np.int64),
        "n_het": np.zeros(n, dtype=np.int64),
        "n_hom_alt": np.zeros(n, dtype=np.int64),
        "n_hom_ref": np.zeros(n, dtype=np.int64),
        "n_low_mac_carrier": np.zeros(n, dtype=np.int64),
        "w_ad_valid": np.zeros(n, dtype=np.float64),
        "w_ad_missing": np.zeros(n, dtype=np.float64),
        "w_gt_missing": np.zeros(n, dtype=np.float64),
        "w_gt_missing_ad_present": np.zeros(n, dtype=np.float64),
        "w_single_alt": np.zeros(n, dtype=np.float64),
        "w_low_mac_carrier": np.zeros(n, dtype=np.float64),
    }


def update_sample_accum(
    target: dict,
    gt_c: np.ndarray,
    valid: np.ndarray,
    am: np.ndarray,
    gm: np.ndarray,
    d_c: np.ndarray,
    a_c: np.ndarray,
    site_weight: float,
    is_low: bool,
    car_minor: np.ndarray | None,
) -> None:
    """Accumulate one site's sample-level QC into an existing accumulator."""
    target["n_ad_valid"] += valid
    target["n_ad_missing"] += am
    target["n_gt_missing_ad_present"] += gm & valid
    target["n_vcf_gt_missing"] += gm
    target["n_bed_gt_missing"] += gt_c == 1
    target["n_depth_valid"] += valid & (d_c > 0)
    target["depth_sum"] += np.where(valid, d_c, 0.0)
    target["n_alt_reads"] += np.where(valid, a_c, 0.0)
    target["n_single_alt"] += valid & (a_c == 1)
    target["n_gt_called"] += gt_c != 1
    target["n_het"] += gt_c == 2
    target["n_hom_alt"] += gt_c == 0
    target["n_hom_ref"] += gt_c == 3
    target["w_ad_valid"] += np.where(valid, site_weight, 0.0)
    target["w_ad_missing"] += np.where(am, site_weight, 0.0)
    target["w_gt_missing"] += np.where(gt_c == 1, site_weight, 0.0)
    target["w_gt_missing_ad_present"] += np.where(gm & valid, site_weight, 0.0)
    target["w_single_alt"] += np.where(valid & (a_c == 1), site_weight, 0.0)
    if is_low:
        if car_minor is None:
            raise ValueError("low-MAC site lacks carrier vector")
        target["n_low_mac_carrier"] += car_minor
        target["w_low_mac_carrier"] += np.where(car_minor, site_weight, 0.0)


def build_sample_metrics(
    sample_order, acc, n_sites, weight_total, n_low_mac_sites,
    w_low_mac_sites, low_mac_max,
) -> pd.DataFrame:
    """Build the per-sample QC table for one panel/site universe."""
    n = len(sample_order)
    metrics = pd.DataFrame({"sample": sample_order})
    for key, val in acc.items():
        if len(val) != n:
            raise ValueError("accumulator length mismatch: {}".format(key))
        metrics[key] = val
    metrics["n_low_mac_sites"] = int(n_low_mac_sites)
    metrics["low_mac_max"] = int(low_mac_max)
    metrics["depth_mean_valid"] = np.where(
        metrics["n_ad_valid"] > 0,
        metrics["depth_sum"] / metrics["n_ad_valid"],
        np.nan,
    )
    metrics["ad_missing_rate"] = metrics["n_ad_missing"] / n_sites
    metrics["ad_missing_rate_weighted"] = metrics["w_ad_missing"] / weight_total
    metrics["bed_gt_missing_rate"] = metrics["n_bed_gt_missing"] / n_sites
    metrics["bed_gt_missing_rate_weighted"] = metrics["w_gt_missing"] / weight_total
    metrics["vcf_gt_missing_rate"] = metrics["n_vcf_gt_missing"] / n_sites
    metrics["vcf_gt_missing_ad_present_rate"] = np.where(
        metrics["n_ad_valid"] > 0,
        metrics["n_gt_missing_ad_present"] / metrics["n_ad_valid"],
        np.nan,
    )
    metrics["vcf_gt_missing_ad_present_rate_weighted"] = np.where(
        metrics["w_ad_valid"] > 0,
        metrics["w_gt_missing_ad_present"] / metrics["w_ad_valid"],
        np.nan,
    )
    metrics["heterozygosity"] = np.where(
        metrics["n_gt_called"] > 0,
        metrics["n_het"] / metrics["n_gt_called"],
        np.nan,
    )
    metrics["single_alt_support_rate"] = np.where(
        metrics["n_ad_valid"] > 0,
        metrics["n_single_alt"] / metrics["n_ad_valid"],
        np.nan,
    )
    metrics["single_alt_support_rate_weighted"] = np.where(
        metrics["w_ad_valid"] > 0,
        metrics["w_single_alt"] / metrics["w_ad_valid"],
        np.nan,
    )
    metrics["low_mac_carrier_rate"] = np.where(
        n_low_mac_sites > 0,
        metrics["n_low_mac_carrier"] / n_low_mac_sites,
        np.nan,
    )
    metrics["low_mac_carrier_rate_weighted"] = np.where(
        w_low_mac_sites > 0,
        metrics["w_low_mac_carrier"] / w_low_mac_sites,
        np.nan,
    )
    metrics["n_sites"] = int(n_sites)
    return metrics


def bh_adjust(p_values, testable) -> np.ndarray:
    """Benjamini-Hochberg q only over the eligible/testable mask."""
    p = np.asarray(p_values, dtype=float)
    tested = np.asarray(testable, dtype=bool)
    q = np.ones_like(p)
    idx = np.flatnonzero(tested)
    if len(idx):
        order = idx[np.argsort(p[idx], kind="mergesort")]
        m = len(order)
        raw = p[order] * m / np.arange(1, m + 1)
        adj = np.minimum.accumulate(raw[::-1])[::-1]
        q[order] = np.minimum(adj, 1.0)
    return q


def site_counts(depths, alt_counts, alt_carrier):
    """Return D, A, R, M, n_carrier used for sites not eligible for testing."""
    d = np.asarray(depths, dtype=np.int64)
    a = np.asarray(alt_counts, dtype=np.int64)
    c = np.asarray(alt_carrier, dtype=bool)
    D = int(d.sum())
    A = int(a.sum())
    R = D - A
    M = min(A, R) if A > 0 and R > 0 else 0
    return D, A, R, M, int(c.sum())


def _json_ready(value):
    if isinstance(value, dict):
        return {str(k): _json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_ready(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, float):
        return None if not math.isfinite(value) else value
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def run_analysis(
    ad_npz: Path,
    sites_tsv: Path,
    samples_file: Path,
    bed_root: Path,
    common_meta: Path,
    out_results: Path,
    out_summary: Path,
    out_metrics: Path,
    out_metrics_test: Path,
    out_categories: Path,
    n_null: int,
    n_power: int,
    alpha: float,
    seed_base: int,
    low_mac_max: int = LOW_MAC_MAX,
) -> dict:
    for path in (
        out_results, out_summary, out_metrics, out_metrics_test, out_categories,
    ):
        require_new_output(path)
    sites = pd.read_csv(sites_tsv, sep="\t")
    require_single_chr001(sorted(sites["arm"].unique(), key=_arm_number))
    ad_samples = [x for x in samples_file.read_text(encoding="utf-8").splitlines() if x]
    if len(set(ad_samples)) != len(ad_samples):
        raise ValueError("duplicate union samples")
    sample_to_col = {s: i for i, s in enumerate(ad_samples)}
    npz = np.load(ad_npz, allow_pickle=False)
    depth_all = npz["depth"]
    alt_all = npz["alt"]
    ad_missing_all = npz["ad_missing"].astype(bool)
    vcf_gt_missing_all = npz["gt_missing"].astype(bool)
    vcf_gt_code_all = npz["gt_code"]
    if depth_all.shape[0] != len(sites):
        raise ValueError("NPZ/site row mismatch")
    if depth_all.shape[1] != len(ad_samples):
        raise ValueError("NPZ/sample column mismatch")
    meta = pd.read_csv(common_meta, sep="\t")
    if "ploidy" not in meta.columns:
        raise ValueError("common metadata lacks ploidy")
    common_set = set(meta.loc[meta["ploidy"] == "AABBDD", "sample"])
    common_order = sorted(common_set)
    if len(common_order) != 5036:
        raise ValueError("expected 5036 AABBDD samples, got {}".format(len(common_order)))
    missing_common_union = sorted(common_set - set(ad_samples))
    if missing_common_union:
        raise ValueError("AABBDD samples absent from extraction: {}".format(missing_common_union[:5]))

    arms = sorted(sites["arm"].unique(), key=_arm_number)
    # Frame/BED agreement is required before using the BED as GT baseline.
    frame_checks = []
    results = []
    sample_acc = _empty_sample_accum(len(common_order))
    sample_acc_test = _empty_sample_accum(len(common_order))
    w_total = float(sites["site_weight"].sum())
    w_low_mac_sites = 0.0
    n_low_mac_sites = 0
    low_mac_site_count = 0

    for arm in arms:
        arm_sites = sites.loc[sites["arm"] == arm].reset_index(drop=False)
        if arm_sites.empty:
            continue
        if len(arm_sites) != 90:
            # Subset runs (pilot) have fewer arms, but every selected arm must
            # still contribute 90 MAC>=3 frame sites.
            raise ValueError("{} has {} selected sites (expected 90)".format(arm, len(arm_sites)))
        prefix = bed_prefix(bed_root, arm)
        fam, variants, gt = load_bed_selected(prefix, arm_sites)
        if not fam:
            raise ValueError("empty FAM for {}".format(arm))
        if set(fam) > set(ad_samples):
            raise ValueError("BED samples absent from extraction: {}".format(arm))
        if "samples" in arm_sites.columns:
            frame_ns = arm_sites["samples"].unique()
            if len(frame_ns) != 1 or int(frame_ns[0]) != len(fam):
                raise ValueError(
                    "{} frame samples {} != FAM {}".format(arm, frame_ns.tolist(), len(fam))
                )
        arm_an, arm_ac, arm_mac = panel_genotypes(gt)
        frame_an = arm_sites["an"].to_numpy(dtype=np.int64)
        frame_ac = arm_sites["ac"].to_numpy(dtype=np.int64)
        frame_mac = arm_sites["mac"].to_numpy(dtype=np.int64)
        if not (np.array_equal(arm_an, frame_an) and
                np.array_equal(arm_ac, frame_ac) and
                np.array_equal(arm_mac, frame_mac)):
            bad = np.flatnonzero(
                (arm_an != frame_an) | (arm_ac != frame_ac) | (arm_mac != frame_mac)
            )
            raise ValueError(
                "{} BED/frame MAC AN mismatch at {} sites; first {}".format(
                    arm, len(bad), int(bad[0]) if len(bad) else -1
                )
            )
        frame_checks.append({
            "arm": arm,
            "n_sites": len(arm_sites),
            "n_bed_samples": len(fam),
            "an_ac_mac_match_frame": True,
        })
        fam_pos = {s: i for i, s in enumerate(fam)}
        if not set(common_order) <= set(fam_pos):
            raise ValueError("AABBDD samples missing from {} keep".format(arm))
        common_fam_idx = np.asarray([fam_pos[s] for s in common_order], dtype=np.int64)
        full_vcf_idx = np.asarray([sample_to_col[s] for s in fam], dtype=np.int64)
        common_vcf_idx = np.asarray([sample_to_col[s] for s in common_order], dtype=np.int64)
        gt_full = gt
        gt_common = gt[:, common_fam_idx]
        c_an, c_ac, c_mac = panel_genotypes(gt_common)
        if not np.all(c_an > 0):
            raise ValueError("{} common panel has all-missing site(s)".format(arm))

        for local_i in range(len(arm_sites)):
            global_i = int(arm_sites.iloc[local_i]["index"])
            row = arm_sites.iloc[local_i]
            site_weight = float(row["site_weight"])
            gt_common_row = gt_common[local_i]
            # Full keep panel test arrays.
            d_full_all = depth_all[global_i, full_vcf_idx]
            a_full_all = alt_all[global_i, full_vcf_idx]
            am_full_all = ad_missing_all[global_i, full_vcf_idx]
            gm_full_all = vcf_gt_missing_all[global_i, full_vcf_idx]
            gc_full_all = vcf_gt_code_all[global_i, full_vcf_idx]
            valid_full = ~am_full_all
            pos_full = valid_full & (d_full_all > 0)
            car_full_all = (gt_full[local_i] == 0) | (gt_full[local_i] == 2)
            car_full_test = car_full_all[pos_full]
            gt_code_expected = np.where(
                gt_full[local_i] == 0, 2,
                np.where(gt_full[local_i] == 2, 1,
                         np.where(gt_full[local_i] == 3, 0, 3))
            )
            gt_agree = (
                (gt_code_expected != 3) & (gc_full_all != 3) &
                (gt_code_expected == gc_full_all)
            )
            gt_both_missing = (gt_code_expected == 3) & (gc_full_all == 3)
            gt_discordant = (~gt_agree) & (~gt_both_missing)
            full_mac_ge3 = bool(int(arm_mac[local_i]) >= 3)
            if full_mac_ge3:
                st_full = site_test(
                    d_full_all[pos_full].astype(np.int64),
                    a_full_all[pos_full].astype(np.int64),
                    car_full_test,
                    int(n_null), int(n_power), float(alpha),
                    np.uint64(derive_seed(seed_base, arm, row["id"], "full_keep", "null")),
                    np.uint64(derive_seed(seed_base, arm, row["id"], "full_keep", "power")),
                )
            else:
                D, A, R, M, nc = site_counts(
                    d_full_all[pos_full], a_full_all[pos_full], car_full_test
                )
                st_full = (False, D, A, R, M, nc, np.nan, np.nan, np.nan, np.nan, False)
            # Common AABBDD panel test arrays.
            d_com_all = depth_all[global_i, common_vcf_idx]
            a_com_all = alt_all[global_i, common_vcf_idx]
            am_com_all = ad_missing_all[global_i, common_vcf_idx]
            gm_com_all = vcf_gt_missing_all[global_i, common_vcf_idx]
            valid_com = ~am_com_all
            pos_com = valid_com & (d_com_all > 0)
            car_com_all = (gt_common_row == 0) | (gt_common_row == 2)
            car_com_test = car_com_all[pos_com]
            common_mac_ge3 = bool(int(c_mac[local_i]) >= 3)
            if common_mac_ge3:
                st_com = site_test(
                    d_com_all[pos_com].astype(np.int64),
                    a_com_all[pos_com].astype(np.int64),
                    car_com_test,
                    int(n_null), int(n_power), float(alpha),
                    np.uint64(derive_seed(seed_base, arm, row["id"], "common_aabbdd", "null")),
                    np.uint64(derive_seed(seed_base, arm, row["id"], "common_aabbdd", "power")),
                )
            else:
                D, A, R, M, nc = site_counts(
                    d_com_all[pos_com], a_com_all[pos_com], car_com_test
                )
                st_com = (False, D, A, R, M, nc, np.nan, np.nan, np.nan, np.nan, False)
            # Per-sample sample-QC accumulations, common AABBDD order.
            gt_c = gt_common_row
            valid = valid_com
            am = am_com_all
            gm = gm_com_all
            d_c = d_com_all.astype(np.float64)
            a_c = a_com_all.astype(np.float64)
            if not np.all(gt_c.shape == valid.shape == d_c.shape):
                raise ValueError("shape mismatch in per-sample QC")
            car_minor = None
            is_low = bool(1 <= int(c_mac[local_i]) <= low_mac_max)
            if is_low:
                an_i = int(c_an[local_i])
                ac_i = int(c_ac[local_i])
                if 2 * ac_i < an_i:
                    car_minor = (gt_c == 0) | (gt_c == 2)
                else:
                    car_minor = (gt_c == 2) | (gt_c == 3)
            update_sample_accum(
                sample_acc, gt_c, valid, am, gm, d_c, a_c, site_weight,
                is_low, car_minor,
            )
            if common_mac_ge3:
                update_sample_accum(
                    sample_acc_test, gt_c, valid, am, gm, d_c, a_c, site_weight,
                    is_low, car_minor,
                )
            if is_low:
                n_low_mac_sites += 1
                w_low_mac_sites += site_weight
                low_mac_site_count += 1

            results.append({
                "arm": arm,
                "subgenome": row["subgenome"],
                "split": row["split"],
                "chrom": row["chrom"],
                "pos": row["pos"],
                "id": row["id"],
                "ref": row["ref"],
                "alt": row["alt"],
                "site_weight": site_weight,
                "frame_an": int(row["an"]),
                "frame_ac": int(row["ac"]),
                "frame_mac": int(row["mac"]),
                "frame_mac_bin": row["mac_bin"],
                "frame_samples": int(row["samples"]),
                "keep_n_total": int(len(fam)),
                "keep_an": int(arm_an[local_i]),
                "keep_ac": int(arm_ac[local_i]),
                "keep_mac": int(arm_mac[local_i]),
                "keep_mac_ge3": bool(full_mac_ge3),
                "keep_removed_mac_lt3": not full_mac_ge3,
                "keep_n_valid_ad": int(valid_full.sum()),
                "keep_n_positive_depth": int(pos_full.sum()),
                "keep_n_ad_missing": int(am_full_all.sum()),
                "keep_n_gt_missing_ad_present": int((gm_full_all & valid_full).sum()),
                "keep_n_gt_missing_ad_missing": int((gm_full_all & ~valid_full).sum()),
                "keep_n_gt_present_ad_missing": int((~gm_full_all & ~valid_full).sum()),
                "keep_n_zero_depth_ad_present": int((valid_full & (d_full_all == 0)).sum()),
                "keep_n_gt_missing": int(gm_full_all.sum()),
                "keep_n_gt_code4": int((gc_full_all == 4).sum()),
                "keep_n_carrier_alt": int(car_full_all.sum()),
                "keep_n_carrier_alt_test": int(car_full_test.sum()),
                "keep_n_vcf_bed_gt_agree": int(gt_agree.sum()),
                "keep_n_vcf_bed_gt_both_missing": int(gt_both_missing.sum()),
                "keep_n_vcf_bed_gt_discordant": int(gt_discordant.sum()),
                "keep_testable": bool(st_full[0]),
                "keep_D": int(st_full[1]),
                "keep_A": int(st_full[2]),
                "keep_R": int(st_full[3]),
                "keep_M": int(st_full[4]),
                "keep_n_carrier_alt_test_returned": int(st_full[5]),
                "keep_L_obs": float(st_full[6]),
                "keep_p": float(st_full[7]),
                "keep_L_cut": float(st_full[8]),
                "keep_power": float(st_full[9]) if not np.isnan(st_full[9]) else np.nan,
                "keep_power_possible": bool(st_full[10]),
                "common_n_total": int(len(common_order)),
                "common_an": int(c_an[local_i]),
                "common_ac": int(c_ac[local_i]),
                "common_mac": int(c_mac[local_i]),
                "common_mac_ge3": bool(common_mac_ge3),
                "common_removed_mac_lt3": not common_mac_ge3,
                "common_n_valid_ad": int(valid_com.sum()),
                "common_n_positive_depth": int(pos_com.sum()),
                "common_n_ad_missing": int(am_com_all.sum()),
                "common_n_gt_missing_ad_present": int((gm_com_all & valid_com).sum()),
                "common_n_gt_missing_ad_missing": int((gm_com_all & ~valid_com).sum()),
                "common_n_gt_present_ad_missing": int((~gm_com_all & ~valid_com).sum()),
                "common_n_zero_depth_ad_present": int((valid_com & (d_com_all == 0)).sum()),
                "common_n_gt_missing": int(gm_com_all.sum()),
                "common_n_gt_code4": int((vcf_gt_code_all[global_i, common_vcf_idx] == 4).sum()),
                "common_n_carrier_alt": int(car_com_all.sum()),
                "common_n_carrier_alt_test": int(car_com_test.sum()),
                "common_testable": bool(st_com[0]),
                "common_D": int(st_com[1]),
                "common_A": int(st_com[2]),
                "common_R": int(st_com[3]),
                "common_M": int(st_com[4]),
                "common_n_carrier_alt_test_returned": int(st_com[5]),
                "common_L_obs": float(st_com[6]),
                "common_p": float(st_com[7]),
                "common_L_cut": float(st_com[8]),
                "common_power": float(st_com[9]) if not np.isnan(st_com[9]) else np.nan,
                "common_power_possible": bool(st_com[10]),
            })

    results_df = pd.DataFrame(results)
    if results_df.empty:
        raise ValueError("no site results")
    if results_df["id"].duplicated().any():
        raise ValueError("duplicate site ids in results")

    # BH separately within each panel's own MAC>=3 universe and testable set.
    # Removed MAC<3 sites are not in the universe, not tested, and get q=NaN.
    # Eligible zero-information sites stay separate with q=1.
    for prefix in ("keep", "common"):
        eligible = results_df[prefix + "_mac_ge3"].to_numpy(dtype=bool)
        tested = eligible & results_df[prefix + "_testable"].to_numpy(dtype=bool)
        p = results_df[prefix + "_p"].to_numpy(dtype=float)
        q = np.full(len(results_df), np.nan, dtype=float)
        q[eligible] = 1.0
        q[tested] = bh_adjust(p, tested)[tested]
        results_df[prefix + "_q"] = q

    results_df.to_csv(out_results, sep="\t", index=False)

    # Sample metrics in the fixed common AABBDD order.  The first table spans
    # all 90 chr001 sites; the second spans only common-MAC>=3 retained sites,
    # which is the universe used for the same-ploidy site tests and the pilot.
    n_common = len(common_order)
    n_sites = len(results_df)
    metrics = build_sample_metrics(
        common_order, sample_acc, n_sites, w_total,
        low_mac_site_count, w_low_mac_sites, low_mac_max,
    )
    metrics.to_csv(out_metrics, sep="\t", index=False)
    common_eligible = results_df["common_mac_ge3"].to_numpy(dtype=bool)
    n_sites_test = int(common_eligible.sum())
    w_total_test = float(results_df.loc[common_eligible, "site_weight"].sum())
    low_test_mask = (
        common_eligible &
        (results_df["common_mac"].to_numpy(dtype=int) <= low_mac_max)
    )
    n_low_test = int(low_test_mask.sum())
    w_low_test = float(results_df.loc[low_test_mask, "site_weight"].sum())
    metrics_test = build_sample_metrics(
        common_order, sample_acc_test, n_sites_test, w_total_test,
        n_low_test, w_low_test, low_mac_max,
    )
    metrics_test.to_csv(out_metrics_test, sep="\t", index=False)

    # Weighted category table.
    category_rows = []
    for prefix, panel in (("keep", "full_keep"), ("common", "common_AABBDD")):
        eligible = results_df[prefix + "_mac_ge3"].to_numpy(dtype=bool)
        tested = eligible & results_df[prefix + "_testable"].to_numpy(dtype=bool)
        p = results_df[prefix + "_p"].to_numpy(dtype=float)
        q = results_df[prefix + "_q"].to_numpy(dtype=float)
        weight = results_df["site_weight"].to_numpy(dtype=float)
        cats = np.full(len(results_df), "removed_mac_lt3", dtype=object)
        cats[eligible] = "zero_info_mac_ge3"
        cats[tested] = "tested_p_gt_0.01_q_gt_0.05"
        cats[tested & (p <= 0.01) & (q > 0.05)] = "tested_p_le_0.01_q_gt_0.05"
        cats[tested & (p > 0.01) & (q <= 0.05)] = "tested_p_gt_0.01_q_le_0.05"
        cats[tested & (p <= 0.01) & (q <= 0.05)] = "tested_p_le_0.01_q_le_0.05"
        w_mac = float(weight[eligible].sum())
        w_tested = float(weight[tested].sum())
        for cat in (
            "removed_mac_lt3", "zero_info_mac_ge3",
            "tested_p_gt_0.01_q_gt_0.05", "tested_p_le_0.01_q_gt_0.05",
            "tested_p_gt_0.01_q_le_0.05", "tested_p_le_0.01_q_le_0.05",
        ):
            m = cats == cat
            m_mac = m & eligible
            m_tested = m & tested
            category_rows.append({
                "panel": panel,
                "category": cat,
                "n_sites": int(m.sum()),
                "weight": float(weight[m].sum()),
                "weight_share_all": float(weight[m].sum() / w_total) if w_total else np.nan,
                "weight_share_mac_ge3": (
                    float(weight[m_mac].sum() / w_mac) if w_mac else np.nan
                ),
                "weight_share_tested": (
                    float(weight[m_tested].sum() / w_tested) if w_tested else np.nan
                ),
            })
    pd.DataFrame(category_rows).to_csv(out_categories, sep="\t", index=False)

    # Summaries.
    panel_summaries = {}
    frame_count = int(results_df.shape[0])
    for prefix, panel in (("keep", "full_keep"), ("common", "common_AABBDD")):
        eligible = results_df[prefix + "_mac_ge3"].to_numpy(dtype=bool)
        tested = eligible & results_df[prefix + "_testable"].to_numpy(dtype=bool)
        p = results_df[prefix + "_p"].to_numpy(dtype=float)
        q = results_df[prefix + "_q"].to_numpy(dtype=float)
        w = results_df["site_weight"].to_numpy(dtype=float)
        mac = results_df[prefix + "_mac"].to_numpy(dtype=int)
        power = results_df[prefix + "_power"].to_numpy(dtype=float)
        power_possible = results_df[prefix + "_power_possible"].to_numpy(dtype=bool)
        w_total = float(w.sum())
        w_mac = float(w[eligible].sum())
        w_tested = float(w[tested].sum())
        p_le = tested & (p <= 0.01)
        q_le = tested & (q <= 0.05)
        both = p_le & q_le
        df_el = results_df.loc[eligible]
        df_rm = results_df.loc[~eligible]
        panel_summaries[panel] = {
            "n_sites": frame_count,
            "n_mac_ge3_recount": int(eligible.sum()),
            "n_mac_lt3_removed": int((~eligible).sum()),
            "n_testable": int(tested.sum()),
            "n_zero_info": int((eligible & ~tested).sum()),
            "n_no_valid_ad": int((eligible & (results_df[prefix + "_D"] <= 0)).sum()),
            "weight_total": w_total,
            "weight_mac_ge3": w_mac,
            "weight_removed_mac_lt3": float(w[~eligible].sum()),
            "weight_tested": w_tested,
            "weight_zero_info": float(w[eligible & ~tested].sum()),
            "weight_retained_fraction": float(w_tested / w_total) if w_total else np.nan,
            "weight_tested_fraction_of_mac_ge3": float(w_tested / w_mac) if w_mac else np.nan,
            "n_removed_mac_lt3": int((~eligible).sum()),
            "n_p_le_0.01": int(p_le.sum()),
            "weight_p_le_0.01": float(w[p_le].sum()),
            "weight_fraction_p_le_0.01": float(w[p_le].sum() / w_total) if w_total else np.nan,
            "weight_fraction_p_le_0.01_of_mac_ge3": float(w[p_le].sum() / w_mac) if w_mac else np.nan,
            "n_q_le_0.05": int(q_le.sum()),
            "weight_q_le_0.05": float(w[q_le].sum()),
            "weight_fraction_q_le_0.05": float(w[q_le].sum() / w_total) if w_total else np.nan,
            "weight_fraction_q_le_0.05_of_mac_ge3": float(w[q_le].sum() / w_mac) if w_mac else np.nan,
            "n_p_le_0.01_and_q_le_0.05": int(both.sum()),
            "weight_p_le_0.01_and_q_le_0.05": float(w[both].sum()),
            "weight_fraction_p_le_0.01_and_q_le_0.05_of_mac_ge3": float(w[both].sum() / w_mac) if w_mac else np.nan,
            "n_power_possible": int((eligible & power_possible).sum()),
            "power_possible_mean": float(np.nanmean(power[eligible & power_possible])) if (eligible & power_possible).any() else np.nan,
            "power_possible_median": float(np.nanmedian(power[eligible & power_possible])) if (eligible & power_possible).any() else np.nan,
            "p_median_tested": float(np.median(p[tested])) if tested.any() else np.nan,
            "p_min_tested": float(p[tested].min()) if tested.any() else np.nan,
            "n_ad_missing_cells": int(df_el[prefix + "_n_ad_missing"].sum()),
            "n_ad_missing_cells_removed_mac_lt3": int(df_rm[prefix + "_n_ad_missing"].sum()),
            "n_gt_missing_ad_present_cells": int(
                df_el[prefix + "_n_gt_missing_ad_present"].sum()
            ),
            "n_gt_missing_ad_missing_cells": int(
                df_el[prefix + "_n_gt_missing_ad_missing"].sum()
            ),
            "n_gt_present_ad_missing_cells": int(
                df_el[prefix + "_n_gt_present_ad_missing"].sum()
            ),
            "n_zero_depth_ad_present_cells": int(
                df_el[prefix + "_n_zero_depth_ad_present"].sum()
            ),
            "n_panel_samples_total_cells": int(df_el[prefix + "_n_total"].sum()),
            "n_panel_samples_total_cells_removed_mac_lt3": int(df_rm[prefix + "_n_total"].sum()),
        }
    keep_sample_counts = {
        arm: int(len([x for x in (bed_prefix(bed_root, arm).with_suffix(".fam")).open() if x.strip()]))
        for arm in arms
    }
    vcf_bed_gt_discordant = int(results_df["keep_n_vcf_bed_gt_discordant"].sum())
    summary = {
        "inputs": {
            "ad_npz": str(ad_npz),
            "sites_tsv": str(sites_tsv),
            "samples_file": str(samples_file),
            "bed_root": str(bed_root),
            "common_meta": str(common_meta),
            "sites": frame_count,
            "arms": arms,
            "n_common_AABBDD": n_common,
            "n_keep_samples_by_arm": keep_sample_counts,
        },
        "parameters": {
            "test": "two-sided Fisher-Freeman-Halton probability-ordering, fixed 2 x N margins; H0 is exchangeability/homogeneity of per-sample ALT read rates after conditioning on per-sample depth and total ALT",
            "n_null": int(n_null),
            "n_power": int(n_power),
            "alpha_power": float(alpha),
            "seed_base": int(seed_base),
            "rng": "xoshiro256** seeded by splitmix64; per-site/panel derived SHA-256 seed",
            "p_rule": "(1 + count(L_null <= L_obs + tie_eps)) / (n_null + 1)",
            "tie_eps_log": 1e-9,
            "power_rule": "power counts rejection under a carrier-concentrated ALT-read scenario (all ALT reads placed uniformly among ALT-carrier reads); this is NOT a genotype-dosage, Mendelian-transmission, or dose-response power calculation",
            "power_plus_one": False,
            "estimate": "site-average; original site-stage inverse-probability weights",
            "mac_test_universe": "each panel first recounts AC/AN/MAC from its own BED GT and retains MAC>=3; sites removed from that panel are listed separately, receive no test, and are not in BH",
            "zero_info": "within panel MAC>=3; separate; p=1, q=1, power=NA, not included in BH tested set",
            "missing_ad": "excluded from table; never set to zero",
            "gt_missing_ad_present": "retained in AD table and counted separately",
            "mac_gt": "21run BED keep genotype, derived from the same chr001 v1_check_mac pfile; full-keep and common-AABBDD panels recalculated",
            "frame_vs_bed_an_ac_mac_agreement": all(x["an_ac_mac_match_frame"] for x in frame_checks),
            "vcf_bed_gt_discordant_cells": vcf_bed_gt_discordant,
            "low_mac_max": int(low_mac_max),
        },
        "panel_summaries": panel_summaries,
        "frame_checks": frame_checks,
        "outputs": {
            "site_results": str(out_results),
            "sample_metrics_all90": str(out_metrics),
            "sample_metrics_mac_ge3_test_universe": str(out_metrics_test),
            "category_weights": str(out_categories),
        },
        "notes": [
            "Primary p-value threshold is p <= 0.01; BH q <= 0.05 is reported separately within each panel's own MAC>=3 test universe.",
            "Sites whose panel-specific recount MAC is <3 are removed before testing/BH and are reported in a separate category with their weight.",
            "A site with p > 0.01 or q > 0.05 is not evidence of absence; no faking of null results.",
            "H0 is homogeneous per-sample ALT read rates; the computed power is for a carrier-concentrated ALT-read alternative, not dosage power.",
            "Scope is chr001 only; no other arm or chromosome was run.",
        ],
    }
    out_summary.write_text(json.dumps(_json_ready(summary), indent=2) + "\n", encoding="utf-8")
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ad-npz", type=Path, required=True)
    ap.add_argument("--sites-tsv", type=Path, required=True)
    ap.add_argument("--samples-file", type=Path, required=True)
    ap.add_argument("--bed-root", type=Path, default=Path(DEFAULT_BED_ROOT))
    ap.add_argument("--common-meta", type=Path, default=Path(DEFAULT_COMMON_META))
    ap.add_argument("--out-results", type=Path, required=True)
    ap.add_argument("--out-summary", type=Path, required=True)
    ap.add_argument("--out-metrics", type=Path, required=True)
    ap.add_argument("--out-metrics-test", type=Path, required=True)
    ap.add_argument("--out-categories", type=Path, required=True)
    ap.add_argument("--n-null", type=int, default=999)
    ap.add_argument("--n-power", type=int, default=999)
    ap.add_argument("--alpha", type=float, default=0.01)
    ap.add_argument("--seed", type=int, default=SEED_BASE)
    ap.add_argument("--low-mac-max", type=int, default=LOW_MAC_MAX)
    args = ap.parse_args(argv)
    summary = run_analysis(
        args.ad_npz, args.sites_tsv, args.samples_file, args.bed_root,
        args.common_meta, args.out_results, args.out_summary, args.out_metrics,
        args.out_metrics_test, args.out_categories, args.n_null, args.n_power,
        args.alpha, args.seed, args.low_mac_max,
    )
    print(json.dumps(_json_ready({
        "sites": summary["inputs"]["sites"],
        "arms": summary["inputs"]["arms"],
        "panel_summaries": {
            k: {kk: vv for kk, vv in v.items() if kk in (
                "n_testable", "n_zero_info", "n_p_le_0.01", "n_q_le_0.05",
                "n_p_le_0.01_and_q_le_0.05", "weight_retained_fraction",
            )}
            for k, v in summary["panel_summaries"].items()
        },
    }), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
