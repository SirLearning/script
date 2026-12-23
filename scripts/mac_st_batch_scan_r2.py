#!/usr/bin/env python3
"""Incremental run/lane header scan for the chr001-only batch pilot.

Reuse the already-successful 400-sample header scan and scan only the
remaining single-BAM common AABBDD samples.  Only BAM headers are read.
The output records sample denominators at each eligibility step and identifies
same-source, complete run-lane and complete run-set groups.  Mixed-run samples
are flagged; they are excluded from the primary run-lane grouping and retained
for complete run-set stratification.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mac_st_batch import (  # noqa: E402
    DEFAULT_BAM_MAP,
    DEFAULT_SAMTOOLS,
    DEFAULT_V3,
    _listing,
    _stat_row,
    bam_source,
    parse_pu,
    read_bam_map,
    scan_bam_header,
)
from mac_st_guard import (  # noqa: E402
    require_new_directory,
    require_single_chr001,
)

RUN_LANE_TOKEN_RE = re.compile(r"^(?P<run>.+)_L(?P<lane>\d+)$")


def split_list(value) -> list[str]:
    if value is None:
        return []
    if isinstance(value, float) and math.isnan(value):
        return []
    s = str(value).strip()
    if not s or s == "nan":
        return []
    return sorted({x for x in s.split(";") if x})


def parse_run_lane_token(token: str) -> tuple[str, int] | None:
    m = RUN_LANE_TOKEN_RE.match(token)
    if not m:
        return None
    return m.group("run"), int(m.group("lane"))


def summarize_sample(
    sample: str, bam: str, coverage: float, study_source_value: str,
    rg_count: int, platforms: list[str], run_lanes: list[str],
    sm_ids: list[str], pu_raw: list[str],
) -> dict:
    platforms = sorted(set(platforms))
    run_lanes = sorted(set(run_lanes))
    sm_ids = sorted(set(sm_ids))
    pu_raw = sorted(set(pu_raw))
    runs: set[str] = set()
    lanes: set[int] = set()
    for token in run_lanes:
        parsed = parse_run_lane_token(token)
        if parsed is None:
            raise ValueError("unparseable parsed run-lane token: {}".format(token))
        run, lane = parsed
        runs.add(run)
        lanes.add(lane)
    unparsed_pus = sorted(
        pu for pu in pu_raw if parse_pu(pu)["run_lane"] == ""
    )
    n_platforms = len(platforms)
    n_sm = len(sm_ids)
    multi_platform = n_platforms > 1
    multi_sm = n_sm > 1
    mixed_run = len(runs) > 1
    has_pu = bool(pu_raw)
    has_run_lane = bool(run_lanes)
    has_unparsed_pu = bool(unparsed_pus)
    run_sort = sorted(runs)
    run_combo = ";".join(run_sort)
    run_lane_combo = ";".join(run_lanes)
    run_lane_primary_eligible = bool(
        has_run_lane and not has_unparsed_pu and not mixed_run
        and not multi_platform and not multi_sm
    )
    run_combo_eligible = bool(
        has_run_lane and not has_unparsed_pu
        and not multi_platform and not multi_sm
    )
    return {
        "sample": sample,
        "bam": bam,
        "coverage": coverage,
        "study_source": study_source_value,
        "rg_count": int(rg_count),
        "has_pu": has_pu,
        "has_run_lane": has_run_lane,
        "has_unparsed_pu": has_unparsed_pu,
        "n_unparsed_pu": len(unparsed_pus),
        "unparsed_pu_raw": ";".join(unparsed_pus),
        "platform": platforms[0] if len(platforms) == 1 else ";".join(platforms),
        "n_platforms": n_platforms,
        "multi_platform": multi_platform,
        "run_lane": run_lane_combo,
        "run_lanes": run_lane_combo,
        "run_combo": run_combo,
        "n_runs": len(run_sort),
        "runs": run_combo,
        "n_run_lanes": len(run_lanes),
        "n_lanes": len(lanes),
        "multi_run_lane": len(run_lanes) > 1,
        "mixed_run": mixed_run,
        "run_lane_combo": run_lane_combo,
        "run_combo_full": run_combo,
        "n_sm": n_sm,
        "multi_sm": multi_sm,
        "n_bams": 1,
        "run_lane_primary_eligible": run_lane_primary_eligible,
        "run_combo_eligible": run_combo_eligible,
        "run_lane_primary_group": (
            "{}|{}".format(study_source_value, run_lane_combo)
            if run_lane_primary_eligible else ""
        ),
        "run_combo_group": (
            "{}|{}".format(study_source_value, run_combo)
            if run_combo_eligible else ""
        ),
    }


def _split_inv_row(row) -> tuple[list[str], list[str], list[str], list[str]]:
    return (
        split_list(row.get("platforms")),
        split_list(row.get("run_lanes")),
        split_list(row.get("sm_ids")),
        split_list(row.get("pu_raw")),
    )


def scan_main(args) -> int:
    require_single_chr001([args.arm])
    out = require_new_directory(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    v3 = pd.read_csv(args.v3_meta, sep="\t")
    common = set(v3.loc[v3["ploidy"] == "AABBDD", "sample"])
    bam_rows = read_bam_map(args.bam_map)
    by_sample = {r["sample"]: r for r in bam_rows}
    single = [
        by_sample[s] for s in sorted(common & set(by_sample))
        if len(by_sample[s]["bams"]) == 1
    ]
    single_by_sample = {r["sample"]: r for r in single}
    if not args.previous_scan_dir.exists():
        raise FileNotFoundError(args.previous_scan_dir)
    prev_map = pd.read_csv(args.previous_scan_dir / "sample_batch_map.tsv", sep="\t")
    prev_inv = pd.read_csv(args.previous_scan_dir / "bam_rg_inventory.tsv", sep="\t")
    if len(prev_map) != len(prev_inv) or prev_map["sample"].duplicated().any():
        raise ValueError("previous scan map/inventory mismatch")
    prev_samples = set(prev_map["sample"])
    if not prev_samples <= set(single_by_sample):
        raise ValueError("previous scan contains samples outside current single-BAM common set")
    if set(prev_inv["bam"]) != set(prev_map["bam"]):
        raise ValueError("previous scan bam map and inventory differ")
    prev_inv_by_bam = prev_inv.set_index("bam", drop=False)
    prev_stat_before = pd.read_csv(args.previous_scan_dir / "bam_stat_before.tsv", sep="\t")
    prev_stat_after = pd.read_csv(args.previous_scan_dir / "bam_stat_after.tsv", sep="\t")
    prev_availability = json.loads(
        (args.previous_scan_dir / "batch_availability.json").read_text(encoding="utf-8")
    )
    if prev_availability.get("bam_header_failures", 0) != 0:
        raise ValueError("previous scan had BAM header failures")
    if prev_availability.get("bam_stat_changed", []):
        raise ValueError("previous scan reported BAM stat changes")

    sample_out = []
    inv_out = []
    prev_derived = {}
    for row in prev_map.itertuples(index=False):
        mapped = single_by_sample[row.sample]
        bam = mapped["bams"][0]
        if row.bam != bam:
            raise ValueError("previous scan BAM differs from map: {}".format(row.sample))
        inv = prev_inv_by_bam.loc[bam]
        platforms, run_lanes, sm_ids, pu_raw = _split_inv_row(inv)
        derived = summarize_sample(
            row.sample, bam, mapped["coverage"], bam_source(bam),
            int(inv["rg_count"]), platforms, run_lanes, sm_ids, pu_raw,
        )
        # Check that the previous scan's exposed map fields are consistent.
        if not pd.isna(row.platform) and str(row.platform) not in ("None", ""):
            if derived["platform"] != str(row.platform):
                raise ValueError("previous platform mismatch: {}".format(row.sample))
        prev_derived[row.sample] = derived
        sample_out.append({**derived, "scan_source": "reused_existing_400"})
        inv_out.append(inv.to_dict())

    remaining = [r for r in single if r["sample"] not in prev_samples]
    if not remaining:
        raise ValueError("no remaining single-BAM samples to scan")
    out_paths = []
    for r in remaining:
        out_paths.append(r["bams"][0])
    unique_bams = sorted(set(out_paths))
    stat_before = [_stat_row(Path(b)) for b in unique_bams]
    dirs = sorted({Path(b).parent for b in unique_bams})
    listing_before = {str(d): _listing(d) for d in dirs}
    pd.DataFrame(stat_before).to_csv(out / "bam_stat_before.tsv", sep="\t", index=False)
    with (out / "bam_dir_listing_before.json").open("w", encoding="utf-8") as f:
        json.dump(listing_before, f, indent=2, sort_keys=True)

    scans = {}
    print(json.dumps({
        "reused_existing_400": len(prev_samples),
        "remaining_to_scan": len(remaining),
        "threads": args.threads,
    }), flush=True)
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = {
            pool.submit(scan_bam_header, b, args.samtools): b for b in unique_bams
        }
        for done, fut in enumerate(as_completed(futures), 1):
            result = fut.result()
            scans[result["bam"]] = result
            if done % 250 == 0 or done == len(unique_bams):
                print("SCANNED {} / {}".format(done, len(unique_bams)), flush=True)

    stat_after = [_stat_row(Path(b)) for b in unique_bams]
    listing_after = {str(d): _listing(d) for d in dirs}
    pd.DataFrame(stat_after).to_csv(out / "bam_stat_after.tsv", sep="\t", index=False)
    with (out / "bam_dir_listing_after.json").open("w", encoding="utf-8") as f:
        json.dump(listing_after, f, indent=2, sort_keys=True)
    stat_changed = []
    for b, before in zip(unique_bams, stat_before):
        after = next(x for x in stat_after if x["path"] == b)
        if {k: after[k] for k in ("size", "mtime_ns", "ctime_ns", "inode")} != {
            k: before[k] for k in ("size", "mtime_ns", "ctime_ns", "inode")
        }:
            stat_changed.append(b)
    new_files = []
    for d in listing_before:
        for name in sorted(set(listing_after[d]) - set(listing_before[d])):
            new_files.append(str(Path(d) / name))

    for r in remaining:
        bam = r["bams"][0]
        sc = scans[bam]
        inv = {
            "bam": bam,
            "exit": sc["exit"],
            "rg_count": sc["rg_count"],
            "header_lines": sc["header_lines"],
            "error": sc["error"],
            "platforms": ";".join(sc["platforms"]),
            "run_lanes": ";".join(sc["run_lanes"]),
            "library_ids": ";".join(sc["library_ids"]),
            "sm_ids": ";".join(sc["sm_ids"]),
            "rg_ids": ";".join(sc["rg_ids"]),
            "pu_raw": ";".join(sc["pu_raw"]),
            "command": sc["command"],
        }
        inv_out.append(inv)
        derived = summarize_sample(
            r["sample"], bam, r["coverage"], bam_source(bam),
            int(sc["rg_count"]), sc["platforms"], sc["run_lanes"],
            sc["sm_ids"], sc["pu_raw"],
        )
        sample_out.append({**derived, "scan_source": "new_increment"})

    # Persist the newly scanned rows before any later consistency assertion so
    # a downstream validation failure never requires repeating this scan.
    pd.DataFrame(
        [x for x in sample_out if x.get("scan_source") == "new_increment"]
    ).to_csv(out / "new_scan_sample_map_r2.tsv", sep="\t", index=False)
    pd.DataFrame(inv_out[-len(remaining):]).to_csv(
        out / "new_scan_rg_inventory_r2.tsv", sep="\t", index=False
    )
    sample_df = pd.DataFrame(sample_out).sort_values("sample", kind="mergesort").reset_index(drop=True)
    inv_df = pd.DataFrame(inv_out).sort_values("bam", kind="mergesort").reset_index(drop=True)
    if len(sample_df) != len(single) or sample_df["sample"].duplicated().any():
        raise ValueError("combined scan does not cover exactly all single-BAM common samples")
    if sample_df["bam"].duplicated().any():
        raise ValueError("duplicate BAM among combined samples")
    # Ensure the reused 400 map fields were reproduced.
    prev_platform = prev_map.set_index("sample")["platform"].astype(str)
    for sample, row in sample_df.set_index("sample").iterrows():
        if sample not in prev_samples:
            continue
        old = prev_platform.loc[sample]
        if not pd.isna(old) and str(old) not in ("", "None") and str(old) != str(row["platform"]):
            raise ValueError("reused platform mismatch for {}".format(sample))
    sample_df.to_csv(out / "sample_batch_map_r2.tsv", sep="\t", index=False)
    inv_df.to_csv(out / "bam_rg_inventory_r2.tsv", sep="\t", index=False)
    prev_stat_combined = pd.concat([prev_stat_before, prev_stat_after], ignore_index=True)
    prev_stat_combined.to_csv(out / "previous_bam_stat_before_after_r2.tsv", sep="\t", index=False)
    stat_all_before = pd.concat([prev_stat_before, pd.DataFrame(stat_before)], ignore_index=True)
    stat_all_after = pd.concat([prev_stat_after, pd.DataFrame(stat_after)], ignore_index=True)
    stat_all_before.to_csv(out / "bam_stat_before_all_r2.tsv", sep="\t", index=False)
    stat_all_after.to_csv(out / "bam_stat_after_all_r2.tsv", sep="\t", index=False)

    # Denominators and grouping (all groups, including singleton groups).
    primary = sample_df.loc[sample_df["run_lane_primary_eligible"]].copy()
    combo = sample_df.loc[sample_df["run_combo_eligible"]].copy()
    group_rows = []
    for label, frame, key, colname in (
        ("run_lane_combo_excluding_mixed_run", primary, "run_lane_primary_group", "run_lane_combo"),
        ("run_combo_complete_including_same_complete_set", combo, "run_combo_group", "run_combo"),
    ):
        counts = (
            frame.groupby(key, dropna=False)
            .agg(n_samples=("sample", "size"), n_bams=("bam", "nunique"),
                 n_platforms=("n_platforms", "nunique"))
            .reset_index()
        )
        for row in counts.itertuples(index=False):
            group_value = str(row[0])
            source, combo_value = group_value.split("|", 1)
            group_rows.append({
                "group_type": label,
                "source": source,
                "combo": combo_value,
                "combo_column": colname,
                "n_samples": int(row.n_samples),
                "n_bams": int(row.n_bams),
                "n_platforms_in_group": int(row.n_platforms),
                "comparable_n_ge_2": bool(int(row.n_samples) >= 2),
            })
    groups_df = pd.DataFrame(group_rows).sort_values(
        ["group_type", "source", "n_samples", "combo"], ascending=[True, True, False, True],
        kind="mergesort",
    )
    groups_df.to_csv(out / "comparable_run_groups_r2.tsv", sep="\t", index=False)

    # Run-lane token sharing across all parsed samples (regardless of source).
    token_counts = {}
    for row in sample_df.itertuples(index=False):
        if not bool(row.has_run_lane) or pd.isna(row.run_lane_combo):
            continue
        for token in str(row.run_lane_combo).split(";"):
            if token and token != "nan":
                token_counts[token] = token_counts.get(token, 0) + 1
    token_rows = [
        {"run_lane_token": token, "n_samples": int(n), "shared": bool(n >= 2)}
        for token, n in sorted(token_counts.items())
    ]
    pd.DataFrame(token_rows).to_csv(out / "run_lane_token_sharing_r2.tsv", sep="\t", index=False)

    # Load the R1 metrics sample set for denominator overlap checks only.
    metrics = pd.read_csv(args.metrics, sep="\t")
    metric_samples = set(metrics["sample"])
    sample_df["in_r1_metrics"] = sample_df["sample"].isin(metric_samples)
    step_rows = [
        ("common_AABBDD_v3_meta", len(common), "v3 meta ploidy AABBDD"),
        ("mapped_in_bam_map", len(common & set(by_sample)), "common samples in BAM map"),
        ("single_bam_common", len(single), "exactly one BAM in map and common AABBDD"),
        ("scanned_combined", len(sample_df), "reused 400 + newly scanned remaining single-BAM common"),
        ("reused_previous_scan", len(prev_samples), "successful previous 400-sample scan reused"),
        ("new_increment_scan", len(remaining), "new header scans in this R2 increment"),
        ("header_success", int((sample_df["bam"].isin(inv_df.loc[inv_df["exit"] == 0, "bam"])).sum()), "BAM header exit 0"),
        ("has_any_pu", int(sample_df["has_pu"].sum()), "at least one RG PU field"),
        ("has_parsed_run_lane", int(sample_df["has_run_lane"].sum()), "at least one PU _L<n> token"),
        ("has_unparsed_pu", int(sample_df["has_unparsed_pu"].sum()), "PU present but no parsed run-lane token"),
        ("mixed_run", int(sample_df["mixed_run"].sum()), "more than one distinct run ID"),
        ("multi_platform", int(sample_df["multi_platform"].sum()), "more than one RG platform"),
        ("multi_sm", int(sample_df["multi_sm"].sum()), "more than one RG SM"),
        ("run_lane_primary_eligible", len(primary), "parsed, no unparsed PU, not mixed-run, single platform/SM"),
        ("run_combo_eligible", len(combo), "parsed, no unparsed PU, single platform/SM; mixed-run allowed"),
        ("primary_group_n_ge_2", int(primary["run_lane_primary_group"].map(primary["run_lane_primary_group"].value_counts()).ge(2).sum()), "primary eligible samples in groups with n>=2"),
        ("combo_group_n_ge_2", int(combo["run_combo_group"].map(combo["run_combo_group"].value_counts()).ge(2).sum()), "complete run-set eligible samples in groups with n>=2"),
        ("in_r1_metrics", int(sample_df["in_r1_metrics"].sum()), "present in R1 common MAC>=3 sample metrics"),
    ]
    pd.DataFrame(step_rows, columns=["step", "n", "definition"]).to_csv(
        out / "sample_denominators_r2.tsv", sep="\t", index=False
    )

    availability = {
        "arm": args.arm,
        "scope": "chr001 only; common AABBDD; single-BAM samples; BAM headers only",
        "single_bam_common_available": len(single),
        "previous_scan_reused": len(prev_samples),
        "new_scan_count": len(remaining),
        "total_scanned_combined": len(sample_df),
        "bam_header_failures_new": int(sum(1 for r in scans.values() if r["exit"] != 0)),
        "bam_stat_changed_new": stat_changed,
        "new_files_in_bam_dirs_new": new_files,
        "previous_scan_header_failures": int(prev_availability.get("bam_header_failures", 0)),
        "previous_scan_bam_stat_changed": prev_availability.get("bam_stat_changed", []),
        "samples_any_pu": int(sample_df["has_pu"].sum()),
        "samples_parsed_run_lane": int(sample_df["has_run_lane"].sum()),
        "samples_unparsed_pu": int(sample_df["has_unparsed_pu"].sum()),
        "samples_mixed_run": int(sample_df["mixed_run"].sum()),
        "samples_multi_run_lane": int(sample_df["multi_run_lane"].sum()),
        "samples_multi_platform": int(sample_df["multi_platform"].sum()),
        "samples_multi_sm": int(sample_df["multi_sm"].sum()),
        "run_lane_primary_eligible": len(primary),
        "run_combo_eligible": len(combo),
        "run_lane_primary_group_n_ge_2_samples": int(primary["run_lane_primary_group"].map(primary["run_lane_primary_group"].value_counts()).ge(2).sum()),
        "run_combo_group_n_ge_2_samples": int(combo["run_combo_group"].map(combo["run_combo_group"].value_counts()).ge(2).sum()),
        "primary_group_count_ge_2": int(groups_df.loc[(groups_df["group_type"] == "run_lane_combo_excluding_mixed_run") & groups_df["comparable_n_ge_2"]].shape[0]),
        "combo_group_count_ge_2": int(groups_df.loc[(groups_df["group_type"] == "run_combo_complete_including_same_complete_set") & groups_df["comparable_n_ge_2"]].shape[0]),
        "source_counts_all": sample_df["study_source"].value_counts().to_dict(),
        "source_counts_primary": primary["study_source"].value_counts().to_dict(),
        "source_counts_combo": combo["study_source"].value_counts().to_dict(),
        "primary_group_sizes": primary["run_lane_primary_group"].value_counts().to_dict(),
        "combo_group_sizes": combo["run_combo_group"].value_counts().to_dict(),
        "token_shared_count": int(sum(1 for n in token_counts.values() if n >= 2)),
        "token_total_count": len(token_counts),
        "in_r1_metrics": int(sample_df["in_r1_metrics"].sum()),
    }
    (out / "batch_availability_r2.json").write_text(
        json.dumps(availability, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(availability, indent=2, sort_keys=True), flush=True)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", default="chr001", help="chr001 only")
    ap.add_argument("--previous-scan-dir", type=Path, required=True)
    ap.add_argument("--metrics", type=Path, required=True)
    ap.add_argument("--v3-meta", type=Path, default=Path(DEFAULT_V3))
    ap.add_argument("--bam-map", type=Path, default=Path(DEFAULT_BAM_MAP))
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--samtools", default=DEFAULT_SAMTOOLS)
    args = ap.parse_args(argv)
    return scan_main(args)


if __name__ == "__main__":
    raise SystemExit(main())
