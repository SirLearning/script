#!/usr/bin/env python3
"""R1 review: strict validation, full input manifest, and incremental tables.

The statistical pipeline is reused from ``mac_null_analysis.py``. This script
does not rewrite the prior outputs; it computes the same analysis in memory,
compares the primary statistical tables, and writes only small revision tables
plus the 47-file input manifest. The 21run held-out split is a reused,
post-hoc exploratory set, not an independent confirmation set.
"""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

SCOPE_NOTE = (
    "post-hoc exploratory; 21run held-out reused; not independent confirmation"
)


def _load_main():
    path = Path(__file__).with_name("mac_null_analysis.py")
    spec = importlib.util.spec_from_file_location("mac_null_analysis", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def selected_summary(summary: pd.DataFrame) -> pd.DataFrame:
    """Held-out/all-subgenome MAF, Ho, and H/C for k=1,2,3,4,5,10."""
    keep = ["1", "2", "3", "4", "5", "10"]
    out = summary[
        (summary["split"] == "heldout")
        & (summary["subgenome"] == "all")
        & (summary["mac_bin"].isin(keep))
    ].copy()
    out["mac_bin"] = pd.Categorical(out["mac_bin"], categories=keep, ordered=True)
    out = out.sort_values("mac_bin")
    out = out[
        ["split", "subgenome", "mac_bin", "n_sites", "MAF", "Ho", "H_C"]
    ].copy()
    out["mac_bin"] = out["mac_bin"].astype(str)
    out["scope_note"] = SCOPE_NOTE
    return out.reset_index(drop=True)


def selected_technical(technical: pd.DataFrame) -> pd.DataFrame:
    """Held-out/all-subgenome MQ-low, ParaMask-multi, and call contrasts, 1 vs 5-10."""
    outcomes = ["mq_low30", "paramask_multi", "call_fail80", "call_rate_mean"]
    out = technical[
        (technical["split"] == "heldout")
        & (technical["subgenome"] == "all")
        & (technical["comparison"] == "1_vs_5-10")
        & (technical["outcome"].isin(outcomes))
    ].copy()
    out["outcome"] = pd.Categorical(
        out["outcome"], categories=outcomes, ordered=True
    )
    out = out.sort_values("outcome")
    out = out[
        [
            "source", "split", "subgenome", "comparison", "outcome", "diff_pp",
            "ci_low_pp", "ci_high_pp", "coverage_ref", "coverage_alt",
            "common_support_share", "n_ref_total", "n_alt_total",
        ]
    ].copy()
    out["outcome"] = out["outcome"].astype(str)
    out["scope_note"] = SCOPE_NOTE
    return out.reset_index(drop=True)


def _compare_tables(
    old: pd.DataFrame, new: pd.DataFrame, key_cols: list[str]
) -> dict:
    """Compare an old TSV table with its in-memory recomputation."""
    result = {
        "old_rows": int(len(old)),
        "new_rows": int(len(new)),
        "columns_match": bool(list(old.columns) == list(new.columns)),
        "key_mismatches": np.nan,
        "numeric_columns": 0,
        "max_abs_diff": np.nan,
        "nonnumeric_mismatches": np.nan,
    }
    if list(old.columns) != list(new.columns):
        return result
    old_sorted = old.sort_values(key_cols, kind="mergesort").reset_index(drop=True)
    new_sorted = new.sort_values(key_cols, kind="mergesort").reset_index(drop=True)
    if len(old_sorted) != len(new_sorted):
        return result
    key_mismatches = 0
    for key in key_cols:
        a = old_sorted[key].astype(str).fillna("")
        b = new_sorted[key].astype(str).fillna("")
        key_mismatches += int((a != b).sum())
    result["key_mismatches"] = key_mismatches

    numeric_columns = 0
    max_abs_diff = 0.0
    nonnumeric_mismatches = 0
    for col in old.columns:
        if (
            pd.api.types.is_bool_dtype(old[col])
            or pd.api.types.is_bool_dtype(new[col])
        ):
            a = old_sorted[col].fillna(False).astype(bool)
            b = new_sorted[col].fillna(False).astype(bool)
            nonnumeric_mismatches += int((a != b).sum())
        elif pd.api.types.is_numeric_dtype(old[col]) and pd.api.types.is_numeric_dtype(new[col]):
            a = old_sorted[col].to_numpy(dtype=float)
            b = new_sorted[col].to_numpy(dtype=float)
            both_nan = np.isnan(a) & np.isnan(b)
            diff = np.abs(a - b)
            diff[both_nan] = 0.0
            max_abs_diff = max(max_abs_diff, float(np.nanmax(diff)))
            numeric_columns += 1
        else:
            a = old_sorted[col].astype(str).fillna("")
            b = new_sorted[col].astype(str).fillna("")
            nonnumeric_mismatches += int((a != b).sum())
    result["numeric_columns"] = numeric_columns
    result["max_abs_diff"] = max_abs_diff
    result["nonnumeric_mismatches"] = nonnumeric_mismatches
    result["match"] = bool(
        result["columns_match"]
        and result["key_mismatches"] == 0
        and result["nonnumeric_mismatches"] == 0
        and result["max_abs_diff"] <= 1e-9
    )
    return result


def exclusion_diagnostics(
    flags: pd.DataFrame,
    count_valid: pd.Series,
    df: pd.DataFrame,
    dataset: str,
    descriptions: dict[str, str],
) -> pd.DataFrame:
    """Small per-criterion exclusion/validity table for one input table."""
    mac = pd.to_numeric(df["mac"], errors="coerce")
    rows = [
        ("rows_total", int(len(df)), "all rows in the input table"),
        ("count_valid_rows", int(count_valid.sum()), "all strict count checks pass"),
        ("count_invalid_rows", int((~count_valid).sum()), "one or more strict count checks fail"),
        ("mac_zero_rows", int((mac == 0).sum()), "mac==0, excluded by the mac>=1 rule if count-valid"),
        ("valid_mac_ge1_rows", int((count_valid & (mac >= 1)).sum()), "strict count-valid and mac>=1"),
    ]
    for reason in flags.columns:
        rows.append(
            (
                f"fail_{reason}",
                int(flags[reason].sum()),
                descriptions[reason],
            )
        )
    out = pd.DataFrame(
        rows, columns=["metric", "n_rows", "description"]
    )
    out.insert(0, "dataset", dataset)
    out["scope_note"] = SCOPE_NOTE
    return out


def write_tsv(new_df: pd.DataFrame, path: Path):
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing output: {path}")
    new_df.to_csv(path, sep="\t", index=False)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--prior-output", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261220)
    return parser.parse_args()


def main():
    args = parse_args()
    if args.repetitions < 20:
        raise ValueError("At least 20 bootstrap repetitions are required")
    if args.output.resolve().is_relative_to(args.run.resolve()):
        raise ValueError("Output must not be inside the read-only source run")
    if not args.prior_output.is_dir():
        raise ValueError("Prior output directory does not exist")

    mac = _load_main()
    frame, fmt, diagnostics = mac.load_inputs(args.run)
    summary = mac.genotype_summary(frame, args.repetitions, args.seed)
    technical = mac.technical_standardized(frame, fmt, args.repetitions, args.seed)
    distribution = mac.h_distribution(frame)
    inbreeding = mac.inbreeding_sensitivity(frame)

    manifest, diag = mac.input_manifest(args.run, diagnostics)
    if len(manifest) != 47:
        raise ValueError(f"Expected 47 input files, got {len(manifest)}")
    if int(manifest["path"].astype(str).str.endswith("/mq.tsv").sum()) != 21:
        raise ValueError("Expected 21 per-arm mq.tsv files")
    if int(manifest["path"].astype(str).str.endswith("/sites.tsv").sum()) != 21:
        raise ValueError("Expected 21 per-arm format sites.tsv files")
    if not manifest["exists"].all():
        raise ValueError("One or more manifest inputs are missing")

    comparisons = [
        ("mac_genotype_summary.tsv", "mac_genotype_summary.tsv", summary,
         ["split", "subgenome", "mac_bin"]),
        ("mac_technical_standardized.tsv", "mac_technical_standardized.tsv", technical,
         ["source", "split", "subgenome", "comparison", "outcome"]),
        ("mac_h_distribution.tsv", "mac_h_distribution.tsv", distribution,
         ["split", "subgenome", "mac_bin", "h"]),
        ("mac_inbreeding_sensitivity.tsv", "mac_inbreeding_sensitivity.tsv", inbreeding,
         ["split", "subgenome", "mac_bin", "F"]),
    ]
    consistency_rows = []
    for old_name, new_name, new_count, keys in comparisons:
        old = pd.read_csv(args.prior_output / old_name, sep="\t")
        row = _compare_tables(old, new_count, keys)
        row["table"] = new_name
        row["scope_note"] = SCOPE_NOTE
        consistency_rows.append(row)
    consistency = pd.DataFrame(consistency_rows)
    consistency = consistency[
        [
            "table", "old_rows", "new_rows", "columns_match", "key_mismatches",
            "numeric_columns", "max_abs_diff", "nonnumeric_mismatches", "match",
            "scope_note",
        ]
    ]

    raw_frame = pd.read_csv(
        args.run / "site_frame_final_v2.tsv", sep="\t", dtype={"id": str}
    )
    raw_format = pd.read_csv(
        args.run / "format_sites.tsv", sep="\t", dtype={"id": str}
    )
    frame_valid, frame_flags = mac.strict_genotype_checks(raw_frame)
    format_valid, format_flags = mac.strict_genotype_checks(raw_format)
    exclusions = pd.concat(
        [
            exclusion_diagnostics(
                frame_flags, frame_valid, raw_frame, "frame",
                mac.STRICT_CHECK_DESCRIPTIONS,
            ),
            exclusion_diagnostics(
                format_flags, format_valid, raw_format, "format",
                mac.STRICT_CHECK_DESCRIPTIONS,
            ),
        ],
        ignore_index=True,
    )

    selected_sum = selected_summary(summary)
    selected_tech = selected_technical(technical)

    manifest = manifest.copy()
    manifest["scope_note"] = SCOPE_NOTE
    validation = diag.copy()
    validation["scope_note"] = SCOPE_NOTE

    args.output.mkdir(parents=True, exist_ok=True)
    outputs = [
        ("mac_r1_input_manifest.tsv", manifest),
        ("mac_r1_validation_diagnostics.tsv", validation),
        ("mac_r1_exclusion_diagnostics.tsv", exclusions),
        ("mac_r1_consistency.tsv", consistency),
        ("mac_r1_summary_selected.tsv", selected_sum),
        ("mac_r1_technical_selected.tsv", selected_tech),
    ]
    for filename, table in outputs:
        write_tsv(table, args.output / filename)

    print(f"Wrote {len(outputs)} small R1 tables to {args.output}")
    print(f"Manifest rows: {len(manifest)} (21 mq.tsv + 21 format sites.tsv included)")
    print("Consistency: " + ", ".join(
        f"{row['table']}={row['match']}" for _, row in consistency.iterrows()
    ))
    print("Selected MAF/Ho/H-C rows: " + ", ".join(selected_sum["mac_bin"].tolist()))
    print("Selected technical outcomes: " + ", ".join(selected_tech["outcome"].tolist()))


if __name__ == "__main__":
    main()
