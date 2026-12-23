#!/usr/bin/env python3
"""R2 audit for constant AD-depth bootstrap intervals.

This revision reuses the existing held-out selected-heterozygote table and
recomputes only the standardized table with the updated CI-status rule. It
writes a revised 48-row table, an incremental table for the degenerate rows,
and a compact audit showing that all other numeric values are unchanged.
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
KEYS = ["analysis_set", "strata", "comparison", "outcome"]
INTERVAL_COLUMNS = ["ci_low", "ci_high", "ci_low_pp", "ci_high_pp"]


def _load_ad_module():
    path = Path(__file__).with_name("mac_null_ad_depth.py")
    spec = importlib.util.spec_from_file_location("mac_null_ad_depth", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_tsv(table: pd.DataFrame, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing output: {path}")
    table.to_csv(path, sep="\t", index=False)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selected", type=Path, required=True)
    parser.add_argument("--prior-standardized", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261220)
    return parser.parse_args()


def main():
    args = parse_args()
    if args.repetitions < 20:
        raise ValueError("repetitions must be at least 20")
    selected = pd.read_csv(args.selected, sep="\t")
    prior = pd.read_csv(args.prior_standardized, sep="\t")
    if len(prior) != 48:
        raise ValueError(f"Expected 48 prior standardized rows, got {len(prior)}")

    ad = _load_ad_module()
    revised = ad.standardized_table(selected, args.repetitions, args.seed)
    if len(revised) != 48:
        raise ValueError(f"Expected 48 revised standardized rows, got {len(revised)}")

    merged = prior.merge(
        revised, on=KEYS, how="inner", validate="one_to_one", suffixes=("_prior", "_revised")
    )
    if len(merged) != 48:
        raise ValueError("Prior and revised row keys do not match one-to-one")

    status_counts = revised["ci_status"].value_counts().to_dict()
    degenerate = merged["ci_status"] == "degenerate_constant"
    n_degenerate = int(degenerate.sum())

    prior_numeric = prior.select_dtypes(include="number").columns.tolist()
    noninterval = [c for c in prior_numeric if c not in INTERVAL_COLUMNS]
    missing_revised = [c for c in noninterval if c not in revised.columns]
    if missing_revised:
        raise ValueError(f"Revised table lacks numeric columns: {missing_revised}")

    noninterval_mismatches = 0
    noninterval_max_abs_diff = 0.0
    for col in noninterval:
        a = merged[f"{col}_prior"].to_numpy(dtype=float)
        b = merged[f"{col}_revised"].to_numpy(dtype=float)
        equal = (a == b) | (np.isnan(a) & np.isnan(b))
        noninterval_mismatches += int((~equal).sum())
        diff = np.abs(a - b)
        diff[equal] = 0.0
        noninterval_max_abs_diff = max(
            noninterval_max_abs_diff, float(np.nanmax(diff))
        )

    expected_interval_blanks = 0
    unexpected_interval_changes = 0
    for col in INTERVAL_COLUMNS:
        a = merged[f"{col}_prior"]
        b = merged[f"{col}_revised"]
        equal = (a == b) | (a.isna() & b.isna())
        changed = ~equal
        expected_interval_blanks += int((changed & degenerate & b.isna()).sum())
        unexpected_interval_changes += int((changed & ~degenerate).sum())
        # Degenerate rows must be missing in the revised column, not merely
        # different, so a numeric zero cannot be mistaken for a valid interval.
        unexpected_interval_changes += int((degenerate & b.notna()).sum())

    degenerate_prior_zero = int(
        (
            degenerate
            & merged["ci_low_prior"].eq(0.0)
            & merged["ci_high_prior"].eq(0.0)
        ).sum()
    )
    degenerate_revised_nonmissing = int(
        (
            degenerate
            & (
                merged["ci_low_revised"].notna()
                | merged["ci_high_revised"].notna()
            )
        ).sum()
    )

    increment = merged.loc[
        degenerate,
        [
            "analysis_set", "strata", "comparison", "outcome",
            "diff_revised", "ci_low_prior", "ci_high_prior",
            "ci_low_revised", "ci_high_revised",
            "ci_low_pp_prior", "ci_high_pp_prior",
            "ci_low_pp_revised", "ci_high_pp_revised", "ci_status",
        ],
    ].copy()
    increment = increment.rename(
        columns={
            "diff_revised": "diff",
            "ci_low_prior": "prior_ci_low",
            "ci_high_prior": "prior_ci_high",
            "ci_low_revised": "revised_ci_low",
            "ci_high_revised": "revised_ci_high",
            "ci_low_pp_prior": "prior_ci_low_pp",
            "ci_high_pp_prior": "prior_ci_high_pp",
            "ci_low_pp_revised": "revised_ci_low_pp",
            "ci_high_pp_revised": "revised_ci_high_pp",
        }
    )
    increment["scope_note"] = SCOPE_NOTE
    increment = increment[
        [
            "analysis_set", "strata", "comparison", "outcome", "diff",
            "prior_ci_low", "prior_ci_high", "revised_ci_low", "revised_ci_high",
            "prior_ci_low_pp", "prior_ci_high_pp",
            "revised_ci_low_pp", "revised_ci_high_pp", "ci_status", "scope_note",
        ]
    ]

    audit_rows = [
        ("prior_rows", int(len(prior))),
        ("revised_rows", int(len(revised))),
        ("key_matched_rows", int(len(merged))),
        ("ci_status_ok_rows", int(status_counts.get("ok", 0))),
        ("ci_status_degenerate_constant_rows", n_degenerate),
        (
            "ci_status_insufficient_bootstrap_rows",
            int(status_counts.get("insufficient_bootstrap", 0)),
        ),
        ("noninterval_numeric_columns", int(len(noninterval))),
        ("noninterval_numeric_cells", int(len(noninterval) * len(merged))),
        ("noninterval_numeric_mismatches", int(noninterval_mismatches)),
        ("noninterval_max_abs_diff", float(noninterval_max_abs_diff)),
        ("degenerate_prior_ci_zero_rows", degenerate_prior_zero),
        ("degenerate_revised_ci_nonmissing_rows", degenerate_revised_nonmissing),
        ("expected_interval_cells_blanked", int(expected_interval_blanks)),
        ("unexpected_interval_changes", int(unexpected_interval_changes)),
        (
            "passed",
            bool(
                n_degenerate == 8
                and noninterval_mismatches == 0
                and noninterval_max_abs_diff == 0.0
                and expected_interval_blanks == 4 * n_degenerate
                and unexpected_interval_changes == 0
                and degenerate_prior_zero == n_degenerate
                and degenerate_revised_nonmissing == 0
            ),
        ),
    ]
    audit = pd.DataFrame(
        {
            "metric": [row[0] for row in audit_rows],
            "value": pd.Series([row[1] for row in audit_rows], dtype=object),
        }
    )
    audit["scope_note"] = SCOPE_NOTE

    revised = revised.copy()
    revised["scope_note"] = SCOPE_NOTE

    args.output.mkdir(parents=True, exist_ok=True)
    outputs = [
        ("mac_ad_standardized_r2.tsv", revised),
        ("mac_ad_ci_degenerate_increment.tsv", increment),
        ("mac_ad_r2_consistency.tsv", audit),
    ]
    for filename, table in outputs:
        write_tsv(table, args.output / filename)

    print(f"Wrote {len(outputs)} R2 tables to {args.output}")
    print(f"ci_status: {status_counts}")
    print(
        "Audit: "
        + ", ".join(f"{row[0]}={row[1]}" for row in audit_rows)
    )


if __name__ == "__main__":
    main()
