#!/usr/bin/env python3
"""Compare validated no-kinship and kinship-LMM gene-based tests.

The generator joins paired shard results on panel, gene, mask and trait,
recomputes statistics on identical paired finite test sets, pins the run 54
summary as a derivative of the run 52 baseline shards by recomputing it,
verifies the paired baseline p subset against the unjoined baseline, validates
single-valued null provenance hashes against the K and prior-52 source files,
and writes a standalone offline HTML report plus a numeric summary TSV.
"""

from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats as scipy_stats

TRAITS = tuple(f"{name}_mean" for name in (
    "DTA", "DTH", "DTM", "DTSG", "FE_Ct_1Plnt", "IE_Ct_1Plnt", "TN_Ct_1Plnt",
    "FLeafLLng_M_cm", "FLeafLWid_M_cm", "GW_M_g1000grn", "I_SplN_Ct_MSpk",
    "MSpkGW_M_g1000grn", "MSpkL_M_cm", "MSpkW_M_g", "PH_M_cm", "PW_M_g",
    "SLUE_M_cm", "S_SpkN_Ct_SP", "TAwnL_M_cmMSpk", "T_SpkN_Ct_SP", "T_SplN_Ct_MSpk",
))
MASKS = ("plof_rare_wap", "protein_altering_rare_both")
PANELS = ("A", "B", "D")
KEY_COLS = ["panel", "gene", "mask", "trait"]
VARIANTS = ("burden", "skat_strict", "skat_fallback")
BASELINE_METHODS = ("burden", "burden_zero_sensitivity", "skat_strict", "skat_with_fallback")
SUMMARY_COLS = [
    "trait", "mask", "method", "expected", "finite_tests", "nominal",
    "bonferroni_threshold", "bonferroni", "lambda", "n_samples_min", "n_samples_max",
]
BASELINE_REQUIRED = [
    "gene", "chrom", "position", "mask", "trait", "n_samples", "n_variants_input",
    "n_variants_tested", "n_missing", "n_carriers", "burden_beta", "burden_p",
    "burden_zero_p", "skat_p", "skat_converged", "skat_method", "status",
]
LMM_REQUIRED = [
    "gene", "chrom", "position", "mask", "trait", "n_samples", "n_variants_input",
    "n_variants_tested", "n_missing", "n_carriers", "burden_beta", "burden_p",
    "skat_p", "skat_method", "status",
]
COUNT_COLS = [
    "n_samples", "n_variants_input", "n_variants_tested", "n_missing", "n_carriers",
]
EQUAL_COLS = ["chrom", "position"] + COUNT_COLS
ALLOWED_STATUS = {
    "ok", "skat_liu_fallback", "skat_warning", "skat_invalid", "skat_nonconverged",
    "test_error", "null_invalid", "no_polymorphic_variants", "burden_singular",
}
FAILED_STATUS = {"test_error", "null_invalid"}
SUCCESS_STATUS = {"ok", "skat_liu_fallback"}
P_FLOOR = 2.2250738585072014e-308
CHI2_MEDIAN = float(scipy_stats.chi2.isf(0.5, 1))
FORBIDDEN_HEADER = re.compile(
    r"^(iid|fid|sample|sampleid|sample_id|individual|individual_id|genotype_id)$",
    re.IGNORECASE,
)
HTML_PLACEHOLDER = "__LMM_REPORT_DATA__"
NULL_OPTIONAL_FIELDS = ("va", "ve", "converged", "boundary")
NULL_HASH_FIELDS = ("k_sha256", "fam_sha256", "phenotype_sha256", "pca_sha256")
MAX_N_SAMPLES = 1993
MAX_HTML_BYTES = 20 * 1024 * 1024
PRIMARY_FIELDS = [
    "n_before", "n_after", "n_paired", "n_before_only", "n_after_only",
    "lambda_before", "lambda_after", "lambda_delta", "lambda_ratio",
    "nominal_before", "nominal_after", "hits_before", "hits_after",
    "hits_gained", "hits_lost", "threshold",
]
SUMMARY_HEADER = (
    ["trait", "mask", "method", "n_expected", "n_samples"] + PRIMARY_FIELDS
    + [f"skat_strict_{field}" for field in PRIMARY_FIELDS]
    + [f"skat_fallback_{field}" for field in PRIMARY_FIELDS]
    + ["null_n_samples", "null_h2", "null_n_pcs"]
    + [f"null_{field}" for field in NULL_OPTIONAL_FIELDS]
    + ["n_fallback_before", "n_fallback_after",
       "n_no_polymorphic_before", "n_no_polymorphic_after"]
)


class ReportError(ValueError):
    """A validation or input error that prevents report generation."""


def finite_expr(column: str) -> pl.Expr:
    return (
        pl.col(column).is_not_null()
        & pl.col(column).is_finite()
        & pl.col(column).ge(0)
        & pl.col(column).le(1)
    )


def check_headers(header: list[str], source: Path, required: set[str] | None = None) -> None:
    if not header or any(not name.strip() for name in header):
        raise ReportError(f"Empty or malformed TSV header: {source}")
    if len(header) != len(set(header)):
        raise ReportError(f"Duplicate TSV columns in {source}: {header}")
    for name in header:
        if FORBIDDEN_HEADER.match(name.strip()):
            raise ReportError(f"Sample-level column is not allowed in report inputs: {source}: {name}")
    if required is not None:
        missing = sorted(required - set(header))
        if missing:
            raise ReportError(f"Missing required columns in {source}: {', '.join(missing)}")


def read_header(path: Path) -> list[str]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quotechar='"')
        try:
            return [name.strip() for name in next(reader)]
        except StopIteration as error:
            raise ReportError(f"Empty TSV file: {path}") from error


def expand_specs(specs: list[str], label: str) -> list[Path]:
    paths: list[Path] = []
    for spec in specs:
        text = str(spec)
        matches = glob.glob(text) if any(char in text for char in "*?[") else (
            [text] if Path(text).exists() else []
        )
        if not matches:
            raise ReportError(f"{label}: no input file matches {text}")
        paths.extend(Path(match).resolve() for match in matches)
    unique = sorted(set(paths))
    if not unique:
        raise ReportError(f"{label}: no input files")
    for path in unique:
        if not path.is_file():
            raise ReportError(f"{label}: not a regular file: {path}")
    return unique


def discover_shards(specs: list[str], label: str, required: list[str]) -> dict[str, list[dict]]:
    paths = expand_specs(specs, label)
    infos: list[dict] = []
    seen_names: set[str] = set()
    for path in paths:
        name = path.name
        if name in seen_names:
            raise ReportError(f"{label}: duplicate shard basename would be ambiguous: {name}")
        seen_names.add(name)
        header = read_header(path)
        check_headers(header, path, set(required))
        panel_match = re.match(r"^([ABD])(?:[._-])", name)
        panel = panel_match.group(1) if panel_match else None
        if panel is None:
            with path.open(encoding="utf-8-sig", newline="") as handle:
                reader = csv.reader(handle, delimiter="\t", quotechar='"')
                next(reader)
                row = next(reader, None)
            if row is not None and "chrom" in header:
                chrom = row[header.index("chrom")]
                chrom_match = re.match(r"^chr[1-7]([ABD])$", chrom)
                if chrom_match:
                    panel = chrom_match.group(1)
        if panel is None:
            raise ReportError(f"{label}: cannot determine panel from filename or chrom: {path}")
        shard_match = re.search(r"shard(\d+)", name, re.IGNORECASE)
        infos.append({
            "path": path,
            "name": name,
            "header": header,
            "panel": panel,
            "shard": int(shard_match.group(1)) if shard_match else None,
        })
    grouped: dict[str, list[dict]] = {panel: [] for panel in PANELS}
    for info in infos:
        grouped[info["panel"]].append(info)
    for panel in PANELS:
        if not grouped[panel]:
            raise ReportError(f"{label}: no shards for panel {panel}")
        indices = [info["shard"] for info in grouped[panel]]
        if all(index is not None for index in indices) and sorted(indices) != list(range(len(indices))):
            raise ReportError(f"{label}: panel {panel} shard indices must be contiguous from 0")
    return grouped


def numeric_overrides(header: list[str]) -> dict[str, pl.DataType]:
    overrides: dict[str, pl.DataType] = {}
    for column in header:
        if column in {"position"} | set(COUNT_COLS):
            overrides[column] = pl.Int64
        elif column in {"burden_beta", "burden_p", "burden_zero_beta", "burden_zero_p",
                        "skat_p", "skat_reported_davies_p", "skat_liu_p"}:
            overrides[column] = pl.Float64
        elif column in {"skat_converged", "status", "skat_method", "gene", "chrom", "mask", "trait"}:
            overrides[column] = pl.Utf8
    return overrides


def read_panel(files: list[dict], panel: str, side: str, required: list[str],
               optional: list[str]) -> tuple[pl.DataFrame, bool]:
    frames: list[pl.DataFrame] = []
    has_conv = all("skat_converged" in info["header"] for info in files)
    for info in files:
        path: Path = info["path"]
        header: list[str] = info["header"]
        columns = list(required)
        for column in optional:
            if column == "skat_converged" and not has_conv:
                continue
            if column in header and column not in columns:
                columns.append(column)
        overrides = numeric_overrides(header)
        frame = (
            pl.scan_csv(
                str(path), separator="\t", quote_char='"', null_values=["NA", ""],
                schema_overrides={key: value for key, value in overrides.items() if key in columns},
            )
            .select(columns)
            .collect()
        )
        if frame.height == 0:
            raise ReportError(f"{side}: empty shard: {path}")
        for column in optional:
            if column == "skat_converged" and not has_conv:
                continue
            if column not in frame.columns:
                frame = frame.with_columns(pl.lit(None).alias(column))
        frame = frame.with_columns(pl.lit(panel).alias("panel"))
        frames.append(frame)
    combined = pl.concat(frames, how="vertical")
    return combined, has_conv


def prepare_frame(frame: pl.DataFrame, side: str, label: str, has_conv: bool) -> pl.DataFrame:
    string_cols = [c for c in ("gene", "chrom", "mask", "trait", "status", "skat_method",
                               "skat_converged") if c in frame.columns]
    frame = frame.with_columns([pl.col(c).cast(pl.Utf8).str.strip_chars() for c in string_cols])
    if frame.select(pl.col("gene").is_null().any())["gene"][0]:
        raise ReportError(f"{label}/{side}: missing gene identifier")
    if frame.select(pl.col("status").is_null().any())["status"][0]:
        raise ReportError(f"{label}/{side}: missing status")
    frame = frame.with_columns(
        pl.col("chrom").str.extract(r"^chr[1-7]([ABD])$", 1).alias("_chrom_panel")
    )
    bad = frame.filter(pl.col("_chrom_panel").is_null() | pl.col("_chrom_panel").ne(pl.col("panel")))
    if bad.height:
        examples = bad.select(["panel", "chrom", "gene"]).head(5).to_dicts()
        raise ReportError(f"{label}/{side}: chromosome/panel mismatch: {examples}")
    frame = frame.drop("_chrom_panel")
    panel = frame["panel"][0]
    expected_chroms = {f"chr{i}{panel}" for i in range(1, 8)}
    found_chroms = set(frame["chrom"].unique().to_list())
    if found_chroms != expected_chroms:
        raise ReportError(
            f"{label}/{side}: unexpected chromosome inventory {sorted(found_chroms)}; "
            f"expected {sorted(expected_chroms)}"
        )
    traits = set(frame["trait"].unique().to_list())
    if traits != set(TRAITS):
        missing = sorted(set(TRAITS) - traits)
        extra = sorted(traits - set(TRAITS))
        raise ReportError(f"{label}/{side}: trait inventory mismatch; missing={missing}, extra={extra}")
    masks = set(frame["mask"].unique().to_list())
    if masks != set(MASKS):
        raise ReportError(f"{label}/{side}: mask inventory mismatch: {sorted(masks)}")
    duplicates = (
        frame.group_by(KEY_COLS).len().filter(pl.col("len") > 1).head(5).to_dicts()
    )
    if duplicates:
        raise ReportError(f"{label}/{side}: duplicate panel/gene/mask/trait keys: {duplicates}")
    statuses = set(frame["status"].unique().to_list())
    if not statuses <= ALLOWED_STATUS:
        raise ReportError(f"{label}/{side}: unknown status values: {sorted(statuses - ALLOWED_STATUS)}")

    if frame.select(pl.col("n_samples").is_null().all())["n_samples"][0]:
        raise ReportError(f"{label}/{side}: n_samples is all null")
    too_large = frame.filter(
        pl.col("n_samples").is_not_null() & (pl.col("n_samples") > MAX_N_SAMPLES)
    )
    if too_large.height:
        raise ReportError(
            f"{label}/{side}: n_samples exceeds {MAX_N_SAMPLES} for {too_large.height} rows"
        )
    checked = frame.filter(~pl.col("status").is_in(list(FAILED_STATUS)))
    for column in COUNT_COLS:
        nulls = checked.filter(pl.col(column).is_null())
        if nulls.height:
            examples = nulls.select(KEY_COLS + [column]).head(5).to_dicts()
            raise ReportError(f"{label}/{side}: missing {column} on non-error rows: {examples}")
    if checked.filter(pl.col("n_samples") <= 0).height:
        raise ReportError(f"{label}/{side}: non-positive n_samples")
    if checked.filter(
        (pl.col("n_variants_input") < 0)
        | (pl.col("n_variants_tested") < 0)
        | (pl.col("n_variants_tested") > pl.col("n_variants_input"))
    ).height:
        raise ReportError(f"{label}/{side}: invalid variant counts")
    if frame.filter(pl.col("status").is_in(list(SUCCESS_STATUS)) & (pl.col("n_variants_tested") < 1)).height:
        raise ReportError(f"{label}/{side}: successful test without a tested variant")
    for column in ("burden_p", "skat_p", "burden_zero_p"):
        if column not in frame.columns:
            continue
        invalid = frame.filter(
            pl.col(column).is_not_null()
            & (~pl.col(column).is_finite() | ~pl.col(column).is_between(0, 1))
        )
        if invalid.height:
            examples = invalid.select(KEY_COLS + [column]).head(5).to_dicts()
            raise ReportError(f"{label}/{side}: invalid {column} value: {examples}")

    if has_conv and "skat_converged" in frame.columns:
        conv = (
            pl.col("skat_converged").cast(pl.Utf8).str.to_uppercase().is_in(["TRUE", "T", "1"])
            .fill_null(False)
        )
    elif side == "after":
        conv = pl.lit(True)
    else:
        conv = pl.lit(False)
    frame = frame.with_columns(conv.alias("conv"))
    ok = frame.filter(pl.col("status") == "ok")
    fallback = frame.filter(pl.col("status") == "skat_liu_fallback")
    if ok.height:
        for column in ("burden_p", "skat_p"):
            if ok.filter(~finite_expr(column)).height:
                raise ReportError(f"{label}/{side}: status ok requires finite {column}")
        if ok.filter(pl.col("skat_method").is_null() | (pl.col("skat_method") == "")).height:
            raise ReportError(f"{label}/{side}: status ok requires skat_method")
        if has_conv and ok.filter(~pl.col("conv")).height:
            raise ReportError(f"{label}/{side}: status ok requires skat_converged TRUE")
        if side == "before" and ok.filter(
            ~pl.col("skat_method").is_in(["davies", "single_variant_liu"])
        ).height:
            raise ReportError(f"{label}/before: status ok requires a baseline SKAT method")
    if fallback.height:
        for column in ("burden_p", "skat_p"):
            if fallback.filter(~finite_expr(column)).height:
                raise ReportError(f"{label}/{side}: status skat_liu_fallback requires finite {column}")
        if fallback.filter(pl.col("skat_method").is_null() | (pl.col("skat_method") == "")).height:
            raise ReportError(f"{label}/{side}: status skat_liu_fallback requires skat_method")
        if has_conv and fallback.filter(pl.col("conv")).height:
            raise ReportError(f"{label}/{side}: skat_liu_fallback requires skat_converged FALSE")
        if side == "before" and fallback.filter(pl.col("skat_method") != "liu_mod_fallback").height:
            raise ReportError(f"{label}/before: skat_liu_fallback requires liu_mod_fallback")
    no_poly = frame.filter(pl.col("status") == "no_polymorphic_variants")
    if no_poly.height and (
        no_poly.filter(pl.col("burden_p").is_not_null() | pl.col("skat_p").is_not_null()).height
    ):
        raise ReportError(f"{label}/{side}: no_polymorphic_variants rows must have null burden_p and skat_p")
    return frame


def collect_summary_arrays(frame: pl.DataFrame, method: str) -> pl.DataFrame:
    if method == "burden":
        p_col, condition = "burden_p", finite_expr("burden_p")
    elif method == "burden_zero_sensitivity":
        if "burden_zero_p" not in frame.columns:
            raise ReportError(f"Summary method {method} requires burden_zero_p in shards")
        p_col, condition = "burden_zero_p", finite_expr("burden_zero_p")
    elif method == "skat_strict":
        p_col = "skat_p"
        condition = finite_expr("skat_p") & (pl.col("status") == "ok") & pl.col("conv")
    elif method == "skat_with_fallback":
        p_col = "skat_p"
        condition = finite_expr("skat_p") & pl.col("status").is_in(["ok", "skat_liu_fallback"])
    else:
        raise ReportError(f"Unsupported summary method: {method}")
    selected = frame.filter(condition).select(
        ["trait", "mask", pl.col(p_col).alias("p"), pl.col("n_samples").alias("n")]
    )
    return selected.group_by(["trait", "mask"]).agg(
        [pl.col("p").implode().alias("p"), pl.col("n").implode().alias("n")]
    )


def add_grouped_arrays(store: dict, grouped: pl.DataFrame) -> None:
    for row in grouped.iter_rows(named=True):
        key = (row["trait"], row["mask"])
        store[key].append((np.asarray(row["p"], dtype=float), np.asarray(row["n"], dtype=float)))


def concatenate_arrays(store: dict, key: tuple[str, str]) -> tuple[np.ndarray, np.ndarray]:
    pieces = store.get(key, [])
    if not pieces:
        return np.asarray([], dtype=float), np.asarray([], dtype=float)
    return (
        np.concatenate([piece[0] for piece in pieces]),
        np.concatenate([piece[1] for piece in pieces]),
    )


def verify_paired_baseline_p_identity(
    base: pl.DataFrame, paired_frame: pl.DataFrame, p_col: str, label: str
) -> int:
    """Check that paired baseline p-values are exactly the unjoined baseline subset."""
    if paired_frame.height == 0:
        return 0
    expected = paired_frame.select([
        *KEY_COLS,
        pl.col(f"{p_col}_before").alias("paired_p"),
    ])
    unjoined = base.select([
        *KEY_COLS,
        pl.col(p_col).alias("unjoined_p"),
    ])
    checked = expected.join(unjoined, on=KEY_COLS, how="left")
    if checked.height != expected.height:
        raise ReportError(f"{label}: paired baseline p subset changed row count")
    missing = checked.filter(pl.col("unjoined_p").is_null())
    if missing.height:
        raise ReportError(
            f"{label}: paired baseline p subset is not present in unjoined baseline: "
            f"{missing.head(5).to_dicts()}"
        )
    mismatches = checked.filter(~pl.col("paired_p").eq_missing(pl.col("unjoined_p")))
    if mismatches.height:
        raise ReportError(
            f"{label}: paired baseline p values differ from unjoined baseline: "
            f"{mismatches.head(5).to_dicts()}"
        )
    return checked.height


def genomic_lambda(p_values: np.ndarray) -> float | None:
    if len(p_values) == 0:
        return None
    clipped = np.clip(np.asarray(p_values, dtype=float), P_FLOOR, 1.0)
    return float(np.median(scipy_stats.chi2.isf(clipped, 1)) / CHI2_MEDIAN)


def read_summary(path: Path, label: str) -> pl.DataFrame:
    header = read_header(path)
    check_headers(header, path, set(SUMMARY_COLS))
    frame = pl.read_csv(
        str(path), separator="\t", quote_char='"', null_values=["NA", ""],
        schema_overrides={
            "expected": pl.Int64, "finite_tests": pl.Int64, "nominal": pl.Int64,
            "bonferroni": pl.Int64, "bonferroni_threshold": pl.Float64,
            "lambda": pl.Float64, "n_samples_min": pl.Int64, "n_samples_max": pl.Int64,
        },
    )
    frame = frame.select(SUMMARY_COLS).with_columns(
        [pl.col(c).cast(pl.Utf8).str.strip_chars() for c in ("trait", "mask", "method")]
    )
    if frame.select(["trait", "mask", "method"]).is_duplicated().any():
        raise ReportError(f"{label}: duplicate trait/mask/method rows")
    methods = set(frame["method"].unique().to_list())
    if not methods <= set(BASELINE_METHODS):
        raise ReportError(f"{label}: unknown summary methods: {sorted(methods - set(BASELINE_METHODS))}")
    for method in methods:
        keys = {(trait, mask) for trait in TRAITS for mask in MASKS}
        present = {
            (row["trait"], row["mask"])
            for row in frame.filter(pl.col("method") == method).select(["trait", "mask"]).iter_rows(named=True)
        }
        if present != keys:
            raise ReportError(f"{label}: incomplete summary families for {method}")
    return frame


def compare_summary(frame: pl.DataFrame, label: str, method_arrays: dict,
                    expected_counts: dict) -> None:
    mismatches: list[str] = []
    for row in frame.iter_rows(named=True):
        key = (row["trait"], row["mask"])
        method = row["method"]
        ps, ns = concatenate_arrays(method_arrays[method], key)
        n = int(len(ps))
        if n:
            nominal = int((ps < 0.05).sum())
            threshold = 0.05 / n
            bonferroni = int((ps < threshold).sum())
            lam: float | None = float(genomic_lambda(ps))
            n_min = int(ns.min())
            n_max = int(ns.max())
        else:
            nominal = bonferroni = 0
            threshold = None
            lam = None
            n_min = n_max = None
        expected = int(expected_counts.get(key, 0))

        def fail(field: str, actual, expected_value) -> None:
            mismatches.append(
                f"{label}: {row['trait']}/{row['mask']}/{method} {field}: "
                f"summary={expected_value!r}, recomputed={actual!r}"
            )

        if int(row["expected"]) != expected:
            fail("expected", expected, row["expected"])
        if int(row["finite_tests"]) != n:
            fail("finite_tests", n, row["finite_tests"])
        if int(row["nominal"]) != nominal:
            fail("nominal", nominal, row["nominal"])
        if row["bonferroni"] is None or int(row["bonferroni"]) != bonferroni:
            fail("bonferroni", bonferroni, row["bonferroni"])
        if threshold is None:
            if row["bonferroni_threshold"] is not None:
                fail("bonferroni_threshold", None, row["bonferroni_threshold"])
        elif row["bonferroni_threshold"] is None or not math.isclose(
            float(row["bonferroni_threshold"]), threshold, rel_tol=1e-9, abs_tol=1e-12
        ):
            fail("bonferroni_threshold", threshold, row["bonferroni_threshold"])
        if lam is None:
            if row["lambda"] is not None:
                fail("lambda", None, row["lambda"])
        elif row["lambda"] is None or not math.isclose(
            float(row["lambda"]), lam, rel_tol=1e-9, abs_tol=1e-12
        ):
            fail("lambda", lam, row["lambda"])
        if n_min is None:
            if row["n_samples_min"] is not None:
                fail("n_samples_min", None, row["n_samples_min"])
            if row["n_samples_max"] is not None:
                fail("n_samples_max", None, row["n_samples_max"])
        else:
            if row["n_samples_min"] is None or int(row["n_samples_min"]) != n_min:
                fail("n_samples_min", n_min, row["n_samples_min"])
            if row["n_samples_max"] is None or int(row["n_samples_max"]) != n_max:
                fail("n_samples_max", n_max, row["n_samples_max"])
        if len(mismatches) >= 8:
            break
    if mismatches:
        raise ReportError(f"{label}: summary validation failed:\n" + "\n".join(mismatches))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def kinship_sha256(path: Path) -> str:
    """Mirror lmm_kinship_sha256: direct file, or combined GCTA .grm.bin/.grm.id."""
    candidate = Path(path)
    if candidate.is_dir():
        bins = sorted(candidate.glob("*.grm.bin"))
        if len(bins) != 1:
            raise ReportError(
                f"Kinship directory must contain exactly one .grm.bin file: {candidate}"
            )
        candidate = bins[0]
    prefix_bin = Path(f"{candidate}.grm.bin")
    if not candidate.exists() and not prefix_bin.is_file():
        raise ReportError(f"Kinship source does not exist: {candidate}")
    is_binary = candidate.name.lower().endswith(".grm.bin") or prefix_bin.is_file()
    if not is_binary:
        return sha256_file(candidate)
    if candidate.name.lower().endswith(".grm.bin"):
        binary = candidate
    else:
        binary = Path(f"{candidate}.grm.bin")
    stem = re.sub(r"\.grm\.bin$", "", binary.name, flags=re.IGNORECASE)
    identity = binary.with_name(stem + ".grm.id")
    if not identity.is_file():
        raise ReportError(f"GCTA/PLINK GRM is missing .grm.id: {identity}")
    combined = f"{sha256_file(binary)}\n{sha256_file(identity)}"
    return hashlib.sha256(combined.encode("utf-8")).hexdigest()


def verify_null_hash_sources(null_hashes: dict[str, str], sources: dict[str, str]) -> dict:
    expected_fields = set(NULL_HASH_FIELDS)
    missing = sorted(expected_fields - set(sources))
    if missing:
        raise ReportError(
            "Null source hash validation requires files for: " + ", ".join(missing)
        )
    hashers = {
        "k_sha256": kinship_sha256,
        "fam_sha256": sha256_file,
        "phenotype_sha256": sha256_file,
        "pca_sha256": sha256_file,
    }
    observed = {}
    for field in NULL_HASH_FIELDS:
        path = Path(sources[field])
        actual = hashers[field](path)
        if actual.lower() != null_hashes[field].lower():
            raise ReportError(
                f"Null metadata {field} does not match its source file {path.name}: "
                f"null={null_hashes[field]}, source={actual.lower()}"
            )
        observed[field] = path.name
    return {"status": "matched", "sources": observed}


def parse_bool_column(frame: pl.DataFrame, column: str, label: str) -> pl.Expr:
    raw = pl.col(column).cast(pl.Utf8).str.strip_chars().str.to_uppercase()
    valid = raw.is_in(["TRUE", "T", "1", "FALSE", "F", "0"])
    if frame.filter(~valid.fill_null(False)).height:
        raise ReportError(f"Null metadata: {column} must be boolean ({label})")
    return raw.is_in(["TRUE", "T", "1"])


def read_null(path: Path) -> tuple[pl.DataFrame, dict[str, int], list[str], dict[str, str]]:
    header = read_header(path)
    required = {"trait", "n_samples", "h2", "n_pcs", "va", "ve"} | set(NULL_HASH_FIELDS)
    check_headers(header, path, required)
    if "converged" not in header and "convergence" not in header:
        raise ReportError(f"Missing required columns in {path}: converged")
    overrides = {
        "trait": pl.Utf8,
        "n_samples": pl.Int64,
        "h2": pl.Float64,
        "n_pcs": pl.Int64,
        "va": pl.Float64,
        "ve": pl.Float64,
        "delta": pl.Float64,
    }
    for field in NULL_HASH_FIELDS:
        overrides[field] = pl.Utf8
    frame = pl.read_csv(
        str(path), separator="\t", quote_char='"', null_values=["NA", ""],
        schema_overrides=overrides,
    )
    if "converged" not in frame.columns:
        frame = frame.rename({"convergence": "converged"})
    frame = frame.with_columns(pl.col("trait").cast(pl.Utf8).str.strip_chars())
    if frame.select(["trait"]).is_duplicated().any():
        raise ReportError("Null metadata: duplicate trait rows")
    traits = set(frame["trait"].unique().to_list())
    if traits != set(TRAITS):
        raise ReportError(
            "Null metadata: trait inventory mismatch; "
            f"missing={sorted(set(TRAITS) - traits)}, extra={sorted(traits - set(TRAITS))}"
        )
    if frame.height == 0:
        raise ReportError("Null metadata: no trait rows")
    if frame["n_samples"].null_count() == frame.height:
        raise ReportError("Null metadata: n_samples is all null")
    if frame["n_samples"].null_count():
        raise ReportError("Null metadata: missing n_samples")
    if frame.filter(pl.col("n_samples") <= 0).height:
        raise ReportError("Null metadata: n_samples must be positive")
    too_large = frame.filter(pl.col("n_samples") > MAX_N_SAMPLES)
    if too_large.height:
        raise ReportError(
            f"Null metadata: n_samples exceeds {MAX_N_SAMPLES} for "
            + ", ".join(too_large["trait"].to_list())
        )
    if frame.filter(pl.col("h2").is_null() | ~pl.col("h2").is_finite()).height:
        raise ReportError("Null metadata: h2 must be finite for every trait")
    outside = frame.filter((pl.col("h2") < 0) | (pl.col("h2") > 1))
    if outside.height:
        raise ReportError(
            "Null metadata: h2 must be in [0, 1] for: " + ", ".join(outside["trait"].to_list())
        )
    if frame["n_pcs"].null_count():
        raise ReportError("Null metadata: missing n_pcs")
    bad_pcs = frame.filter(pl.col("n_pcs") != 10)
    if bad_pcs.height:
        raise ReportError(
            "Null metadata: n_pcs must be 10 for every trait; observed "
            + ", ".join(f"{row['trait']}={row['n_pcs']}" for row in bad_pcs.head(5).to_dicts())
        )
    for field in ("va", "ve"):
        if frame.filter(pl.col(field).is_null() | ~pl.col(field).is_finite()).height:
            raise ReportError(f"Null metadata: {field} must be finite for every trait")
        if frame.filter(pl.col(field) < 0).height:
            raise ReportError(f"Null metadata: {field} must be non-negative")
    if frame.filter((pl.col("va") + pl.col("ve")) <= 0).height:
        raise ReportError("Null metadata: va + ve must be positive")
    converged = parse_bool_column(frame, "converged", "converged")
    if "convergence" in frame.columns:
        convergence = parse_bool_column(frame, "convergence", "convergence")
        if frame.filter(converged != convergence).height:
            raise ReportError("Null metadata: converged and convergence disagree")
    bad_conv = frame.filter(~converged)
    if bad_conv.height:
        raise ReportError(
            "Null metadata: converged must be TRUE for: " + ", ".join(bad_conv["trait"].to_list())
        )
    if "boundary" in frame.columns:
        boundary = parse_bool_column(frame, "boundary", "boundary")
    else:
        if "delta" not in frame.columns:
            raise ReportError("Null metadata: boundary (or REML delta) is required")
        if frame.filter(pl.col("delta").is_null() | ~pl.col("delta").is_finite()).height:
            raise ReportError("Null metadata: delta must be finite when boundary is absent")
        low_delta = math.exp(-10) * (1.0 + 1e-8)
        high_delta = math.exp(10) * (1.0 - 1e-8)
        boundary = (pl.col("delta") <= low_delta) | (pl.col("delta") >= high_delta)
    frame = frame.with_columns([
        converged.alias("converged"),
        boundary.alias("boundary"),
    ])
    warnings = []
    boundary_traits = frame.filter(boundary)["trait"].to_list()
    if boundary_traits:
        warnings.append("boundary REML fit flagged for: " + ", ".join(boundary_traits))
    null_hashes: dict[str, str] = {}
    for field in NULL_HASH_FIELDS:
        if frame[field].null_count():
            raise ReportError(f"Null metadata: missing {field}")
        normalized = (
            frame[field].cast(pl.Utf8).str.strip_chars().str.to_lowercase()
        )
        if frame.filter(normalized.is_null() | (normalized.str.len_chars() == 0)).height:
            raise ReportError(f"Null metadata: empty {field}")
        unique = normalized.unique().to_list()
        if len(unique) != 1:
            raise ReportError(
                f"Null metadata: {field} must have a single value across the whole analysis"
            )
        value = unique[0]
        if not re.fullmatch(r"[0-9a-f]{64}", value or ""):
            raise ReportError(f"Null metadata: {field} must be a 64-hex SHA-256 value")
        null_hashes[field] = value
    frame = frame.with_columns([
        pl.lit(null_hashes[field]).alias(field) for field in NULL_HASH_FIELDS
    ])
    null_n = {
        row["trait"]: int(row["n_samples"])
        for row in frame.select(["trait", "n_samples"]).iter_rows(named=True)
    }
    return frame, null_n, warnings, null_hashes

def null_display_rows(frame: pl.DataFrame) -> list[dict]:
    rows = []
    for raw in frame.iter_rows(named=True):
        row = {}
        for key, value in raw.items():
            if key == "trait":
                row[key] = str(value)
            elif key == "n_samples":
                row[key] = int(value)
            elif key == "h2":
                row[key] = round(float(value), 6)
            elif value is None:
                row[key] = None
            elif isinstance(value, bool):
                row[key] = "true" if value else "false"
            elif isinstance(value, float):
                row[key] = round(value, 6)
            elif isinstance(value, int):
                row[key] = int(value)
            else:
                row[key] = str(value)[:200]
        rows.append(row)
    return rows


def initialize_family_store(default_factory):
    return {(trait, mask): default_factory() for trait in TRAITS for mask in MASKS}


def lead_row_to_json(row: dict) -> dict:
    out = {}
    for key, value in row.items():
        if isinstance(value, float):
            out[key] = round(value, 8) if math.isfinite(value) else None
        elif isinstance(value, int):
            out[key] = int(value)
        else:
            out[key] = value
    return out


def qq_payload(p_before: np.ndarray, p_after: np.ndarray, points: int) -> dict:
    n = int(len(p_before))
    if n == 0:
        return {"n": 0, "x": [], "before": [], "after": []}
    k = min(max(2, int(points)), n)
    ranks = np.unique(np.round(np.linspace(1, n, k)).astype(int))
    x = -np.log10((ranks - 0.5) / n)
    before = -np.log10(np.maximum(np.sort(p_before)[ranks - 1], P_FLOOR))
    after = -np.log10(np.maximum(np.sort(p_after)[ranks - 1], P_FLOOR))

    def rounded(values: np.ndarray) -> list[float]:
        return [round(float(value), 6) for value in values]

    return {"n": n, "x": rounded(x), "before": rounded(before), "after": rounded(after)}


def make_stats(p_before: np.ndarray, p_after: np.ndarray, counts: dict) -> dict:
    n = int(len(p_before))
    asserted_paired = int(counts.get("n_paired", 0))
    if asserted_paired != n:
        raise ReportError(f"Paired count mismatch: counted {asserted_paired}, arrays have {n}")
    n_before = int(counts.get("n_before", 0))
    n_after = int(counts.get("n_after", 0))
    if n_before < n or n_after < n:
        raise ReportError("Paired set exceeds a single-side finite set")
    if n:
        lam_before = genomic_lambda(p_before)
        lam_after = genomic_lambda(p_after)
        nominal_before = int((p_before < 0.05).sum())
        nominal_after = int((p_after < 0.05).sum())
        threshold = 0.05 / n
        hits_before = int((p_before < threshold).sum())
        hits_after = int((p_after < threshold).sum())
        gained = int(((p_after < threshold) & ~(p_before < threshold)).sum())
        lost = int(((p_before < threshold) & ~(p_after < threshold)).sum())
        delta = float(lam_after - lam_before)
        ratio = float(lam_after / lam_before) if lam_before else None
    else:
        lam_before = lam_after = delta = ratio = None
        nominal_before = nominal_after = hits_before = hits_after = gained = lost = 0
        threshold = None
    return {
        "n_before": n_before,
        "n_after": n_after,
        "n_paired": n,
        "n_before_only": n_before - n,
        "n_after_only": n_after - n,
        "lambda_before": round(lam_before, 8) if lam_before is not None else None,
        "lambda_after": round(lam_after, 8) if lam_after is not None else None,
        "lambda_delta": round(delta, 8) if delta is not None else None,
        "lambda_ratio": round(ratio, 8) if ratio is not None else None,
        "nominal_before": nominal_before,
        "nominal_after": nominal_after,
        "hits_before": hits_before,
        "hits_after": hits_after,
        "hits_gained": gained,
        "hits_lost": lost,
        "threshold": round(threshold, 12) if threshold is not None else None,
    }


def format_value(value, digits: int = 10) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return format(value, f".{digits}g")
    return str(value)


def summary_tsv_rows(families: list[dict], null_by_trait: dict, status_before: dict,
                     status_after: dict) -> list[list[str]]:
    rows = []
    for family in families:
        trait, mask, method = family["trait"], family["mask"], family["method"]
        key = (trait, mask)
        main = family["stats"]
        strict = family.get("strict")
        fallback = family.get("fallback")
        null_row = null_by_trait[trait]
        row = [trait, mask, method, str(family["n_expected"]), str(family["n_samples"])]
        row.extend(format_value(main.get(field)) for field in PRIMARY_FIELDS)
        for prefix, stats in (("skat_strict", strict), ("skat_fallback", fallback)):
            if method == "skat" and stats is not None:
                row.extend(format_value(stats.get(field)) for field in PRIMARY_FIELDS)
            else:
                row.extend([""] * len(PRIMARY_FIELDS))
        row.extend([
            format_value(null_row.get("n_samples")),
            format_value(null_row.get("h2")),
            format_value(null_row.get("n_pcs")),
        ])
        row.extend([format_value(null_row.get(field)) for field in NULL_OPTIONAL_FIELDS])
        row.extend([
            str(status_before.get(key, {}).get("skat_liu_fallback", 0)),
            str(status_after.get(key, {}).get("skat_liu_fallback", 0)),
            str(status_before.get(key, {}).get("no_polymorphic_variants", 0)),
            str(status_after.get(key, {}).get("no_polymorphic_variants", 0)),
        ])
        rows.append(row)
    return rows


def generate_report(
    before_results: list[str],
    after_results: list[str],
    before_summary: str,
    null_path: str,
    output_html: str,
    output_summary: str,
    after_summary: str | None = None,
    hash_sources: dict[str, str] | None = None,
    title: str = "v1_1_exon WAP gene tests: no-kinship vs kinship LMM diagnostic comparison",
    qq_points: int = 120,
    top_k: int = 10,
    max_html_bytes: int = MAX_HTML_BYTES,
) -> dict:
    output_html_path = Path(output_html)
    output_summary_path = Path(output_summary)
    if output_html_path.exists():
        raise FileExistsError(output_html_path)
    if output_summary_path.exists():
        raise FileExistsError(output_summary_path)
    if output_html_path.resolve() == output_summary_path.resolve():
        raise ReportError("HTML and summary output paths must differ")
    if qq_points < 10:
        raise ReportError("qq_points must be at least 10")
    if top_k < 1:
        raise ReportError("top_k must be at least 1")
    if max_html_bytes < 1024:
        raise ReportError("max_html_bytes must be at least 1024")
    if hash_sources is None:
        raise ReportError(
            "Null source hash validation is required for K, fam, phenotype and PCA files"
        )
    missing_hash_sources = sorted(set(NULL_HASH_FIELDS) - set(hash_sources))
    if missing_hash_sources:
        raise ReportError(
            "Null source hash validation requires files for: "
            + ", ".join(missing_hash_sources)
        )

    before_inventory = discover_shards(before_results, "before", BASELINE_REQUIRED)
    after_inventory = discover_shards(after_results, "after", LMM_REQUIRED)
    before_summary_frame = read_summary(Path(before_summary), "before summary")
    after_summary_frame = (
        read_summary(Path(after_summary), "after summary") if after_summary else None
    )
    null_frame, null_n, warnings, null_hashes = read_null(Path(null_path))
    hash_validation = verify_null_hash_sources(null_hashes, hash_sources)

    before_methods = set(before_summary_frame["method"].unique().to_list())
    if before_methods != set(BASELINE_METHODS):
        raise ReportError(
            "before summary must contain burden, burden_zero_sensitivity, "
            "skat_strict and skat_with_fallback"
        )
    after_methods = (
        set(after_summary_frame["method"].unique().to_list())
        if after_summary_frame is not None else set()
    )
    after_has_zero = all(
        "burden_zero_p" in info["header"] for panel in PANELS for info in after_inventory[panel]
    )
    if "burden_zero_sensitivity" in after_methods and not after_has_zero:
        raise ReportError(
            "after summary requests burden_zero_sensitivity but LMM shards lack burden_zero_p"
        )

    before_arrays = {method: defaultdict(list) for method in before_methods}
    after_arrays = {method: defaultdict(list) for method in after_methods}
    expected_before = defaultdict(int)
    expected_after = defaultdict(int)
    paired_arrays = {variant: defaultdict(list) for variant in VARIANTS}
    paired_counts = {variant: initialize_family_store(dict) for variant in VARIANTS}
    status_before = initialize_family_store(dict)
    status_after = initialize_family_store(dict)
    method_before = initialize_family_store(dict)
    method_after = initialize_family_store(dict)
    lead_pool = {variant: defaultdict(list) for variant in VARIANTS}
    total_before_rows = 0
    total_after_rows = 0
    paired_baseline_p_checks = 0

    def add_counts(store: dict, frame: pl.DataFrame, column: str) -> None:
        grouped = frame.group_by(["trait", "mask", column]).len()
        for row in grouped.iter_rows(named=True):
            key = (row["trait"], row["mask"])
            value = row[column]
            if value is None:
                value = "NA"
            store[key][value] = store[key].get(value, 0) + int(row["len"])

    for panel in PANELS:
        base, base_has_conv = read_panel(
            before_inventory[panel], panel, "before", BASELINE_REQUIRED, []
        )
        after, after_has_conv = read_panel(
            after_inventory[panel], panel, "after", LMM_REQUIRED,
            ["skat_converged", "burden_zero_p", "burden_zero_beta"],
        )
        if not base_has_conv:
            raise ReportError("before shards require skat_converged")
        base = prepare_frame(base, "before", panel, base_has_conv)
        after = prepare_frame(after, "after", panel, after_has_conv)
        total_before_rows += base.height
        total_after_rows += after.height

        for trait in TRAITS:
            expected_n = null_n[trait]
            for frame, side in ((base, "before"), (after, "after")):
                values = (
                    frame.filter(pl.col("trait") == trait)
                    .select(
                        pl.col("n_samples").min().alias("min"),
                        pl.col("n_samples").max().alias("max"),
                    )
                    .to_dicts()[0]
                )
                if values["min"] is not None and (
                    values["min"] != expected_n or values["max"] != expected_n
                ):
                    raise ReportError(
                        f"Null metadata n_samples mismatch for {trait} ({side}, panel {panel}): "
                        f"expected {expected_n}, observed {values['min']}..{values['max']}"
                    )

        for row in base.group_by(["trait", "mask"]).len().iter_rows(named=True):
            expected_before[(row["trait"], row["mask"])] += int(row["len"])
        for row in after.group_by(["trait", "mask"]).len().iter_rows(named=True):
            expected_after[(row["trait"], row["mask"])] += int(row["len"])
        for method in before_methods:
            add_grouped_arrays(before_arrays[method], collect_summary_arrays(base, method))
        for method in after_methods:
            add_grouped_arrays(after_arrays[method], collect_summary_arrays(after, method))
        add_counts(status_before, base, "status")
        add_counts(status_after, after, "status")
        add_counts(method_before, base, "skat_method")
        add_counts(method_after, after, "skat_method")

        nonkeys_before = [c for c in base.columns if c not in set(KEY_COLS)]
        nonkeys_after = [c for c in after.columns if c not in set(KEY_COLS)]
        base_join = base.rename({c: f"{c}_before" for c in nonkeys_before})
        after_join = after.rename({c: f"{c}_after" for c in nonkeys_after})
        joined = base_join.join(after_join, on=KEY_COLS, how="inner")
        if joined.height != base.height or joined.height != after.height:
            missing = (
                base.select(KEY_COLS).join(after.select(KEY_COLS), on=KEY_COLS, how="anti")
                .head(5).to_dicts()
            )
            extra = (
                after.select(KEY_COLS).join(base.select(KEY_COLS), on=KEY_COLS, how="anti")
                .head(5).to_dicts()
            )
            raise ReportError(
                f"Panel {panel}: key inventory mismatch; baseline={base.height}, "
                f"LMM={after.height}, paired={joined.height}; baseline-only={missing}, LMM-only={extra}"
            )
        for column in EQUAL_COLS:
            mismatch = joined.filter(
                ~pl.col(f"{column}_before").eq_missing(pl.col(f"{column}_after"))
            )
            if mismatch.height:
                examples = mismatch.select(
                    KEY_COLS + [f"{column}_before", f"{column}_after"]
                ).head(5).to_dicts()
                raise ReportError(
                    f"Panel {panel}: {column} differs between baseline and LMM for "
                    f"{mismatch.height} keys: {examples}"
                )
        del base_join, after_join

        for variant in VARIANTS:
            p_col = "burden_p" if variant == "burden" else "skat_p"

            def side_condition(side: str) -> pl.Expr:
                p = finite_expr(f"{p_col}_{side}")
                if variant == "burden":
                    return p
                if variant == "skat_strict":
                    return p & (pl.col(f"status_{side}") == "ok") & pl.col(f"conv_{side}")
                return p & pl.col(f"status_{side}").is_in(["ok", "skat_liu_fallback"])

            before_condition = side_condition("before")
            after_condition = side_condition("after")
            paired = before_condition & after_condition
            with_flags = joined.with_columns([
                before_condition.alias("_before_ok"),
                after_condition.alias("_after_ok"),
                paired.alias("_paired"),
            ])
            grouped = with_flags.group_by(["trait", "mask"]).agg([
                pl.col("_before_ok").cast(pl.Int32).sum().alias("n_before"),
                pl.col("_after_ok").cast(pl.Int32).sum().alias("n_after"),
                pl.col("_paired").cast(pl.Int32).sum().alias("n_paired"),
            ])
            for row in grouped.iter_rows(named=True):
                key = (row["trait"], row["mask"])
                current = paired_counts[variant][key]
                paired_counts[variant][key] = {
                    "n_before": current.get("n_before", 0) + int(row["n_before"]),
                    "n_after": current.get("n_after", 0) + int(row["n_after"]),
                    "n_paired": current.get("n_paired", 0) + int(row["n_paired"]),
                }

            paired_frame = with_flags.filter(pl.col("_paired"))
            paired_baseline_p_checks += verify_paired_baseline_p_identity(
                base, paired_frame, p_col, f"{panel}/{variant}"
            )
            if paired_frame.height:
                arrays = (
                    paired_frame.select([
                        "trait", "mask",
                        pl.col(f"{p_col}_before").alias("p_b"),
                        pl.col(f"{p_col}_after").alias("p_a"),
                    ])
                    .group_by(["trait", "mask"])
                    .agg([
                        pl.col("p_b").implode().alias("p_b"),
                        pl.col("p_a").implode().alias("p_a"),
                    ])
                )
                for row in arrays.iter_rows(named=True):
                    key = (row["trait"], row["mask"])
                    paired_arrays[variant][key].append((
                        np.asarray(row["p_b"], dtype=float),
                        np.asarray(row["p_a"], dtype=float),
                    ))

            lead_keep = max(25, top_k)
            leads = (
                paired_frame.select([
                    "trait", "mask", "gene",
                    pl.col("chrom_before").alias("chrom"),
                    pl.col("position_before").alias("position"),
                    pl.col(f"{p_col}_before").alias("p_before"),
                    pl.col(f"{p_col}_after").alias("p_after"),
                    pl.col("n_variants_input_before").alias("n_variants_input"),
                    pl.col("n_variants_tested_before").alias("n_variants_tested"),
                    pl.col("n_carriers_before").alias("n_carriers"),
                    pl.col("burden_beta_before").alias("burden_beta_before"),
                    pl.col("burden_beta_after").alias("burden_beta_after"),
                    pl.col("skat_method_before").alias("skat_method_before"),
                    pl.col("skat_method_after").alias("skat_method_after"),
                    pl.col("status_before").alias("status_before"),
                    pl.col("status_after").alias("status_after"),
                ])
                .with_columns([
                    pl.min_horizontal(pl.col("p_before"), pl.col("p_after")).alias("best_p"),
                    (
                        pl.col("p_before").clip(lower_bound=P_FLOOR).log10()
                        - pl.col("p_after").clip(lower_bound=P_FLOOR).log10()
                    ).alias("delta"),
                ])
                .with_columns([
                    pl.col("best_p").rank("ordinal").over(["trait", "mask"]).alias("_rank_p"),
                    pl.col("delta").abs().rank("ordinal").over(["trait", "mask"]).alias("_rank_d"),
                ])
                .filter((pl.col("_rank_p") <= lead_keep) | (pl.col("_rank_d") <= top_k))
            )
            for row in leads.drop(["_rank_p", "_rank_d"]).iter_rows(named=True):
                lead_pool[variant][(row["trait"], row["mask"])].append(lead_row_to_json(row))
            del with_flags, paired_frame, leads
        del base, after

    compare_summary(before_summary_frame, "before summary", before_arrays, expected_before)
    if after_summary_frame is not None:
        compare_summary(after_summary_frame, "after summary", after_arrays, expected_after)

    families: list[dict] = []
    qq_data: dict[str, dict] = {}
    leads_data: dict[str, list[dict]] = {}
    for trait in TRAITS:
        for mask in MASKS:
            key = (trait, mask)
            variant_stats = {}
            for variant in VARIANTS:
                pieces = paired_arrays[variant].get(key, [])
                if pieces:
                    p_before = np.concatenate([piece[0] for piece in pieces])
                    p_after = np.concatenate([piece[1] for piece in pieces])
                else:
                    p_before = np.asarray([], dtype=float)
                    p_after = np.asarray([], dtype=float)
                variant_stats[variant] = make_stats(
                    p_before, p_after, paired_counts[variant][key]
                )
                qq_data[f"{trait}|{mask}|{variant}"] = qq_payload(
                    p_before, p_after, qq_points
                )
                rows = lead_pool[variant].get(key, [])
                top_p = sorted(
                    rows, key=lambda item: (item["best_p"], item["p_after"], item["p_before"])
                )[:top_k]
                top_d = sorted(
                    rows, key=lambda item: (-abs(item["delta"]), item["best_p"])
                )[:top_k]
                combined: list[dict] = []
                seen: set[tuple] = set()
                for item in top_p + top_d:
                    identity = (item["gene"], item["chrom"], item["position"])
                    if identity in seen:
                        continue
                    seen.add(identity)
                    combined.append(item)
                combined.sort(key=lambda item: (item["best_p"], item["p_after"], item["p_before"]))
                leads_data[f"{trait}|{mask}|{variant}"] = combined
            n_expected = int(expected_before.get(key, 0))
            n_samples = int(null_n[trait])
            families.append({
                "trait": trait,
                "mask": mask,
                "method": "burden",
                "n_expected": n_expected,
                "n_samples": n_samples,
                "stats": variant_stats["burden"],
                "status_before": status_before[key],
                "status_after": status_after[key],
                "skat_method_before": method_before[key],
                "skat_method_after": method_after[key],
            })
            families.append({
                "trait": trait,
                "mask": mask,
                "method": "skat",
                "n_expected": n_expected,
                "n_samples": n_samples,
                "stats": variant_stats["skat_fallback"],
                "strict": variant_stats["skat_strict"],
                "fallback": variant_stats["skat_fallback"],
                "status_before": status_before[key],
                "status_after": status_after[key],
                "skat_method_before": method_before[key],
                "skat_method_after": method_after[key],
            })

    global_pool: list[dict] = []
    for variant in VARIANTS:
        method = "burden" if variant == "burden" else "skat"
        for (trait, mask), rows in lead_pool[variant].items():
            for row in rows:
                item = dict(row)
                item["method"] = method
                item["variant"] = variant
                global_pool.append(item)
    global_pool.sort(key=lambda item: (item["best_p"], item["p_after"], item["p_before"]))
    global_leads: list[dict] = []
    seen_global: set[tuple] = set()
    for item in global_pool:
        identity = (item["trait"], item["mask"], item["variant"], item["gene"])
        if identity in seen_global:
            continue
        seen_global.add(identity)
        global_leads.append(item)
        if len(global_leads) >= 20:
            break

    null_rows = null_display_rows(null_frame)
    null_by_trait = {row["trait"]: row for row in null_rows}
    summary_rows = summary_tsv_rows(
        families, null_by_trait, status_before, status_after
    )
    paired_vs_full = {
        "paired_tests_total": int(sum(f["stats"]["n_paired"] for f in families)),
        "full_before_tests_total": int(sum(f["stats"]["n_before"] for f in families)),
        "full_after_tests_total": int(sum(f["stats"]["n_after"] for f in families)),
        "before_only_total": int(sum(f["stats"]["n_before_only"] for f in families)),
        "after_only_total": int(sum(f["stats"]["n_after_only"] for f in families)),
        "definition": (
            "Full-side eligible finite tests versus the identical paired intersection; "
            "counts are summed across the 84 reported families."
        ),
    }
    validation = {
        "baseline_summary": {
            "status": "matched",
            "families": int(before_summary_frame.height),
            "file": Path(before_summary).name,
            "sha256": sha256_file(Path(before_summary)),
            "role": "derived from baseline shards; full-baseline summary recomputed and matched",
        },
        "after_summary": (
            {"status": "matched", "families": int(after_summary_frame.height),
             "file": Path(after_summary).name,
             "sha256": sha256_file(Path(after_summary))}
            if after_summary_frame is not None else {"status": "not_provided"}
        ),
        "baseline_shard_files": sum(len(before_inventory[panel]) for panel in PANELS),
        "lmm_shard_files": sum(len(after_inventory[panel]) for panel in PANELS),
        "baseline_rows": int(total_before_rows),
        "lmm_rows": int(total_after_rows),
        "held_families": len(families),
        "null_traits": int(null_frame.height),
        "null_hashes": null_hashes,
        "null_hash_validation": hash_validation,
        "paired_baseline_p_identity": {
            "status": "verified",
            "rows_checked": int(paired_baseline_p_checks),
            "against": "unjoined baseline shards",
        },
        "paired_vs_full": paired_vs_full,
        "warnings": warnings,
    }
    data = {
        "title": title,
        "traits": list(TRAITS),
        "masks": list(MASKS),
        "families": families,
        "qq": qq_data,
        "leads": leads_data,
        "global_leads": global_leads,
        "nulls": null_rows,
        "summary": {"header": SUMMARY_HEADER, "rows": summary_rows},
        "validation": validation,
        "disclaimer": (
            "The run-54 baseline summary is pinned as a derivative of the run-52 baseline shards: "
            "all family-method statistics are recomputed from those shards and must match before "
            "report generation. That summary describes full-baseline finite tests; this report's "
            "comparisons use identical paired finite sets, and full baseline, full LMM, paired, "
            "baseline-only and LMM-only counts are reported for every family. Lambda is a diagnostic "
            "p-to-chi-square median summary, not a formal calibration test, and is never used to "
            "inflate or deflate p-values. All p-values shown are uncorrected; Bonferroni thresholds "
            "are 0.05 divided by the paired test count for each family. Null metadata values "
            "n_samples, h2, n_pcs=10, va, ve, converged and boundary are validated, and the "
            "single-valued K, fam, phenotype and PCA SHA-256 fields are validated against their "
            "source files. Families share traits, masks and tests, so counts are not independent "
            "discoveries."
        ),
    }

    html = HTML_TEMPLATE.replace(HTML_PLACEHOLDER, json.dumps(
        data, ensure_ascii=True, separators=(",", ":")
    ).replace("</", "<\\/"))
    html_bytes = len(html.encode("utf-8"))
    if html_bytes > max_html_bytes:
        raise ReportError(
            f"HTML report exceeds the bounded size limit: {html_bytes} > {max_html_bytes} bytes"
        )
    output_html_path.parent.mkdir(parents=True, exist_ok=True)
    output_summary_path.parent.mkdir(parents=True, exist_ok=True)
    with output_summary_path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SUMMARY_HEADER)
        writer.writerows(summary_rows)
    with output_html_path.open("x", encoding="utf-8", newline="") as handle:
        handle.write(html)
    log = {
        "output_html": str(output_html_path.resolve()),
        "output_summary": str(output_summary_path.resolve()),
        "html_bytes": int(html_bytes),
        "max_html_bytes": int(max_html_bytes),
        "summary_bytes": output_summary_path.stat().st_size,
        "families": len(families),
        "baseline_rows": int(total_before_rows),
        "lmm_rows": int(total_after_rows),
        "baseline_summary_matched": True,
        "after_summary": validation["after_summary"]["status"],
        "null_traits": int(null_frame.height),
        "null_hashes": null_hashes,
        "null_hash_validation": hash_validation,
        "paired_baseline_p_rows_checked": int(paired_baseline_p_checks),
        "paired_vs_full": paired_vs_full,
        "warnings": warnings,
    }
    return {"log": log, "data": data}


HTML_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>v1_1_exon WAP gene tests · kinship LMM diagnostic comparison</title>
<style>
:root{--ink:#17282b;--muted:#607276;--line:#dbe5e2;--bg:#f2f6f4;--card:#fff;--accent:#0b6b62;--accent2:#a24b28;--soft:#e7f3ef;--warn:#8a3b16}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
main{max-width:1380px;margin:0 auto;padding:24px 22px 48px}
header.top{background:linear-gradient(130deg,#123f3c,#0b6b62 65%,#24837a);color:#fff;border-radius:14px;padding:24px 26px;display:flex;gap:20px;justify-content:space-between;flex-wrap:wrap;align-items:flex-end}
.eyebrow{margin:0 0 6px;font-size:11px;letter-spacing:.16em;text-transform:uppercase;opacity:.8}
h1{margin:0 0 8px;font-size:clamp(22px,3vw,32px);font-weight:600;letter-spacing:-.01em}
.lede{margin:0;max-width:760px;color:#d8efea}
.badges{display:flex;gap:8px;flex-wrap:wrap}
.badge{background:rgba(255,255,255,.14);border:1px solid rgba(255,255,255,.28);border-radius:999px;padding:5px 10px;font-size:12px;white-space:nowrap}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:10px;margin:14px 0}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.card span{display:block;color:var(--muted);font-size:11px;letter-spacing:.04em;text-transform:uppercase}
.card b{display:block;font-size:22px;font-weight:600;margin-top:3px;font-variant-numeric:tabular-nums}
.controls{display:flex;flex-wrap:wrap;gap:10px;align-items:center;background:var(--card);border:1px solid var(--line);border-radius:10px;padding:11px 14px;margin-bottom:14px}
.controls label{display:flex;align-items:center;gap:6px;color:var(--muted);font-size:12px}
select,input{font:inherit;color:var(--ink);border:1px solid #c8d6d2;border-radius:6px;padding:5px 8px;background:#fff;max-width:100%}
button{font:inherit;border:1px solid #c8d6d2;border-radius:6px;padding:6px 11px;background:#fff;color:var(--ink);cursor:pointer}
button:hover{background:var(--soft);border-color:#8bb8ae}
.grid{display:grid;grid-template-columns:minmax(0,1.35fr) minmax(320px,.8fr);gap:14px;margin:14px 0}
.panel{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:15px 16px;min-width:0}
.panel h2{margin:0 0 10px;font-size:16px}
.panel h3{margin:14px 0 8px;font-size:14px}
.panelHead{display:flex;align-items:baseline;justify-content:space-between;gap:12px}
.panelHead span{color:var(--muted);font-size:12px}
.tableWrap{overflow:auto;max-height:520px;border:1px solid #e8efec;border-radius:8px}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:12.5px}
th,td{padding:7px 9px;border-bottom:1px solid #edf2f0;text-align:right;white-space:nowrap}
th{position:sticky;top:0;background:#f7faf9;color:#496063;font-weight:600;z-index:1;cursor:pointer;user-select:none}
th:first-child,td:first-child{text-align:left}
th.left,td.left{text-align:left}
tbody tr{cursor:pointer}
tbody tr:hover{background:#f1f8f5}
tbody tr.selected{background:#e0f1eb}
tbody tr:last-child td{border-bottom:0}
small,.note{color:var(--muted)}
.note{margin:8px 0 0;font-size:12px}
.empty{padding:16px;color:var(--muted);font-size:12px}
.ref{stroke:#b86b3f;stroke-width:1;stroke-dasharray:3 3}
.identity{stroke:#7b8b90;stroke-width:1;stroke-dasharray:4 4}
#qqChart svg,#lambdaChart svg{width:100%;height:auto;display:block}
.legend{display:flex;gap:14px;flex-wrap:wrap;font-size:11px;color:var(--muted);margin-top:4px}
.swatch{display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:5px;vertical-align:middle}
.detailStats{display:flex;gap:18px;flex-wrap:wrap;margin:2px 0 8px;color:var(--muted);font-size:12px}
.detailStats b{color:var(--ink);font-weight:600}
.two{display:grid;grid-template-columns:1fr 1fr;gap:14px}
.metaBox{border:1px solid #e8efec;border-radius:8px;padding:10px 12px;background:#fbfdfc;font-size:12px}
.metaBox dl{margin:0;display:grid;grid-template-columns:auto 1fr;gap:4px 10px}
.metaBox dt{color:var(--muted)}
.metaBox dd{margin:0;overflow-wrap:anywhere}
.downloads{display:flex;gap:8px;flex-wrap:wrap}
footer{margin-top:16px;color:var(--muted);font-size:12px;line-height:1.55}
footer strong{color:var(--ink)}
.warn{color:var(--warn)}
@media(max-width:940px){.grid,.two{grid-template-columns:1fr}.tableWrap{max-height:420px}}
</style>
</head>
<body>
<main>
<header class="top">
 <div>
  <p class="eyebrow">v1_1_exon · WAP gene-based tests</p>
  <h1 id="title">Kinship LMM diagnostic comparison</h1>
  <p class="lede">Paired comparison of validated no-kinship results and the kinship-LMM analysis across 21 WAP traits, two coding masks, three subgenome panels and burden/SKAT gene tests, with a diagnostic λ summary and uncorrected p-values.</p>
 </div>
 <div class="badges" id="badges"></div>
</header>
<section class="cards" id="cards"></section>
<section class="controls" aria-label="Filters">
 <label>Trait <select id="traitFilter" aria-label="Trait filter"></select></label>
 <label>Mask <select id="maskFilter" aria-label="Mask filter"></select></label>
 <label>Method <select id="methodFilter" aria-label="Method filter"><option value="all">All methods</option><option value="burden">Burden</option><option value="skat">SKAT</option></select></label>
 <label>SKAT <select id="skatMode" aria-label="SKAT mode"><option value="fallback">Fallback-inclusive</option><option value="strict">Strict</option></select></label>
</section>
<div class="grid">
 <section class="panel">
  <div class="panelHead"><h2>Families (84)</h2><span id="familyCount"></span></div>
  <div class="tableWrap">
   <table id="familyTable">
    <thead><tr>
     <th class="left" data-sort="trait">Trait</th><th class="left" data-sort="mask">Mask</th><th class="left" data-sort="method">Method</th>
     <th data-sort="n_before">Full baseline n</th><th data-sort="n_after">Full LMM n</th><th data-sort="n_paired">Paired n</th><th data-sort="n_before_only">Baseline-only</th><th data-sort="n_after_only">LMM-only</th><th data-sort="threshold">Bonf threshold</th><th data-sort="lambda_before">λ (diag.) before</th><th data-sort="lambda_after">λ (diag.) after</th>
     <th data-sort="lambda_delta">Δ diagnostic λ</th><th data-sort="hits_before">Hits before</th><th data-sort="hits_after">Hits after</th>
     <th data-sort="hits_gained">Gained</th><th data-sort="hits_lost">Lost</th>
    </tr></thead>
    <tbody id="familyBody"></tbody>
   </table>
  </div>
  <p class="note">Full baseline n and Full LMM n count eligible finite tests before pairing; Paired n is the identical intersection used for diagnostic λ, QQ, hits and top genes; Baseline-only and LMM-only show the paired-versus-full difference. The run-54 summary is recomputed from the run-52 shards and matched against full-baseline statistics, so full counts can exceed paired counts. Hits use uncorrected p-values and the per-family Bonferroni threshold 0.05 / paired n; λ is never used to correct p-values. Click a header to sort; click a row to inspect it.</p>
 </section>
 <section class="panel">
  <div class="panelHead"><h2>Diagnostic λ vs 1</h2><span>before vs after; not a formal calibration test</span></div>
  <div id="lambdaChart"></div>
  <div class="legend"><span><i class="swatch" style="background:#0b6b62"></i>Burden</span><span><i class="swatch" style="background:#a24b28"></i>SKAT</span><span>Reference lines: x = 1, y = 1, y = x</span></div>
  <p class="note">Diagnostic only: λ is a p-to-chi-square median summary, not a formal calibration test, and is not used to inflate or deflate p-values.</p>
 </section>
</div>
<section class="panel">
 <div class="panelHead"><h2 id="detailTitle">Selected family</h2><span id="detailMode"></span></div>
 <div class="detailStats" id="detailStats"></div>
 <div class="two">
  <div><h3>Paired QQ</h3><div id="qqChart"></div><div class="legend"><span><i class="swatch" style="background:#7b8b90"></i>Before</span><span><i class="swatch" style="background:#0b6b62"></i>After (kinship LMM)</span><span>Dashed: expected = observed</span></div></div>
  <div><h3>Null model, variance components and method/fallback</h3><div id="nullBox"></div></div>
 </div>
 <div class="panelHead" style="margin-top:12px"><h3 style="margin:0">Top genes</h3>
  <div><input id="topSearch" type="search" placeholder="Filter gene" aria-label="Filter top genes"> <select id="topMode" aria-label="Top gene ranking"><option value="p">Top by p</option><option value="delta">Largest change</option></select></div>
 </div>
 <div class="tableWrap" style="max-height:360px">
  <table id="topTable">
   <thead><tr><th class="left">Gene</th><th class="left">Chr</th><th>Pos</th><th>p before (uncorrected)</th><th>p after (uncorrected)</th><th>Δ (−log10 p)</th><th>Variants</th><th>Carriers</th><th class="left">SKAT method (before → after)</th><th class="left">Status (before → after)</th></tr></thead>
   <tbody id="topBody"></tbody>
  </table>
 </div>
 <p class="note">p-values are uncorrected. The per-family Bonferroni threshold is 0.05 / paired tests and is shown above for the selected family; there is no λ-based inflation correction.</p>
</section>
<section class="panel" style="margin-top:14px">
 <div class="panelHead"><h2>Strongest leads</h2><span>Top paired signals across families</span></div>
 <div class="tableWrap" style="max-height:360px">
  <table id="globalTable">
   <thead><tr><th class="left">Method</th><th class="left">Trait</th><th class="left">Mask</th><th class="left">Gene</th><th class="left">Chr</th><th>Pos</th><th>p before (uncorrected)</th><th>p after (uncorrected)</th><th>Δ (−log10 p)</th><th class="left">SKAT method (before → after)</th></tr></thead>
   <tbody id="globalBody"></tbody>
  </table>
 </div>
 <p class="note">Strongest leads are ranked on uncorrected paired p-values; each row belongs to a family whose per-family Bonferroni threshold is shown when that family is selected.</p>
</section>
<section class="panel" style="margin-top:14px">
 <h2>Downloads</h2>
 <div class="downloads">
  <button id="dlFamilies" type="button">Family summary CSV (84 rows, strict + fallback)</button>
  <button id="dlTop" type="button">Selected family top genes CSV</button>
  <button id="dlQq" type="button">Selected family QQ CSV</button>
  <button id="dlNull" type="button">Null metadata CSV</button>
  <button id="dlJson" type="button">Report data JSON</button>
 </div>
 <p class="note">Downloads are generated in the browser from embedded data. No network requests, external fonts, images or sample identifiers are used.</p>
</section>
<footer id="validation"></footer>
</main>
<script id="report-data" type="application/json">__LMM_REPORT_DATA__</script>
<script>
"use strict";
const data = JSON.parse(document.getElementById("report-data").textContent);
const $ = id => document.getElementById(id);
const state = {trait:"all", mask:"all", method:"all", skat:"fallback", sortKey:"trait", sortDir:1, selected:null, topMode:"p", topSearch:""};
const esc = value => String(value ?? "").replace(/[&<>"']/g, char => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[char]));
const fmtInt = value => value === null || value === undefined || !Number.isFinite(Number(value)) ? "—" : Number(value).toLocaleString("en-US");
const fmtTwo = (value, digits) => value === null || value === undefined || !Number.isFinite(Number(value)) ? "—" : Number(value).toFixed(digits ?? 2);
const fmtP = value => value === null || value === undefined ? "—" : Number(value) === 0 ? "0" : (Number(value) < 1e-3 ? Number(value).toExponential(2) : Number(value).toFixed(4));
const fmtDelta = value => value === null || value === undefined || !Number.isFinite(Number(value)) ? "—" : (Number(value) >= 0 ? "+" : "") + Number(value).toFixed(2);
const methodLabel = method => method === "burden" ? "Burden" : "SKAT";
const statsFor = (family, skat) => family.method === "burden" ? family.stats : (skat === "strict" ? family.strict : family.fallback);
const familyKey = family => family.trait + "|" + family.mask + "|" + family.method;
function median(values) {
 if (!values.length) return null;
 const sorted = [...values].sort((a,b)=>a-b);
 const mid = Math.floor(sorted.length/2);
 return sorted.length % 2 ? sorted[mid] : (sorted[mid-1]+sorted[mid])/2;
}
function visibleFamilies() {
 return data.families.filter(family =>
  (state.trait === "all" || family.trait === state.trait) &&
  (state.mask === "all" || family.mask === state.mask) &&
  (state.method === "all" || family.method === state.method));
}
function sortedFamilies() {
 const rows = visibleFamilies().map(family => ({family, stats:statsFor(family, state.skat)}));
 const key = state.sortKey;
 const value = row => key === "trait" ? row.family.trait : key === "mask" ? row.family.mask : key === "method" ? row.family.method : row.stats[key];
 rows.sort((a,b)=>{
  let x = value(a), y = value(b);
  if (x === null || x === undefined) x = typeof y === "string" ? "\uffff" : Infinity;
  if (y === null || y === undefined) y = typeof x === "string" ? "\uffff" : Infinity;
  if (typeof x === "string" || typeof y === "string") return String(x).localeCompare(String(y)) * state.sortDir;
  return (x - y) * state.sortDir;
 });
 return rows;
}
function populateControls() {
 const traitSelect = $("traitFilter");
 if (traitSelect && traitSelect.options.length <= 1) {
  traitSelect.innerHTML = '<option value="all">All traits</option>' + data.traits.map(trait => '<option value="'+esc(trait)+'">'+esc(trait)+'</option>').join("");
 }
 const maskSelect = $("maskFilter");
 if (maskSelect && maskSelect.options.length <= 1) {
  maskSelect.innerHTML = '<option value="all">All masks</option>' + data.masks.map(mask => '<option value="'+esc(mask)+'">'+esc(mask)+'</option>').join("");
 }
}
function cardsHtml(rows) {
 const lambdasBefore = rows.map(row => row.stats.lambda_before).filter(Number.isFinite);
 const lambdasAfter = rows.map(row => row.stats.lambda_after).filter(Number.isFinite);
 const closer = rows.filter(row => row.stats.lambda_before !== null && row.stats.lambda_after !== null && Math.abs(row.stats.lambda_after - 1) < Math.abs(row.stats.lambda_before - 1)).length;
 const paired = rows.reduce((sum,row)=>sum+row.stats.n_paired,0);
 const fullBefore = rows.reduce((sum,row)=>sum+row.stats.n_before,0);
 const hitsBefore = rows.reduce((sum,row)=>sum+row.stats.hits_before,0);
 const hitsAfter = rows.reduce((sum,row)=>sum+row.stats.hits_after,0);
 const gained = rows.reduce((sum,row)=>sum+row.stats.hits_gained,0);
 const lost = rows.reduce((sum,row)=>sum+row.stats.hits_lost,0);
 const cards = [
  ["Families shown", fmtInt(rows.length)],
  ["Paired / full baseline tests", fmtInt(paired) + " / " + fmtInt(fullBefore)],
  ["Median diagnostic λ", fmtTwo(median(lambdasBefore),2) + " → " + fmtTwo(median(lambdasAfter),2)],
  ["Bonferroni hits (uncorrected p)", fmtInt(hitsBefore) + " → " + fmtInt(hitsAfter)],
  ["Families closer to diagnostic λ = 1", fmtInt(closer) + " / " + fmtInt(rows.length)],
  ["Hits gained / lost", "+" + fmtInt(gained) + " / −" + fmtInt(lost)]
 ];
 return cards.map(card => '<div class="card"><span>'+esc(card[0])+'</span><b>'+esc(card[1])+'</b></div>').join("");
}
function familyRowsHtml(rows) {
 if (!rows.length) return '<tr><td colspan="16" class="empty">No families match the current filters.</td></tr>';
 return rows.map(row => {
  const f = row.family, s = row.stats;
  const selected = state.selected === familyKey(f) ? " selected" : "";
  return '<tr class="familyRow'+selected+'" data-key="'+esc(familyKey(f))+'">' +
   '<td class="left">'+esc(f.trait)+'</td><td class="left">'+esc(f.mask)+'</td><td class="left">'+esc(methodLabel(f.method))+'</td>' +
   '<td>'+fmtInt(s.n_before)+'</td><td>'+fmtInt(s.n_after)+'</td><td>'+fmtInt(s.n_paired)+'</td><td>'+fmtInt(s.n_before_only)+'</td><td>'+fmtInt(s.n_after_only)+'</td>' +
   '<td>'+fmtP(s.threshold)+'</td><td>'+fmtTwo(s.lambda_before,2)+'</td><td>'+fmtTwo(s.lambda_after,2)+'</td><td>'+fmtDelta(s.lambda_delta)+'</td>' +
   '<td>'+fmtInt(s.hits_before)+'</td><td>'+fmtInt(s.hits_after)+'</td><td>'+fmtInt(s.hits_gained)+'</td><td>'+fmtInt(s.hits_lost)+'</td></tr>';
 }).join("");
}
function calibrationSvg(rows) {
 const points = rows.filter(row => Number.isFinite(row.stats.lambda_before) && Number.isFinite(row.stats.lambda_after));
 if (!points.length) return '<p class="empty">No diagnostic λ values for the current filters.</p>';
 const values = [1, ...points.map(row=>row.stats.lambda_before), ...points.map(row=>row.stats.lambda_after)];
 let lo = Math.min(...values), hi = Math.max(...values);
 if (hi - lo < 0.2) { lo -= 0.1; hi += 0.1; }
 lo = Math.max(0, lo - (hi-lo)*0.06); hi += (hi-lo)*0.06;
 const w = 470, h = 360, left = 54, right = 18, top = 16, bottom = 42;
 const X = value => left + (value - lo) / (hi - lo) * (w - left - right);
 const Y = value => h - bottom - (value - lo) / (hi - lo) * (h - top - bottom);
 const ticks = [0,0.25,0.5,0.75,1].map(t => lo + (hi-lo)*t);
 const grid = ticks.map(t => '<line x1="'+X(t).toFixed(1)+'" y1="'+Y(lo).toFixed(1)+'" x2="'+X(t).toFixed(1)+'" y2="'+Y(hi).toFixed(1)+'" stroke="#eef3f1"/><line x1="'+X(lo).toFixed(1)+'" y1="'+Y(t).toFixed(1)+'" x2="'+X(hi).toFixed(1)+'" y2="'+Y(t).toFixed(1)+'" stroke="#eef3f1"/>').join("");
 const line = (a,b,c,d,cls) => '<line x1="'+X(a).toFixed(1)+'" y1="'+Y(b).toFixed(1)+'" x2="'+X(c).toFixed(1)+'" y2="'+Y(d).toFixed(1)+'" class="'+cls+'"/>';
 const dots = points.map(row => {
  const f = row.family, s = row.stats;
  const selected = state.selected === familyKey(f);
  const color = f.method === "burden" ? "#0b6b62" : "#a24b28";
  const title = esc(f.trait + " / " + f.mask + " / " + methodLabel(f.method) + "  λ " + fmtTwo(s.lambda_before,2) + " → " + fmtTwo(s.lambda_after,2));
  return '<circle class="calPoint" data-key="'+esc(familyKey(f))+'" cx="'+X(s.lambda_before).toFixed(1)+'" cy="'+Y(s.lambda_after).toFixed(1)+'" r="'+(selected?5:3.2)+'" fill="'+color+'" fill-opacity="'+(selected?1:0.7)+'" stroke="'+(selected?"#17282b":"#fff")+'" stroke-width="'+(selected?1.6:1)+'"><title>'+title+'</title></circle>';
 }).join("");
 const labels = ticks.map(t => '<text x="'+X(t).toFixed(1)+'" y="'+(h-bottom+18)+'" text-anchor="middle" font-size="10" fill="#607276">'+fmtTwo(t,2)+'</text><text x="'+(left-8)+'" y="'+(Y(t)+3).toFixed(1)+'" text-anchor="end" font-size="10" fill="#607276">'+fmtTwo(t,2)+'</text>').join("");
 return '<svg viewBox="0 0 '+w+' '+h+'" role="img" aria-label="Diagnostic lambda before and after scatterplot">' +
  '<rect x="0" y="0" width="'+w+'" height="'+h+'" fill="#fff"/>' + grid +
  line(1,lo,1,hi,"ref") + line(lo,1,hi,1,"ref") + line(lo,lo,hi,hi,"identity") +
  labels + '<text x="'+((left+w-right)/2)+'" y="'+(h-8)+'" text-anchor="middle" font-size="11" fill="#496063">λ before (no kinship)</text>' +
  '<text x="14" y="'+((top+h-bottom)/2)+'" text-anchor="middle" font-size="11" fill="#496063" transform="rotate(-90 14 '+((top+h-bottom)/2)+')">λ after (kinship LMM)</text>' + dots + '</svg>';
}
function qqSvg(key) {
 const q = data.qq[key];
 if (!q || !q.n) return '<p class="empty">No paired finite tests for this family.</p>';
 const w = 470, h = 340, left = 50, right = 16, top = 14, bottom = 42;
 const all = q.x.concat(q.before, q.after).filter(Number.isFinite);
 const xmax = Math.max(...q.x, 1), ymax = Math.max(...q.before, ...q.after, xmax, 1) * 1.06;
 const X = value => left + value / xmax * (w - left - right);
 const Y = value => h - bottom - value / ymax * (h - top - bottom);
 const path = values => values.map((value, index) => (index ? "L" : "M") + X(q.x[index]).toFixed(1) + "," + Y(value).toFixed(1)).join(" ");
 const ticksX = [0,0.25,0.5,0.75,1].map(f => xmax*f);
 const ticksY = [0,0.25,0.5,0.75,1].map(f => ymax*f);
 const grid = ticksX.map(t => '<line x1="'+X(t).toFixed(1)+'" y1="'+Y(0).toFixed(1)+'" x2="'+X(t).toFixed(1)+'" y2="'+Y(ymax).toFixed(1)+'" stroke="#eef3f1"/>').join("") +
  ticksY.map(t => '<line x1="'+X(0).toFixed(1)+'" y1="'+Y(t).toFixed(1)+'" x2="'+X(xmax).toFixed(1)+'" y2="'+Y(t).toFixed(1)+'" stroke="#eef3f1"/>').join("");
 const labels = '<text x="'+((left+w-right)/2)+'" y="'+(h-8)+'" text-anchor="middle" font-size="11" fill="#496063">Expected −log10 p (paired set)</text>' +
  '<text x="14" y="'+((top+h-bottom)/2)+'" text-anchor="middle" font-size="11" fill="#496063" transform="rotate(-90 14 '+((top+h-bottom)/2)+')">Observed −log10 p</text>' +
  [0,0.5,1].map(f => '<text x="'+X(xmax*f).toFixed(1)+'" y="'+(h-bottom+16)+'" text-anchor="middle" font-size="10" fill="#607276">'+(xmax*f).toFixed(1)+'</text><text x="'+(left-7)+'" y="'+(Y(ymax*f)+3).toFixed(1)+'" text-anchor="end" font-size="10" fill="#607276">'+(ymax*f).toFixed(1)+'</text>').join("");
 return '<svg viewBox="0 0 '+w+' '+h+'" role="img" aria-label="Paired QQ plot">' +
  '<rect x="0" y="0" width="'+w+'" height="'+h+'" fill="#fff"/>' + grid +
  '<line x1="'+X(0).toFixed(1)+'" y1="'+Y(0).toFixed(1)+'" x2="'+X(xmax).toFixed(1)+'" y2="'+Y(Math.min(ymax, xmax)).toFixed(1)+'" stroke="#9aa9ac" stroke-dasharray="4 4"/>' +
  '<path d="'+path(q.before)+'" fill="none" stroke="#7b8b90" stroke-width="1.3"/>' +
  '<path d="'+path(q.after)+'" fill="none" stroke="#0b6b62" stroke-width="1.6"/>' + labels + '</svg>';
}
function selectedFamily() {
 const rows = sortedFamilies();
 if (!rows.length) return null;
 let row = rows.find(item => familyKey(item.family) === state.selected);
 if (!row) { state.selected = familyKey(rows[0].family); row = rows[0]; }
 return row;
}
function topTableHtml(row) {
 if (!row) return '<tr><td colspan="10" class="empty">No family selected.</td></tr>';
 const f = row.family;
 const variant = f.method === "burden" ? "burden" : (state.skat === "strict" ? "skat_strict" : "skat_fallback");
 let rows = (data.leads[f.trait + "|" + f.mask + "|" + variant] || []);
 const query = state.topSearch.trim().toLowerCase();
 if (query) rows = rows.filter(item => String(item.gene).toLowerCase().includes(query));
 rows = [...rows].sort((a,b) => state.topMode === "p" ? a.best_p - b.best_p : Math.abs(b.delta) - Math.abs(a.delta)).slice(0, 20);
 if (!rows.length) return '<tr><td colspan="10" class="empty">No top-gene rows for this selection.</td></tr>';
 return rows.map(item => {
  const methodText = f.method === "burden" ? "—" : esc((item.skat_method_before ?? "—") + " → " + (item.skat_method_after ?? "—"));
  return '<tr><td class="left">'+esc(item.gene)+'</td><td class="left">'+esc(item.chrom)+'</td><td>'+fmtInt(item.position)+'</td>' +
   '<td>'+fmtP(item.p_before)+'</td><td>'+fmtP(item.p_after)+'</td><td>'+fmtDelta(item.delta)+'</td>' +
   '<td>'+fmtInt(item.n_variants_tested)+'</td><td>'+fmtInt(item.n_carriers)+'</td>' +
   '<td class="left">'+methodText+'</td><td class="left">'+esc((item.status_before ?? "—") + " → " + (item.status_after ?? "—"))+'</td></tr>';
 }).join("");
}
function nullBoxHtml(row) {
 if (!row) return '<p class="empty">No family selected.</p>';
 const f = row.family;
 const nullRow = data.nulls.find(item => item.trait === f.trait) || {};
 const preferred = ["n_samples", "h2", "n_pcs", "va", "ve", "converged", "boundary"];
 const keys = Object.keys(nullRow).filter(key => key !== "trait");
 const ordered = preferred.filter(key => keys.includes(key)).concat(keys.filter(key => !preferred.includes(key)));
 const nullFields = ordered.map(key => '<dt>'+esc(key)+'</dt><dd>'+esc(nullRow[key] === null || nullRow[key] === undefined ? "—" : nullRow[key])+'</dd>').join("");
 const counts = keys => Object.keys(keys || {}).sort().map(key => esc(key)+": "+fmtInt(keys[key])).join(" · ") || "—";
 return '<div class="metaBox"><strong>One genomic kinship matrix and null model per trait</strong>' +
  '<p class="note" style="margin:4px 0 8px">Shared across panels and masks; joined by trait. Validated fields: n_samples (≤1,993), h2 in [0,1], n_pcs=10, va, ve, converged and boundary. K, fam, phenotype and PCA SHA-256 fields are single-valued and source-verified.</p>' +
  '<dl>'+nullFields+'</dl>' +
  '<h3 style="margin:10px 0 4px">Status counts (before)</h3><div>'+counts(f.status_before)+'</div>' +
  '<h3 style="margin:8px 0 4px">Status counts (after)</h3><div>'+counts(f.status_after)+'</div>' +
  '<h3 style="margin:8px 0 4px">SKAT method counts (before)</h3><div>'+counts(f.skat_method_before)+'</div>' +
  '<h3 style="margin:8px 0 4px">SKAT method counts (after)</h3><div>'+counts(f.skat_method_after)+'</div>' +
  '</div>';
}
function globalTableHtml() {
 const rows = data.global_leads.slice(0, 20);
 if (!rows.length) return '<tr><td colspan="10" class="empty">No strongest leads available.</td></tr>';
 return rows.map(item => {
  const methodText = item.method === "burden" ? "Burden" : (item.variant === "skat_strict" ? "SKAT strict" : "SKAT fallback");
  const skatText = item.method === "burden" ? "—" : esc((item.skat_method_before ?? "—") + " → " + (item.skat_method_after ?? "—"));
  return '<tr data-trait="'+esc(item.trait)+'" data-mask="'+esc(item.mask)+'" data-method="'+esc(item.method)+'" data-variant="'+esc(item.variant)+'">' +
   '<td class="left">'+methodText+'</td><td class="left">'+esc(item.trait)+'</td><td class="left">'+esc(item.mask)+'</td><td class="left">'+esc(item.gene)+'</td>' +
   '<td class="left">'+esc(item.chrom)+'</td><td>'+fmtInt(item.position)+'</td><td>'+fmtP(item.p_before)+'</td><td>'+fmtP(item.p_after)+'</td>' +
   '<td>'+fmtDelta(item.delta)+'</td><td class="left">'+skatText+'</td></tr>';
 }).join("");
}
function validationHtml() {
 const v = data.validation;
 const baseline = v.baseline_summary;
 const after = v.after_summary;
 const paired = v.paired_vs_full || {};
 const identity = v.paired_baseline_p_identity || {};
 const hash = v.null_hash_validation || {status:"not_provided"};
 const hashValues = v.null_hashes || {};
 const hashSummary = Object.keys(hashValues).map(key => esc(key) + '=' + esc(String(hashValues[key]).slice(0, 12)) + '…').join(' · ');
 const afterText = after.status === "matched" ? "matched (" + after.families + " families)" : "not provided";
 const warningText = (v.warnings && v.warnings.length) ? '<span class="warn">Warnings: '+esc(v.warnings.join("; "))+'</span><br>' : "";
 const hashText = hash.status === "matched" ? 'Null input hashes are single-valued and match K, fam, phenotype and PCA sources (' + hashSummary + ').' : 'Null hash source validation: ' + esc(hash.status || "not provided") + '.';
 return '<strong>Validation and provenance.</strong> Baseline summary '+esc(baseline.file||"summary")+' ('+esc(baseline.status)+', '+fmtInt(baseline.families)+' family-method rows) is pinned as a derivative of '+esc(v.baseline_shard_files)+' baseline shard files ('+fmtInt(v.baseline_rows)+' rows): all family-method statistics were recomputed and matched. Full-side counts: '+fmtInt(paired.full_before_tests_total)+' baseline and '+fmtInt(paired.full_after_tests_total)+' LMM eligible finite tests; paired intersection: '+fmtInt(paired.paired_tests_total)+', with '+fmtInt(paired.before_only_total)+' baseline-only and '+fmtInt(paired.after_only_total)+' LMM-only rows across 84 families. The paired baseline p subset was verified identical to the unjoined baseline ('+fmtInt(identity.rows_checked)+' paired rows checked). Kinship LMM: '+esc(v.lmm_shard_files)+' shard files, '+fmtInt(v.lmm_rows)+' rows; optional summary '+afterText+'. Null metadata: '+fmtInt(v.null_traits)+' traits; '+hashText+' One genomic kinship matrix and null model per trait. ' + warningText + '<br>' + esc(data.disclaimer) + '<br>Inputs contain aggregate gene-test rows only; no sample identifiers, external resources or network calls.';
}
function render() {
 populateControls();
 const rows = sortedFamilies();
 if (!state.selected || !rows.some(row => familyKey(row.family) === state.selected)) {
  state.selected = rows.length ? familyKey(rows[0].family) : null;
 }
 $("title").textContent = data.title;
 $("badges").innerHTML = '<span class="badge">21 traits × 2 masks</span><span class="badge">84 families</span><span class="badge">Paired finite sets</span><span class="badge">Uncorrected p</span><span class="badge">Diagnostic λ</span><span class="badge">Offline</span>';
 $("cards").innerHTML = cardsHtml(rows);
 $("familyCount").textContent = rows.length + " shown · " + data.families.length + " total · " + (state.skat === "strict" ? "SKAT strict" : "SKAT fallback-inclusive");
 $("familyBody").innerHTML = familyRowsHtml(rows);
 $("lambdaChart").innerHTML = calibrationSvg(rows);
 const row = selectedFamily();
 if (!row) {
  $("detailTitle").textContent = "Selected family";
  $("detailMode").textContent = "";
  $("detailStats").textContent = "";
  $("qqChart").innerHTML = '<p class="empty">No family selected.</p>';
  $("nullBox").innerHTML = '<p class="empty">No family selected.</p>';
  $("topBody").innerHTML = topTableHtml(null);
 } else {
  const f = row.family, s = row.stats;
  const variant = f.method === "burden" ? "burden" : (state.skat === "strict" ? "skat_strict" : "skat_fallback");
  $("detailTitle").textContent = f.trait + " · " + f.mask + " · " + methodLabel(f.method);
  $("detailMode").textContent = variant === "skat_strict" ? "SKAT strict" : (variant === "skat_fallback" ? "SKAT fallback-inclusive" : "Burden");
  $("detailStats").innerHTML =
   '<span>Paired tests <b>'+fmtInt(s.n_paired)+'</b></span>' +
   '<span>Full baseline / full LMM <b>'+fmtInt(s.n_before)+' / '+fmtInt(s.n_after)+'</b></span>' +
   '<span>Baseline-only / LMM-only <b>'+fmtInt(s.n_before_only)+' / '+fmtInt(s.n_after_only)+'</b></span>' +
   '<span>Diagnostic λ before → after <b>'+fmtTwo(s.lambda_before,3)+' → '+fmtTwo(s.lambda_after,3)+'</b></span>' +
   '<span>Δ diagnostic λ <b>'+fmtDelta(s.lambda_delta)+'</b></span>' +
   '<span>Bonferroni threshold (0.05 / paired n) <b>'+fmtP(s.threshold)+'</b></span>' +
   '<span>Hits before → after <b>'+fmtInt(s.hits_before)+' → '+fmtInt(s.hits_after)+'</b></span>' +
   '<span>Gained / lost <b>+'+fmtInt(s.hits_gained)+' / −'+fmtInt(s.hits_lost)+'</b></span>';
  $("qqChart").innerHTML = qqSvg(f.trait + "|" + f.mask + "|" + variant);
  $("nullBox").innerHTML = nullBoxHtml(row);
  $("topBody").innerHTML = topTableHtml(row);
 }
 $("globalBody").innerHTML = globalTableHtml();
 $("validation").innerHTML = validationHtml();
}
function toCsv(rows) {
 return rows.map(row => row.map(value => {
  const text = value === null || value === undefined ? "" : String(value);
  return /[",\n]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
 }).join(",")).join("\n") + "\n";
}
function buildFamilyCsv() { return toCsv([data.summary.header, ...data.summary.rows]); }
function buildTopCsv() {
 const row = selectedFamily();
 if (!row) return "gene,chrom,position,p_before,p_after,delta\n";
 const f = row.family;
 const variant = f.method === "burden" ? "burden" : (state.skat === "strict" ? "skat_strict" : "skat_fallback");
 const leads = data.leads[f.trait + "|" + f.mask + "|" + variant] || [];
 const header = ["gene","chrom","position","p_before","p_after","delta","n_variants_tested","n_carriers","skat_method_before","skat_method_after","status_before","status_after"];
 const rows = leads.map(item => [item.gene,item.chrom,item.position,item.p_before,item.p_after,item.delta,item.n_variants_tested,item.n_carriers,item.skat_method_before,item.skat_method_after,item.status_before,item.status_after]);
 return toCsv([header, ...rows]);
}
function buildQqCsv() {
 const row = selectedFamily();
 if (!row) return "expected_log10p,before_log10p,after_log10p\n";
 const f = row.family;
 const variant = f.method === "burden" ? "burden" : (state.skat === "strict" ? "skat_strict" : "skat_fallback");
 const q = data.qq[f.trait + "|" + f.mask + "|" + variant];
 if (!q || !q.n) return "expected_log10p,before_log10p,after_log10p\n";
 return toCsv([["expected_log10p","before_log10p","after_log10p"], ...q.x.map((value,index)=>[value,q.before[index],q.after[index]])]);
}
function buildNullCsv() {
 if (!data.nulls.length) return "";
 const header = Object.keys(data.nulls[0]);
 return toCsv([header, ...data.nulls.map(row => header.map(key => row[key]))]);
}
function download(name, text) {
 const blob = new Blob([text], {type:"text/csv;charset=utf-8"});
 const url = URL.createObjectURL(blob);
 const anchor = document.createElement("a");
 anchor.href = url; anchor.download = name;
 document.body.appendChild(anchor); anchor.click(); anchor.remove();
 URL.revokeObjectURL(url);
}
function selectFamilyKey(key) {
 state.selected = key;
 render();
}
function bindEvents() {
 const onChange = (id, callback) => { const element = $(id); if (element) element.addEventListener("change", callback); };
 onChange("traitFilter", event => { state.trait = event.target.value; render(); });
 onChange("maskFilter", event => { state.mask = event.target.value; render(); });
 onChange("methodFilter", event => { state.method = event.target.value; render(); });
 onChange("skatMode", event => { state.skat = event.target.value; render(); });
 onChange("topMode", event => { state.topMode = event.target.value; render(); });
 const search = $("topSearch"); if (search) search.addEventListener("input", event => { state.topSearch = event.target.value; render(); });
 const table = $("familyTable");
 if (table) table.addEventListener("click", event => {
  const header = event.target.closest ? event.target.closest("th[data-sort]") : null;
  if (header) {
   const key = header.dataset.sort;
   if (state.sortKey === key) state.sortDir = -state.sortDir; else { state.sortKey = key; state.sortDir = 1; }
   render(); return;
  }
  const row = event.target.closest ? event.target.closest("tr[data-key]") : null;
  if (row) { state.selected = row.dataset.key; render(); }
 });
 const lambda = $("lambdaChart");
 if (lambda) lambda.addEventListener("click", event => {
  const circle = event.target.closest ? event.target.closest("circle[data-key]") : null;
  if (circle) { state.selected = circle.dataset.key; render(); }
 });
 const global = $("globalTable");
 if (global) global.addEventListener("click", event => {
  const row = event.target.closest ? event.target.closest("tr[data-trait]") : null;
  if (!row) return;
  state.trait = row.dataset.trait; state.mask = row.dataset.mask; state.method = row.dataset.method;
  state.skat = row.dataset.variant === "skat_strict" ? "strict" : "fallback";
  if ($("traitFilter")) $("traitFilter").value = state.trait;
  if ($("maskFilter")) $("maskFilter").value = state.mask;
  if ($("methodFilter")) $("methodFilter").value = state.method;
  if ($("skatMode")) $("skatMode").value = state.skat;
  state.selected = row.dataset.trait + "|" + row.dataset.mask + "|" + row.dataset.method;
  render();
 });
 const wire = (id, builder, name) => { const element = $(id); if (element) element.addEventListener("click", () => download(name, builder())); };
 wire("dlFamilies", buildFamilyCsv, "abd.lmm.inflation.summary.csv");
 wire("dlTop", buildTopCsv, "abd.lmm.inflation.top_genes.csv");
 wire("dlQq", buildQqCsv, "abd.lmm.inflation.paired_qq.csv");
 wire("dlNull", buildNullCsv, "abd.lmm.inflation.null.csv");
 wire("dlJson", () => JSON.stringify(data, null, 2), "abd.lmm.inflation.report.json");
}
window.__LMM_REPORT__ = {data, state, render, visibleFamilies, sortedFamilies, selectedFamily, selectFamilyKey, buildFamilyCsv, buildTopCsv, buildQqCsv, buildNullCsv, qqSvg, calibrationSvg, topTableHtml};
populateControls();
bindEvents();
render();
</script>
</body>
</html>
"""


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before-results", nargs="+", required=True)
    parser.add_argument("--after-results", nargs="+", required=True)
    parser.add_argument("--before-summary", required=True)
    parser.add_argument("--after-summary")
    parser.add_argument("--null", required=True)
    parser.add_argument("--hash-k-file", required=True)
    parser.add_argument("--hash-fam-file", required=True)
    parser.add_argument("--hash-phenotype-file", required=True)
    parser.add_argument("--hash-pca-file", required=True)
    parser.add_argument("--output-html", required=True)
    parser.add_argument("--output-summary", required=True)
    parser.add_argument("--title", default="v1_1_exon WAP gene tests: no-kinship vs kinship LMM")
    parser.add_argument("--qq-points", type=int, default=120)
    parser.add_argument("--top-k", type=int, default=10)
    parser.add_argument("--max-html-bytes", type=int, default=MAX_HTML_BYTES)
    args = parser.parse_args(argv)
    try:
        result = generate_report(
            before_results=args.before_results,
            after_results=args.after_results,
            before_summary=args.before_summary,
            null_path=args.null,
            output_html=args.output_html,
            output_summary=args.output_summary,
            after_summary=args.after_summary,
            hash_sources={
                "k_sha256": args.hash_k_file,
                "fam_sha256": args.hash_fam_file,
                "phenotype_sha256": args.hash_phenotype_file,
                "pca_sha256": args.hash_pca_file,
            },
            title=args.title,
            qq_points=args.qq_points,
            top_k=args.top_k,
            max_html_bytes=args.max_html_bytes,
        )
    except (ReportError, FileExistsError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result.get("log", {}), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
