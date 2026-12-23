#!/usr/bin/env python3
"""Build compact embedded payloads for the WAP Association Atlas.

The builder joins the published 52run baseline shards and 59run kinship-LMM
shards on the exact shared test keys, applies the same paired finite-test
conditions as the 60run inflation report, and pins each family to the 60run
summary statistics.  Point payloads use a shared gene dictionary, uint32 gene
indices, per-mask gene-position tables, and uint16 -log10(p) values (scale 500)
with an explicit float64 overflow table.  Metadata, the two location tables and
each family series are gzip compressed independently; the browser runtime
decodes metadata on load, a location table only when a family of that mask is
requested, and a family only when its points are requested.

Every paired point and family lead is checked against the true linear reference
chromosome length.  Anchors outside their gene's canonical GFF span are
retained and counted in metadata QC rather than moved or discarded, because
legitimate splice-boundary tests can sit outside the gene feature.

Public API:
    build_atlas_data(...) -> (metadata, chunks, loci)
    encode_atlas_payload(metadata, chunks, loci) -> embedded payload dict
    render_inline_js(payload, runtime_js) -> classic script source
    write_inline_js(...) -> bytes written (refuses to overwrite)
"""

from __future__ import annotations

import argparse
import base64
import csv
import glob
import gzip
import json
import math
import re
import struct
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats as scipy_stats

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_PYTHON = REPO_ROOT / "src/python"
if str(SRC_PYTHON) not in sys.path:
    sys.path.insert(0, str(SRC_PYTHON))
from infra.wheat.ref_v1 import (  # noqa: E402
    get_ref_chromosome_length,
    plink_segment_to_ref_position,
)

PANELS = ("A", "B", "D")
CHROMS = tuple(f"chr{i}{sub}" for i in range(1, 8) for sub in PANELS)
MASK_ALIASES = {
    "plof_rare_wap": "plof",
    "protein_altering_rare_both": "protein",
}
MASK_ORDER = ("plof", "protein")
METHOD_ORDER = ("burden", "skat")
METHOD_ALIASES = ("burden", "skat")
KEY_COLUMNS = ("panel", "gene", "mask", "trait")
EQUAL_COLUMNS = (
    "chrom", "position", "n_samples", "n_variants_input", "n_variants_tested",
    "n_missing", "n_carriers",
)
SHARD_COUNT_PER_PANEL = 24
ALLOWED_STATUS = {
    "ok", "skat_liu_fallback", "skat_warning", "skat_invalid", "skat_nonconverged",
    "test_error", "null_invalid", "no_polymorphic_variants", "burden_singular",
}
SKAT_PAIRED_STATUS = {"ok", "skat_liu_fallback"}
P_FLOOR = 2.2250738585072014e-308
CHI2_MEDIAN = float(scipy_stats.chi2.isf(0.5, 1))
VALUE_SCALE = 500
MAX_QUANTIZED = 65534
OVERFLOW_SENTINEL = 65535
BINARY_PREFIX = "<I"
HEADER_ALIGNMENT = 8
FORMAT_NAME = "wap-atlas-data/2"
QC_EXAMPLE_LIMIT = 20

SHARD_PATTERN = {
    "before": re.compile(r"^([ABD])\.shard(\d+)\.results\.tsv$"),
    "after": re.compile(r"^([ABD])\.shard(\d+)\.lmm\.results\.tsv$"),
}

READ_COLUMNS = (
    "gene", "chrom", "position", "mask", "trait", "n_samples",
    "n_variants_input", "n_variants_tested", "n_missing", "n_carriers",
    "burden_p", "skat_p", "status",
)
SCHEMA_OVERRIDES = {
    "gene": pl.Utf8,
    "chrom": pl.Utf8,
    "position": pl.Int64,
    "mask": pl.Utf8,
    "trait": pl.Utf8,
    "n_samples": pl.Int64,
    "n_variants_input": pl.Int64,
    "n_variants_tested": pl.Int64,
    "n_missing": pl.Int64,
    "n_carriers": pl.Int64,
    "burden_p": pl.Float64,
    "skat_p": pl.Float64,
    "status": pl.Utf8,
}
SUMMARY_REQUIRED = (
    "trait", "mask", "method", "n_samples", "n_paired",
    "lambda_before", "lambda_after", "hits_before", "hits_after", "threshold",
)


class WapAtlasDataError(RuntimeError):
    """Raised for invalid inputs or inconsistent atlas source data."""


def finite_expr(column: str) -> pl.Expr:
    """Match the 60run report finite-p definition for a p-value column."""
    return (
        pl.col(column).is_not_null()
        & pl.col(column).is_finite()
        & pl.col(column).ge(0)
        & pl.col(column).le(1)
    )


def genomic_lambda(p_values: np.ndarray) -> float | None:
    values = np.asarray(p_values, dtype=float)
    if values.size == 0:
        return None
    clipped = np.clip(values, P_FLOOR, 1.0)
    return float(np.median(scipy_stats.chi2.isf(clipped, 1)) / CHI2_MEDIAN)


def _parse_float(value: str, label: str) -> float | None:
    token = (value or "").strip()
    if not token or token.upper() == "NA":
        return None
    try:
        return float(token)
    except ValueError as exc:
        raise WapAtlasDataError(f"{label}: invalid number {value!r}") from exc


def _parse_int(value: str, label: str) -> int | None:
    number = _parse_float(value, label)
    if number is None:
        return None
    if not float(number).is_integer():
        raise WapAtlasDataError(f"{label}: expected integer, got {value!r}")
    return int(number)


def read_summary(path: Path, traits: Sequence[str] | None = None) -> tuple[tuple[str, ...], list[dict]]:
    """Read and validate the selected 60run inflation-summary families."""
    try:
        handle = path.open("r", encoding="utf-8", newline="")
    except OSError as exc:
        raise WapAtlasDataError(f"Cannot open 60run summary {path}: {exc}") from exc
    with handle:
        reader = csv.DictReader(handle, delimiter="\t", quotechar='"')
        fieldnames = list(reader.fieldnames or [])
        missing = [name for name in SUMMARY_REQUIRED if name not in fieldnames]
        if missing:
            raise WapAtlasDataError(
                f"60run summary {path} is missing columns: {', '.join(missing)}"
            )
        rows = list(reader)

    raw_traits: list[str] = []
    for row in rows:
        trait = (row.get("trait") or "").strip()
        if trait and trait not in raw_traits:
            raw_traits.append(trait)
    if traits is None:
        selected = tuple(raw_traits)
    else:
        selected = tuple(dict.fromkeys(str(trait).strip() for trait in traits if str(trait).strip()))
        if not selected:
            raise WapAtlasDataError("No traits selected")
        absent = [trait for trait in selected if trait not in raw_traits]
        if absent:
            raise WapAtlasDataError(f"Traits absent from 60run summary: {', '.join(absent)}")
    if not selected:
        raise WapAtlasDataError("60run summary has no trait rows")

    selected_set = set(selected)
    records: dict[tuple[str, str, str], dict] = {}
    for row in rows:
        trait = (row.get("trait") or "").strip()
        if trait not in selected_set:
            continue
        label = f"60run summary {trait}/{row.get('mask')}/{row.get('method')}"
        raw_mask = (row.get("mask") or "").strip()
        if raw_mask not in MASK_ALIASES:
            raise WapAtlasDataError(f"{label}: unsupported mask {raw_mask!r}")
        mask = MASK_ALIASES[raw_mask]
        method = (row.get("method") or "").strip()
        if method not in METHOD_ALIASES:
            raise WapAtlasDataError(f"{label}: unsupported method {method!r}")
        key = (trait, mask, method)
        if key in records:
            raise WapAtlasDataError(f"{label}: duplicate trait/mask/method summary row")
        n_samples = _parse_int(row.get("n_samples", ""), f"{label} n_samples")
        n_paired = _parse_int(row.get("n_paired", ""), f"{label} n_paired")
        if n_samples is None or n_paired is None:
            raise WapAtlasDataError(f"{label}: n_samples and n_paired must be present")
        records[key] = {
            "trait": trait,
            "mask": mask,
            "mask_raw": raw_mask,
            "method": method,
            "n": n_samples,
            "count": n_paired,
            "lambda_before": _parse_float(row.get("lambda_before", ""), f"{label} lambda_before"),
            "lambda_after": _parse_float(row.get("lambda_after", ""), f"{label} lambda_after"),
            "hits_before": _parse_int(row.get("hits_before", ""), f"{label} hits_before"),
            "hits_after": _parse_int(row.get("hits_after", ""), f"{label} hits_after"),
            "threshold": _parse_float(row.get("threshold", ""), f"{label} threshold"),
        }

    expected = {
        (trait, mask, method)
        for trait in selected
        for mask in MASK_ORDER
        for method in METHOD_ORDER
    }
    missing_keys = sorted(expected - records.keys())
    extra_keys = sorted(records.keys() - expected)
    if missing_keys:
        raise WapAtlasDataError(
            "60run summary lacks expected families: "
            + ", ".join("/".join(key) for key in missing_keys)
        )
    if extra_keys:
        raise WapAtlasDataError(
            "60run summary has unexpected families: "
            + ", ".join("/".join(key) for key in extra_keys)
        )

    trait_index = {trait: i for i, trait in enumerate(selected)}
    mask_index = {mask: i for i, mask in enumerate(MASK_ORDER)}
    method_index = {method: i for i, method in enumerate(METHOD_ORDER)}
    ordered = sorted(
        records.values(),
        key=lambda record: (
            trait_index[record["trait"]], mask_index[record["mask"]],
            method_index[record["method"]],
        ),
    )
    return selected, ordered


def load_gff_genes(path: Path) -> dict[str, tuple[str, int, int, str]]:
    """Return vmap4 linear-chromosome gene spans from the canonical Lulab GFF.

    The Lulab GFF first column uses the published split-contig IDs 0-42.
    Those are mapped to full linear reference chromosomes with ref_v1 so the
    gene spans share the same coordinate system as the 52/59 shard positions.
    """
    target = set(CHROMS)
    genes: dict[str, tuple[str, int, int, str]] = {}
    try:
        handle = path.open("r", encoding="utf-8")
    except OSError as exc:
        raise WapAtlasDataError(f"Cannot open GFF {path}: {exc}") from exc
    with handle:
        for line_number, line in enumerate(handle, 1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                raise WapAtlasDataError(f"{path}:{line_number}: malformed GFF row")
            if fields[2] != "gene":
                continue
            chromosome = fields[0].strip()
            try:
                if chromosome.isdigit():
                    segment = int(chromosome)
                    if segment == 0 or segment > 42:
                        continue
                    mapped_chrom, start = plink_segment_to_ref_position(segment, int(fields[3]))
                    end_chrom, end = plink_segment_to_ref_position(segment, int(fields[4]))
                    if end_chrom != mapped_chrom:
                        raise WapAtlasDataError(
                            f"{path}:{line_number}: segment {segment} maps to two chromosomes"
                        )
                    chrom = mapped_chrom if mapped_chrom.startswith("chr") else f"chr{mapped_chrom}"
                else:
                    chrom = chromosome if chromosome.startswith("chr") else f"chr{chromosome}"
                    start = int(fields[3])
                    end = int(fields[4])
            except (TypeError, ValueError) as exc:
                raise WapAtlasDataError(
                    f"{path}:{line_number}: invalid gene coordinates"
                ) from exc
            if chrom not in target:
                continue
            gene_id = None
            for attribute in fields[8].split(";"):
                attribute = attribute.strip()
                if attribute.startswith("ID="):
                    gene_id = attribute[3:]
                    break
            if not gene_id:
                raise WapAtlasDataError(f"{path}:{line_number}: gene row has no ID")
            strand = fields[6].strip()
            if strand not in {"+", "-"}:
                raise WapAtlasDataError(
                    f"{path}:{line_number}: invalid gene strand {strand!r}"
                )
            if start < 1 or end < start:
                raise WapAtlasDataError(
                    f"{path}:{line_number}: invalid gene span {start}-{end}"
                )
            length = get_ref_chromosome_length(chrom)
            if end > length:
                raise WapAtlasDataError(
                    f"{path}:{line_number}: gene {gene_id} ends past {chrom} length {length}"
                )
            value = (chrom, start, end, strand)
            previous = genes.get(gene_id)
            if previous is not None and previous != value:
                raise WapAtlasDataError(
                    f"{path}:{line_number}: conflicting duplicate gene ID {gene_id}"
                )
            genes[gene_id] = value
    return genes


def discover_shards(pattern: str, side: str) -> dict[str, list[Path]]:
    """Resolve one glob to exactly 24 shards per A/B/D panel."""
    if side not in SHARD_PATTERN:
        raise WapAtlasDataError(f"Unknown shard side: {side}")
    matches = sorted(glob.glob(pattern))
    if not matches:
        raise WapAtlasDataError(f"No {side} shards match {pattern}")
    regex = SHARD_PATTERN[side]
    found: dict[str, dict[int, Path]] = {panel: {} for panel in PANELS}
    for match in matches:
        path = Path(match)
        parsed = regex.match(path.name)
        if parsed is None:
            raise WapAtlasDataError(f"Unexpected {side} shard filename: {path}")
        panel, shard = parsed.group(1), int(parsed.group(2))
        if shard in found[panel]:
            raise WapAtlasDataError(f"Duplicate {side} shard {panel}/{shard}: {path}")
        found[panel][shard] = path
    for panel in PANELS:
        expected = set(range(SHARD_COUNT_PER_PANEL))
        actual = set(found[panel])
        if actual != expected:
            missing = sorted(expected - actual)
            extra = sorted(actual - expected)
            raise WapAtlasDataError(
                f"{side} panel {panel} shard inventory differs from 0..23; "
                f"missing={missing}, extra={extra}"
            )
    return {panel: [found[panel][i] for i in range(SHARD_COUNT_PER_PANEL)] for panel in PANELS}


def _shard_header(path: Path) -> list[str]:
    try:
        with path.open("r", encoding="utf-8") as handle:
            line = handle.readline().rstrip("\r\n")
    except OSError as exc:
        raise WapAtlasDataError(f"Cannot read shard {path}: {exc}") from exc
    header = next(csv.reader([line], delimiter="\t", quotechar='"'))
    if not header or any(not name.strip() for name in header):
        raise WapAtlasDataError(f"Empty or malformed shard header: {path}")
    if len(header) != len(set(header)):
        raise WapAtlasDataError(f"Duplicate shard columns in {path}: {header}")
    missing = [name for name in READ_COLUMNS if name not in header]
    if missing:
        raise WapAtlasDataError(
            f"Shard {path} lacks required columns: {', '.join(missing)}"
        )
    return header


def _read_panel(
    files: list[Path],
    panel: str,
    side: str,
    selected_traits: Sequence[str],
) -> pl.DataFrame:
    frames: list[pl.DataFrame] = []
    for path in files:
        _shard_header(path)
        frame = (
            pl.scan_csv(
                str(path),
                separator="\t",
                quote_char='"',
                null_values=["NA", ""],
                schema_overrides=SCHEMA_OVERRIDES,
            )
            .select(list(READ_COLUMNS))
            .filter(pl.col("trait").is_in(list(selected_traits)))
            .collect()
        )
        if frame.height == 0:
            raise WapAtlasDataError(f"{side}: empty shard for selected traits: {path}")
        frame = frame.with_columns(pl.lit(panel).alias("panel"))
        frames.append(frame)
    frame = pl.concat(frames, how="vertical")
    frame = frame.with_columns(
        [pl.col(column).str.strip_chars() for column in ("gene", "chrom", "mask", "trait", "status")]
    )
    for column in ("gene", "chrom", "mask", "trait", "status"):
        if frame.select(pl.col(column).is_null().any())[column][0]:
            raise WapAtlasDataError(f"{side}/{panel}: missing values in {column}")
    bad_traits = set(frame["trait"].unique().to_list()) - set(selected_traits)
    if bad_traits:
        raise WapAtlasDataError(f"{side}/{panel}: unexpected traits {sorted(bad_traits)}")
    present_traits = set(frame["trait"].unique().to_list())
    missing_traits = set(selected_traits) - present_traits
    if missing_traits:
        raise WapAtlasDataError(f"{side}/{panel}: missing traits {sorted(missing_traits)}")
    if set(frame["mask"].unique().to_list()) != set(MASK_ALIASES):
        raise WapAtlasDataError(
            f"{side}/{panel}: mask inventory is not the two expected masks"
        )
    if not set(frame["status"].unique().to_list()) <= ALLOWED_STATUS:
        raise WapAtlasDataError(
            f"{side}/{panel}: unknown status values "
            f"{sorted(set(frame['status'].unique().to_list()) - ALLOWED_STATUS)}"
        )
    bad_chrom = frame.filter(~pl.col("chrom").str.contains(r"^chr[1-7][ABD]$"))
    if bad_chrom.height:
        raise WapAtlasDataError(
            f"{side}/{panel}: invalid chromosome names "
            f"{bad_chrom.select('chrom').unique().head(5).to_dicts()}"
        )
    suffix = frame.with_columns(pl.col("chrom").str.slice(-1).alias("_panel_suffix"))
    bad_panel = suffix.filter(pl.col("_panel_suffix") != panel)
    if bad_panel.height:
        raise WapAtlasDataError(
            f"{side}/{panel}: chromosome/panel mismatch "
            f"{bad_panel.select(['chrom', 'gene']).head(5).to_dicts()}"
        )
    duplicates = (
        frame.group_by(list(KEY_COLUMNS)).len().filter(pl.col("len") > 1).head(5).to_dicts()
    )
    if duplicates:
        raise WapAtlasDataError(f"{side}/{panel}: duplicate test keys {duplicates}")
    return frame


def _pair_panel(
    before: pl.DataFrame,
    after: pl.DataFrame,
    panel: str,
) -> pl.DataFrame:
    nonkeys_before = [column for column in before.columns if column not in KEY_COLUMNS]
    nonkeys_after = [column for column in after.columns if column not in KEY_COLUMNS]
    left = before.rename({column: f"{column}_before" for column in nonkeys_before})
    right = after.rename({column: f"{column}_after" for column in nonkeys_after})
    joined = left.join(right, on=list(KEY_COLUMNS), how="inner")
    if joined.height != before.height or joined.height != after.height:
        missing = (
            before.select(list(KEY_COLUMNS))
            .join(after.select(list(KEY_COLUMNS)), on=list(KEY_COLUMNS), how="anti")
            .head(5).to_dicts()
        )
        extra = (
            after.select(list(KEY_COLUMNS))
            .join(before.select(list(KEY_COLUMNS)), on=list(KEY_COLUMNS), how="anti")
            .head(5).to_dicts()
        )
        raise WapAtlasDataError(
            f"Panel {panel}: key inventory mismatch; baseline={before.height}, "
            f"LMM={after.height}, paired={joined.height}; baseline-only={missing}, LMM-only={extra}"
        )
    for column in EQUAL_COLUMNS:
        mismatched = joined.filter(
            ~pl.col(f"{column}_before").eq_missing(pl.col(f"{column}_after"))
        )
        if mismatched.height:
            raise WapAtlasDataError(
                f"Panel {panel}: {column} differs for {mismatched.height} paired keys; "
                f"examples={mismatched.select(list(KEY_COLUMNS) + [f'{column}_before', f'{column}_after']).head(5).to_dicts()}"
            )
    return joined


def _paired_variant(joined: pl.DataFrame, variant: str) -> pl.DataFrame:
    if variant == "burden":
        p_column = "burden_p"
        before_condition = finite_expr(f"{p_column}_before")
        after_condition = finite_expr(f"{p_column}_after")
    elif variant == "skat":
        p_column = "skat_p"
        before_condition = finite_expr(f"{p_column}_before") & pl.col(
            "status_before"
        ).is_in(sorted(SKAT_PAIRED_STATUS))
        after_condition = finite_expr(f"{p_column}_after") & pl.col(
            "status_after"
        ).is_in(sorted(SKAT_PAIRED_STATUS))
    else:
        raise WapAtlasDataError(f"Unknown paired variant: {variant}")
    return (
        joined.filter(before_condition & after_condition)
        .select([
            "trait", "mask", "gene",
            pl.col("chrom_before").alias("chrom"),
            pl.col("position_before").alias("position"),
            pl.col("n_samples_before").alias("n_samples"),
            pl.col(f"{p_column}_before").alias("p_before"),
            pl.col(f"{p_column}_after").alias("p_after"),
        ])
    )


def _build_points(
    before_results_glob: str,
    after_results_glob: str,
    selected_traits: Sequence[str],
) -> dict[str, pl.DataFrame]:
    before_files = discover_shards(before_results_glob, "before")
    after_files = discover_shards(after_results_glob, "after")
    pieces: dict[str, list[pl.DataFrame]] = {"burden": [], "skat": []}
    for panel in PANELS:
        before = _read_panel(before_files[panel], panel, "before", selected_traits)
        after = _read_panel(after_files[panel], panel, "after", selected_traits)
        joined = _pair_panel(before, after, panel)
        for variant in ("burden", "skat"):
            pieces[variant].append(_paired_variant(joined, variant))
        del before, after, joined
    result: dict[str, pl.DataFrame] = {}
    for variant, frames in pieces.items():
        combined = pl.concat(frames, how="vertical")
        # A panel-local stack is not globally ordered; sort by loci for a
        # deterministic payload and better compression of index/position arrays.
        result[variant] = combined.sort(["chrom", "position", "gene"])
    return result


def _quantize(values: np.ndarray) -> tuple[np.ndarray, list[list[float | int]]]:
    array = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(array)):
        raise WapAtlasDataError("Cannot quantize non-finite -log10(p) values")
    if np.any(array < 0):
        raise WapAtlasDataError("Cannot quantize negative -log10(p) values")
    scaled = np.rint(array * VALUE_SCALE).astype(np.int64)
    overflow_mask = scaled > MAX_QUANTIZED
    quantized = np.where(overflow_mask, OVERFLOW_SENTINEL, scaled).astype(np.uint16)
    overflow = [
        [int(index), float(array[index])]
        for index in np.flatnonzero(overflow_mask)
    ]
    return quantized, overflow


def _encoded_chunk(
    gene_indices: np.ndarray,
    before: np.ndarray,
    after: np.ndarray,
) -> bytes:
    n = len(gene_indices)
    if len(before) != n or len(after) != n:
        raise WapAtlasDataError("Point series arrays are not parallel")
    quantized_before, overflow_before = _quantize(before)
    quantized_after, overflow_after = _quantize(after)
    header = {
        "n": n,
        "b": overflow_before,
        "a": overflow_after,
    }
    header_bytes = json.dumps(header, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    prefix = struct.pack(BINARY_PREFIX, len(header_bytes))
    prefix_end = len(prefix) + len(header_bytes)
    padding = (-prefix_end) % HEADER_ALIGNMENT
    arrays = (
        np.asarray(gene_indices, dtype="<u4").tobytes(order="C")
        + np.asarray(quantized_before, dtype="<u2").tobytes(order="C")
        + np.asarray(quantized_after, dtype="<u2").tobytes(order="C")
    )
    return prefix + header_bytes + (b"\x00" * padding) + arrays


def _gzip_base64(data: bytes) -> str:
    return base64.b64encode(
        gzip.compress(data, compresslevel=9, mtime=0)
    ).decode("ascii")


def encode_atlas_payload(
    meta: Mapping,
    chunks: Mapping[str, bytes],
    loci: Mapping[str, bytes],
) -> dict:
    """Compress metadata, per-mask loci and per-family binary series."""
    family_keys = {
        f"{family['trait']}|{family['mask']}|{family['method']}" for family in meta["families"]
    }
    if set(chunks) != family_keys:
        raise WapAtlasDataError("Chunk keys do not match the family list")
    family_masks = {family["mask"] for family in meta["families"]}
    if set(loci) != family_masks:
        raise WapAtlasDataError("Locus tables do not match the family masks")
    gene_count = sum(len(rows) for rows in meta["genes"].values())
    for mask, table in loci.items():
        if len(bytes(table)) != gene_count * 4:
            raise WapAtlasDataError(
                f"Locus table {mask} has {len(bytes(table))} bytes; expected {gene_count * 4}"
            )
    meta_bytes = json.dumps(
        meta, ensure_ascii=False, separators=(",", ":")
    ).encode("utf-8")
    return {
        "format": FORMAT_NAME,
        "version": meta["version"],
        "meta": _gzip_base64(meta_bytes),
        "loci": {mask: _gzip_base64(bytes(table)) for mask, table in loci.items()},
        "chunks": {key: _gzip_base64(bytes(value)) for key, value in chunks.items()},
    }


def render_inline_js(payload: Mapping, runtime_js: str) -> str:
    """Return a classic inline script installing window.WapData and its payload."""
    payload_json = json.dumps(payload, ensure_ascii=True, separators=(",", ":"))
    payload_json = payload_json.replace("</", "<\\/")
    if not runtime_js.strip():
        raise WapAtlasDataError("Atlas JS runtime is empty")
    return (
        "window.__WAP_ATLAS_PAYLOAD__ = " + payload_json + ";\n"
        + runtime_js.rstrip() + "\n"
    )


def build_atlas_data(
    *,
    before_results_glob: str,
    after_results_glob: str,
    summary: str | Path,
    gff: str | Path,
    traits: Sequence[str] | None = None,
    version: str = "lite",
    density: Mapping | None = None,
    lite: Mapping | None = None,
) -> tuple[dict, dict[str, bytes], dict[str, bytes]]:
    """Return (metadata, raw chunk bytes, raw per-mask locus tables).

    Point series are limited to exactly the paired finite tests used by the
    60run inflation report.  Metadata is pinned to its summary, and every
    point gene must have a canonical Lulab GFF span on the linear reference
    chromosome.  A gene's tested minimum variant position depends only on its
    mask, so each mask has one locus table shared by all families; series
    chunks store only gene indices and quantized -log10(p) arrays.
    """
    if version not in {"lite", "full"}:
        raise WapAtlasDataError(f"Unsupported atlas version: {version!r}")
    if density is not None and not isinstance(density, Mapping):
        raise WapAtlasDataError("density must be a JSON object")
    if lite is not None and not isinstance(lite, Mapping):
        raise WapAtlasDataError("lite must be a JSON object")
    selected_traits, summary_families = read_summary(Path(summary), traits)
    point_frames = _build_points(
        before_results_glob, after_results_glob, selected_traits
    )

    union = pl.concat(
        [
            frame.select(["gene", "chrom"])
            for frame in point_frames.values()
            if frame.height
        ],
        how="vertical",
    ).unique()
    duplicate_genes = (
        union.group_by("gene").len().filter(pl.col("len") > 1).head(5).to_dicts()
    )
    if duplicate_genes:
        raise WapAtlasDataError(f"Genes occur on more than one chromosome: {duplicate_genes}")
    gene_chrom = dict(union.iter_rows())

    gff_genes = load_gff_genes(Path(gff))
    missing_genes = sorted(set(gene_chrom) - set(gff_genes))
    if missing_genes:
        raise WapAtlasDataError(
            "Paired point genes absent from canonical GFF: "
            + ", ".join(missing_genes[:20])
        )
    mismatched = [
        gene for gene, chrom in gene_chrom.items() if gff_genes[gene][0] != chrom
    ]
    if mismatched:
        raise WapAtlasDataError(
            "Point chromosome differs from GFF mapped chromosome: "
            + ", ".join(mismatched[:20])
        )

    chrom_index = {chrom: i for i, chrom in enumerate(CHROMS)}
    gene_entries = sorted(
        (
            (chrom_index[gene_chrom[gene]], gff_genes[gene][1], gff_genes[gene][2], gene)
            for gene in gene_chrom
        ),
    )
    gene_order = [entry[3] for entry in gene_entries]
    gene_index = {gene: i for i, gene in enumerate(gene_order)}
    gene_count = len(gene_order)
    loci_tables = {mask: np.zeros(gene_count, dtype=np.uint32) for mask in MASK_ORDER}
    genes_by_chrom: dict[str, list[list]] = {chrom: [] for chrom in CHROMS}
    for gene in gene_order:
        chrom, start, end, strand = gff_genes[gene]
        genes_by_chrom[chrom].append([gene, start, end, strand])

    chroms = [{"chrom": chrom, "length": int(get_ref_chromosome_length(chrom))} for chrom in CHROMS]
    chrom_lengths = {entry["chrom"]: entry["length"] for entry in chroms}
    gene_starts = np.fromiter(
        (gff_genes[gene][1] for gene in gene_order), dtype=np.int64, count=gene_count
    )
    gene_ends = np.fromiter(
        (gff_genes[gene][2] for gene in gene_order), dtype=np.int64, count=gene_count
    )
    chunks: dict[str, bytes] = {}
    families: list[dict] = []
    points_checked = 0
    leads_checked = 0
    points_outside_gff_span = 0
    leads_outside_gff_span = 0
    families_with_points_outside_gff_span = 0
    outside_gff_span_examples: list[dict] = []
    for summary_family in summary_families:
        trait = summary_family["trait"]
        mask = summary_family["mask"]
        method = summary_family["method"]
        variant = method
        frame = point_frames[variant]
        subset = frame.filter(
            (pl.col("trait") == trait) & (pl.col("mask") == summary_family["mask_raw"])
        ).sort(["chrom", "position", "gene"])
        count = subset.height
        if count != summary_family["count"]:
            raise WapAtlasDataError(
                f"{trait}/{mask}/{method}: paired count from shards ({count}) "
                f"does not match 60run summary ({summary_family['count']})"
            )
        if count:
            n_samples = sorted(subset["n_samples"].unique().to_list())
            if n_samples != [summary_family["n"]]:
                raise WapAtlasDataError(
                    f"{trait}/{mask}/{method}: n_samples {n_samples} differs from "
                    f"60run summary {summary_family['n']}"
                )
        gene_ids = subset["gene"].to_list()
        if len(set(gene_ids)) != count:
            raise WapAtlasDataError(
                f"{trait}/{mask}/{method}: duplicate gene rows after pairing"
            )
        gene_indices = np.fromiter(
            (gene_index[gene] for gene in gene_ids), dtype=np.uint32, count=count
        )
        positions = subset["position"].to_numpy().astype(np.int64)
        if count and (positions.min() < 1 or positions.max() > 0xFFFFFFFF):
            raise WapAtlasDataError(f"{trait}/{mask}/{method}: position outside uint32 range")
        if count:
            chrom_limits = np.fromiter(
                (chrom_lengths[chrom] for chrom in subset["chrom"]),
                dtype=np.int64,
                count=count,
            )
            outside_chrom = (positions < 1) | (positions > chrom_limits)
            if outside_chrom.any():
                bad = int(np.flatnonzero(outside_chrom)[0])
                raise WapAtlasDataError(
                    f"{trait}/{mask}/{method}: point anchor {int(positions[bad])} for "
                    f"{gene_ids[bad]} on {subset['chrom'][bad]} is outside reference "
                    f"chromosome length {int(chrom_limits[bad])}; raw 52/59 anchors are "
                    "never relocated"
                )
            points_checked += count
            starts = gene_starts[gene_indices]
            ends = gene_ends[gene_indices]
            outside_span = (positions < starts) | (positions > ends)
            outside_span_count = int(outside_span.sum())
            if outside_span_count:
                points_outside_gff_span += outside_span_count
                families_with_points_outside_gff_span += 1
                for bad in np.flatnonzero(outside_span):
                    if len(outside_gff_span_examples) >= QC_EXAMPLE_LIMIT:
                        break
                    start = int(starts[bad])
                    end = int(ends[bad])
                    position = int(positions[bad])
                    if position < start:
                        side = "belowStart"
                        distance = start - position
                    else:
                        side = "aboveEnd"
                        distance = position - end
                    outside_gff_span_examples.append({
                        "trait": trait,
                        "mask": mask,
                        "method": method,
                        "gene": gene_ids[bad],
                        "chrom": subset["chrom"][int(bad)],
                        "start": start,
                        "end": end,
                        "position": position,
                        "side": side,
                        "distance": distance,
                    })
        else:
            outside_span = np.zeros(0, dtype=bool)
        p_before = subset["p_before"].to_numpy().astype(float)
        p_after = subset["p_after"].to_numpy().astype(float)
        if not np.all(np.isfinite(p_before)) or not np.all(np.isfinite(p_after)):
            raise WapAtlasDataError(f"{trait}/{mask}/{method}: non-finite paired p-values")
        if np.any((p_before < 0) | (p_before > 1) | (p_after < 0) | (p_after > 1)):
            raise WapAtlasDataError(f"{trait}/{mask}/{method}: paired p-value outside [0,1]")

        lam_before = genomic_lambda(p_before)
        lam_after = genomic_lambda(p_after)
        threshold = 0.05 / count if count else None
        hits_before = int((p_before < threshold).sum()) if threshold is not None else 0
        hits_after = int((p_after < threshold).sum()) if threshold is not None else 0

        def expect(field: str, computed, reported) -> None:
            if computed is None or reported is None:
                if computed is not reported:
                    raise WapAtlasDataError(
                        f"{trait}/{mask}/{method}: {field} computed={computed!r}, "
                        f"60run summary={reported!r}"
                    )
                return
            if not isinstance(computed, int) and not isinstance(reported, int):
                if not math.isclose(float(computed), float(reported), rel_tol=1e-9, abs_tol=1e-8):
                    raise WapAtlasDataError(
                        f"{trait}/{mask}/{method}: {field} computed={computed!r}, "
                        f"60run summary={reported!r}"
                    )
            elif computed != reported:
                raise WapAtlasDataError(
                    f"{trait}/{mask}/{method}: {field} computed={computed!r}, "
                    f"60run summary={reported!r}"
                )

        # The 60run summary rounds lambda to 8 decimals and threshold to 12.
        expected_lambda_before = round(lam_before, 8) if lam_before is not None else None
        expected_lambda_after = round(lam_after, 8) if lam_after is not None else None
        expected_threshold = round(threshold, 12) if threshold is not None else None
        expect("lambda_before", expected_lambda_before, summary_family["lambda_before"])
        expect("lambda_after", expected_lambda_after, summary_family["lambda_after"])
        expect("threshold", expected_threshold, summary_family["threshold"])
        expect("hits_before", hits_before, summary_family["hits_before"])
        expect("hits_after", hits_after, summary_family["hits_after"])

        lead = None
        lead_chrom = None
        lead_position = None
        if count:
            # Strongest LMM hit; ties resolve by baseline p and then gene.
            order = np.lexsort((np.asarray(gene_ids), p_before, p_after))
            index = int(order[0])
            lead = gene_ids[index]
            lead_chrom = subset["chrom"][index]
            lead_position = int(positions[index])
            if not (1 <= lead_position <= chrom_lengths[lead_chrom]):
                raise WapAtlasDataError(
                    f"{trait}/{mask}/{method}: lead anchor {lead_position} for "
                    f"{lead} on {lead_chrom} is outside reference chromosome length "
                    f"{chrom_lengths[lead_chrom]}; raw 52/59 anchors are never relocated"
                )
            leads_checked += 1
            if outside_span[index]:
                leads_outside_gff_span += 1

        if count:
            table = loci_tables[mask]
            existing = table[gene_indices]
            mismatch = (existing != 0) & (existing != positions.astype(np.uint32))
            if mismatch.any():
                bad = int(np.flatnonzero(mismatch)[0])
                raise WapAtlasDataError(
                    f"{trait}/{mask}/{method}: tested position differs for gene "
                    f"{gene_ids[bad]}: table={int(existing[bad])}, series={int(positions[bad])}"
                )
            table[gene_indices] = positions.astype(np.uint32)
        before_values = -np.log10(np.clip(p_before, P_FLOOR, 1.0))
        after_values = -np.log10(np.clip(p_after, P_FLOOR, 1.0))
        chunk_key = f"{trait}|{mask}|{method}"
        chunks[chunk_key] = _encoded_chunk(
            gene_indices,
            before_values,
            after_values,
        )
        families.append({
            "trait": trait,
            "mask": mask,
            "method": method,
            "n": summary_family["n"],
            "count": count,
            "lambdaBefore": summary_family["lambda_before"],
            "lambdaAfter": summary_family["lambda_after"],
            "hitsBefore": summary_family["hits_before"],
            "hitsAfter": summary_family["hits_after"],
            "threshold": summary_family["threshold"],
            "lead": lead,
            "leadChrom": lead_chrom,
            "leadPosition": lead_position,
        })

    qc = {
        "pointsChecked": int(points_checked),
        "leadsChecked": int(leads_checked),
        "pointsOutsideRefChromosome": 0,
        "leadsOutsideRefChromosome": 0,
        "pointsOutsideGffSpan": int(points_outside_gff_span),
        "leadsOutsideGffSpan": int(leads_outside_gff_span),
        "familiesWithPointsOutsideGffSpan": int(families_with_points_outside_gff_span),
        "outsideGffSpanExamples": outside_gff_span_examples,
        "note": (
            "Raw 52/59 minimum tested anchors are checked against the true linear "
            "reference chromosome length and their canonical GFF gene span. "
            "Anchors outside a GFF span are retained at their raw coordinate and "
            "counted here; they are never moved or discarded, because legitimate "
            "splice-boundary tests can sit outside the gene feature."
        ),
    }
    meta = {
        "version": version,
        "chroms": chroms,
        "traits": list(selected_traits),
        "genes": genes_by_chrom,
        "density": dict(density) if density is not None else {},
        "families": families,
        "lite": dict(lite) if lite is not None else {},
        "qc": qc,
    }
    used_masks = {family["mask"] for family in families}
    loci = {
        mask: loci_tables[mask].astype("<u4", copy=False).tobytes(order="C")
        for mask in MASK_ORDER
        if mask in used_masks
    }
    return meta, chunks, loci


def write_inline_js(
    output_js: str | Path,
    *,
    meta: Mapping,
    chunks: Mapping[str, bytes],
    loci: Mapping[str, bytes],
    runtime_path: str | Path,
) -> int:
    """Write the inline payload+runtime script, refusing to overwrite a file."""
    output = Path(output_js)
    if output.exists():
        raise WapAtlasDataError(f"Refusing to overwrite existing output: {output}")
    try:
        runtime = Path(runtime_path).read_text(encoding="utf-8")
    except OSError as exc:
        raise WapAtlasDataError(f"Cannot read JS runtime {runtime_path}: {exc}") from exc
    payload = encode_atlas_payload(meta, chunks, loci)
    source = render_inline_js(payload, runtime)
    try:
        with output.open("x", encoding="utf-8") as handle:
            handle.write(source)
    except FileExistsError as exc:
        raise WapAtlasDataError(f"Refusing to overwrite existing output: {output}") from exc
    return len(source.encode("utf-8"))


def _load_json_object(path: str | None, label: str) -> dict:
    if path is None:
        return {}
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise WapAtlasDataError(f"Cannot read {label} JSON {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise WapAtlasDataError(f"{label} JSON must be an object")
    return value


def _parse_traits(value: str | None) -> Sequence[str] | None:
    if value is None:
        return None
    traits = [part.strip() for part in value.split(",") if part.strip()]
    if not traits:
        raise WapAtlasDataError("--traits did not name any traits")
    return traits


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build the embedded data payload for the WAP Association Atlas."
    )
    parser.add_argument("--before-results-glob", required=True,
                        help="glob for the 72 run-52 baseline shard TSVs")
    parser.add_argument("--after-results-glob", required=True,
                        help="glob for the 72 run-59 LMM shard TSVs")
    parser.add_argument("--summary", required=True,
                        help="60run inflation summary TSV")
    parser.add_argument("--gff", required=True,
                        help="canonical v1.1 Lulab gene GFF")
    parser.add_argument("--version", required=True, choices=("lite", "full"))
    parser.add_argument("--traits", default=None,
                        help="comma-separated trait names; default: every summary trait")
    parser.add_argument("--density", default=None, help="density JSON object file")
    parser.add_argument("--lite", default=None, help="lite LD-window JSON object file")
    parser.add_argument("--require-aux", action="store_true",
                        help="fail unless both density and lite objects are non-empty")
    parser.add_argument("--runtime", default=str(Path(__file__).with_name("wap_atlas_data.js")),
                        help="classic JS runtime file")
    parser.add_argument("--output-js", required=True,
                        help="new inline JS file; existing files are never overwritten")
    args = parser.parse_args(argv)

    try:
        selected_traits = _parse_traits(args.traits)
        density = _load_json_object(args.density, "density")
        lite = _load_json_object(args.lite, "lite")
        if args.require_aux and (not density or not lite):
            raise WapAtlasDataError(
                "--require-aux requires non-empty --density and --lite objects"
            )
        meta, chunks, loci = build_atlas_data(
            before_results_glob=args.before_results_glob,
            after_results_glob=args.after_results_glob,
            summary=args.summary,
            gff=args.gff,
            traits=selected_traits,
            version=args.version,
            density=density,
            lite=lite,
        )
        inline_bytes = write_inline_js(
            args.output_js,
            meta=meta,
            chunks=chunks,
            loci=loci,
            runtime_path=args.runtime,
        )
    except WapAtlasDataError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    summary = {
        "version": meta["version"],
        "output_js": str(Path(args.output_js)),
        "inline_js_bytes": inline_bytes,
        "traits": meta["traits"],
        "families": len(meta["families"]),
        "points": sum(family["count"] for family in meta["families"]),
        "genes": sum(len(rows) for rows in meta["genes"].values()),
        "density_entries": bool(meta["density"]),
        "lite_entries": bool(meta["lite"]),
        "anchor_checks": meta["qc"],
    }
    print(json.dumps(summary, ensure_ascii=False, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
