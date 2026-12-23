#!/usr/bin/env python3
"""Build full-chromosome CsRe anchor maps for the 1964 LR run.

The input is the 21 original CsRe v2 anchor files, never the 51run window
slices.  All anchors are retained.  The build fails closed on source drift,
non-unit block counts, out-of-range or non-monotonic anchors, symlinks, wrong
ownership, or any pre-existing target path.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import importlib.util
import json
import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path

RUN_ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964")
SOURCE_DIR = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/official_sources/csre_qc_v2")
REFERENCE_VERSION = "IWGSC Chinese Spring RefSeq v1.0"
REFERENCE_MODULE = Path("/data/home/tusr1/git/script/src/python/infra/wheat/ref_v1.py")
SOURCE_AUDIT_SHA256 = "b3dcd7918d4687cf8a74ac8ce60a3c2eca17009a2375e8d0b286c034cddfea28"
SOURCE_EXPECTED_TEXT = "Zenodo 4486586 S3 and 4486612"
SOURCE_EXPECTED_UNITS = "cM/Mb"
SOURCE_EXPECTED_INTEGRATION = "relative cM, rate times physical width / 1e6; reset at gaps"
MAX_BP_GAP = 2_000_000
MAX_CM_STEP = 2.0
CHROMS = tuple(f"chr{i}{sg}" for i in range(1, 8) for sg in "ABD")
EXPECTED_CHROM_LENGTHS = {
    "chr1A": 594102056,
    "chr1B": 689851870,
    "chr1D": 495453186,
    "chr2A": 780798557,
    "chr2B": 801256715,
    "chr2D": 651852609,
    "chr3A": 750843639,
    "chr3B": 830829764,
    "chr3D": 615552423,
    "chr4A": 744588157,
    "chr4B": 673617499,
    "chr4D": 509857067,
    "chr5A": 709773743,
    "chr5B": 713149757,
    "chr5D": 566080677,
    "chr6A": 618079260,
    "chr6B": 720988478,
    "chr6D": 473592718,
    "chr7A": 736706236,
    "chr7B": 750620385,
    "chr7D": 638686055,
}
EXPECTED_ANCHOR_SHA256 = {
    "chr1A": "2d9ecfa62e41c06cdd4207afdba3852c0eeff7888623aad9837fffaff8e2d033",
    "chr1B": "f7643ad2128c62fe5cb3b0fc7e49dca709448934fb08bf2ce2113df9095e7ead",
    "chr1D": "340099e9935d7c5af4f30042203a54dd1ae11f88a99d42b38aeff630a8d94c7b",
    "chr2A": "4c5fff6ab293a5ff3abb543e5c7e48f2404a365740c56d585c7a6c2d60ed0f1a",
    "chr2B": "0b14e7824f66d3e4739efec874429c712e21d19daf1e56ed1752f167265f777a",
    "chr2D": "602a7345b13f6456169be5ff903be0193c0d48ac7ccd41dcc4a38950edd140bf",
    "chr3A": "b4733a7977b286af57c0d4cb43bd937d1156120fc0c090fdc8fa828214a20005",
    "chr3B": "38d8bfa31240a8ca56aac94acecd21680108a0876e8dcf3e3fb16f7cf9591069",
    "chr3D": "5730290d6af81b343a7ae706ddfd8cc143806e0597d778849723f035e9ef76fc",
    "chr4A": "620565a43f234932cc02100a1967049a49bf7db87001cf092f6c2487dca18932",
    "chr4B": "28f727fe1c2e2caaeb4b86dfaaff17fe5c61008c4b9a560f41bd28b656d69904",
    "chr4D": "1a76e43a5b2b3d616fcd37c17fc9e5d79904a8d2be0c800656fac3a63392b64b",
    "chr5A": "8194669dd69044b969bb79eaa291d62ca8577ea165fc0370033d0a9a5ab1db88",
    "chr5B": "1509a853fde676bce9f097b8ba8587bee4938251824b0f5172051f9d9ea27ed3",
    "chr5D": "a579b4f568b53dd87536b1946201f86c0d7e5fe3f2409b947f37267285a0c7bd",
    "chr6A": "48feb86582c1884387a93913eaf69960b709b7b201bba35bda5a448fccc44f84",
    "chr6B": "c781488c02d0383f56dd11015ccae9d15d816693fb9031a3022b074261d242d4",
    "chr6D": "e9c3993e392daeaf61f90335463479b114f44f4d84a7ac52ed78d25a8fbcc69a",
    "chr7A": "2fb478a5d05b93f5b3af4b3f009abc9a3c7db6188565abf355122b4e425e021b",
    "chr7B": "4ac9485fa9d0a410b9806760c259f6ddb8eee2ea2f6eb3b1b2c9a66d7601aab0",
    "chr7D": "1a8c72fcf80506dea01d8042c5fc1de572afd4c524a60ae669feeaab5b3c46db",
}


class MapBuildError(ValueError):
    """A source, validation, or interface error."""


class PathConflictError(FileExistsError):
    """A requested output path already exists."""


@dataclass(frozen=True)
class Anchor:
    block: int
    bp: int
    cm: float
    marker: str


@dataclass(frozen=True)
class ChromosomeMap:
    chrom: str
    chrom_len: int
    anchors: tuple[Anchor, ...]
    source_sha256: str
    audit_intervals: int


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_reference_module():
    spec = importlib.util.spec_from_file_location("_lr1964_ref_v1", REFERENCE_MODULE)
    if spec is None or spec.loader is None:
        raise MapBuildError(f"Cannot load reference module: {REFERENCE_MODULE}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _assert_absolute(path: Path) -> Path:
    path = Path(path)
    if not path.is_absolute():
        raise MapBuildError(f"Path must be absolute: {path}")
    return path


def _assert_no_symlink_components(path: Path) -> None:
    path = _assert_absolute(path)
    current = Path(path.anchor)
    for part in path.parts[1:]:
        current = current / part
        if current.is_symlink():
            raise MapBuildError(f"Symlink component rejected: {current}")


def _assert_owned(path: Path) -> None:
    owner = path.stat().st_uid
    if owner != os.getuid():
        raise MapBuildError(f"Unexpected owner {owner} for {path}; expected {os.getuid()}")


def _assert_source_file(path: Path) -> None:
    if path.is_symlink() or not path.is_file():
        raise MapBuildError(f"Source is not a real regular file: {path}")
    _assert_no_symlink_components(path)
    _assert_owned(path)


def ensure_new_directory(path: Path) -> Path:
    path = _assert_absolute(path)
    _assert_no_symlink_components(path)
    if path.exists() or path.is_symlink():
        raise PathConflictError(f"Output path already exists: {path}")
    if not path.parent.is_dir():
        raise MapBuildError(f"Output parent does not exist or is not a directory: {path.parent}")
    return path


def validate_target_root(run_root: Path) -> Path:
    run_root = _assert_absolute(run_root)
    _assert_no_symlink_components(run_root)
    if run_root.is_symlink() or not run_root.is_dir():
        raise MapBuildError(f"Run root is not a real directory: {run_root}")
    _assert_owned(run_root)
    target = ensure_new_directory(run_root / "maps_v1")
    for name in ["README.md", "coverage.tsv", "hashes.tsv"]:
        candidate = target / name
        if candidate.exists() or candidate.is_symlink():
            raise PathConflictError(f"Output path already exists: {candidate}")
    for chrom in CHROMS:
        for suffix in (".map", ".gaps.tsv"):
            candidate = target / f"{chrom}{suffix}"
            if candidate.exists() or candidate.is_symlink():
                raise PathConflictError(f"Output path already exists: {candidate}")
    return target


def load_audit(source_dir: Path) -> dict:
    source_dir = _assert_absolute(source_dir)
    if source_dir.is_symlink() or not source_dir.is_dir():
        raise MapBuildError(f"Source directory is not a real directory: {source_dir}")
    _assert_no_symlink_components(source_dir)
    _assert_owned(source_dir)
    if source_dir.name != "csre_qc_v2":
        raise MapBuildError(f"Expected csre_qc_v2 source directory, got: {source_dir}")
    audit_path = source_dir / "csre_audit.json"
    _assert_source_file(audit_path)
    if sha256_file(audit_path) != SOURCE_AUDIT_SHA256:
        raise MapBuildError(f"csre_audit.json SHA-256 differs from the frozen value: {audit_path}")
    audit = json.loads(audit_path.read_text())
    if audit.get("source") != SOURCE_EXPECTED_TEXT:
        raise MapBuildError("Unexpected CsRe source metadata")
    if audit.get("rate_units") != SOURCE_EXPECTED_UNITS:
        raise MapBuildError("Unexpected CsRe rate units")
    if audit.get("integration") != SOURCE_EXPECTED_INTEGRATION:
        raise MapBuildError("Unexpected CsRe integration semantics")
    if audit.get("marker_position_mismatches") != 0 or audit.get("duplicate_genotype_marker_rows") != 0:
        raise MapBuildError("Audit reports source marker-position or duplicate-marker failures")
    entries = {item["chromosome"]: item for item in audit.get("chromosomes", [])}
    if set(entries) != set(CHROMS):
        raise MapBuildError("Audit chromosome set is not the expected 21 chromosomes")
    for chrom, item in entries.items():
        if item.get("blocks") != 1:
            raise MapBuildError(f"{chrom}: audit block count is not 1")
        if item.get("skipped_invalid_intervals") != 0:
            raise MapBuildError(f"{chrom}: audit skipped invalid intervals")
    return audit


def validate_anchor_rows(chrom: str, rows: tuple[Anchor, ...], chrom_len: int) -> None:
    if len(rows) < 2:
        raise MapBuildError(f"{chrom}: expected at least two anchors")
    blocks = {row.block for row in rows}
    if blocks != {1}:
        raise MapBuildError(f"{chrom}: expected exactly one block, found {sorted(blocks)}")
    seen = set()
    for row in rows:
        if row.bp < 1 or row.bp > chrom_len:
            raise MapBuildError(f"{chrom}: bp {row.bp} is outside 1..{chrom_len}")
        if not math.isfinite(row.cm) or row.cm < 0:
            raise MapBuildError(f"{chrom}: invalid cM {row.cm}")
        if not row.marker or row.marker in seen:
            raise MapBuildError(f"{chrom}: missing or duplicate marker ID: {row.marker!r}")
        seen.add(row.marker)
    for left, right in zip(rows, rows[1:]):
        if right.bp <= left.bp:
            raise MapBuildError(f"{chrom}: bp is not strictly increasing at {left.bp}->{right.bp}")
        if right.cm < left.cm:
            raise MapBuildError(f"{chrom}: cM is not non-decreasing at {left.cm}->{right.cm}")


def load_anchor_map(chrom: str, source_dir: Path, chrom_len: int, audit_entry: dict) -> ChromosomeMap:
    path = source_dir / f"{chrom}.anchors.tsv"
    _assert_source_file(path)
    digest = sha256_file(path)
    if digest != EXPECTED_ANCHOR_SHA256[chrom]:
        raise MapBuildError(f"{chrom}: source anchor SHA-256 differs from the frozen value")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        expected_header = ["chromosome", "block", "bp", "relative_cm", "marker"]
        if reader.fieldnames != expected_header:
            raise MapBuildError(f"{chrom}: unexpected anchor header {reader.fieldnames}")
        rows = []
        for row in reader:
            if row["chromosome"] != chrom:
                raise MapBuildError(f"{chrom}: chromosome column disagrees with filename")
            rows.append(Anchor(
                block=int(row["block"]),
                bp=int(row["bp"]),
                cm=float(row["relative_cm"]),
                marker=row["marker"],
            ))
    rows_tuple = tuple(rows)
    validate_anchor_rows(chrom, rows_tuple, chrom_len)
    if len(rows_tuple) - 1 != audit_entry["intervals"]:
        raise MapBuildError(f"{chrom}: audit interval count disagrees with anchors")
    if audit_entry.get("max_within_block_gap_bp") != max(
        right.bp - left.bp for left, right in zip(rows_tuple, rows_tuple[1:])
    ):
        raise MapBuildError(f"{chrom}: audit maximum gap disagrees with anchors")
    return ChromosomeMap(
        chrom=chrom,
        chrom_len=chrom_len,
        anchors=rows_tuple,
        source_sha256=digest,
        audit_intervals=audit_entry["intervals"],
    )


def validate_sources(source_dir: Path = SOURCE_DIR) -> tuple[ChromosomeMap, ...]:
    _assert_source_file(REFERENCE_MODULE)
    reference = _load_reference_module()
    audit = load_audit(source_dir)
    entries = {item["chromosome"]: item for item in audit["chromosomes"]}
    maps = []
    for chrom in CHROMS:
        reference_length = reference.get_chromosome_length(chrom[3:])
        expected_length = EXPECTED_CHROM_LENGTHS[chrom]
        if reference_length != expected_length:
            raise MapBuildError(
                f"{chrom}: reference length {reference_length} does not match "
                f"{REFERENCE_VERSION} length {expected_length}"
            )
        maps.append(load_anchor_map(chrom, source_dir, expected_length, entries[chrom]))
    return tuple(maps)


def is_bad_interval(left: Anchor, right: Anchor) -> bool:
    return (right.bp - left.bp) > MAX_BP_GAP or (right.cm - left.cm) > MAX_CM_STEP


def gap_intervals(anchors: tuple[Anchor, ...]) -> tuple[tuple[int, int, float], ...]:
    gaps = []
    for left, right in zip(anchors, anchors[1:]):
        if is_bad_interval(left, right):
            gaps.append((left.bp, right.bp, right.cm - left.cm))
    return tuple(gaps)


def count_valid_blocks(anchors: tuple[Anchor, ...]) -> int:
    blocks = 0
    in_valid = False
    for left, right in zip(anchors, anchors[1:]):
        if is_bad_interval(left, right):
            in_valid = False
        elif not in_valid:
            blocks += 1
            in_valid = True
    return blocks


def chromosome_metrics(cmap: ChromosomeMap) -> dict:
    anchors = cmap.anchors
    gaps = gap_intervals(anchors)
    anchor_span_bp = anchors[-1].bp - anchors[0].bp
    anchor_span_cm = anchors[-1].cm - anchors[0].cm
    strict_mask_bp = sum(end - start for start, end, _ in gaps)
    strict_mask_cm = sum(delta for _, _, delta in gaps)
    usable_bp = anchor_span_bp - strict_mask_bp
    left_blind_bp = anchors[0].bp - 1
    right_blind_bp = cmap.chrom_len - anchors[-1].bp
    return {
        "n_anchors": len(anchors),
        "source_blocks": len({row.block for row in anchors}),
        "chrom_len_bp": cmap.chrom_len,
        "anchor_span_bp": anchor_span_bp,
        "anchor_cover_frac": anchor_span_bp / cmap.chrom_len,
        "strict_mask_bp": strict_mask_bp,
        "usable_bp": usable_bp,
        "left_blind_bp": left_blind_bp,
        "right_blind_bp": right_blind_bp,
        "terminal_blind_bp": left_blind_bp + right_blind_bp,
        "map_span_cm": anchor_span_cm,
        "strict_mask_cm": strict_mask_cm,
        "usable_cm": anchor_span_cm - strict_mask_cm,
        "n_gap_intervals": len(gaps),
        "n_valid_blocks": count_valid_blocks(anchors),
        "usable_frac": usable_bp / cmap.chrom_len,
    }


def _aggregate_metrics(maps: tuple[ChromosomeMap, ...], rows_metrics: list[dict], scope: str, chrom: str) -> dict:
    totals = {
        "n_anchors": sum(m["n_anchors"] for m in rows_metrics),
        "source_blocks": sum(m["source_blocks"] for m in rows_metrics),
        "chrom_len_bp": sum(m["chrom_len_bp"] for m in rows_metrics),
        "anchor_span_bp": sum(m["anchor_span_bp"] for m in rows_metrics),
        "strict_mask_bp": sum(m["strict_mask_bp"] for m in rows_metrics),
        "usable_bp": sum(m["usable_bp"] for m in rows_metrics),
        "left_blind_bp": sum(m["left_blind_bp"] for m in rows_metrics),
        "right_blind_bp": sum(m["right_blind_bp"] for m in rows_metrics),
        "terminal_blind_bp": sum(m["terminal_blind_bp"] for m in rows_metrics),
        "map_span_cm": sum(m["map_span_cm"] for m in rows_metrics),
        "strict_mask_cm": sum(m["strict_mask_cm"] for m in rows_metrics),
        "usable_cm": sum(m["usable_cm"] for m in rows_metrics),
        "n_gap_intervals": sum(m["n_gap_intervals"] for m in rows_metrics),
        "n_valid_blocks": sum(m["n_valid_blocks"] for m in rows_metrics),
    }
    totals["anchor_cover_frac"] = totals["anchor_span_bp"] / totals["chrom_len_bp"]
    totals["usable_frac"] = totals["usable_bp"] / totals["chrom_len_bp"]
    totals.update(scope=scope, chrom=chrom, n_chromosomes=len(maps))
    return totals


def build_coverage_rows(maps: tuple[ChromosomeMap, ...]) -> list[dict]:
    per_chrom = [chromosome_metrics(cmap) for cmap in maps]
    rows = []
    for cmap, metrics in zip(maps, per_chrom):
        row = dict(metrics)
        row.update(scope="chromosome", chrom=cmap.chrom, n_chromosomes=1)
        rows.append(row)
    for sg in "ABD":
        chosen_maps = tuple(cmap for cmap in maps if cmap.chrom[-1] == sg)
        chosen_metrics = [m for m, cmap in zip(per_chrom, maps) if cmap.chrom[-1] == sg]
        rows.append(_aggregate_metrics(chosen_maps, chosen_metrics, "subgenome", sg))
    rows.append(_aggregate_metrics(maps, per_chrom, "all", "ALL"))
    return rows


def _format_number(value) -> str:
    if isinstance(value, float):
        return format(value, ".17g")
    return str(value)


def format_coverage(rows: list[dict]) -> str:
    columns = [
        "scope", "chrom", "n_chromosomes", "n_anchors", "source_blocks",
        "chrom_len_bp", "anchor_span_bp", "anchor_cover_frac", "strict_mask_bp",
        "usable_bp", "left_blind_bp", "right_blind_bp", "terminal_blind_bp",
        "map_span_cm", "strict_mask_cm", "usable_cm", "n_gap_intervals",
        "n_valid_blocks", "usable_frac",
    ]
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(_format_number(row[column]) for column in columns))
    return "\n".join(lines) + "\n"


def format_map(chrom: str, anchors: tuple[Anchor, ...]) -> str:
    return "".join(
        f"{chrom}\t{row.marker}\t{row.cm:.17g}\t{row.bp}\n"
        for row in anchors
    )


def format_gaps(chrom: str, anchors: tuple[Anchor, ...]) -> str:
    lines = ["chrom\tstart_bp\tend_bp\tdelta_cm"]
    for start, end, delta in gap_intervals(anchors):
        lines.append(f"{chrom}\t{start}\t{end}\t{delta:.17g}")
    return "\n".join(lines) + "\n"


def interpolate(anchors: tuple[Anchor, ...], position: int) -> float:
    """Linearly interpolate within the first/last anchors; never extrapolate."""
    if not anchors:
        raise MapBuildError("No anchors")
    positions = [row.bp for row in anchors]
    position = int(position)
    if position < positions[0] or position > positions[-1]:
        raise MapBuildError(
            f"Position {position} is outside anchored range {positions[0]}..{positions[-1]}; "
            "extrapolation is disabled"
        )
    index = bisect.bisect_left(positions, position)
    if index < len(positions) and positions[index] == position:
        return anchors[index].cm
    left = anchors[index - 1]
    right = anchors[index]
    return left.cm + (right.cm - left.cm) * (position - left.bp) / (right.bp - left.bp)


def make_readme(maps: tuple[ChromosomeMap, ...], coverage_rows: list[dict], source_dir: Path) -> str:
    subgenome = {row["chrom"]: row for row in coverage_rows if row["scope"] in ("subgenome", "all")}
    lines = [
        "# 1964 LR full-chromosome CsRe anchor maps",
        "",
        "Built from the 21 original CsRe v2 full-chromosome anchor files, not the 51run window slices. "
        "All source anchors are retained; no window trimming was applied.",
        "",
        f"- Run root: `{RUN_ROOT}`",
        f"- Source: `{source_dir}`",
        f"- Reference version: {REFERENCE_VERSION}",
        f"- Source metadata: `{SOURCE_EXPECTED_TEXT}`; rate units `{SOURCE_EXPECTED_UNITS}`; "
        f"`{SOURCE_EXPECTED_INTEGRATION}`",
        "- Files: 21 `chr*.map`, 21 `chr*.gaps.tsv`, `coverage.tsv`, `hashes.tsv`, `README.md`.",
        "- No caller, no temporary files, and no block resets or extrapolation were used.",
        "",
        "## Validation",
        "",
        "Every anchor file was checked before any output was written:",
        "",
        "- Frozen SHA-256 matched for all 21 anchors and `csre_audit.json`.",
        "- Exactly one source block per chromosome (`block` count != 1 aborts).",
        "- All marker IDs are present and unique.",
        "- All bp positions are within 1..reference length.",
        "- bp is strictly increasing and cM is non-decreasing.",
        "- Audit interval counts and maximum within-block anchor gaps match the anchors.",
        "- Symlink, ownership, and pre-existing output-path checks fail closed.",
        "",
        "The reference lengths were checked against the loaded v1.0 reference module; "
        "the CsRe source directory is the v2 anchor set. No cross-block concatenation or reset was attempted.",
        "",
        "## Map format",
        "",
        "Each `chr*.map` is headerless, four-column PLINK: chromosome (for example `chr1A`), marker ID, "
        "cM, and bp. cM is printed with 17 significant digits (`%.17g`). The complete source anchor range is kept.",
        "",
        "Each `chr*.gaps.tsv` has the header `chrom start_bp end_bp delta_cm`. A row is written for every "
        f"adjacent anchor pair where `end_bp - start_bp > {MAX_BP_GAP}` or `delta_cm > {MAX_CM_STEP}`. "
        "Long intervals remain in the map; this file is a low-resolution index, not a deletion list.",
        "",
        "## Coverage definitions",
        "",
        "- `anchor_span_bp`: last anchor bp minus first anchor bp (within-anchor interval distance).",
        "- `anchor_cover_frac`: anchor span divided by chromosome length.",
        "- `strict_mask_bp` / `strict_mask_cm`: sums over the >2 Mb or >2 cM adjacent-anchor gaps.",
        "- `usable_bp` / `usable_cm`: anchor span minus the strict mask.",
        "- `left_blind_bp`: bases before the first anchor; `right_blind_bp`: bases after the last anchor.",
        "- `terminal_blind_bp`: left plus right blind bases.",
        "- `map_span_cm`: last anchor cM minus first anchor cM.",
        "- `n_valid_blocks`: contiguous runs of adjacent-anchor intervals that pass both thresholds.",
        "",
        "Mapping must use only the anchor-bounded interval: interpolation is linear inside the first/last "
        "anchor, and positions outside that range are blind/no-extrapolation. No terminal anchoring was added.",
        "",
        "## Subgenome and all-chromosome summary",
        "",
        "| scope | chrom | anchors | anchor span bp | strict mask bp | usable bp | terminal blind bp | usable cM |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for scope, chrom in [("subgenome", "A"), ("subgenome", "B"), ("subgenome", "D"), ("all", "ALL")]:
        row = subgenome[chrom]
        lines.append(
            f"| {scope} | {chrom} | {row['n_anchors']} | {row['anchor_span_bp']} | "
            f"{row['strict_mask_bp']} | {row['usable_bp']} | {row['terminal_blind_bp']} | "
            f"{_format_number(row['usable_cm'])} |"
        )
    lines.extend([
        "",
        "Per-chromosome values, including left/right blind lengths and chromosome-length denominators, "
        "are in `coverage.tsv`.",
        "",
        "## Interface and commands",
        "",
        "Python API: `validate_sources(source_dir)`, `build_coverage_rows(maps)`, `format_map`, "
        "`format_gaps`, `interpolate(anchors, position)` (no extrapolation), and `build(run_root, source_dir)`.",
        "",
        "CLI: `lr1964_maps.py [--run-root PATH] [--source-dir PATH]`. Both defaults are absolute; "
        "relative paths are rejected. The run fails on any pre-existing `maps_v1` path.",
        "",
        "Build command (single-core, no bytecode):",
        "",
        "```text",
        "/usr/bin/taskset -c 0 /usr/bin/env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
        "MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 "
        "/data/home/tusr1/miniconda3/envs/stats/bin/python -B "
        "/data/home/tusr1/git/script/scripts/wheat_panel/lr1964_maps.py",
        "```",
        "",
        "Test command:",
        "",
        "```text",
        "/usr/bin/taskset -c 0 /usr/bin/env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
        "MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 "
        "/data/home/tusr1/miniconda3/envs/stats/bin/python -B "
        "/data/home/tusr1/git/script/scripts/wheat_panel/test_lr1964_maps.py",
        "```",
        "",
        "## Hash manifest",
        "",
        "`hashes.tsv` records SHA-256 and byte size for all source anchors, `csre_audit.json`, "
        "the reference module, both scripts, all 21 maps, all 21 gap files, `coverage.tsv`, and this README. "
        "It intentionally does not include its own hash.",
        "",
        "These maps are a map resource for the 1964 LR run. They do not establish callable marker coverage "
        "for the 1964 LR cohort, and no IBD caller was run.",
    ])
    return "\n".join(lines) + "\n"


def _add_manifest_row(rows: list[tuple[str, str, Path, str, int]], role: str, chrom: str, path: Path, digest: str, size: int) -> None:
    rows.append((role, chrom, path, digest, size))


def make_manifest(
    maps: tuple[ChromosomeMap, ...],
    output_files: dict[str, bytes],
    source_dir: Path,
    maps_dir: Path,
) -> str:
    rows: list[tuple[str, str, Path, str, int]] = []
    for cmap in maps:
        path = source_dir / f"{cmap.chrom}.anchors.tsv"
        _add_manifest_row(rows, "source_anchor", cmap.chrom, path, cmap.source_sha256, path.stat().st_size)
    audit_path = source_dir / "csre_audit.json"
    _add_manifest_row(rows, "source_audit", "-", audit_path, sha256_file(audit_path), audit_path.stat().st_size)
    _add_manifest_row(
        rows, "reference_module", "-", REFERENCE_MODULE,
        sha256_file(REFERENCE_MODULE), REFERENCE_MODULE.stat().st_size,
    )
    build_script = Path(__file__).resolve()
    test_script = build_script.with_name("test_lr1964_maps.py")
    for script in (build_script, test_script):
        if script.is_file():
            _add_manifest_row(rows, "script", "-", script, sha256_file(script), script.stat().st_size)
    for name, data in output_files.items():
        if name == "hashes.tsv":
            continue
        role = "output_map" if name.endswith(".map") else (
            "output_gaps" if name.endswith(".gaps.tsv") else (
                "output_coverage" if name == "coverage.tsv" else (
                    "output_readme" if name == "README.md" else "output"
                )
            )
        )
        chrom = name.split(".", 1)[0] if name.startswith("chr") else "-"
        _add_manifest_row(rows, role, chrom, maps_dir / name, sha256_bytes(data), len(data))
    lines = ["role\tchrom\tpath\tsha256\tbytes"]
    for role, chrom, path, digest, size in rows:
        lines.append(f"{role}\t{chrom}\t{path}\t{digest}\t{size}")
    return "\n".join(lines) + "\n"


def write_new(path: Path, data: bytes) -> None:
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    descriptor = os.open(path, flags, 0o600)
    with os.fdopen(descriptor, "wb") as handle:
        handle.write(data)


def build(run_root: Path = RUN_ROOT, source_dir: Path = SOURCE_DIR) -> dict:
    run_root = _assert_absolute(run_root)
    source_dir = _assert_absolute(source_dir)
    maps_dir = validate_target_root(run_root)
    chrom_maps = validate_sources(source_dir)
    output_files: dict[str, bytes] = {}
    for cmap in chrom_maps:
        output_files[f"{cmap.chrom}.map"] = format_map(cmap.chrom, cmap.anchors).encode("ascii")
        output_files[f"{cmap.chrom}.gaps.tsv"] = format_gaps(cmap.chrom, cmap.anchors).encode("ascii")
    coverage_rows = build_coverage_rows(chrom_maps)
    output_files["coverage.tsv"] = format_coverage(coverage_rows).encode("ascii")
    output_files["README.md"] = make_readme(chrom_maps, coverage_rows, source_dir).encode("utf-8")
    output_files["hashes.tsv"] = make_manifest(chrom_maps, output_files, source_dir, maps_dir).encode("utf-8")
    maps_dir.mkdir(mode=0o700)
    for name, data in output_files.items():
        write_new(maps_dir / name, data)
    for name, data in output_files.items():
        if (maps_dir / name).read_bytes() != data:
            raise MapBuildError(f"Post-write byte verification failed: {maps_dir / name}")
    return {
        "maps_dir": maps_dir,
        "maps": len(chrom_maps),
        "files": len(output_files),
        "anchors": sum(len(cmap.anchors) for cmap in chrom_maps),
        "coverage": {row["chrom"]: row for row in coverage_rows if row["scope"] in ("subgenome", "all")},
        "hashes_sha256": sha256_bytes(output_files["hashes.tsv"]),
        "coverage_sha256": sha256_bytes(output_files["coverage.tsv"]),
        "readme_sha256": sha256_bytes(output_files["README.md"]),
    }


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, default=RUN_ROOT)
    parser.add_argument("--source-dir", type=Path, default=SOURCE_DIR)
    options = parser.parse_args(argv)
    if not options.run_root.is_absolute() or not options.source_dir.is_absolute():
        parser.error("run-root and source-dir must be absolute paths")
    return options


def main(argv=None) -> int:
    options = parse_args(argv)
    try:
        result = build(options.run_root, options.source_dir)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"built {result['maps']} maps and {result['files']} files under {result['maps_dir']}")
    print(f"anchors={result['anchors']} hashes_sha256={result['hashes_sha256']}")
    for chrom in ("A", "B", "D", "ALL"):
        row = result["coverage"][chrom]
        print(
            f"{chrom}: anchor_span_bp={row['anchor_span_bp']} strict_mask_bp={row['strict_mask_bp']} "
            f"usable_bp={row['usable_bp']} terminal_blind_bp={row['terminal_blind_bp']} "
            f"usable_cm={_format_number(row['usable_cm'])}"
        )
    print(f"coverage_sha256={result['coverage_sha256']} readme_sha256={result['readme_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
