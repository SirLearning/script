#!/usr/bin/env python3
"""Prepare the CL-only CL1576 Beagle input and ChromoPainter phase shards.

This is a new, CL-only path.  It never rewrites LR genotypes or LR outputs and
never selects sites from CL allele frequencies.  The site set is the frozen
559,744-site LR `markers_v1` set; the Beagle map is the same LR map and the
Beagle invocation is built by the existing LR `lr1964_phase.beagle_argv`
function, with the same seed and resources.  After CL-only phasing, exactly the
existing 89,237-marker `cp_input_v2` projection is selected and split into
48-individual ChromoPainter recipient phase/ID shards.

The input stage reads v4_filtered `.pvar` and `.pgen` directly.  It does not
read a CL BED/BIM file.  The LR BED/BIM contract that this path mirrors is
documented in `lr1964_markers.py` (PLINK2 BIM A1=ALT, A2=REF; VCF REF=A2,
ALT=A1; BED code 0=1/1, 1=./., 2=0/1, 3=0/0).  A pvar row is matched only when
its (CHROM, POS, REF, ALT) is a unique exact match.  A swapped REF/ALT, an
ambiguous same-position record, a multiallelic target record, or a missing
marker is a refusal; alleles are never silently flipped.

Sample IDs are resolved through the `.psam` `IID` column (the v4 file has only
`#IID`; an optional FID column is ignored).  pgenlib is called with a sorted
uint32 sample-index subset and the resulting allele pairs are reordered back to
the frozen CL1576 roster order.  PGEN sample order is checked against the
number of `.psam` rows.  The frozen roster is checked against its accepted
SHA-256.

Dependencies: Python 3.12, numpy, the optional `pgenlib` package for any
genotype-reading stage, and the existing LR Beagle 5.4 Java/JAR.  If `pgenlib`
is not installed, every genotype stage refuses before writing output.  The
real v4 PGEN/PVAR files are never read by the tests in this repository.

The independently installed pgenlib 0.95.2 is loaded by the caller with a
temporary PYTHONPATH, for example:

    PYTHONPATH=/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964/pgenlib_v1/site \
      /data/home/tusr1/miniconda3/envs/stats/bin/python -B \
      scripts/wheat_panel/cl1576_prepare.py plan --chrom chr1A

The executable/script and pgenlib identities are recorded in manifests.

CLI (run from this repository, preferably with `stats/python -B`):

    cl1576_prepare.py plan   --chrom chr1A
    cl1576_prepare.py input  --chrom chr1A --execute
    cl1576_prepare.py phase  --chrom chr1A --execute
    cl1576_prepare.py convert --chrom chr1A --execute

Without `--execute`, `input`, `phase`, and `convert` only describe/check their
stage and write nothing.  `plan` is always read-only.  All output paths are
exclusive: an existing chrom output directory is refused, output files are
opened with `x`/`xb`, and nothing is deleted or cleaned on failure.
"""

from __future__ import annotations

import argparse
import contextlib
import gzip
import hashlib
import importlib
import json
import math
import os
import stat
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator, Sequence

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import lr1964_phase as lr_phase  # noqa: E402

Refusal = lr_phase.Refusal

RUN_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
V4_FILTERED_DEFAULT = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered"
)
OUTPUT_NAME = "cl1576_phase_v1"
CHROMS = (
    "chr1A",
    "chr1B",
    "chr1D",
    "chr2A",
    "chr2B",
    "chr2D",
    "chr3A",
    "chr3B",
    "chr3D",
    "chr4A",
    "chr4B",
    "chr4D",
    "chr5A",
    "chr5B",
    "chr5D",
    "chr6A",
    "chr6B",
    "chr6D",
    "chr7A",
    "chr7B",
    "chr7D",
)
EXPECTED_CL_SAMPLES = 1576
EXPECTED_LR_SAMPLES = lr_phase.EXPECTED_SAMPLES
EXPECTED_LR_MARKERS_TOTAL = 559744
EXPECTED_CP_MARKERS_TOTAL = 89237
CHUNK_SIZE = 48
EXPECTED_CL_IDS_SHA256 = (
    "44a2a33c8d9a1578de3f84d3a8b43574a64f1c450440760e5c037cab80dddd33"
)
EXPECTED_LR_IDS_SHA256 = (
    "3770d5f8e08238123b46ef51a62996c68da71da6c630b52895c066a06ca87eeb"
)
SEED = lr_phase.SEED
DEFAULT_TIMEOUT_SECONDS = lr_phase.DEFAULT_TIMEOUT_SECONDS
DEFAULT_JAVA = lr_phase.DEFAULT_JAVA
DEFAULT_BEAGLE_JAR = lr_phase.DEFAULT_BEAGLE_JAR
DEFAULT_BEAGLE_SHA256 = lr_phase.DEFAULT_BEAGLE_SHA256

# Directories in the shared 57run that this tool must never write into.
PROTECTED_RUN_DIRS = (
    "markers_v1",
    "bed_v1",
    "bed_fix_v1",
    "maps_v1",
    "phase_v1",
    "mask_v1",
    "cp_input_v2",
    "cp_shard_v1",
    "cp_combine_v1",
)

MARKER_INDEX_HEADER = (
    "chrom",
    "pos",
    "id",
    "ref",
    "alt",
    "v4_variant_index",
    "v4_pvar_id",
    "v4_pvar_ref",
    "v4_pvar_alt",
)

GT_TO_DOSAGE = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2, "./.": None}
DOSAGE_TO_GT = {0: "0/0", 1: "0/1", 2: "1/1"}
PHASED_GT_TO_DOSAGE = {"0|0": 0, "0|1": 1, "1|0": 1, "1|1": 2}


@dataclass(frozen=True)
class LrMarker:
    chrom: str
    pos: int
    marker_id: str
    ref: str
    alt: str


@dataclass(frozen=True)
class PvarMatch:
    marker: LrMarker
    variant_idx: int
    pvar_id: str
    pvar_ref: str
    pvar_alt: str


@dataclass(frozen=True)
class PvarScan:
    matches: list[PvarMatch]
    n_variants: int


@dataclass(frozen=True)
class PsamInfo:
    path: Path
    header: tuple[str, ...]
    iid_index: int
    fid_index: int | None
    iids: tuple[str, ...]


@dataclass(frozen=True)
class SampleSelection:
    roster_ids: tuple[str, ...]
    psam_iids: tuple[str, ...]
    raw_indices: tuple[int, ...]
    subset_indices: tuple[int, ...]
    roster_positions_in_subset: tuple[int, ...]


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def file_identity(path: Path) -> dict[str, Any]:
    status = Path(path).stat()
    return {
        "path": str(path),
        "bytes": status.st_size,
        "inode": status.st_ino,
        "mtime_ns": status.st_mtime_ns,
    }


def _absolute_normal(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_absolute():
        raise Refusal(f"{label} must be an absolute path: {path}")
    if os.path.normpath(str(path)) != str(path):
        raise Refusal(
            f"{label} must be normalized (no '.', '..' or repeated separators): {path}"
        )
    return path


def _owned_file(path: Path, label: str) -> Path:
    path = _absolute_normal(path, label)
    if path.is_symlink():
        raise Refusal(f"{label} is a symlink: {path}")
    if not path.exists():
        raise Refusal(f"{label} does not exist: {path}")
    if os.path.realpath(path) != str(path):
        raise Refusal(f"{label} traverses a symlink: {path}")
    status = path.stat()
    if not stat.S_ISREG(status.st_mode):
        raise Refusal(f"{label} is not a regular file: {path}")
    if status.st_uid != os.geteuid():
        raise Refusal(f"{label} is not owned by the current user: {path}")
    return path


def _owned_dir(path: Path, label: str) -> Path:
    path = _absolute_normal(path, label)
    if path.is_symlink():
        raise Refusal(f"{label} is a symlink: {path}")
    if not path.exists():
        raise Refusal(f"{label} does not exist: {path}")
    if os.path.realpath(path) != str(path):
        raise Refusal(f"{label} traverses a symlink: {path}")
    status = path.stat()
    if not stat.S_ISDIR(status.st_mode):
        raise Refusal(f"{label} is not a directory: {path}")
    if status.st_uid != os.geteuid():
        raise Refusal(f"{label} is not owned by the current user: {path}")
    return path


def _ensure_owned_dir(path: Path, label: str) -> Path:
    path = _absolute_normal(path, label)
    if path.is_symlink():
        raise Refusal(f"{label} is a symlink: {path}")
    if path.exists():
        return _owned_dir(path, label)
    parent = path.parent
    _owned_dir(parent, f"{label} parent")
    path.mkdir()
    return _owned_dir(path, label)


def _check_output_location(run_root: Path, output_root: Path) -> tuple[Path, Path]:
    run_root = _owned_dir(run_root, "run root")
    output_root = _absolute_normal(output_root, "output root")
    if output_root == run_root:
        raise Refusal(f"output root must be new and distinct from run root: {output_root}")
    if run_root not in output_root.parents:
        raise Refusal(f"output root must be under the shared run root: {output_root}")
    for name in PROTECTED_RUN_DIRS:
        protected = run_root / name
        if output_root == protected or protected in output_root.parents:
            raise Refusal(f"output root overlaps an LR/CP run directory: {output_root}")
    if output_root.is_symlink():
        raise Refusal(f"output root is a symlink: {output_root}")
    if output_root.exists():
        _owned_dir(output_root, "output root")
    return run_root, output_root


def prepare_new_stage_dir(
    run_root: Path, output_root: Path, stage: str, chrom: str
) -> Path:
    if stage not in {"input", "phase", "cp_input"}:
        raise Refusal(f"unknown output stage: {stage!r}")
    if chrom not in CHROMS:
        raise Refusal(f"unknown chromosome: {chrom!r}")
    run_root, output_root = _check_output_location(run_root, output_root)
    output_root = _ensure_owned_dir(output_root, "output root")
    stage_root = _ensure_owned_dir(output_root / stage, f"stage root {stage}")
    target = stage_root / chrom
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"exclusive output directory already exists: {target}")
    target.mkdir()
    target = _owned_dir(target, "new output directory")
    return target


def _write_text_exclusive(path: Path, text: str) -> None:
    with Path(path).open("x", encoding="utf-8", newline="") as handle:
        handle.write(text)


def _write_json_exclusive(path: Path, payload: dict[str, Any]) -> None:
    with Path(path).open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")


def _write_tsv_exclusive(path: Path, header: Sequence[str], rows: Sequence[Sequence[Any]]) -> None:
    with Path(path).open("x", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(value) for value in row) + "\n")


def _sha_entry(path: Path) -> dict[str, Any]:
    status = path.stat()
    return {
        "path": str(path),
        "bytes": status.st_size,
        "sha256": sha256_file(path),
    }


def _identity_entry(path: Path) -> dict[str, Any]:
    # PGEN/PVAR are multi-GiB.  They are identified by physical file identity
    # instead of re-reading the entire file for a second hash pass.
    return file_identity(path)


def _read_json(path: Path, label: str) -> dict[str, Any]:
    path = _owned_file(path, label)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise Refusal(f"{label} is not valid UTF-8 JSON: {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise Refusal(f"{label} is not a JSON object: {path}")
    return payload


def read_id_list(
    path: Path,
    label: str,
    *,
    expected_count: int,
    expected_sha256: str | None = None,
) -> list[str]:
    path = _owned_file(path, label)
    actual_sha256 = sha256_file(path)
    if expected_sha256 is not None and actual_sha256 != expected_sha256:
        raise Refusal(
            f"{label} SHA-256 mismatch: expected {expected_sha256}, actual {actual_sha256}"
        )
    lines = path.read_text(encoding="utf-8").splitlines()
    if any(line == "" for line in lines):
        raise Refusal(f"{label} contains blank lines: {path}")
    if lines and (
        lines[0].startswith("#") or lines[0].strip().lower() in {"iid", "sample", "id"}
    ):
        raise Refusal(f"{label} must be headerless, one ID per line: {path}")
    if any(not value or any(ch.isspace() for ch in value) for value in lines):
        raise Refusal(f"{label} contains empty, padded or multi-column IDs: {path}")
    if len(lines) != expected_count:
        raise Refusal(f"{label} has {len(lines)} IDs; expected {expected_count}")
    if len(set(lines)) != len(lines):
        raise Refusal(f"{label} contains duplicate IDs: {path}")
    return list(lines)


def load_cl_ids(run_root: Path) -> list[str]:
    return read_id_list(
        Path(run_root) / "cohort_v1" / "cl.ids",
        "cohort_v1/cl.ids",
        expected_count=EXPECTED_CL_SAMPLES,
        expected_sha256=EXPECTED_CL_IDS_SHA256,
    )


def load_lr_ids(run_root: Path) -> list[str]:
    return read_id_list(
        Path(run_root) / "cohort_v1" / "lr.ids",
        "cohort_v1/lr.ids",
        expected_count=EXPECTED_LR_SAMPLES,
        expected_sha256=EXPECTED_LR_IDS_SHA256,
    )


def read_psam(path: Path) -> PsamInfo:
    path = _owned_file(path, "psam")
    with path.open("rt", encoding="utf-8", newline="") as handle:
        header_line = handle.readline().rstrip("\r\n")
        if not header_line.startswith("#"):
            raise Refusal(f"psam header must start with '#': {path}")
        raw_header = header_line.split("\t")
        raw_header[0] = raw_header[0][1:]
        header = tuple(raw_header)
        if "IID" not in header:
            raise Refusal(f"psam header has no IID column: {path}")
        if len(set(header)) != len(header):
            raise Refusal(f"psam header contains duplicate column names: {path}")
        iid_index = header.index("IID")
        fid_index = header.index("FID") if "FID" in header else None
        iids: list[str] = []
        for lineno, line in enumerate(handle, 2):
            line = line.rstrip("\r\n")
            if line == "":
                raise Refusal(f"psam contains a blank line {lineno}: {path}")
            fields = line.split("\t")
            if len(fields) != len(header):
                raise Refusal(
                    f"psam line {lineno} has {len(fields)} fields; expected {len(header)}: {path}"
                )
            iid = fields[iid_index]
            if not iid or any(ch.isspace() for ch in iid):
                raise Refusal(f"psam line {lineno} has an invalid IID: {path}")
            iids.append(iid)
    if not iids:
        raise Refusal(f"psam contains no sample rows: {path}")
    if len(set(iids)) != len(iids):
        raise Refusal(f"psam contains duplicate IIDs: {path}")
    return PsamInfo(
        path=path,
        header=header,
        iid_index=iid_index,
        fid_index=fid_index,
        iids=tuple(iids),
    )


def select_samples(roster_ids: Sequence[str], psam: PsamInfo) -> SampleSelection:
    if len(set(roster_ids)) != len(roster_ids):
        raise Refusal("CL roster contains duplicate IDs")
    by_iid: dict[str, int] = {iid: index for index, iid in enumerate(psam.iids)}
    raw_indices: list[int] = []
    for iid in roster_ids:
        try:
            raw_indices.append(by_iid[iid])
        except KeyError as exc:
            raise Refusal(f"CL roster IID is absent from psam: {iid!r}") from exc
    subset = sorted(raw_indices)
    sorted_position = {raw: position for position, raw in enumerate(subset)}
    roster_positions = [sorted_position[raw] for raw in raw_indices]
    return SampleSelection(
        roster_ids=tuple(roster_ids),
        psam_iids=psam.iids,
        raw_indices=tuple(raw_indices),
        subset_indices=tuple(subset),
        roster_positions_in_subset=tuple(roster_positions),
    )


def load_lr_marker_manifest(run_root: Path, chrom: str) -> dict[str, Any]:
    path = Path(run_root) / "markers_v1" / chrom / "lr.manifest.json"
    manifest = _read_json(path, f"LR marker manifest for {chrom}")
    if manifest.get("status") != "complete":
        raise Refusal(f"LR marker manifest is not complete for {chrom}")
    if manifest.get("chrom") != chrom:
        raise Refusal(f"LR marker manifest chrom mismatch for {chrom}")
    if manifest.get("schema") != "wheat_lr1964_markers.manifest.v1":
        raise Refusal(f"unexpected LR marker manifest schema for {chrom}")
    if manifest.get("n_samples") != EXPECTED_LR_SAMPLES:
        raise Refusal(f"unexpected LR marker manifest sample count for {chrom}")
    if manifest.get("ref_alt_mapping") != "REF=BIM_A2, ALT=BIM_A1":
        raise Refusal(f"unexpected LR marker REF/ALT orientation contract for {chrom}")
    if manifest.get("bed_gt_code") != {
        "0": "1/1",
        "1": "./.",
        "2": "0/1",
        "3": "0/0",
    }:
        raise Refusal(f"unexpected LR marker BED genotype contract for {chrom}")
    if not isinstance(manifest.get("n_selected_markers"), int):
        raise Refusal(f"LR marker manifest has no integer n_selected_markers for {chrom}")
    if not isinstance(manifest.get("outputs"), dict):
        raise Refusal(f"LR marker manifest has no outputs object for {chrom}")
    for name in ("lr.vcf.gz", "lr.map"):
        entry = manifest["outputs"].get(name)
        if not isinstance(entry, dict) or not isinstance(entry.get("sha256"), str):
            raise Refusal(f"LR marker manifest lacks SHA-256 for {name} on {chrom}")
    return manifest


def load_cp_marker_file(path: Path, chrom: str) -> list[LrMarker]:
    path = _owned_file(path, "cp_input_v2 markers.tsv")
    with path.open("rt", encoding="utf-8", newline="") as handle:
        header = handle.readline().rstrip("\r\n")
        if header != "chrom\tpos\tid\tref\talt":
            raise Refusal(f"unexpected cp markers.tsv header: {path}")
        markers: list[LrMarker] = []
        previous_pos: int | None = None
        for lineno, line in enumerate(handle, 2):
            line = line.rstrip("\r\n")
            if line == "":
                raise Refusal(f"blank cp markers.tsv line {lineno}: {path}")
            fields = line.split("\t")
            if len(fields) != 5:
                raise Refusal(f"cp markers.tsv line {lineno} is not 5 columns: {path}")
            row_chrom, pos_text, marker_id, ref, alt = fields
            if row_chrom != chrom:
                raise Refusal(f"cp markers.tsv chrom mismatch at line {lineno}: {path}")
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise Refusal(f"invalid cp marker position at line {lineno}: {path}") from exc
            if pos <= 0 or (previous_pos is not None and pos <= previous_pos):
                raise Refusal(f"cp marker positions are not strictly increasing: {path}")
            previous_pos = pos
            if marker_id != f"{chrom}:{pos}":
                raise Refusal(f"cp marker ID must be chrom:pos at line {lineno}: {path}")
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                raise Refusal(f"cp marker is not a biallelic ACGT site at line {lineno}: {path}")
            markers.append(LrMarker(row_chrom, pos, marker_id, ref, alt))
    if not markers:
        raise Refusal(f"cp markers.tsv contains no markers: {path}")
    return markers


def load_cp_projection(
    run_root: Path,
    chrom: str,
    full_markers: Sequence[LrMarker],
    *,
    expected_lr_samples: int = EXPECTED_LR_SAMPLES,
) -> list[LrMarker]:
    cp_dir = Path(run_root) / "cp_input_v2" / chrom
    cp_markers = load_cp_marker_file(cp_dir / "markers.tsv", chrom)
    full_by_pos = {marker.pos: marker for marker in full_markers}
    for marker in cp_markers:
        full = full_by_pos.get(marker.pos)
        if full is None:
            raise Refusal(f"projection marker is absent from LR markers_v1: {marker.marker_id}")
        if (
            full.chrom != marker.chrom
            or full.marker_id != marker.marker_id
            or full.ref != marker.ref
            or full.alt != marker.alt
        ):
            raise Refusal(f"projection marker differs from LR markers_v1: {marker.marker_id}")

    rec_path = _owned_file(cp_dir / "lr.rec", "cp_input_v2 lr.rec")
    with rec_path.open("rt", encoding="utf-8", newline="") as handle:
        header = handle.readline().rstrip("\r\n")
        if header != "start.pos recom.rate.perbp":
            raise Refusal(f"unexpected lr.rec header: {rec_path}")
        rec_positions: list[int] = []
        previous_rec_pos: int | None = None
        for lineno, line in enumerate(handle, 2):
            line = line.rstrip("\r\n")
            if line == "":
                raise Refusal(f"blank lr.rec line {lineno}: {rec_path}")
            fields = line.split("\t")
            if len(fields) != 2:
                raise Refusal(f"lr.rec line {lineno} is not 2 columns: {rec_path}")
            try:
                pos = int(fields[0])
                rate = float(fields[1])
            except ValueError as exc:
                raise Refusal(f"invalid lr.rec position/rate at line {lineno}: {rec_path}") from exc
            if pos <= 0 or (previous_rec_pos is not None and pos <= previous_rec_pos):
                raise Refusal(f"lr.rec positions are not strictly increasing: {rec_path}")
            if not math.isfinite(rate) or rate < 0:
                raise Refusal(f"invalid lr.rec rate at line {lineno}: {rec_path}")
            previous_rec_pos = pos
            rec_positions.append(pos)
    if len(rec_positions) != len(cp_markers) or rec_positions != [m.pos for m in cp_markers]:
        raise Refusal("lr.rec positions do not equal the cp marker projection")

    phase_path = _owned_file(cp_dir / "lr.phase", "cp_input_v2 lr.phase")
    with phase_path.open("rt", encoding="utf-8", newline="") as handle:
        first = handle.readline().rstrip("\r\n")
        second = handle.readline().rstrip("\r\n")
        third = handle.readline().rstrip("\r\n")
    if first != str(2 * expected_lr_samples):
        raise Refusal(f"cp lr.phase first line is not {2 * expected_lr_samples}: {phase_path}")
    if second != str(len(cp_markers)):
        raise Refusal(f"cp lr.phase site count is not {len(cp_markers)}: {phase_path}")
    if not third.startswith("P "):
        raise Refusal(f"cp lr.phase third line is not a P position line: {phase_path}")
    try:
        phase_positions = [int(value) for value in third[2:].split()]
    except ValueError as exc:
        raise Refusal(f"cp lr.phase has an invalid P position: {phase_path}") from exc
    if phase_positions != [m.pos for m in cp_markers]:
        raise Refusal("cp lr.phase positions do not equal the cp marker projection")
    return cp_markers


def load_lr_markers_and_map(
    vcf_path: Path,
    map_path: Path,
    chrom: str,
    *,
    expected_lr_ids: Sequence[str] | None = None,
    expected_count: int | None = None,
) -> tuple[list[LrMarker], dict[str, Any]]:
    vcf_path = _owned_file(vcf_path, "LR marker VCF")
    map_path = _owned_file(map_path, "LR marker map")
    markers: list[LrMarker] = []
    previous_pos: int | None = None
    reader = lr_phase.VcfReader(vcf_path)
    try:
        header = reader.header_fields
        if header is None or header[:9] != [
            "#CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "QUAL",
            "FILTER",
            "INFO",
            "FORMAT",
        ]:
            raise Refusal(f"unexpected LR marker VCF header columns: {vcf_path}")
        if expected_lr_ids is not None and reader.samples != list(expected_lr_ids):
            raise Refusal(f"LR marker VCF sample order differs from cohort_v1/lr.ids: {vcf_path}")
        width = len(header)
        for lineno, line in enumerate(reader, 1):
            row = line
            if len(row) != width:
                raise Refusal(f"LR marker VCF row width mismatch at record {lineno}: {vcf_path}")
            row_chrom, pos_text, marker_id, ref, alt = row[:5]
            if row_chrom != chrom:
                raise Refusal(f"LR marker VCF chrom mismatch: {vcf_path}")
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise Refusal(f"invalid LR marker position on {chrom}: {pos_text!r}") from exc
            if pos <= 0 or (previous_pos is not None and pos <= previous_pos):
                raise Refusal(f"LR marker positions are not strictly increasing on {chrom}")
            previous_pos = pos
            if marker_id != f"{chrom}:{pos}":
                raise Refusal(f"LR marker ID must be chrom:pos at {chrom}:{pos}")
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                raise Refusal(f"LR marker is not a biallelic ACGT site at {chrom}:{pos}")
            if row[8] != "GT":
                raise Refusal(f"LR marker VCF FORMAT is not GT at {chrom}:{pos}")
            markers.append(LrMarker(chrom, pos, marker_id, ref, alt))
    finally:
        reader.close()
    if expected_count is not None and len(markers) != expected_count:
        raise Refusal(
            f"LR marker count on {chrom} is {len(markers)}; expected {expected_count}"
        )

    with map_path.open("rt", encoding="utf-8", newline="") as handle:
        map_rows: list[tuple[str, str, float, int]] = []
        previous_cm: float | None = None
        for lineno, line in enumerate(handle, 1):
            stripped = line.rstrip("\r\n")
            if stripped == "":
                raise Refusal(f"blank LR marker map line {lineno}: {map_path}")
            fields = stripped.split()
            if len(fields) != 4:
                raise Refusal(f"LR marker map line {lineno} is not 4 columns: {map_path}")
            mchrom, marker_id, cm_text, bp_text = fields
            try:
                cm = float(cm_text)
                bp = int(bp_text)
            except ValueError as exc:
                raise Refusal(f"invalid LR marker map cM/bp at line {lineno}") from exc
            if not math.isfinite(cm):
                raise Refusal(f"non-finite LR marker map cM at line {lineno}")
            if previous_cm is not None and cm < previous_cm:
                raise Refusal(f"LR marker map cM is not nondecreasing: {map_path}")
            previous_cm = cm
            map_rows.append((mchrom, marker_id, cm, bp))
    if len(map_rows) != len(markers):
        raise Refusal(f"LR marker map row count differs from marker VCF on {chrom}")
    for marker, (mchrom, marker_id, _cm, bp) in zip(markers, map_rows):
        if mchrom != chrom or marker_id != marker.marker_id or bp != marker.pos:
            raise Refusal(f"LR marker map identity differs from marker VCF on {chrom}")

    first = markers[0] if markers else None
    last = markers[-1] if markers else None
    stats = {
        "n_markers": len(markers),
        "n_lr_samples": len(reader.samples or []),
        "vcf_sha256": sha256_file(vcf_path),
        "map_sha256": sha256_file(map_path),
        "first_marker": None
        if first is None
        else {"id": first.marker_id, "pos": first.pos, "ref": first.ref, "alt": first.alt},
        "last_marker": None
        if last is None
        else {"id": last.marker_id, "pos": last.pos, "ref": last.ref, "alt": last.alt},
    }
    return markers, stats


def _marker_shape(marker: LrMarker, chrom: str) -> None:
    if marker.chrom != chrom:
        raise Refusal(f"marker chrom mismatch: {marker.marker_id}")
    if marker.pos <= 0 or marker.marker_id != f"{chrom}:{marker.pos}":
        raise Refusal(f"invalid marker position/ID: {marker.marker_id}")
    if (
        len(marker.ref) != 1
        or len(marker.alt) != 1
        or marker.ref not in "ACGT"
        or marker.alt not in "ACGT"
        or marker.ref == marker.alt
    ):
        raise Refusal(f"marker is not a biallelic ACGT site: {marker.marker_id}")


def scan_pvar_matches(
    pvar_path: Path, chrom: str, markers: Sequence[LrMarker]
) -> PvarScan:
    pvar_path = _owned_file(pvar_path, "v4_filtered pvar")
    markers = list(markers)
    if not markers:
        raise Refusal("cannot match an empty marker set")
    for index, marker in enumerate(markers):
        _marker_shape(marker, chrom)
        if index and marker.pos <= markers[index - 1].pos:
            raise Refusal("LR marker positions must be strictly increasing before pvar matching")

    matches: list[PvarMatch | None] = [None] * len(markers)
    mi = 0
    candidate_count = 0
    candidate_multiallelic = False
    candidate_row: tuple[int, str, str, str] | None = None
    pvar_variant_ct = 0
    previous_pos: int | None = None

    def finalize_current() -> None:
        nonlocal candidate_count, candidate_multiallelic, candidate_row
        if mi >= len(markers):
            return
        marker = markers[mi]
        if candidate_count == 0:
            raise Refusal(
                f"no exact marker record in pvar for {marker.marker_id} ({marker.ref}/{marker.alt})"
            )
        if candidate_count != 1:
            raise Refusal(
                f"ambiguous same-position marker records for {marker.marker_id}: {candidate_count}"
            )
        if candidate_multiallelic or candidate_row is None:
            raise Refusal(
                f"target marker has a multiallelic pvar record and cannot be matched uniquely: "
                f"{marker.marker_id}"
            )
        variant_idx, pvar_id, ref, alt = candidate_row
        matches[mi] = PvarMatch(
            marker=marker,
            variant_idx=variant_idx,
            pvar_id=pvar_id,
            pvar_ref=ref,
            pvar_alt=alt,
        )
        candidate_count = 0
        candidate_multiallelic = False
        candidate_row = None

    with pvar_path.open("rt", encoding="utf-8", newline="") as handle:
        header_fields: list[str] | None = None
        for raw_line in handle:
            if raw_line.startswith("##"):
                continue
            header_fields = raw_line.rstrip("\r\n").split("\t")
            break
        if header_fields is None:
            raise Refusal(f"pvar has no header: {pvar_path}")
        if header_fields[:6] != ["#CHROM", "POS", "ID", "REF", "ALT", "INFO"]:
            raise Refusal(f"unexpected pvar header: {pvar_path}")
        for lineno, raw_line in enumerate(handle, 2):
            if raw_line.startswith("#"):
                raise Refusal(f"unexpected header line in pvar after records: {pvar_path}")
            line = raw_line.rstrip("\r\n")
            if line == "":
                raise Refusal(f"blank pvar line {lineno}: {pvar_path}")
            fields = line.split("\t")
            if len(fields) < 6:
                raise Refusal(f"pvar line {lineno} has fewer than 6 columns: {pvar_path}")
            row_chrom, pos_text, pvar_id, ref, alt = fields[:5]
            if row_chrom != chrom:
                raise Refusal(f"pvar chrom mismatch at line {lineno}: {pvar_path}")
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise Refusal(f"invalid pvar position at line {lineno}: {pvar_path}") from exc
            if pos <= 0:
                raise Refusal(f"non-positive pvar position at line {lineno}: {pvar_path}")
            if previous_pos is not None and pos < previous_pos:
                raise Refusal(f"pvar positions are not sorted at line {lineno}: {pvar_path}")
            previous_pos = pos

            variant_idx = pvar_variant_ct
            pvar_variant_ct += 1

            while mi < len(markers) and markers[mi].pos < pos:
                finalize_current()
                mi += 1

            if mi < len(markers) and markers[mi].pos == pos:
                marker = markers[mi]
                alt_values = alt.split(",")
                if ref == marker.ref and marker.alt in alt_values:
                    candidate_count += 1
                    if len(alt_values) != 1:
                        candidate_multiallelic = True
                    elif candidate_row is None:
                        candidate_row = (variant_idx, pvar_id, ref, alt)

        while mi < len(markers):
            finalize_current()
            mi += 1

    if any(match is None for match in matches):
        raise Refusal(f"some markers were not matched in pvar for {chrom}")
    return PvarScan(matches=[m for m in matches if m is not None], n_variants=pvar_variant_ct)


def load_pgenlib() -> Any:
    try:
        return importlib.import_module("pgenlib")
    except Exception as exc:
        raise Refusal(
            "pgenlib is required for PGEN genotype reads but is not importable; "
            "install pgenlib before executing input/phase/convert"
        ) from exc


def _import_numpy() -> Any:
    try:
        import numpy as np
    except Exception as exc:
        raise Refusal("numpy is required for PGEN sample-subset reads") from exc
    return np


@contextlib.contextmanager
def open_pgen(
    pgen_path: Path,
    selection: SampleSelection,
    *,
    pgen_module: Any | None = None,
    expected_variant_ct: int | None = None,
) -> Iterator[Any]:
    pgen_path = _owned_file(pgen_path, "pgen")
    module = load_pgenlib() if pgen_module is None else pgen_module
    np = _import_numpy()
    if list(selection.subset_indices) != sorted(set(selection.subset_indices)):
        raise Refusal("pgenlib sample_subset must be sorted unique indexes")
    if len(selection.subset_indices) != len(selection.roster_ids):
        raise Refusal("sample subset length differs from the roster length")
    if expected_variant_ct is None:
        raise Refusal("pgenlib variant_ct must be supplied before opening PGEN")
    sample_subset = np.ascontiguousarray(
        np.asarray(selection.subset_indices, dtype=np.uint32)
    )
    try:
        # Validated local LR/PGEN method: pass raw_sample_ct from PSAM and
        # variant_ct from PVAR.  sample_subset is the strictly increasing,
        # contiguous uint32 subset of PSAM 0-based indexes; selected rows need
        # not be adjacent.  read() returns results in this subset order.
        reader = module.PgenReader(
            str(pgen_path).encode("utf-8"),
            raw_sample_ct=len(selection.psam_iids),
            variant_ct=expected_variant_ct,
            sample_subset=sample_subset,
        )
    except Exception as exc:
        raise Refusal(f"pgenlib could not open {pgen_path}: {exc}") from exc
    try:
        if reader.get_raw_sample_ct() != len(selection.psam_iids):
            raise Refusal(
                f"PGEN raw sample count differs from psam rows: {pgen_path}"
            )
        if expected_variant_ct is not None and reader.get_variant_ct() != expected_variant_ct:
            raise Refusal(
                f"PGEN variant count {reader.get_variant_ct()} differs from pvar "
                f"variant count {expected_variant_ct}: {pgen_path}"
            )
        phase_present = reader.hardcall_phase_present()
        if phase_present:
            raise Refusal(
                "PGEN already has phased hardcalls; CL-independent phasing refuses to "
                f"discard that phase information: {pgen_path}"
            )
        yield reader
    finally:
        close = getattr(reader, "close", None)
        if callable(close):
            close()


def read_alt_dosages(
    reader: Any, selection: SampleSelection, variant_idx: int
) -> list[int | None]:
    if variant_idx < 0:
        raise Refusal(f"negative variant index: {variant_idx}")
    np = _import_numpy()
    if "read" not in dir(reader):
        raise Refusal("pgenlib reader does not expose read()")
    dosages = np.empty(len(selection.subset_indices), dtype=np.int32)
    try:
        # Local LR-validated API.  allele_idx=1 returns ALT dosage in subset
        # order as int32; missing is -9.  It does not use sample adjacency.
        reader.read(variant_idx, dosages, allele_idx=1)
    except Exception as exc:
        raise Refusal(
            f"pgenlib read failed for variant index {variant_idx}: {exc}"
        ) from exc
    if dosages.shape != (len(selection.subset_indices),):
        raise Refusal("pgenlib returned an unexpected dosage buffer shape")
    result: list[int | None] = []
    # read() results are in sorted PSAM-subset order.  The frozen CL roster
    # may be in any order, so explicitly reorder every result to roster order.
    for subset_pos in selection.roster_positions_in_subset:
        value = int(dosages[subset_pos])
        if value == -9:
            result.append(None)
        elif value in (0, 1, 2):
            result.append(value)
        else:
            raise Refusal(
                f"unexpected ALT dosage {value} at variant index {variant_idx}; "
                "a selected target must be biallelic"
            )
    return result


def _gt_from_dosage(dosage: int | None) -> str:
    if dosage is None:
        return "./."
    if dosage not in DOSAGE_TO_GT:
        raise Refusal(f"invalid diploid dosage: {dosage!r}")
    return DOSAGE_TO_GT[dosage]


def write_unphased_beagle_vcf(
    path: Path,
    markers: Sequence[LrMarker],
    matches: Sequence[PvarMatch],
    selection: SampleSelection,
    reader: Any,
) -> dict[str, Any]:
    path = _absolute_normal(path, "Beagle input VCF")
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"exclusive Beagle input VCF already exists: {path}")
    if len(markers) != len(matches):
        raise Refusal("marker count differs from pvar match count")
    header = (
        "##fileformat=VCFv4.2\n"
        "##source=wheat_cl1576_prepare.py\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(selection.roster_ids)
        + "\n"
    )
    counts: dict[str, Any] = {
        "sites": 0,
        "samples": len(selection.roster_ids),
        "cells": 0,
        "known_cells": 0,
        "missing_cells": 0,
        "genotype_counts": {"0/0": 0, "0/1": 0, "1/1": 0, "./.": 0},
        "dosage_counts": {"0": 0, "1": 0, "2": 0},
    }
    with path.open("xb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as output:
            output.write(header.encode("utf-8"))
            for marker, match in zip(markers, matches):
                if match.marker != marker:
                    raise Refusal(f"pvar match does not belong to marker {marker.marker_id}")
                dosages = read_alt_dosages(reader, selection, match.variant_idx)
                genotypes: list[str] = []
                for dosage in dosages:
                    genotype = _gt_from_dosage(dosage)
                    genotypes.append(genotype)
                    counts["genotype_counts"][genotype] += 1
                    if dosage is None:
                        counts["missing_cells"] += 1
                    else:
                        counts["known_cells"] += 1
                        counts["dosage_counts"][str(dosage)] += 1
                record = "\t".join(
                    [
                        marker.chrom,
                        str(marker.pos),
                        marker.marker_id,
                        marker.ref,
                        marker.alt,
                        ".",
                        ".",
                        ".",
                        "GT",
                        *genotypes,
                    ]
                )
                output.write((record + "\n").encode("utf-8"))
                counts["sites"] += 1
                counts["cells"] += len(genotypes)
    return counts


def _check_vcf_header_and_samples(
    reader: lr_phase.VcfReader,
    selection: SampleSelection,
    path: Path,
    *,
    unphased: bool,
) -> None:
    header = reader.header_fields
    expected = [
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "QUAL",
        "FILTER",
        "INFO",
        "FORMAT",
    ]
    if header is None or header[:9] != expected:
        raise Refusal(f"unexpected VCF header columns: {path}")
    if len(header) != 9 + len(selection.roster_ids):
        raise Refusal(f"VCF header width does not match the CL roster: {path}")
    if reader.samples != list(selection.roster_ids):
        raise Refusal(f"VCF sample order differs from the CL roster: {path}")
    if header[8] != "FORMAT":
        raise Refusal(f"VCF column 9 is not FORMAT: {path}")
    _ = unphased


def _check_record(
    row: list[str], match: PvarMatch, width: int, path: Path
) -> None:
    if len(row) != width:
        raise Refusal(f"VCF record width mismatch at {match.marker.marker_id}: {path}")
    marker = match.marker
    if (
        row[0] != marker.chrom
        or row[1] != str(marker.pos)
        or row[2] != marker.marker_id
        or row[3] != marker.ref
        or row[4] != marker.alt
    ):
        raise Refusal(f"VCF marker differs from the frozen LR marker: {marker.marker_id}: {path}")
    if row[8].split(":")[0] != "GT":
        raise Refusal(f"VCF FORMAT is not GT at {marker.marker_id}: {path}")


def verify_unphased_beagle_vcf(
    path: Path,
    matches: Sequence[PvarMatch],
    selection: SampleSelection,
    reader: Any,
) -> dict[str, Any]:
    path = _owned_file(path, "Beagle input VCF")
    counts: dict[str, Any] = {
        "sites": 0,
        "samples": len(selection.roster_ids),
        "cells": 0,
        "known_cells": 0,
        "missing_cells": 0,
        "genotype_counts": {"0/0": 0, "0/1": 0, "1/1": 0, "./.": 0},
        "dosage_counts": {"0": 0, "1": 0, "2": 0},
        "known_dosage_mismatches": 0,
    }
    vcf_reader = lr_phase.VcfReader(path)
    try:
        _check_vcf_header_and_samples(vcf_reader, selection, path, unphased=True)
        width = 9 + len(selection.roster_ids)
        iterator = iter(vcf_reader)
        for match in matches:
            try:
                row = next(iterator)
            except StopIteration as exc:
                raise Refusal(f"Beagle input VCF is truncated: {path}") from exc
            _check_record(row, match, width, path)
            dosages = read_alt_dosages(reader, selection, match.variant_idx)
            for expected, gt in zip(dosages, row[9:]):
                if gt not in GT_TO_DOSAGE:
                    raise Refusal(f"unexpected unphased GT {gt!r} in Beagle input: {path}")
                observed = GT_TO_DOSAGE[gt]
                if observed != expected:
                    counts["known_dosage_mismatches"] += 1
                    raise Refusal(
                        f"Beagle input dosage mismatch at {match.marker.marker_id}: "
                        f"PGEN {expected!r}, VCF {gt!r}"
                    )
                counts["genotype_counts"][gt] += 1
                if expected is None:
                    counts["missing_cells"] += 1
                else:
                    counts["known_cells"] += 1
                    counts["dosage_counts"][str(expected)] += 1
                counts["cells"] += 1
            counts["sites"] += 1
        try:
            next(iterator)
        except StopIteration:
            pass
        else:
            raise Refusal(f"Beagle input VCF has extra records: {path}")
    finally:
        vcf_reader.close()
    if counts["known_dosage_mismatches"]:
        raise Refusal("Beagle input VCF is not a lossless copy of the original GT")
    return counts


def write_marker_index(
    path: Path,
    markers: Sequence[LrMarker],
    matches: Sequence[PvarMatch],
) -> None:
    if len(markers) != len(matches):
        raise Refusal("marker count differs from pvar match count")
    rows: list[list[Any]] = []
    previous_variant = -1
    for marker, match in zip(markers, matches):
        if match.marker != marker:
            raise Refusal(f"marker index match does not belong to marker {marker.marker_id}")
        if match.variant_idx <= previous_variant:
            raise Refusal("marker index variant indexes are not strictly increasing")
        previous_variant = match.variant_idx
        rows.append(
            [
                marker.chrom,
                marker.pos,
                marker.marker_id,
                marker.ref,
                marker.alt,
                match.variant_idx,
                match.pvar_id,
                match.pvar_ref,
                match.pvar_alt,
            ]
        )
    _write_tsv_exclusive(path, MARKER_INDEX_HEADER, rows)


def read_marker_index(path: Path) -> list[PvarMatch]:
    path = _owned_file(path, "marker index")
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        raise Refusal(f"marker index is empty: {path}")
    if lines[0].split("\t") != list(MARKER_INDEX_HEADER):
        raise Refusal(f"unexpected marker index header: {path}")
    matches: list[PvarMatch] = []
    previous_pos: int | None = None
    previous_variant = -1
    for lineno, line in enumerate(lines[1:], 2):
        fields = line.split("\t")
        if len(fields) != len(MARKER_INDEX_HEADER):
            raise Refusal(f"marker index line {lineno} has the wrong width: {path}")
        chrom, pos_text, marker_id, ref, alt, idx_text, pvar_id, pvar_ref, pvar_alt = fields
        try:
            pos = int(pos_text)
            variant_idx = int(idx_text)
        except ValueError as exc:
            raise Refusal(f"invalid marker index numeric field at line {lineno}: {path}") from exc
        marker = LrMarker(chrom, pos, marker_id, ref, alt)
        _marker_shape(marker, marker.chrom)
        if previous_pos is not None and pos <= previous_pos:
            raise Refusal(f"marker index positions are not strictly increasing: {path}")
        previous_pos = pos
        if variant_idx <= previous_variant:
            raise Refusal(f"marker index variant indexes are not strictly increasing: {path}")
        previous_variant = variant_idx
        if pvar_ref != marker.ref or pvar_alt != marker.alt:
            raise Refusal(f"marker index pvar ref/alt differs from the marker at line {lineno}: {path}")
        matches.append(
            PvarMatch(
                marker=marker,
                variant_idx=variant_idx,
                pvar_id=pvar_id,
                pvar_ref=pvar_ref,
                pvar_alt=pvar_alt,
            )
        )
    if not matches:
        raise Refusal(f"marker index contains no markers: {path}")
    return matches


def validate_phase_vcf(
    path: Path,
    matches: Sequence[PvarMatch],
    selection: SampleSelection,
    reader: Any,
) -> dict[str, Any]:
    path = _owned_file(path, "phased VCF")
    n_samples = len(selection.roster_ids)
    counts: dict[str, Any] = {
        "sites": 0,
        "samples": n_samples,
        "cells": 0,
        "known_cells": 0,
        "known_cells_missing": 0,
        "known_dosage_mismatches": 0,
        "fully_phased_violations": 0,
        "unphased_called": 0,
        "pre": {
            "genotype_counts": {"0/0": 0, "0/1": 0, "1/1": 0, "./.": 0},
            "known_cells": 0,
            "missing_cells": 0,
        },
        "post": {
            "phased_genotype_counts": {"0|0": 0, "0|1": 0, "1|0": 0, "1|1": 0},
            "missing_cells": 0,
            "original_missing_preserved": 0,
            "original_missing_imputed": 0,
            "known_het_cells": 0,
            "known_het_retained": 0,
        },
    }
    vcf_reader = lr_phase.VcfReader(path)
    try:
        _check_vcf_header_and_samples(vcf_reader, selection, path, unphased=False)
        width = 9 + n_samples
        iterator = iter(vcf_reader)
        for match in matches:
            try:
                row = next(iterator)
            except StopIteration as exc:
                raise Refusal(f"phased VCF is truncated: {path}") from exc
            _check_record(row, match, width, path)
            dosages = read_alt_dosages(reader, selection, match.variant_idx)
            for pre, gt_field in zip(dosages, row[9:]):
                gt = gt_field.split(":")[0]
                pre_label = _gt_from_dosage(pre)
                counts["pre"]["genotype_counts"][pre_label] += 1
                if pre is None:
                    counts["pre"]["missing_cells"] += 1
                else:
                    counts["pre"]["known_cells"] += 1

                if pre is not None:
                    counts["known_cells"] += 1
                    if pre == 1:
                        counts["post"]["known_het_cells"] += 1

                if gt in ("./.", ".|."):
                    out_dosage: int | None = None
                    out_missing = True
                else:
                    if len(gt) != 3 or gt[1] not in ("|", "/"):
                        raise Refusal(f"invalid phased GT {gt!r} at {match.marker.marker_id}: {path}")
                    if gt[0] not in "01" or gt[2] not in "01":
                        raise Refusal(f"invalid phased alleles {gt!r} at {match.marker.marker_id}: {path}")
                    if gt[1] == "/":
                        counts["unphased_called"] += 1
                        raise Refusal(
                            f"called unphased GT {gt!r} at {match.marker.marker_id}: {path}"
                        )
                    out_dosage = int(gt[0]) + int(gt[2])
                    out_missing = False
                    counts["post"]["phased_genotype_counts"][gt] += 1

                if out_missing:
                    counts["fully_phased_violations"] += 1
                    counts["post"]["missing_cells"] += 1
                    if pre is None:
                        counts["post"]["original_missing_preserved"] += 1
                    else:
                        counts["known_cells_missing"] += 1
                elif pre is None:
                    counts["post"]["original_missing_imputed"] += 1

                if pre is None:
                    pass
                elif out_missing or out_dosage != pre:
                    counts["known_dosage_mismatches"] += 1
                else:
                    if pre == 1:
                        counts["post"]["known_het_retained"] += 1

                counts["cells"] += 1
            counts["sites"] += 1
        try:
            next(iterator)
        except StopIteration:
            pass
        else:
            raise Refusal(f"phased VCF has extra records: {path}")
    finally:
        vcf_reader.close()

    if (
        counts["unphased_called"]
        or counts["known_cells_missing"]
        or counts["known_dosage_mismatches"]
        or counts["fully_phased_violations"]
    ):
        raise Refusal(
            "phased VCF failed the original-GT dosage/phase check: "
            f"unphased_called={counts['unphased_called']}, "
            f"known_cells_missing={counts['known_cells_missing']}, "
            f"known_dosage_mismatches={counts['known_dosage_mismatches']}, "
            f"fully_phased_violations={counts['fully_phased_violations']}"
        )
    return counts


def chunk_bounds(n_samples: int, chunk_size: int = CHUNK_SIZE) -> list[tuple[int, int]]:
    if n_samples <= 0 or chunk_size <= 0:
        raise Refusal("chunk_bounds requires positive sample count and chunk size")
    return [
        (start, min(start + chunk_size, n_samples))
        for start in range(0, n_samples, chunk_size)
    ]


def write_cp_chunks(
    phase_vcf: Path,
    matches: Sequence[PvarMatch],
    markers: Sequence[LrMarker],
    selection: SampleSelection,
    out_dir: Path,
    *,
    chunk_size: int = CHUNK_SIZE,
) -> dict[str, Any]:
    out_dir = _owned_dir(out_dir, "cp output directory")
    if chunk_size != CHUNK_SIZE:
        raise Refusal(f"CL1576 chunk size is fixed at {CHUNK_SIZE}, got {chunk_size}")
    if not markers:
        raise Refusal("CP projection is empty")

    full_positions = {match.marker.pos: match.marker for match in matches}
    cp_positions: set[int] = set()
    previous_cp_pos: int | None = None
    for marker in markers:
        _marker_shape(marker, marker.chrom)
        if previous_cp_pos is not None and marker.pos <= previous_cp_pos:
            raise Refusal("CP projection markers are not strictly increasing")
        previous_cp_pos = marker.pos
        full = full_positions.get(marker.pos)
        if full is None or full != marker:
            raise Refusal(f"CP projection marker is absent from the full marker list: {marker.marker_id}")
        if marker.pos in cp_positions:
            raise Refusal(f"duplicate CP projection marker position: {marker.pos}")
        cp_positions.add(marker.pos)

    n_samples = len(selection.roster_ids)
    n_cp = len(markers)
    rows: list[list[bytearray]] = [[bytearray(n_cp), bytearray(n_cp)] for _ in range(n_samples)]
    cp_index = 0
    vcf_reader = lr_phase.VcfReader(phase_vcf)
    try:
        _check_vcf_header_and_samples(vcf_reader, selection, phase_vcf, unphased=False)
        width = 9 + n_samples
        iterator = iter(vcf_reader)
        for match in matches:
            try:
                row = next(iterator)
            except StopIteration as exc:
                raise Refusal(f"phased VCF is truncated while selecting CP markers: {phase_vcf}") from exc
            _check_record(row, match, width, phase_vcf)
            is_cp = False
            if cp_index < n_cp and markers[cp_index].pos == match.marker.pos:
                is_cp = True
                if markers[cp_index] != match.marker:
                    raise Refusal(f"CP projection marker differs from phased VCF at {match.marker.marker_id}")
            elif cp_index < n_cp and markers[cp_index].pos < match.marker.pos:
                raise Refusal(f"CP projection marker is absent from phased VCF: {markers[cp_index].marker_id}")
            if is_cp:
                for sample_idx, gt_field in enumerate(row[9:]):
                    first = rows[sample_idx][0]
                    second = rows[sample_idx][1]
                    gt = gt_field.split(":")[0]
                    if len(gt) == 3 and gt[1] == "|" and gt[0] in "01" and gt[2] in "01":
                        first[cp_index] = ord(gt[0])
                        second[cp_index] = ord(gt[2])
                    else:
                        raise Refusal(
                            f"non-phased or missing GT in CP extraction at "
                            f"{match.marker.marker_id}: {gt!r}"
                        )
                cp_index += 1
        try:
            next(iterator)
        except StopIteration:
            pass
        else:
            raise Refusal(f"phased VCF has extra records during CP extraction: {phase_vcf}")
        if cp_index != n_cp:
            raise Refusal(f"CP projection is incomplete after reading phased VCF: {cp_index}/{n_cp}")
    finally:
        vcf_reader.close()

    positions = " ".join(str(marker.pos) for marker in markers)
    chunks: list[dict[str, Any]] = []
    for chunk_index, (start, end) in enumerate(chunk_bounds(n_samples, chunk_size), 1):
        chunk_dir = out_dir / f"chunk_{chunk_index:04d}"
        if chunk_dir.exists() or chunk_dir.is_symlink():
            raise FileExistsError(f"exclusive CP chunk directory already exists: {chunk_dir}")
        chunk_dir.mkdir()
        phase_path = chunk_dir / "cl.phase"
        ids_path = chunk_dir / "cl.ids"
        with phase_path.open("xb") as handle:
            handle.write(f"{2 * (end - start)}\n".encode("ascii"))
            handle.write(f"{n_cp}\n".encode("ascii"))
            handle.write(("P " + positions + "\n").encode("ascii"))
            for sample_idx in range(start, end):
                handle.write(bytes(rows[sample_idx][0]) + b"\n")
                handle.write(bytes(rows[sample_idx][1]) + b"\n")
        ids_text = "".join(
            f"{iid}\t{iid}\t1\n" for iid in selection.roster_ids[start:end]
        )
        with ids_path.open("x", encoding="utf-8", newline="") as handle:
            handle.write(ids_text)
        chunks.append(
            {
                "index": chunk_index,
                "directory": str(chunk_dir),
                "start": start,
                "end": end,
                "samples": end - start,
                "phase": _sha_entry(phase_path),
                "ids": _sha_entry(ids_path),
            }
        )
    return {
        "n_samples": n_samples,
        "n_markers": n_cp,
        "chunk_size": chunk_size,
        "n_chunks": len(chunks),
        "chunks": chunks,
    }


def verify_global_contracts(run_root: Path) -> dict[str, Any]:
    run_root = _owned_dir(run_root, "run root")
    cl_ids = load_cl_ids(run_root)
    lr_ids = load_lr_ids(run_root)
    lr_counts: dict[str, int] = {}
    cp_counts: dict[str, int] = {}
    for chrom in CHROMS:
        manifest = load_lr_marker_manifest(run_root, chrom)
        count = manifest["n_selected_markers"]
        if not isinstance(count, int) or count <= 0:
            raise Refusal(f"invalid LR marker count for {chrom}")
        lr_counts[chrom] = count
        cp_markers = load_cp_marker_file(
            run_root / "cp_input_v2" / chrom / "markers.tsv", chrom
        )
        cp_counts[chrom] = len(cp_markers)
    total_lr = sum(lr_counts.values())
    total_cp = sum(cp_counts.values())
    if total_lr != EXPECTED_LR_MARKERS_TOTAL:
        raise Refusal(
            f"sum of LR marker counts is {total_lr}; expected {EXPECTED_LR_MARKERS_TOTAL}"
        )
    if total_cp != EXPECTED_CP_MARKERS_TOTAL:
        raise Refusal(
            f"sum of CP marker counts is {total_cp}; expected {EXPECTED_CP_MARKERS_TOTAL}"
        )
    return {
        "cl_samples": len(cl_ids),
        "cl_ids_sha256": EXPECTED_CL_IDS_SHA256,
        "lr_samples": len(lr_ids),
        "lr_ids_sha256": EXPECTED_LR_IDS_SHA256,
        "lr_marker_counts": lr_counts,
        "total_lr_markers": total_lr,
        "cp_marker_counts": cp_counts,
        "total_cp_markers": total_cp,
    }


def beagle_argv(
    java: Path,
    jar: Path,
    input_vcf: Path,
    map_path: Path,
    prefix: Path,
    seed: int,
) -> list[str]:
    return lr_phase.beagle_argv(java, jar, input_vcf, map_path, prefix, seed)


def _check_toolchain(java: Path, jar: Path) -> dict[str, Any]:
    java = _absolute_normal(java, "Java executable")
    jar = _owned_file(jar, "Beagle jar")
    jar_sha256 = sha256_file(jar)
    if jar_sha256 != DEFAULT_BEAGLE_SHA256:
        raise Refusal(
            "Beagle jar SHA-256 differs from the LR production Beagle 5.4 jar: "
            f"{jar_sha256} != {DEFAULT_BEAGLE_SHA256}"
        )
    if not java.exists():
        raise Refusal(f"Java executable does not exist: {java}")
    resolved_java = Path(os.path.realpath(java))
    if not resolved_java.is_file():
        raise Refusal(f"resolved Java executable is not a file: {resolved_java}")
    if resolved_java.stat().st_uid != os.geteuid():
        raise Refusal(f"resolved Java executable is not owned by the current user: {resolved_java}")
    if not os.access(resolved_java, os.X_OK):
        raise Refusal(f"Java executable is not executable: {resolved_java}")
    return {
        "java_path": str(java),
        "java_realpath": str(resolved_java),
        "java_sha256": sha256_file(resolved_java),
        "beagle_jar_path": str(jar),
        "beagle_jar_sha256": jar_sha256,
    }


def _script_identity() -> dict[str, Any]:
    path = Path(__file__).resolve()
    return {"path": str(path), "sha256": sha256_file(path)}


def _pgenlib_identity(module: Any | None = None) -> dict[str, Any]:
    module = load_pgenlib() if module is None else module
    path = getattr(module, "__file__", None)
    info: dict[str, Any] = {
        "version": getattr(module, "__version__", None),
        "file": None,
        "sha256": None,
    }
    if path:
        resolved = Path(os.path.realpath(path))
        if resolved.is_file():
            info["file"] = str(resolved)
            info["sha256"] = sha256_file(resolved)
    return info


def _check_seed(seed: int) -> None:
    if seed != SEED:
        raise Refusal(f"CL phasing seed is fixed to the LR seed {SEED}, got {seed}")


def _check_timeout(timeout_seconds: int) -> None:
    if timeout_seconds <= 0:
        raise Refusal(f"timeout must be positive, got {timeout_seconds}")


def _input_context(
    run_root: Path,
    chrom: str,
    v4_root: Path,
) -> dict[str, Any]:
    run_root = _owned_dir(run_root, "run root")
    v4_root = _owned_dir(v4_root, "v4_filtered directory")
    contracts = verify_global_contracts(run_root)
    lr_ids = load_lr_ids(run_root)
    manifest = load_lr_marker_manifest(run_root, chrom)
    markers, marker_stats = load_lr_markers_and_map(
        run_root / "markers_v1" / chrom / "lr.vcf.gz",
        run_root / "markers_v1" / chrom / "lr.map",
        chrom,
        expected_lr_ids=lr_ids,
        expected_count=manifest["n_selected_markers"],
    )
    for filename, actual_sha in (
        ("lr.vcf.gz", marker_stats["vcf_sha256"]),
        ("lr.map", marker_stats["map_sha256"]),
    ):
        expected_sha = manifest["outputs"][filename]["sha256"]
        if expected_sha != actual_sha:
            raise Refusal(
                f"LR marker {filename} SHA-256 differs from its manifest on {chrom}"
            )
    cl_ids = load_cl_ids(run_root)
    pgen_path = v4_root / f"{chrom}.plink2.pgen"
    pvar_path = v4_root / f"{chrom}.plink2.pvar"
    psam_path = v4_root / f"{chrom}.plink2.psam"
    for path, label in (
        (pgen_path, "v4 pgen"),
        (pvar_path, "v4 pvar"),
        (psam_path, "v4 psam"),
    ):
        _owned_file(path, label)
    psam = read_psam(psam_path)
    selection = select_samples(cl_ids, psam)
    pvar_scan = scan_pvar_matches(pvar_path, chrom, markers)
    return {
        "contracts": contracts,
        "lr_ids": lr_ids,
        "cl_ids": cl_ids,
        "marker_manifest": manifest,
        "markers": markers,
        "matches": pvar_scan.matches,
        "pvar_variants": pvar_scan.n_variants,
        "marker_stats": marker_stats,
        "psam": psam,
        "selection": selection,
        "pgen_path": pgen_path,
        "pvar_path": pvar_path,
        "psam_path": psam_path,
        "v4_root": v4_root,
    }


def plan_input(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    *,
    output_root: Path,
    java: Path,
    jar: Path,
    seed: int,
    timeout_seconds: int,
) -> dict[str, Any]:
    _check_seed(seed)
    _check_timeout(timeout_seconds)
    context = _input_context(run_root, chrom, v4_root)
    output_root = output_root if output_root is not None else run_root / OUTPUT_NAME
    run_root, output_root = _check_output_location(run_root, output_root)
    _require_absent(output_root / "input" / chrom, "input output directory")
    toolchain = _check_toolchain(java, jar)
    availability = True
    availability_error = None
    pgen_module: Any | None = None
    try:
        pgen_module = load_pgenlib()
    except Refusal as exc:
        availability = False
        availability_error = str(exc)
    phase_prefix = output_root / "phase" / chrom / "cl"
    input_vcf = output_root / "input" / chrom / "cl.unphased.vcf.gz"
    arrow = beagle_argv(java, jar, input_vcf, run_root / "markers_v1" / chrom / "lr.map", phase_prefix, seed)
    return {
        "stage": "input",
        "chrom": chrom,
        "ready": availability,
        "ready_detail": availability_error,
        "output_root": str(output_root),
        "software": {
            "script": _script_identity(),
            "pgenlib": _pgenlib_identity(pgen_module) if pgen_module is not None else None,
        },
        "marker_count": len(context["markers"]),
        "pvar_variant_count": context["pvar_variants"],
        "pvar_match_method": "streaming exact unique (CHROM,POS,REF,ALT); no flip; no CL MAF",
        "cl_sample_count": len(context["cl_ids"]),
        "lr_sample_count": len(context["lr_ids"]),
        "selection": {
            "psam_header": list(context["psam"].header),
            "iid_index": context["psam"].iid_index,
            "fid_index": context["psam"].fid_index,
            "subset_count": len(context["selection"].subset_indices),
        },
        "inputs_identity": {
            "pgen": file_identity(context["pgen_path"]),
            "pvar": file_identity(context["pvar_path"]),
            "psam": _sha_entry(context["psam_path"]),
        },
        "pre_phasing_counts": {
            "sites": len(context["markers"]),
            "samples": len(context["selection"].roster_ids),
            "cells": len(context["markers"]) * len(context["selection"].roster_ids),
            "cl_maf_filter": False,
        },
        "toolchain": toolchain,
        "beagle_plan": {
            "argv": arrow,
            "argv_sha256": lr_phase._argv_sha256(arrow),
            "seed": seed,
            "timeout_seconds": timeout_seconds,
            "threads": lr_phase.THREADS,
            "heap_gib": lr_phase.HEAP_GIB,
        },
    }


def execute_input(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    *,
    output_root: Path,
    java: Path,
    jar: Path,
    seed: int,
    timeout_seconds: int,
) -> dict[str, Any]:
    _check_seed(seed)
    _check_timeout(timeout_seconds)
    context = _input_context(run_root, chrom, v4_root)
    output_root = output_root if output_root is not None else run_root / OUTPUT_NAME
    run_root, output_root = _check_output_location(run_root, output_root)
    toolchain = _check_toolchain(java, jar)
    pgen_module = load_pgenlib()
    stage_dir = prepare_new_stage_dir(run_root, output_root, "input", chrom)
    input_vcf = stage_dir / "cl.unphased.vcf.gz"
    marker_index = stage_dir / "marker_index.tsv"
    beagle_prefix = output_root / "phase" / chrom / "cl"
    phase_vcf_planned = output_root / "phase" / chrom / "cl.vcf.gz"
    arrow = beagle_argv(
        java, jar, input_vcf, run_root / "markers_v1" / chrom / "lr.map", beagle_prefix, seed
    )
    with open_pgen(
        context["pgen_path"],
        context["selection"],
        expected_variant_ct=context["pvar_variants"],
    ) as reader:
        counts = write_unphased_beagle_vcf(
            input_vcf,
            context["markers"],
            context["matches"],
            context["selection"],
            reader,
        )
    with open_pgen(
        context["pgen_path"],
        context["selection"],
        expected_variant_ct=context["pvar_variants"],
    ) as reader:
        verification = verify_unphased_beagle_vcf(
            input_vcf, context["matches"], context["selection"], reader
        )
    write_marker_index(marker_index, context["markers"], context["matches"])
    if counts["cells"] != verification["cells"]:
        raise Refusal("input VCF write/verification cell counts differ")
    if counts["missing_cells"] != verification["missing_cells"]:
        raise Refusal("input VCF write/verification missing counts differ")
    manifest = {
        "schema": "wheat_cl1576_prepare_input.v1",
        "status": "complete",
        "mode": "execute",
        "chrom": chrom,
        "run_root": str(run_root),
        "v4_root": str(context["v4_root"]),
        "output_root": str(output_root),
        "created_at_utc": _utcnow(),
        "software": {
            "script": _script_identity(),
            "pgenlib": _pgenlib_identity(pgen_module),
        },
        "inputs": {
            "cl_ids": {
                "path": str(run_root / "cohort_v1" / "cl.ids"),
                "sha256": EXPECTED_CL_IDS_SHA256,
                "samples": len(context["cl_ids"]),
            },
            "lr_ids": {
                "path": str(run_root / "cohort_v1" / "lr.ids"),
                "sha256": EXPECTED_LR_IDS_SHA256,
                "samples": len(context["lr_ids"]),
            },
            "lr_marker_manifest": _sha_entry(
                run_root / "markers_v1" / chrom / "lr.manifest.json"
            ),
            "lr_markers_vcf": _sha_entry(
                run_root / "markers_v1" / chrom / "lr.vcf.gz"
            ),
            "lr_map": _sha_entry(run_root / "markers_v1" / chrom / "lr.map"),
            "psam": _sha_entry(context["psam_path"]),
            "pgen": _identity_entry(context["pgen_path"]),
            "pvar": _identity_entry(context["pvar_path"]),
        },
        "hash_policy": (
            "All generated outputs and all small metadata/genotype site files are "
            "SHA-256 hashed. Multi-GiB v4 PGEN/PVAR are identified by path, byte size, "
            "inode and mtime; they are not fully re-read for a second hash pass."
        ),
        "contracts": {
            "site_selection": "frozen markers_v1 only; zero CL MAF filtering",
            "pvar_match": "exact unique (CHROM,POS,REF,ALT); no silent flip",
            "lr_bed_bim_reference": "REF=BIM_A2, ALT=BIM_A1; BED code 0=1/1, 1=./., 2=0/1, 3=0/0",
            "cl_bed_bim_read": False,
            "cl_and_lr_independent": True,
            "lr_never_updated": True,
        },
        "samples": {
            "psam_header": list(context["psam"].header),
            "psam_iid_index": context["psam"].iid_index,
            "psam_fid_index": context["psam"].fid_index,
            "psam_iid_count": len(context["psam"].iids),
            "cl_roster_sha256": EXPECTED_CL_IDS_SHA256,
            "cl_roster_count": len(context["cl_ids"]),
            "selected_subset_count": len(context["selection"].subset_indices),
            "psam_id_join": "IID only; FID ignored",
        },
        "pvar_match": {
            "n_variants": context["pvar_variants"],
            "n_markers": len(context["markers"]),
            "method": "streaming pvar; exact unique allele match",
            "cl_maf_filter": False,
            "pgen_reader": {
                "constructor": (
                    "PgenReader(path, raw_sample_ct=n_psam, variant_ct=n_pvar, "
                    "sample_subset=subset)"
                ),
                "sample_subset": (
                    "strictly increasing contiguous uint32 PSAM 0-based indexes; "
                    "non-adjacent selections are allowed"
                ),
                "read": (
                    "read(variant_idx, int32_out, allele_idx=1) ALT dosage; "
                    "results are explicitly reordered to the frozen CL roster"
                ),
                "allele_idx_offsets": (
                    "omitted; every selected target pvar record is exact-matched "
                    "and biallelic, so ALT2+ collapse cannot touch a printed marker"
                ),
            },
        },
        "counts": {
            "pre_phasing": counts,
            "verification": verification,
            "sites": len(context["markers"]),
            "samples": len(context["selection"].roster_ids),
        },
        "toolchain": toolchain,
        "beagle_plan": {
            "argv": arrow,
            "argv_sha256": lr_phase._argv_sha256(arrow),
            "seed": seed,
            "timeout_seconds": timeout_seconds,
            "threads": lr_phase.THREADS,
            "heap_gib": lr_phase.HEAP_GIB,
            "planned_phase_vcf": str(phase_vcf_planned),
        },
        "outputs": {
            "cl.unphased.vcf.gz": _sha_entry(input_vcf),
            "marker_index.tsv": _sha_entry(marker_index),
        },
    }
    _write_json_exclusive(stage_dir / "manifest.json", manifest)
    return manifest



# ---------------------------------------------------------------------------
# Input/phase manifest validation and phase/convert orchestration
# ---------------------------------------------------------------------------


def _check_sha_record(record: Any, path: Path, label: str) -> str:
    if not isinstance(record, dict):
        raise Refusal(f"{label} manifest entry is not an object")
    if record.get("path") != str(path):
        raise Refusal(f"{label} manifest path is not the frozen path: {record.get('path')!r}")
    path = _owned_file(path, label)
    actual = sha256_file(path)
    if record.get("sha256") != actual:
        raise Refusal(f"{label} SHA-256 mismatch: {actual} != {record.get('sha256')!r}")
    if "bytes" in record and record["bytes"] != path.stat().st_size:
        raise Refusal(f"{label} byte count mismatch: {path}")
    return actual


def _check_identity_record(record: Any, path: Path, label: str) -> None:
    if not isinstance(record, dict):
        raise Refusal(f"{label} manifest identity entry is not an object")
    if record.get("path") != str(path):
        raise Refusal(f"{label} manifest identity path mismatch: {record.get('path')!r}")
    path = _owned_file(path, label)
    actual = file_identity(path)
    for key in ("bytes", "inode", "mtime_ns"):
        if record.get(key) != actual[key]:
            raise Refusal(f"{label} file identity changed at {key}: {path}")


def _input_manifest_path(output_root: Path, chrom: str) -> Path:
    return Path(output_root) / "input" / chrom / "manifest.json"


def _load_input_manifest(
    stage_dir: Path,
    run_root: Path,
    chrom: str,
    v4_root: Path,
) -> dict[str, Any]:
    stage_dir = _owned_dir(stage_dir, "input stage directory")
    manifest_path = _owned_file(stage_dir / "manifest.json", "input manifest")
    manifest = _read_json(manifest_path, "input manifest")
    if manifest.get("schema") != "wheat_cl1576_prepare_input.v1":
        raise Refusal(f"unexpected input manifest schema: {manifest.get('schema')!r}")
    if manifest.get("status") != "complete" or manifest.get("mode") != "execute":
        raise Refusal(f"input manifest is not a completed execute result for {chrom}")
    if manifest.get("chrom") != chrom:
        raise Refusal(f"input manifest chrom mismatch for {chrom}")

    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal(f"input manifest has no outputs object for {chrom}")
    expected_outputs = {
        "cl.unphased.vcf.gz": stage_dir / "cl.unphased.vcf.gz",
        "marker_index.tsv": stage_dir / "marker_index.tsv",
    }
    output_hashes: dict[str, str] = {}
    for name, path in expected_outputs.items():
        output_hashes[name] = _check_sha_record(outputs.get(name), path, f"input output {name}")

    inputs = manifest.get("inputs")
    if not isinstance(inputs, dict):
        raise Refusal(f"input manifest has no inputs object for {chrom}")
    expected_inputs = {
        "cl_ids": run_root / "cohort_v1" / "cl.ids",
        "lr_ids": run_root / "cohort_v1" / "lr.ids",
        "lr_marker_manifest": run_root / "markers_v1" / chrom / "lr.manifest.json",
        "lr_markers_vcf": run_root / "markers_v1" / chrom / "lr.vcf.gz",
        "lr_map": run_root / "markers_v1" / chrom / "lr.map",
        "psam": v4_root / f"{chrom}.plink2.psam",
    }
    for name, path in expected_inputs.items():
        _check_sha_record(inputs.get(name), path, f"input {name}")
    _check_identity_record(inputs.get("pgen"), v4_root / f"{chrom}.plink2.pgen", "input pgen")
    _check_identity_record(inputs.get("pvar"), v4_root / f"{chrom}.plink2.pvar", "input pvar")

    samples = manifest.get("samples")
    if not isinstance(samples, dict):
        raise Refusal(f"input manifest has no samples object for {chrom}")
    if samples.get("cl_roster_count") != EXPECTED_CL_SAMPLES:
        raise Refusal(f"input manifest CL roster count differs for {chrom}")
    if samples.get("cl_roster_sha256") != EXPECTED_CL_IDS_SHA256:
        raise Refusal(f"input manifest CL roster SHA differs for {chrom}")
    if samples.get("selected_subset_count") != samples.get("cl_roster_count"):
        raise Refusal(f"input manifest selected subset count differs for {chrom}")
    pvar_match = manifest.get("pvar_match")
    if not isinstance(pvar_match, dict):
        raise Refusal(f"input manifest has no pvar_match object for {chrom}")
    if pvar_match.get("cl_maf_filter") is not False:
        raise Refusal(f"input manifest does not assert zero CL MAF filtering: {chrom}")
    if not isinstance(pvar_match.get("n_variants"), int) or pvar_match["n_variants"] <= 0:
        raise Refusal(f"input manifest has an invalid pvar variant count for {chrom}")
    if not isinstance(pvar_match.get("n_markers"), int):
        raise Refusal(f"input manifest has an invalid marker count for {chrom}")
    counts = manifest.get("counts")
    if not isinstance(counts, dict) or not isinstance(counts.get("pre_phasing"), dict):
        raise Refusal(f"input manifest has no pre-phasing counts for {chrom}")
    if counts.get("sites") != pvar_match.get("n_markers"):
        raise Refusal(f"input manifest site count differs from pvar match count for {chrom}")
    contracts = manifest.get("contracts")
    if not isinstance(contracts, dict) or contracts.get("cl_bed_bim_read") is not False:
        raise Refusal(f"input manifest does not conform to the no-CL-BED contract for {chrom}")

    return {
        "stage_dir": stage_dir,
        "manifest_path": manifest_path,
        "manifest": manifest,
        "manifest_sha256": sha256_file(manifest_path),
        "input_vcf": expected_outputs["cl.unphased.vcf.gz"],
        "input_vcf_sha256": output_hashes["cl.unphased.vcf.gz"],
        "marker_index": expected_outputs["marker_index.tsv"],
        "marker_index_sha256": output_hashes["marker_index.tsv"],
    }


def _phase_context(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    output_root: Path,
) -> dict[str, Any]:
    run_root = _owned_dir(run_root, "run root")
    v4_root = _owned_dir(v4_root, "v4_filtered directory")
    run_root, output_root = _check_output_location(run_root, output_root)
    input_stage = _load_input_manifest(
        output_root / "input" / chrom, run_root, chrom, v4_root
    )
    input_manifest = input_stage["manifest"]

    cl_ids = load_cl_ids(run_root)
    lr_ids = load_lr_ids(run_root)
    psam_path = v4_root / f"{chrom}.plink2.psam"
    psam = read_psam(psam_path)
    if sha256_file(psam_path) != input_manifest["inputs"]["psam"]["sha256"]:
        raise Refusal(f"psam changed after input stage for {chrom}")
    selection = select_samples(cl_ids, psam)
    if len(selection.subset_indices) != EXPECTED_CL_SAMPLES:
        raise Refusal(f"CL selection is not {EXPECTED_CL_SAMPLES} samples for {chrom}")

    lr_manifest = load_lr_marker_manifest(run_root, chrom)
    markers, marker_stats = load_lr_markers_and_map(
        run_root / "markers_v1" / chrom / "lr.vcf.gz",
        run_root / "markers_v1" / chrom / "lr.map",
        chrom,
        expected_lr_ids=lr_ids,
        expected_count=lr_manifest["n_selected_markers"],
    )
    if len(markers) != input_manifest["pvar_match"]["n_markers"]:
        raise Refusal(f"input marker index count differs from LR markers_v1 for {chrom}")
    if marker_stats["vcf_sha256"] != input_manifest["inputs"]["lr_markers_vcf"]["sha256"]:
        raise Refusal(f"LR marker VCF SHA changed for {chrom}")
    if marker_stats["map_sha256"] != input_manifest["inputs"]["lr_map"]["sha256"]:
        raise Refusal(f"LR map SHA changed for {chrom}")
    if marker_stats["vcf_sha256"] != lr_manifest["outputs"]["lr.vcf.gz"]["sha256"]:
        raise Refusal(f"LR marker VCF no longer matches markers_v1 manifest for {chrom}")
    if marker_stats["map_sha256"] != lr_manifest["outputs"]["lr.map"]["sha256"]:
        raise Refusal(f"LR map no longer matches markers_v1 manifest for {chrom}")

    matches = read_marker_index(input_stage["marker_index"])
    if [match.marker for match in matches] != markers:
        raise Refusal(f"input marker index is not the frozen marker set/map order for {chrom}")
    if len(matches) != input_manifest["counts"]["sites"]:
        raise Refusal(f"input marker index count differs for {chrom}")
    if [match.variant_idx for match in matches] != sorted(
        match.variant_idx for match in matches
    ):
        raise Refusal(f"input marker index variant order differs for {chrom}")
    pvar_path = v4_root / f"{chrom}.plink2.pvar"
    _check_identity_record(input_manifest["inputs"]["pvar"], pvar_path, "v4 pvar")
    pgen_path = v4_root / f"{chrom}.plink2.pgen"
    _check_identity_record(input_manifest["inputs"]["pgen"], pgen_path, "v4 pgen")
    if input_manifest["inputs"]["psam"]["sha256"] != sha256_file(psam_path):
        raise Refusal(f"psam SHA differs from the input stage for {chrom}")

    map_path = run_root / "markers_v1" / chrom / "lr.map"
    return {
        "run_root": run_root,
        "output_root": output_root,
        "v4_root": v4_root,
        "chrom": chrom,
        "input_stage": input_stage,
        "input_manifest_sha256": input_stage["manifest_sha256"],
        "cl_ids": cl_ids,
        "lr_ids": lr_ids,
        "psam": psam,
        "selection": selection,
        "lr_manifest": lr_manifest,
        "markers": markers,
        "marker_stats": marker_stats,
        "matches": matches,
        "n_variants": input_manifest["pvar_match"]["n_variants"],
        "map_path": map_path,
        "pgen_path": pgen_path,
        "pvar_path": pvar_path,
        "psam_path": psam_path,
        "input_vcf_path": input_stage["input_vcf"],
        "marker_index_path": input_stage["marker_index"],
    }


def _require_absent(path: Path, label: str) -> None:
    path = _absolute_normal(path, label)
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"exclusive output already exists ({label}): {path}")


def _record_failure(
    stage_dir: Path,
    stage: str,
    chrom: str,
    exc: BaseException,
    detail: dict[str, Any] | None = None,
) -> None:
    path = stage_dir / "failure.json"
    if path.exists() or path.is_symlink():
        return
    payload: dict[str, Any] = {
        "schema": "wheat_cl1576_prepare_failure.v1",
        "status": "failed",
        "stage": stage,
        "chrom": chrom,
        "recorded_at_utc": _utcnow(),
        "error": str(exc),
    }
    if detail:
        payload["detail"] = detail
    try:
        _write_json_exclusive(path, payload)
    except Exception:
        # The primary failure must not be hidden by a secondary failure to
        # write the evidence record.  No cleanup is attempted.
        pass


def _phase_output_paths(stage_dir: Path) -> dict[str, Path]:
    return {
        "vcf": stage_dir / "cl.vcf.gz",
        "log": stage_dir / "cl.log",
        "stdout": stage_dir / "beagle.stdout.log",
        "verification": stage_dir / "verification.json",
    }


def plan_phase(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    *,
    output_root: Path,
    java: Path,
    jar: Path,
    seed: int,
    timeout_seconds: int,
) -> dict[str, Any]:
    _check_seed(seed)
    _check_timeout(timeout_seconds)
    context = _phase_context(run_root, chrom, v4_root, output_root)
    run_root = context["run_root"]
    output_root = context["output_root"]
    target = output_root / "phase" / chrom
    _require_absent(target, "phase output directory")
    toolchain = _check_toolchain(java, jar)
    availability = True
    availability_error = None
    pgen_module: Any | None = None
    try:
        pgen_module = load_pgenlib()
    except Refusal as exc:
        availability = False
        availability_error = str(exc)
    prefix = target / "cl"
    arrow = beagle_argv(
        java, jar, context["input_vcf_path"], context["map_path"], prefix, seed
    )
    return {
        "stage": "phase",
        "chrom": chrom,
        "ready": availability,
        "ready_detail": availability_error,
        "output_root": str(output_root),
        "software": {
            "script": _script_identity(),
            "pgenlib": _pgenlib_identity(pgen_module) if pgen_module is not None else None,
        },
        "phase_target": str(target),
        "phase_target_exists": target.exists() or target.is_symlink(),
        "marker_count": len(context["markers"]),
        "pvar_variant_count": context["n_variants"],
        "cl_sample_count": len(context["cl_ids"]),
        "input_manifest_sha256": context["input_manifest_sha256"],
        "input_vcf_sha256": context["input_stage"]["input_vcf_sha256"],
        "marker_index_sha256": context["input_stage"]["marker_index_sha256"],
        "pre_phasing_counts": context["input_stage"]["manifest"]["counts"]["pre_phasing"],
        "map_sha256": context["marker_stats"]["map_sha256"],
        "toolchain": toolchain,
        "beagle_plan": {
            "argv": arrow,
            "argv_sha256": lr_phase._argv_sha256(arrow),
            "seed": seed,
            "timeout_seconds": timeout_seconds,
            "threads": lr_phase.THREADS,
            "heap_gib": lr_phase.HEAP_GIB,
            "kill_grace_seconds": lr_phase.KILL_GRACE_SECONDS,
        },
    }


def execute_phase(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    *,
    output_root: Path,
    java: Path,
    jar: Path,
    seed: int,
    timeout_seconds: int,
    beagle_runner: Any | None = None,
) -> dict[str, Any]:
    _check_seed(seed)
    _check_timeout(timeout_seconds)
    context = _phase_context(run_root, chrom, v4_root, output_root)
    run_root = context["run_root"]
    output_root = context["output_root"]
    toolchain = _check_toolchain(java, jar)
    pgen_module = load_pgenlib()
    target = output_root / "phase" / chrom
    _require_absent(target, "phase output directory")
    with open_pgen(
        context["pgen_path"],
        context["selection"],
        expected_variant_ct=context["n_variants"],
    ):
        pass

    stage_dir = prepare_new_stage_dir(run_root, output_root, "phase", chrom)
    prefix = stage_dir / "cl"
    arrow = beagle_argv(
        java, jar, context["input_vcf_path"], context["map_path"], prefix, seed
    )
    runner = lr_phase.run_beagle if beagle_runner is None else beagle_runner
    stdout_path = stage_dir / "beagle.stdout.log"
    beagle_result: dict[str, Any] | None = None
    validation: dict[str, Any] | None = None
    try:
        beagle_result = runner(arrow, stdout_path, timeout_seconds)
        if not isinstance(beagle_result, dict):
            raise Refusal("Beagle runner did not return a result object")
        if beagle_result.get("argv") != arrow:
            raise Refusal("Beagle runner changed the exact LR Beagle command")
        if beagle_result.get("start_error"):
            raise Refusal(f"Beagle failed to start: {beagle_result['start_error']}")
        if beagle_result.get("timed_out"):
            raise Refusal(f"Beagle timed out after {timeout_seconds} seconds")
        if beagle_result.get("returncode") != 0:
            raise Refusal(f"Beagle returned non-zero status: {beagle_result.get('returncode')}")
        outputs = _phase_output_paths(stage_dir)
        _owned_file(outputs["vcf"], "Beagle phase VCF")
        _owned_file(outputs["log"], "Beagle log")
        _owned_file(outputs["stdout"], "Beagle stdout log")
        with open_pgen(
            context["pgen_path"],
            context["selection"],
            expected_variant_ct=context["n_variants"],
        ) as reader:
            validation = validate_phase_vcf(
                outputs["vcf"], context["matches"], context["selection"], reader
            )
        expected_pre = context["input_stage"]["manifest"]["counts"]["pre_phasing"]
        normalized_pre = {
            "genotype_counts": expected_pre["genotype_counts"],
            "known_cells": expected_pre["known_cells"],
            "missing_cells": expected_pre["missing_cells"],
        }
        if validation["pre"] != normalized_pre:
            raise Refusal("pre-phasing counts differ from the accepted input manifest")
        if validation["sites"] != len(context["matches"]):
            raise Refusal("phased VCF site count differs from the marker index")
        if validation["samples"] != len(context["selection"].roster_ids):
            raise Refusal("phased VCF sample count differs from the CL roster")
    except Exception as exc:
        _record_failure(
            stage_dir,
            "phase",
            chrom,
            exc,
            {"argv": arrow, "beagle": beagle_result, "toolchain": toolchain},
        )
        raise

    if validation is None or beagle_result is None:
        raise Refusal("phase validation did not complete")
    outputs = _phase_output_paths(stage_dir)
    verification = {
        "schema": "wheat_cl1576_prepare_phase_verification.v1",
        "status": "passed",
        "accepted": True,
        "chrom": chrom,
        "sites": validation["sites"],
        "samples": validation["samples"],
        "cells": validation["cells"],
        "known_cells_checked": validation["known_cells"],
        "known_cells_missing": validation["known_cells_missing"],
        "known_dosage_mismatches": validation["known_dosage_mismatches"],
        "fully_phased_violations": validation["fully_phased_violations"],
        "unphased_called": validation["unphased_called"],
        "pre_phasing": validation["pre"],
        "post_phasing": validation["post"],
        "input_pre_phasing": context["input_stage"]["manifest"]["counts"]["pre_phasing"],
        "beagle_argv": arrow,
        "beagle_argv_sha256": lr_phase._argv_sha256(arrow),
        "beagle_returncode": beagle_result.get("returncode"),
        "beagle_timed_out": beagle_result.get("timed_out"),
        "toolchain": toolchain,
        "interpretation": (
            "All original known GTs retain their unordered dosage. All output cells "
            "are hardcalled diploid phased [01]|[01]. Beagle 5.4 default imputation "
            "may turn originally missing GTs into called haplotypes; those cells are "
            "counted in post_phasing.original_missing_imputed and never treated as "
            "known-GT concordance."
        ),
    }
    verification_path = outputs["verification"]
    _write_json_exclusive(verification_path, verification)

    manifest = {
        "schema": "wheat_cl1576_prepare_phase.v1",
        "status": "complete",
        "mode": "execute",
        "chrom": chrom,
        "run_root": str(run_root),
        "v4_root": str(context["v4_root"]),
        "output_root": str(output_root),
        "created_at_utc": _utcnow(),
        "software": {
            "script": _script_identity(),
            "pgenlib": _pgenlib_identity(pgen_module),
        },
        "inputs": {
            "input_manifest": _sha_entry(
                output_root / "input" / chrom / "manifest.json"
            ),
            "input_vcf": _sha_entry(context["input_vcf_path"]),
            "marker_index": _sha_entry(context["marker_index_path"]),
            "lr_map": _sha_entry(context["map_path"]),
            "psam": _sha_entry(context["psam_path"]),
            "pgen": _identity_entry(context["pgen_path"]),
            "pvar": _identity_entry(context["pvar_path"]),
            "cl_ids": {
                "path": str(run_root / "cohort_v1" / "cl.ids"),
                "sha256": EXPECTED_CL_IDS_SHA256,
                "samples": len(context["cl_ids"]),
            },
            "lr_ids": {
                "path": str(run_root / "cohort_v1" / "lr.ids"),
                "sha256": EXPECTED_LR_IDS_SHA256,
                "samples": len(context["lr_ids"]),
            },
        },
        "toolchain": toolchain,
        "command": {
            "argv": arrow,
            "argv_sha256": lr_phase._argv_sha256(arrow),
            "seed": seed,
            "threads": lr_phase.THREADS,
            "heap_gib": lr_phase.HEAP_GIB,
            "timeout_seconds": timeout_seconds,
            "kill_grace_seconds": lr_phase.KILL_GRACE_SECONDS,
        },
        "beagle": beagle_result,
        "limits": [
            "CL-only Beagle 5.4 phasing; the frozen LR markers_v1 site set and LR map are used.",
            "No CL genotype is copied into or compared with LR output; LR files are never updated.",
            "All output cells are hardcalled diploid phased [01]|[01].",
            "Originally known GTs must keep the same unordered dosage; original missing GTs may be imputed by Beagle 5.4 default and are counted separately.",
            "Acceptance is signaled only by phase/<chrom>/ACCEPTED.json, written last after all checks pass.",
        ],
        "counts": {
            "sites": validation["sites"],
            "samples": validation["samples"],
            "cells": validation["cells"],
            "pre_phasing": validation["pre"],
            "post_phasing": validation["post"],
            "known_cells": validation["known_cells"],
            "known_cells_missing": validation["known_cells_missing"],
            "known_dosage_mismatches": validation["known_dosage_mismatches"],
            "fully_phased_violations": validation["fully_phased_violations"],
            "unphased_called": validation["unphased_called"],
        },
        "outputs": {
            "vcf": _sha_entry(outputs["vcf"]),
            "log": _sha_entry(outputs["log"]),
            "stdout": _sha_entry(outputs["stdout"]),
            "verification": _sha_entry(verification_path),
        },
        "verification": {
            "path": str(verification_path),
            "sha256": sha256_file(verification_path),
        },
    }
    _write_json_exclusive(stage_dir / "manifest.json", manifest)
    manifest_sha = sha256_file(stage_dir / "manifest.json")
    _write_json_exclusive(
        stage_dir / "ACCEPTED.json",
        {
            "schema": "wheat_cl1576_prepare_phase_accept.v1",
            "status": "complete",
            "chrom": chrom,
            "accepted_at_utc": _utcnow(),
            "manifest": {
                "path": "manifest.json",
                "sha256": manifest_sha,
                "bytes": (stage_dir / "manifest.json").stat().st_size,
            },
            "vcf": {
                "path": "cl.vcf.gz",
                "sha256": sha256_file(outputs["vcf"]),
            },
        },
    )
    return manifest


def _load_phase_manifest(context: dict[str, Any]) -> dict[str, Any]:
    output_root = context["output_root"]
    chrom = context["chrom"]
    stage_dir = _owned_dir(output_root / "phase" / chrom, "phase stage directory")
    manifest_path = _owned_file(stage_dir / "manifest.json", "phase manifest")
    manifest = _read_json(manifest_path, "phase manifest")
    if manifest.get("schema") != "wheat_cl1576_prepare_phase.v1":
        raise Refusal(f"unexpected phase manifest schema: {manifest.get('schema')!r}")
    if manifest.get("status") != "complete" or manifest.get("mode") != "execute":
        raise Refusal(f"phase manifest is not a completed execute result for {chrom}")
    if manifest.get("chrom") != chrom:
        raise Refusal(f"phase manifest chrom mismatch for {chrom}")

    accepted_path = _owned_file(stage_dir / "ACCEPTED.json", "phase ACCEPTED.json")
    accepted = _read_json(accepted_path, "phase ACCEPTED.json")
    if accepted.get("schema") != "wheat_cl1576_prepare_phase_accept.v1":
        raise Refusal(f"unexpected phase acceptance schema for {chrom}")
    if accepted.get("status") != "complete" or accepted.get("chrom") != chrom:
        raise Refusal(f"phase acceptance is not complete for {chrom}")
    accepted_manifest = accepted.get("manifest")
    if not isinstance(accepted_manifest, dict) or accepted_manifest.get("sha256") != sha256_file(manifest_path):
        raise Refusal(f"phase manifest SHA does not match ACCEPTED.json for {chrom}")
    accepted_vcf = accepted.get("vcf")
    if not isinstance(accepted_vcf, dict) or accepted_vcf.get("sha256") != sha256_file(
        stage_dir / "cl.vcf.gz"
    ):
        raise Refusal(f"phase VCF SHA does not match ACCEPTED.json for {chrom}")

    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal(f"phase manifest has no outputs object for {chrom}")
    expected_outputs = _phase_output_paths(stage_dir)
    for name in ("vcf", "log", "stdout", "verification"):
        _check_sha_record(outputs.get(name), expected_outputs[name], f"phase output {name}")

    inputs = manifest.get("inputs")
    if not isinstance(inputs, dict):
        raise Refusal(f"phase manifest has no inputs object for {chrom}")
    input_stage = context["input_stage"]
    expected_inputs = {
        "input_manifest": input_stage["manifest_path"],
        "input_vcf": input_stage["input_vcf"],
        "marker_index": input_stage["marker_index"],
        "lr_map": context["map_path"],
        "psam": context["psam_path"],
    }
    for name, path in expected_inputs.items():
        _check_sha_record(inputs.get(name), path, f"phase input {name}")
    _check_identity_record(inputs.get("pgen"), context["pgen_path"], "phase pgen")
    _check_identity_record(inputs.get("pvar"), context["pvar_path"], "phase pvar")
    if sha256_file(input_stage["manifest_path"]) != context["input_manifest_sha256"]:
        raise Refusal("input manifest changed after phase")

    verification_path = expected_outputs["verification"]
    verification = _read_json(verification_path, "phase verification")
    if verification.get("schema") != "wheat_cl1576_prepare_phase_verification.v1":
        raise Refusal(f"unexpected phase verification schema for {chrom}")
    if verification.get("status") != "passed" or verification.get("accepted") is not True:
        raise Refusal(f"phase verification is not passed for {chrom}")

    return {
        "stage_dir": stage_dir,
        "manifest": manifest,
        "manifest_sha256": sha256_file(manifest_path),
        "accepted": accepted,
        "verification": verification,
        "outputs": expected_outputs,
    }


def plan_convert(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    *,
    output_root: Path,
) -> dict[str, Any]:
    context = _phase_context(run_root, chrom, v4_root, output_root)
    verify_global_contracts(context["run_root"])
    phase_data = _load_phase_manifest(context)
    cp_markers = load_cp_projection(
        context["run_root"], chrom, context["markers"]
    )
    target = context["output_root"] / "cp_input" / chrom
    _require_absent(target, "cp input output directory")
    availability = True
    availability_error = None
    pgen_module: Any | None = None
    try:
        pgen_module = load_pgenlib()
    except Refusal as exc:
        availability = False
        availability_error = str(exc)
    return {
        "stage": "convert",
        "chrom": chrom,
        "ready": availability,
        "ready_detail": availability_error,
        "output_root": str(context["output_root"]),
        "software": {
            "script": _script_identity(),
            "pgenlib": _pgenlib_identity(pgen_module) if pgen_module is not None else None,
        },
        "cp_target": str(target),
        "cp_target_exists": target.exists() or target.is_symlink(),
        "phase_manifest_sha256": phase_data["manifest_sha256"],
        "phase_vcf": str(phase_data["outputs"]["vcf"]),
        "phase_vcf_sha256": sha256_file(phase_data["outputs"]["vcf"]),
        "full_marker_count": len(context["markers"]),
        "projection_marker_count": len(cp_markers),
        "projection_sha256": sha256_file(
            context["run_root"] / "cp_input_v2" / chrom / "markers.tsv"
        ),
        "skipped_non_projection_markers": len(context["markers"]) - len(cp_markers),
        "cl_sample_count": len(context["cl_ids"]),
        "chunks": {
            "chunk_size": CHUNK_SIZE,
            "n_chunks": (len(context["cl_ids"]) + CHUNK_SIZE - 1) // CHUNK_SIZE,
            "bounds": [
                {"start": start, "end": end}
                for start, end in chunk_bounds(len(context["cl_ids"]), CHUNK_SIZE)
            ],
        },
        "fs": {
            "intended_flags": "-Rg -Rt",
            "executed": False,
            "note": (
                "Each chunk directory contains cl.phase and cl.ids; donor cp rec "
                "is the existing LR cp_input_v2/<chrom>/lr.rec and is never copied "
                "or modified by this stage."
            ),
        },
    }


def execute_convert(
    run_root: Path,
    chrom: str,
    v4_root: Path,
    *,
    output_root: Path,
) -> dict[str, Any]:
    context = _phase_context(run_root, chrom, v4_root, output_root)
    verify_global_contracts(context["run_root"])
    phase_data = _load_phase_manifest(context)
    cp_markers = load_cp_projection(
        context["run_root"], chrom, context["markers"]
    )
    pgen_module = load_pgenlib()
    target = context["output_root"] / "cp_input" / chrom
    _require_absent(target, "cp input output directory")
    with open_pgen(
        context["pgen_path"],
        context["selection"],
        expected_variant_ct=context["n_variants"],
    ) as reader:
        validation = validate_phase_vcf(
            phase_data["outputs"]["vcf"],
            context["matches"],
            context["selection"],
            reader,
        )
    expected_counts = phase_data["manifest"]["counts"]
    if validation["pre"] != expected_counts["pre_phasing"]:
        raise Refusal("pre-phasing counts differ from the accepted phase manifest")
    if validation["post"] != expected_counts["post_phasing"]:
        raise Refusal("post-phasing counts differ from the accepted phase manifest")
    stage_dir = prepare_new_stage_dir(
        context["run_root"], context["output_root"], "cp_input", chrom
    )
    chunks = write_cp_chunks(
        phase_data["outputs"]["vcf"],
        context["matches"],
        cp_markers,
        context["selection"],
        stage_dir,
    )
    sums_path = stage_dir / "SHA256SUMS"
    sums_lines: list[str] = []
    for chunk in chunks["chunks"]:
        for role in ("phase", "ids"):
            entry = chunk[role]
            relative = Path(entry["path"]).relative_to(stage_dir)
            sums_lines.append(f"{entry['sha256']}  {relative.as_posix()}\n")
    _write_text_exclusive(sums_path, "".join(sums_lines))
    manifest = {
        "schema": "wheat_cl1576_prepare_cp_input.v1",
        "status": "complete",
        "mode": "execute",
        "chrom": chrom,
        "run_root": str(context["run_root"]),
        "v4_root": str(context["v4_root"]),
        "output_root": str(context["output_root"]),
        "created_at_utc": _utcnow(),
        "software": {
            "script": _script_identity(),
            "pgenlib": _pgenlib_identity(pgen_module),
        },
        "inputs": {
            "phase_manifest": {
                "path": str(phase_data["stage_dir"] / "manifest.json"),
                "sha256": phase_data["manifest_sha256"],
            },
            "phase_vcf": _sha_entry(phase_data["outputs"]["vcf"]),
            "marker_index": _sha_entry(context["marker_index_path"]),
            "cp_markers": _sha_entry(
                context["run_root"] / "cp_input_v2" / chrom / "markers.tsv"
            ),
            "cp_rec": _sha_entry(
                context["run_root"] / "cp_input_v2" / chrom / "lr.rec"
            ),
            "cp_phase_projection": _sha_entry(
                context["run_root"] / "cp_input_v2" / chrom / "lr.phase"
            ),
            "psam": _sha_entry(context["psam_path"]),
            "pgen": _identity_entry(context["pgen_path"]),
            "pvar": _identity_entry(context["pvar_path"]),
            "cl_ids": {
                "path": str(context["run_root"] / "cohort_v1" / "cl.ids"),
                "sha256": EXPECTED_CL_IDS_SHA256,
                "samples": len(context["cl_ids"]),
            },
            "lr_ids": {
                "path": str(context["run_root"] / "cohort_v1" / "lr.ids"),
                "sha256": EXPECTED_LR_IDS_SHA256,
                "samples": len(context["lr_ids"]),
            },
        },
        "projection": {
            "source": "cp_input_v2/<chrom>/markers.tsv",
            "requirement": "same 89,237-marker projection as LR",
            "full_marker_count": len(context["markers"]),
            "projection_marker_count": len(cp_markers),
            "skipped_non_projection_markers": len(context["markers"]) - len(cp_markers),
            "first_marker": {
                "id": cp_markers[0].marker_id,
                "pos": cp_markers[0].pos,
                "ref": cp_markers[0].ref,
                "alt": cp_markers[0].alt,
            },
            "last_marker": {
                "id": cp_markers[-1].marker_id,
                "pos": cp_markers[-1].pos,
                "ref": cp_markers[-1].ref,
                "alt": cp_markers[-1].alt,
            },
        },
        "chunking": {
            "chunk_size": CHUNK_SIZE,
            "n_chunks": chunks["n_chunks"],
            "layout": "two consecutive haplotype rows per individual in cl.phase; cl.ids is one row per individual in the same order",
            "phase_header": "line1=2*chunk_individuals; line2=projection_marker_count; line3=P + marker positions",
            "ids_format": "IID<TAB>IID<TAB>1",
            "chunks": chunks["chunks"],
        },
        "fs": {
            "intended_flags": "-Rg -Rt",
            "executed": False,
            "note": "Recipient cl.phase/cl.ids chunks only; donor cp rec remains cp_input_v2/<chrom>/lr.rec.",
        },
        "counts": {
            "sites": validation["sites"],
            "samples": validation["samples"],
            "cells": validation["cells"],
            "pre_phasing": validation["pre"],
            "post_phasing": validation["post"],
            "projection_marker_count": len(cp_markers),
            "projection_cells": len(cp_markers) * len(context["selection"].roster_ids),
            "known_cells_checked": validation["known_cells"],
            "known_dosage_mismatches": validation["known_dosage_mismatches"],
            "fully_phased_violations": validation["fully_phased_violations"],
        },
        "limits": [
            "Recipient phase/ids chunks are CL-only and contain all 559,744 frozen LR marker sites.",
            "Each chunk projects exactly the same 89,237 markers as the LR cp_input_v2 projection.",
            "All output cells are fully phased [01]|[01]; original known GT dosages are unchanged.",
            "Beagle default imputation of originally missing GTs is counted in the phase manifest.",
            "fs cp -Rg -Rt is intended for downstream use and is not executed here.",
            "No LR genotype or LR output file is modified.",
        ],
        "outputs": {
            "chunks": chunks,
            "SHA256SUMS": _sha_entry(sums_path),
        },
    }
    _write_json_exclusive(stage_dir / "manifest.json", manifest)
    manifest_sha = sha256_file(stage_dir / "manifest.json")
    _write_json_exclusive(
        stage_dir / "ACCEPTED.json",
        {
            "schema": "wheat_cl1576_prepare_cp_input_accept.v1",
            "status": "complete",
            "chrom": chrom,
            "accepted_at_utc": _utcnow(),
            "manifest": {
                "path": "manifest.json",
                "sha256": manifest_sha,
                "bytes": (stage_dir / "manifest.json").stat().st_size,
            },
            "n_chunks": chunks["n_chunks"],
            "projection_marker_count": len(cp_markers),
        },
    )
    return manifest

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="CL-only CL1576 preparation (default: read-only without --execute)"
    )
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--run-root", type=Path, default=RUN_ROOT)
    common.add_argument("--chrom", required=True, choices=CHROMS)
    common.add_argument("--v4-root", type=Path, default=V4_FILTERED_DEFAULT)
    common.add_argument("--output-root", type=Path, default=None)
    common.add_argument("--java", type=Path, default=DEFAULT_JAVA)
    common.add_argument("--beagle-jar", type=Path, default=DEFAULT_BEAGLE_JAR)
    common.add_argument("--seed", type=int, default=SEED)
    common.add_argument("--timeout-seconds", type=int, default=DEFAULT_TIMEOUT_SECONDS)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("plan", parents=[common], help="read-only preflight")
    for name, help_text in (
        ("input", "extract CL-only unphased Beagle input"),
        ("phase", "run CL-only Beagle 5.4 with the LR map/seed"),
        ("convert", "write 48-individual CP phase/ID chunks"),
    ):
        stage = subparsers.add_parser(name, parents=[common], help=help_text)
        stage.add_argument(
            "--execute",
            action="store_true",
            help="actually run the stage; without this flag it is a dry plan",
        )
    return parser


def _output_root_from_args(args: argparse.Namespace) -> Path:
    return args.output_root if args.output_root is not None else args.run_root / OUTPUT_NAME


def _print_result(payload: dict[str, Any]) -> None:
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    try:
        output_root = _output_root_from_args(args)
        if args.command == "plan":
            payload = plan_input(
                args.run_root,
                args.chrom,
                args.v4_root,
                output_root=output_root,
                java=args.java,
                jar=args.beagle_jar,
                seed=args.seed,
                timeout_seconds=args.timeout_seconds,
            )
            payload["stage"] = "plan"
            _print_result(payload)
            return 0 if payload.get("ready") else 1
        if not args.execute:
            if args.command == "input":
                payload = plan_input(
                    args.run_root,
                    args.chrom,
                    args.v4_root,
                    output_root=output_root,
                    java=args.java,
                    jar=args.beagle_jar,
                    seed=args.seed,
                    timeout_seconds=args.timeout_seconds,
                )
            elif args.command == "phase":
                payload = plan_phase(
                    args.run_root,
                    args.chrom,
                    args.v4_root,
                    output_root=output_root,
                    java=args.java,
                    jar=args.beagle_jar,
                    seed=args.seed,
                    timeout_seconds=args.timeout_seconds,
                )
            elif args.command == "convert":
                payload = plan_convert(
                    args.run_root,
                    args.chrom,
                    args.v4_root,
                    output_root=output_root,
                )
            else:
                raise Refusal(f"unknown stage: {args.command!r}")
            payload["requested_stage"] = args.command
            payload["mode"] = "dry"
            _print_result(payload)
            return 0 if payload.get("ready") else 1

        if args.command == "input":
            payload = execute_input(
                args.run_root,
                args.chrom,
                args.v4_root,
                output_root=output_root,
                java=args.java,
                jar=args.beagle_jar,
                seed=args.seed,
                timeout_seconds=args.timeout_seconds,
            )
            summary = {
                "stage": "input",
                "status": payload["status"],
                "chrom": payload["chrom"],
                "outputs": payload["outputs"],
                "counts": payload["counts"],
            }
        elif args.command == "phase":
            payload = execute_phase(
                args.run_root,
                args.chrom,
                args.v4_root,
                output_root=output_root,
                java=args.java,
                jar=args.beagle_jar,
                seed=args.seed,
                timeout_seconds=args.timeout_seconds,
            )
            summary = {
                "stage": "phase",
                "status": payload["status"],
                "chrom": payload["chrom"],
                "outputs": payload["outputs"],
                "counts": payload["counts"],
            }
        elif args.command == "convert":
            payload = execute_convert(
                args.run_root,
                args.chrom,
                args.v4_root,
                output_root=output_root,
            )
            summary = {
                "stage": "convert",
                "status": payload["status"],
                "chrom": payload["chrom"],
                "n_chunks": payload["chunking"]["n_chunks"],
                "projection_marker_count": payload["projection"]["projection_marker_count"],
                "outputs": "chunk directories plus SHA256SUMS",
            }
        else:
            raise Refusal(f"unknown stage: {args.command!r}")
        _print_result(summary)
        return 0
    except (Refusal, FileExistsError, OSError) as exc:
        _print_result({"status": "refused", "command": args.command, "error": str(exc)})
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
