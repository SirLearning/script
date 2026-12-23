#!/usr/bin/env python
"""Extract the V1_phylo 4DTv core-plus-outgroup alignments from main_v1.

The final per-arm PLINK 2 files under ``58run_v1_phylo/v1_phylo`` supply the
site universe for each arm.  This script intersects their PVAR records with the
canonical four-fold strict SNPLIST, matches every candidate uniquely to the
main_v1 arm on arm ID + position + REF + ALT, and reads the genotype row directly
from the main_v1 PLINK 1 ``.bed``.  Nothing is transformed: homozygous A1/A2 is
mapped to the matching REF/ALT base, while heterozygotes and missing calls both
become ``N``.

Site usability follows the 47/48 FASTA pool exactly: both REF and ALT must be
observed as homozygotes in the core, and the homozygous call fraction must be
at least 0.5.  Heterozygotes do not count as called because they are exported as
N.  Outgroups are exported at the same homologous sites but never participate
in the variable-site or call-rate test.  There is no Ts/Tv filter, no additional
genotype/MAF/LD filter, and no MAC recomputation here; those belong to the
upstream final per-arm PVAR.

Outputs are restricted to ``<run>/fourdtv/by_arm`` and
``<run>/fourdtv/by_group``.  Every file is opened exclusively and never
overwritten.  Re-running skips arms/groups only after verifying output hashes,
input fingerprints, sample/SNPLIST fingerprints, script SHA-256, and the common
run snapshot; an old artifact mixed with changed inputs or another run is
refused.
FASTA writes retry short ``pwrite`` results, reject zero/failed writes, fsync,
and re-read the final file to verify length and ACGTN-only bases.  Bad BED magic
or size is rejected before any arm output directory is created.

Stages (``--stage``):

``preflight``  validate sample lists, final PFILE paths and main_v1 paths;
               write nothing.
``arm``        process all 42 A/B/D arms, or ``--arms`` selections.
``group``      combine the 14 arms of each A/B/D subgenome into full FASTAs.
``all``        preflight + all arms + all groups.

The three trees use only the 42 A/B/D arms.  The final 000/043/044 files, if
present, are not part of the strict 4DTv universe (the canonical SNPLIST has
segments 1-42 only), so they contribute no tree columns.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import mmap
import os
import re
import shutil
import subprocess
import sys
import time
from contextlib import contextmanager
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterator, Sequence

for _key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True

try:
    import numpy as np
except ImportError as _exc:  # pragma: no cover - environment error
    raise SystemExit("numpy is required (use the stats or popstruct environment)") from _exc

DEFAULT_SNPLIST = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "04run_4dtv_position_table/wap.fourfold.strict.snplist"
)
DEFAULT_MAIN_V1 = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_v1"
)
SUBGENOMES = ("A", "B", "D")
SUBGENOME_ARMS: dict[str, tuple[int, ...]] = {
    "A": (1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38),
    "B": (3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40),
    "D": (5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42),
}
TREE_ARMS: tuple[int, ...] = tuple(
    sorted(number for arms in SUBGENOME_ARMS.values() for number in arms)
)
OTHER_ARMS = (0, 43, 44)
ARM_SUBGENOME = {
    number: subgenome
    for subgenome, arms in SUBGENOME_ARMS.items()
    for number in arms
}
MIN_HOMOZYGOUS_CALL_FRACTION = 0.5
ACGT = frozenset("ACGT")
ACGTN_BYTES = b"ACGTN"
TRANSITIONS = frozenset((frozenset("AG"), frozenset("CT")))
BED_MAGIC = b"\x6c\x1b\x01"
MISSING = ord("N")
DEFAULT_CHUNK_DECODED_ROWS = 2048
ZSTD_MAGIC = b"\x28\xb5\x2f\xfd"
GZIP_MAGIC = b"\x1f\x8b"

ARM_SCHEMA = "v1_phylo_4dtv.arm.v1"
GROUP_SCHEMA = "v1_phylo_4dtv.group.v1"
RUN_SNAPSHOT_SCHEMA = "v1_phylo_4dtv.run_snapshot.v1"
CONTENT_SHA256_LIMIT = 8 * 1024 * 1024

SITE_COLUMNS = (
    "arm",
    "chrom",
    "pos",
    "id",
    "ref",
    "alt",
    "ts_tv",
    "core_n",
    "core_hom_ref",
    "core_het",
    "core_hom_alt",
    "core_missing",
    "core_hom_called",
    "core_call_frac",
    "core_variable",
    "outgroup_n",
    "outgroup_hom_ref",
    "outgroup_het",
    "outgroup_hom_alt",
    "outgroup_missing",
    "usable",
    "reason",
)
SITE_HEADER = "\t".join(SITE_COLUMNS) + "\n"
SAMPLE_ARM_COLUMNS = ("arm", "order", "sample", "n_sites", "n_N", "n_acgt", "all_N")
SAMPLE_GROUP_COLUMNS = (
    "subgenome",
    "order",
    "sample",
    "n_sites",
    "n_N",
    "n_acgt",
    "all_N",
)
CHECK_COLUMNS = ("check", "observed", "expected", "ok", "detail")


class Refusal(RuntimeError):
    """The run must stop without touching an existing output."""


@dataclass(frozen=True)
class SampleGroup:
    subgenome: str
    core: tuple[str, ...]
    outgroup: tuple[str, ...]
    tree: tuple[str, ...]

    @property
    def core_set(self) -> frozenset[str]:
        return frozenset(self.core)

    @property
    def outgroup_set(self) -> frozenset[str]:
        return frozenset(self.outgroup)

    @property
    def tree_set(self) -> frozenset[str]:
        return frozenset(self.tree)


@dataclass(frozen=True)
class ArmPaths:
    arm: str
    number: int
    subgenome: str
    final_pgen: Path
    final_pvar: Path
    final_psam: Path
    main_pvar: Path
    main_psam: Path
    main_bed: Path
    main_bim: Path
    main_fam: Path


@dataclass(frozen=True)
class RunSnapshot:
    run_dir: Path
    pfile_dir: Path
    samples_dir: Path
    main_v1_dir: Path
    snplist: Path
    script_sha256: str
    samples_fingerprint: str
    snplist_fingerprint: str
    payload: dict
    fingerprint: str


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def arm_name(number: int) -> str:
    return f"chr{number:03d}"


def arm_number(token: str) -> int:
    text = str(token).strip()
    match = re.fullmatch(r"(?:chr)?(\d{1,3})", text)
    if not match:
        raise ValueError(f"invalid arm selector: {token!r}")
    number = int(match.group(1))
    if number not in ARM_SUBGENOME:
        raise ValueError(f"arm is not one of the 42 A/B/D arms: {number}")
    return number


def arm_paths(
    number: int,
    run_dir: Path,
    pfile_dir: Path,
    main_v1_dir: Path,
) -> ArmPaths:
    arm = arm_name(number)
    return ArmPaths(
        arm=arm,
        number=number,
        subgenome=ARM_SUBGENOME[number],
        final_pgen=pfile_dir / f"{arm}.plink2.pgen",
        final_pvar=pfile_dir / f"{arm}.plink2.pvar",
        final_psam=pfile_dir / f"{arm}.plink2.psam",
        main_pvar=main_v1_dir / f"{arm}.plink2.pvar",
        main_psam=main_v1_dir / f"{arm}.plink2.psam",
        main_bed=main_v1_dir / f"{arm}.plink.bed",
        main_bim=main_v1_dir / f"{arm}.plink.bim",
        main_fam=main_v1_dir / f"{arm}.plink.fam",
    )


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(1 << 20)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def _canonical_json_sha256(payload: object) -> str:
    encoded = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _file_fingerprint(
    path: Path,
    *,
    label: str,
    force_content_sha: bool = False,
) -> dict:
    """Return a stable input fingerprint, with content SHA for small files."""
    if not path.is_file():
        raise Refusal(f"{label} is missing: {path}")
    try:
        before = path.stat()
    except OSError as exc:
        raise Refusal(f"{label} is unreadable: {path}: {exc}") from exc
    record = {
        "path": str(path),
        "bytes": before.st_size,
        "stat": {
            "device": before.st_dev,
            "inode": before.st_ino,
            "mtime_ns": before.st_mtime_ns,
            "size": before.st_size,
        },
    }
    if force_content_sha or before.st_size <= CONTENT_SHA256_LIMIT:
        digest = sha256_file(path)
        after = path.stat()
        identity_before = (
            before.st_dev,
            before.st_ino,
            before.st_size,
            before.st_mtime_ns,
        )
        identity_after = (
            after.st_dev,
            after.st_ino,
            after.st_size,
            after.st_mtime_ns,
        )
        if identity_after != identity_before:
            raise Refusal(f"{label} changed while hashing: {path}")
        record["kind"] = "sha256"
        record["sha256"] = digest
    else:
        record["kind"] = "stat"
    return record


def _build_run_snapshot(
    run_dir: Path,
    pfile_dir: Path,
    samples_dir: Path,
    main_v1_dir: Path,
    snplist: Path,
) -> RunSnapshot:
    sample_records: dict[str, dict] = {}
    for subgenome in SUBGENOMES:
        for kind in ("core", "outgroup", "tree"):
            name = f"{subgenome}.{kind}.txt"
            sample_records[name] = _file_fingerprint(
                samples_dir / name,
                label=f"sample list {name}",
                force_content_sha=True,
            )
    snplist_record = _file_fingerprint(
        snplist, label="4DTv SNPLIST", force_content_sha=False
    )
    script_path = Path(__file__).resolve()
    script_record = _file_fingerprint(
        script_path, label="v1_phylo_4dtv script", force_content_sha=True
    )
    payload = {
        "schema": RUN_SNAPSHOT_SCHEMA,
        "paths": {
            "run_dir": str(run_dir),
            "pfile_dir": str(pfile_dir),
            "samples_dir": str(samples_dir),
            "main_v1": str(main_v1_dir),
            "snplist": str(snplist),
        },
        "script": script_record,
        "samples": sample_records,
        "snplist": snplist_record,
    }
    return RunSnapshot(
        run_dir=run_dir,
        pfile_dir=pfile_dir,
        samples_dir=samples_dir,
        main_v1_dir=main_v1_dir,
        snplist=snplist,
        script_sha256=script_record["sha256"],
        samples_fingerprint=_canonical_json_sha256(sample_records),
        snplist_fingerprint=_canonical_json_sha256(snplist_record),
        payload=payload,
        fingerprint=_canonical_json_sha256(payload),
    )


def _validate_run_fields(
    done: dict,
    snapshot: RunSnapshot,
    *,
    label: str,
) -> None:
    if done.get("script_sha256") != snapshot.script_sha256:
        raise Refusal(f"{label}: script SHA-256 does not match the current script")
    if done.get("samples_fingerprint") != snapshot.samples_fingerprint:
        raise Refusal(f"{label}: sample-list fingerprint does not match current samples")
    if done.get("snplist_fingerprint") != snapshot.snplist_fingerprint:
        raise Refusal(f"{label}: SNPLIST fingerprint does not match current SNPLIST")
    if done.get("run_snapshot") != snapshot.payload:
        raise Refusal(f"{label}: run snapshot does not match current inputs")
    if done.get("run_fingerprint") != snapshot.fingerprint:
        raise Refusal(f"{label}: run fingerprint does not match current run snapshot")


def _arm_input_fingerprints(paths: ArmPaths) -> dict[str, dict]:
    return {
        name: _file_fingerprint(path, label=f"{paths.arm} {name}")
        for name, path in (
            ("final_pgen", paths.final_pgen),
            ("final_pvar", paths.final_pvar),
            ("final_psam", paths.final_psam),
            ("main_pvar", paths.main_pvar),
            ("main_psam", paths.main_psam),
            ("main_bed", paths.main_bed),
            ("main_bim", paths.main_bim),
            ("main_fam", paths.main_fam),
        )
    }


def _read_id_file(path: Path, label: str) -> tuple[str, ...]:
    if not path.is_file():
        raise Refusal(f"{label} is missing: {path}")
    if path.is_symlink():
        raise Refusal(f"{label} must not be a symlink: {path}")
    ids: list[str] = []
    seen: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            value = line.strip()
            if not value:
                continue
            if any(char.isspace() for char in value) or not value.isascii():
                raise Refusal(f"{label}:{line_no}: invalid sample ID {value!r}")
            if value in seen:
                raise Refusal(f"{label}:{line_no}: duplicate sample ID {value!r}")
            seen.add(value)
            ids.append(value)
    if not ids:
        raise Refusal(f"{label} is empty: {path}")
    return tuple(ids)


def load_sample_groups(samples_dir: Path) -> dict[str, SampleGroup]:
    groups: dict[str, SampleGroup] = {}
    for subgenome in SUBGENOMES:
        core = _read_id_file(samples_dir / f"{subgenome}.core.txt", f"{subgenome}.core")
        outgroup = _read_id_file(
            samples_dir / f"{subgenome}.outgroup.txt", f"{subgenome}.outgroup"
        )
        tree = _read_id_file(samples_dir / f"{subgenome}.tree.txt", f"{subgenome}.tree")
        core_set = frozenset(core)
        outgroup_set = frozenset(outgroup)
        tree_set = frozenset(tree)
        if core_set & outgroup_set:
            raise Refusal(
                f"{subgenome}: core/outgroup overlap: "
                f"{sorted(core_set & outgroup_set)[:5]}"
            )
        expected = core_set | outgroup_set
        if tree_set != expected:
            missing = sorted(expected - tree_set)[:5]
            extra = sorted(tree_set - expected)[:5]
            raise Refusal(
                f"{subgenome}: tree must equal core union outgroup; "
                f"missing={missing}, extra={extra}"
            )
        if len(tree) != len(tree_set):
            raise Refusal(f"{subgenome}: duplicate IDs in tree file")
        groups[subgenome] = SampleGroup(subgenome, core, outgroup, tree)
    return groups


def detect_compression(path: Path) -> str:
    with path.open("rb") as handle:
        magic = handle.read(4)
    if magic == ZSTD_MAGIC:
        return "zstd"
    if magic[:2] == GZIP_MAGIC:
        return "gzip"
    return "plain"


@contextmanager
def open_text(path: Path, *, label: str) -> Iterator[object]:
    """Open plain, gzip or zstd text without loading the file into memory."""
    if not path.is_file():
        raise Refusal(f"{label} is missing: {path}")
    compression = detect_compression(path)
    if compression == "plain":
        with path.open("rt", encoding="utf-8") as handle:
            yield handle
        return
    if compression == "gzip":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            yield handle
        return
    zstd = shutil.which("zstd")
    if not zstd:
        raise Refusal(f"{label} is zstd-compressed but the zstd executable is unavailable")
    process = subprocess.Popen(
        [zstd, "-dc", "--", str(path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="strict",
        bufsize=1 << 20,
    )
    try:
        assert process.stdout is not None
        yield process.stdout
    finally:
        if process.stdout is not None:
            process.stdout.close()
        stderr = process.stderr.read() if process.stderr is not None else ""
        if process.stderr is not None:
            process.stderr.close()
        return_code = process.wait()
        if return_code != 0:
            raise Refusal(f"{label}: zstd failed ({return_code}): {stderr.strip()[:400]}")


def parse_pvar_line(line: str) -> tuple[str, int, str, str, str]:
    """Parse the first five PVAR columns without copying the INFO field."""
    fields: list[str] | None = None
    if "\t" in line:
        start = 0
        parsed: list[str] = []
        for index in range(5):
            cut = line.find("\t", start)
            if cut < 0:
                if index == 4:
                    parsed.append(line[start:])
                    fields = parsed
                break
            parsed.append(line[start:cut])
            start = cut + 1
        if fields is None and len(parsed) == 4:
            # Four fields only: not a valid PVAR row.
            fields = None
    if fields is None:
        fields = line.split()
    if len(fields) < 5:
        raise Refusal(f"short PVAR line: {line[:120]!r}")
    chrom_text, pos_text, variant_id, ref, alt = fields[:5]
    alt = alt.rstrip("\r\n")
    try:
        pos = int(pos_text)
    except ValueError as exc:
        raise Refusal(f"non-integer PVAR position: {pos_text!r}") from exc
    return chrom_text, pos, variant_id, ref, alt


def parse_arm_token(token: str) -> int:
    value = token.strip()
    if value.isdigit():
        return int(value)
    match = re.fullmatch(r"chr(\d{1,3})", value)
    if match:
        return int(match.group(1))
    raise Refusal(f"PVAR chromosome is not an arm id: {token!r}")


def iter_final_pvar(path: Path, number: int) -> Iterator[tuple[int, str, str]]:
    """Yield canonical SNP records and validate every final-PVAR row."""
    expected_id_prefix = str(number)
    with open_text(path, label=f"final PVAR {path}") as handle:
        for line_no, line in enumerate(handle, 1):  # type: ignore[union-attr]
            if not line or line.isspace() or line.startswith("#"):
                continue
            chrom_text, pos, variant_id, ref, alt = parse_pvar_line(line)
            if parse_arm_token(chrom_text) != number:
                raise Refusal(
                    f"{path}:{line_no}: chromosome {chrom_text!r} is not arm {number}"
                )
            if variant_id != f"{expected_id_prefix}-{pos}":
                raise Refusal(
                    f"{path}:{line_no}: ID {variant_id!r} != {expected_id_prefix}-{pos}"
                )
            if (
                len(ref) != 1
                or len(alt) != 1
                or ref not in ACGT
                or alt not in ACGT
                or ref == alt
            ):
                raise Refusal(
                    f"{path}:{line_no}: final PVAR must contain biallelic ACGT SNPs; "
                    f"got REF={ref!r} ALT={alt!r} at {variant_id}"
                )
            yield pos, ref, alt


def _resolve_final_pvar(path: Path) -> Path:
    candidates = [path, Path(str(path) + ".zst")]
    existing = [candidate for candidate in candidates if candidate.is_file()]
    if len(existing) > 1:
        raise Refusal(f"both plain and zstd final PVAR exist: {existing}")
    return existing[0] if existing else path


def resolve_arm_paths(paths: ArmPaths) -> ArmPaths:
    return replace(paths, final_pvar=_resolve_final_pvar(paths.final_pvar))


def iter_strict_blocks(
    path: Path, wanted: set[int]
) -> Iterator[tuple[int, set[int]]]:
    """Yield the wanted arms' SNPLIST positions from the global sorted file."""
    if not wanted:
        return
    current: int | None = None
    want = False
    positions: set[int] = set()
    with open_text(path, label=f"4DTv SNPLIST {path}") as handle:
        for line_no, line in enumerate(handle, 1):  # type: ignore[union-attr]
            text = line.strip()
            if not text:
                continue
            head, separator, tail = text.partition("-")
            if not separator:
                raise Refusal(f"{path}:{line_no}: malformed SNPLIST id {text!r}")
            try:
                chrom = int(head)
                pos = int(tail)
            except ValueError as exc:
                raise Refusal(f"{path}:{line_no}: malformed SNPLIST id {text!r}") from exc
            if chrom != current:
                if current is not None and want:
                    yield current, positions
                current = chrom
                want = chrom in wanted
                positions = set()
            if want:
                if pos in positions:
                    raise Refusal(f"{path}:{line_no}: duplicate SNPLIST position {text}")
                positions.add(pos)
    if current is not None and want:
        yield current, positions


def read_psam_ids(path: Path) -> list[str]:
    if not path.is_file():
        raise Refusal(f"PSAM is missing: {path}")
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n")
        if not header:
            raise Refusal(f"PSAM is empty: {path}")
        fields = header.split()
        iid_index: int | None = None
        has_header = header.startswith("#")
        if has_header:
            for index, name in enumerate(fields):
                if name.lstrip("#") == "IID":
                    iid_index = index
                    break
            if iid_index is None and fields and fields[0] == "#IID":
                iid_index = 0
        elif len(fields) >= 2:
            # Headerless two-column PSAM: FID IID.
            iid_index = 1
        ids: list[str] = []
        seen: set[str] = set()
        for line_no, line in enumerate(handle, 2 if has_header else 1):
            text = line.strip()
            if not text:
                continue
            row = text.split()
            if iid_index is not None and iid_index < len(row):
                value = row[iid_index]
            elif len(row) >= 2:
                value = row[1]
            else:
                value = row[0]
            if value in seen:
                raise Refusal(f"PSAM duplicate sample {value!r} at line {line_no}: {path}")
            seen.add(value)
            ids.append(value)
    if not ids:
        raise Refusal(f"PSAM has no samples: {path}")
    return ids


def read_fam_ids(path: Path) -> list[str]:
    if not path.is_file():
        raise Refusal(f"FAM is missing: {path}")
    ids: list[str] = []
    seen: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            fields = line.split()
            if len(fields) < 2:
                raise Refusal(f"{path}:{line_no}: short FAM line")
            value = fields[1]
            if value in seen:
                raise Refusal(f"{path}:{line_no}: duplicate FAM sample {value!r}")
            seen.add(value)
            ids.append(value)
    if not ids:
        raise Refusal(f"FAM has no samples: {path}")
    return ids


def _read_plink_samples(paths: ArmPaths) -> tuple[list[str], list[str], list[str]]:
    fam = read_fam_ids(paths.main_fam)
    psam = read_psam_ids(paths.main_psam)
    if fam != psam:
        raise Refusal(
            f"{paths.arm}: main_v1 FAM and PSAM orders differ; refusing BED column mapping"
        )
    return fam, psam, fam


def _validate_bed(path: Path, n_samples: int) -> tuple[int, int]:
    if not path.is_file():
        raise Refusal(f"main_v1 BED is missing: {path}")
    with path.open("rb") as handle:
        magic = handle.read(3)
    if magic != BED_MAGIC:
        raise Refusal(f"{path}: bad PLINK BED magic {magic!r}")
    bytes_per_sample = (n_samples + 3) // 4
    if bytes_per_sample <= 0:
        raise Refusal(f"{path}: invalid sample count {n_samples}")
    return bytes_per_sample, os.stat(path).st_size


class BedRows:
    """Read selected packed rows without leaving a numpy view on the mmap."""

    def __init__(self, mapping: mmap.mmap, n_variants: int, bytes_per_sample: int):
        self._mapping = mapping
        self._n_variants = n_variants
        self._bytes_per_sample = bytes_per_sample

    def rows(self, row_indices: np.ndarray) -> np.ndarray:
        view = np.frombuffer(
            self._mapping,
            dtype=np.uint8,
            count=self._n_variants * self._bytes_per_sample,
            offset=3,
        ).reshape(self._n_variants, self._bytes_per_sample)
        try:
            selected = view[row_indices].copy()
        finally:
            del view
        return selected


@contextmanager
def open_bed_rows(path: Path, n_samples: int, n_variants: int):
    bytes_per_sample, size = _validate_bed(path, n_samples)
    expected = 3 + n_variants * bytes_per_sample
    if size != expected:
        raise Refusal(
            f"{path}: BED size {size} != 3 + {n_variants}*{bytes_per_sample} = {expected}"
        )
    fd = os.open(path, os.O_RDONLY)
    mapping = mmap.mmap(fd, 0, access=mmap.ACCESS_READ)
    try:
        yield BedRows(mapping, n_variants, bytes_per_sample)
    finally:
        mapping.close()
        os.close(fd)


def decode_chunk(
    rows: np.ndarray,
    refs: list[str],
    alts: list[str],
    a1_is_ref: np.ndarray,
    sample_byte: np.ndarray,
    sample_shift: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Decode one block of selected BED rows into codes and exported bases."""
    codes = (rows[:, sample_byte] >> sample_shift) & 3
    nrows = rows.shape[0]
    ref_bytes = np.frombuffer("".join(refs).encode("ascii"), dtype=np.uint8).reshape(
        nrows, 1
    )
    alt_bytes = np.frombuffer("".join(alts).encode("ascii"), dtype=np.uint8).reshape(
        nrows, 1
    )
    a1_base = np.where(a1_is_ref[:, None], ref_bytes, alt_bytes)
    a2_base = np.where(a1_is_ref[:, None], alt_bytes, ref_bytes)
    bases = np.full(codes.shape, MISSING, dtype=np.uint8)
    np.copyto(bases, a1_base, where=(codes == 0))
    np.copyto(bases, a2_base, where=(codes == 3))
    return codes, bases


def transition_label(ref: str, alt: str) -> str:
    return "Ts" if frozenset((ref, alt)) in TRANSITIONS else "Tv"


def _write_exclusive(path: Path, text: str) -> None:
    data = text.encode("utf-8")
    with path.open("xb") as handle:
        written = handle.write(data)
        if written != len(data):
            raise Refusal(
                f"{path}: incomplete exclusive write ({written} of {len(data)} bytes)"
            )
        handle.flush()
        os.fsync(handle.fileno())


def _write_json_exclusive(path: Path, payload: dict) -> None:
    _write_exclusive(
        path, json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    )


def _pwrite_all(fd: int, data: bytes, offset: int, *, label: str) -> None:
    """Write all bytes with pwrite; reject zero/short/failed writes after retries."""
    if not data:
        return
    if offset < 0:
        raise Refusal(f"{label}: negative pwrite offset {offset}")
    total = len(data)
    written = 0
    while written < total:
        remaining = total - written
        try:
            count = os.pwrite(fd, data[written:], offset + written)
        except OSError as exc:
            raise Refusal(
                f"{label}: pwrite failed at offset {offset + written}: {exc}"
            ) from exc
        if not isinstance(count, int) or count <= 0:
            raise Refusal(
                f"{label}: pwrite returned {count!r} at offset {offset + written}; "
                f"wrote {written} of {total} bytes"
            )
        if count > remaining:
            raise Refusal(
                f"{label}: pwrite returned {count} for {remaining} remaining bytes "
                f"at offset {offset + written}"
            )
        written += count
    if written != total:
        raise Refusal(f"{label}: pwrite wrote {written} of {total} bytes")


def _verify_final_fasta(
    path: Path,
    tree_ids: Sequence[str],
    expected_sites: int,
    expected_n_counts: Sequence[int] | None,
    *,
    label: str,
) -> dict:
    """Verify final FASTA headers, lengths, ACGTN-only bases, and N counts."""
    digest = hashlib.sha256()
    consumed = 0
    with path.open("rb") as handle:
        for order, sample in enumerate(tree_ids):
            expected_header = f">{sample}\n".encode("utf-8")
            header = handle.readline()
            if header != expected_header:
                raise Refusal(
                    f"{label}: FASTA header/order mismatch at sample {sample}: "
                    f"expected {expected_header!r}, got {header!r}"
                )
            sequence_line = handle.readline()
            if not sequence_line.endswith(b"\n"):
                raise Refusal(
                    f"{label}: FASTA sequence for {sample} is missing a newline "
                    "terminator"
                )
            sequence = sequence_line[:-1]
            if len(sequence) != expected_sites:
                raise Refusal(
                    f"{label}: FASTA sequence length for {sample} is "
                    f"{len(sequence)}, expected {expected_sites}"
                )
            invalid = sequence.translate(None, ACGTN_BYTES)
            if invalid:
                raise Refusal(
                    f"{label}: sample {sample} contains non-ACGTN bytes "
                    f"{sorted(set(invalid))[:10]}"
                )
            if expected_n_counts is not None:
                observed_n = sequence.count(b"N")
                if observed_n != expected_n_counts[order]:
                    raise Refusal(
                        f"{label}: sample {sample} N count {observed_n} != "
                        f"{expected_n_counts[order]}"
                    )
            digest.update(header)
            digest.update(sequence_line)
            consumed += len(header) + len(sequence_line)
        extra = handle.read(1)
        if extra:
            raise Refusal(f"{label}: extra FASTA content after {len(tree_ids)} samples")
    actual_size = path.stat().st_size
    if actual_size != consumed:
        raise Refusal(
            f"{label}: FASTA byte length {actual_size} != consumed {consumed}"
        )
    return {
        "bytes": actual_size,
        "sha256": digest.hexdigest(),
        "records": len(tree_ids),
        "acgtn_check": True,
    }


def _validate_output_root(run_dir: Path) -> Path:
    out_root = run_dir / "fourdtv"
    if out_root.exists():
        if out_root.is_symlink() or not out_root.is_dir():
            raise Refusal(f"fourdtv must be a real directory: {out_root}")
    return out_root


def _ensure_dir(path: Path) -> None:
    if path.exists():
        if path.is_symlink() or not path.is_dir():
            raise Refusal(f"output target must be a real directory: {path}")
        return
    path.mkdir(parents=True, exist_ok=False)


def _ensure_empty_or_completed_dir(path: Path, done_path: Path) -> None:
    if not path.exists():
        return
    if path.is_symlink() or not path.is_dir():
        raise Refusal(f"output target must be a real directory: {path}")
    entries = list(path.iterdir())
    if not entries:
        return
    if not done_path.exists():
        raise Refusal(f"partial output exists without completion marker; refusing: {path}")


def _verify_done(
    directory: Path,
    done_name: str,
    schema: str,
    expected_identity: str,
    identity_key: str,
) -> dict | None:
    done_path = directory / done_name
    if not done_path.exists():
        return None
    try:
        data = json.loads(done_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise Refusal(f"corrupt completion marker: {done_path}") from exc
    if data.get("schema") != schema or data.get("status") != "complete":
        raise Refusal(f"invalid completion marker: {done_path}")
    if data.get(identity_key) != expected_identity:
        raise Refusal(
            f"{done_path}: {identity_key}={data.get(identity_key)!r}, "
            f"expected {expected_identity!r}"
        )
    expected_entries = set(data.get("outputs", {})) | {done_name}
    actual_entries = {entry.name for entry in directory.iterdir()}
    if actual_entries != expected_entries:
        raise Refusal(
            f"{directory}: unexpected output files: "
            f"{sorted(actual_entries - expected_entries)}"
        )
    for name, meta in data.get("outputs", {}).items():
        target = directory / name
        if not target.is_file():
            raise Refusal(f"{done_path}: missing output {name}")
        if target.stat().st_size != meta.get("bytes"):
            raise Refusal(f"{done_path}: byte count mismatch for {name}")
        if sha256_file(target) != meta.get("sha256"):
            raise Refusal(f"{done_path}: SHA-256 mismatch for {name}")
    return data


def _arm_dir(run_dir: Path, number: int) -> Path:
    return run_dir / "fourdtv" / "by_arm" / arm_name(number)


def _group_dir(run_dir: Path, subgenome: str) -> Path:
    return run_dir / "fourdtv" / "by_group" / subgenome


def _check_arm_completed(
    run_dir: Path,
    number: int,
    snapshot: RunSnapshot,
) -> dict | None:
    done_path = _arm_dir(run_dir, number) / "done.json"
    done = _verify_done(
        _arm_dir(run_dir, number),
        "done.json",
        ARM_SCHEMA,
        arm_name(number),
        "arm",
    )
    if done is None:
        return None
    if done.get("subgenome") != ARM_SUBGENOME[number]:
        raise Refusal(f"{done_path}: subgenome does not match arm {number}")
    if done.get("arm_number") != number:
        raise Refusal(f"{done_path}: arm_number does not match arm {number}")
    if not all(check.get("ok") is True for check in done.get("checks", [])):
        raise Refusal(f"{done_path}: arm checks are not all successful")
    _validate_run_fields(done, snapshot, label=str(done_path))
    paths = resolve_arm_paths(
        arm_paths(number, snapshot.run_dir, snapshot.pfile_dir, snapshot.main_v1_dir)
    )
    if done.get("final_pvar_compression") != detect_compression(paths.final_pvar):
        raise Refusal(f"{done_path}: final PVAR compression changed")
    current_inputs = _arm_input_fingerprints(paths)
    if done.get("input_fingerprints") != current_inputs:
        raise Refusal(
            f"{done_path}: current arm input fingerprints differ from done.json"
        )
    return done


def _group_input_fingerprints(
    run_dir: Path,
    arms: Sequence[int],
    arm_dones: dict[int, dict],
) -> dict[str, dict]:
    inputs: dict[str, dict] = {}
    for number in arms:
        arm = arm_name(number)
        arm_dir = _arm_dir(run_dir, number)
        done = arm_dones[number]
        outputs = done.get("outputs", {})
        done_path = arm_dir / "done.json"
        entry = {
            "done.json": {
                "path": str(done_path),
                "bytes": done_path.stat().st_size,
                "sha256": sha256_file(done_path),
            }
        }
        for name in ("sites.tsv", "sites.txt", "sample_audit.tsv"):
            meta = outputs.get(name)
            if meta is None:
                raise Refusal(f"{arm}: arm done.json has no {name} output record")
            entry[name] = {
                "path": str(arm_dir / name),
                "bytes": int(meta["bytes"]),
                "sha256": meta["sha256"],
            }
        usable = int(done.get("counts", {}).get("usable_sites", 0))
        if usable > 0:
            meta = outputs.get("tree.fa")
            if meta is None:
                raise Refusal(f"{arm}: arm done.json has no tree.fa output record")
            entry["tree.fa"] = {
                "path": str(arm_dir / "tree.fa"),
                "bytes": int(meta["bytes"]),
                "sha256": meta["sha256"],
            }
        inputs[arm] = entry
    return inputs


def _check_group_completed(
    run_dir: Path,
    subgenome: str,
    snapshot: RunSnapshot,
    arm_dones: dict[int, dict],
) -> dict | None:
    done_path = _group_dir(run_dir, subgenome) / "done.json"
    done = _verify_done(
        _group_dir(run_dir, subgenome),
        "done.json",
        GROUP_SCHEMA,
        subgenome,
        "subgenome",
    )
    if done is None:
        return None
    if not all(check.get("ok") is True for check in done.get("checks", [])):
        raise Refusal(f"{done_path}: group checks are not all successful")
    _validate_run_fields(done, snapshot, label=str(done_path))
    arms = SUBGENOME_ARMS[subgenome]
    expected_arm_names = [arm_name(number) for number in arms]
    if done.get("arms") != expected_arm_names:
        raise Refusal(f"{done_path}: arm list is not the expected 14 arms")
    expected_arm_runs = {
        arm_name(number): arm_dones[number].get("run_fingerprint") for number in arms
    }
    if done.get("arm_run_fingerprints") != expected_arm_runs:
        raise Refusal(f"{done_path}: arm run fingerprints differ from current arms")
    expected_inputs = _group_input_fingerprints(run_dir, arms, arm_dones)
    if done.get("input_fingerprints") != expected_inputs:
        raise Refusal(
            f"{done_path}: current group input fingerprints differ from done.json"
        )
    return done


def preflight(
    run_dir: Path,
    pfile_dir: Path,
    samples_dir: Path,
    main_v1_dir: Path,
    snplist: Path,
    arm_numbers: Sequence[int] | None = None,
) -> dict:
    groups = load_sample_groups(samples_dir)
    arms = tuple(arm_numbers) if arm_numbers is not None else TREE_ARMS
    report: dict = {
        "schema": "v1_phylo_4dtv.preflight.v1",
        "run_dir": str(run_dir),
        "sample_counts": {
            sg: {
                "core": len(group.core),
                "outgroup": len(group.outgroup),
                "tree": len(group.tree),
            }
            for sg, group in groups.items()
        },
        "arms": {},
        "snplist": {"path": str(snplist)},
        "main_v1": str(main_v1_dir),
    }
    if not snplist.is_file():
        raise Refusal(f"4DTv SNPLIST is missing: {snplist}")
    report["snplist"]["compression"] = detect_compression(snplist)
    missing: list[str] = []
    for number in arms:
        paths = resolve_arm_paths(arm_paths(number, run_dir, pfile_dir, main_v1_dir))
        arm_missing = []
        for required in (
            paths.final_pgen,
            paths.final_pvar,
            paths.final_psam,
            paths.main_pvar,
            paths.main_psam,
            paths.main_bed,
            paths.main_bim,
            paths.main_fam,
        ):
            if not required.is_file():
                arm_missing.append(str(required))
        if arm_missing:
            missing.extend(arm_missing)
            continue
        group = groups[paths.subgenome]
        final_ids = read_psam_ids(paths.final_psam)
        final_set = set(final_ids)
        if len(final_set) != len(final_ids):
            raise Refusal(f"final PSAM has duplicate IDs: {paths.final_psam}")
        absent_core = sorted(group.core_set - final_set)
        fam_ids = read_fam_ids(paths.main_fam)
        psam_ids = read_psam_ids(paths.main_psam)
        if fam_ids != psam_ids:
            raise Refusal(f"{paths.arm}: main_v1 FAM and PSAM orders differ")
        absent_tree = sorted(group.tree_set - set(fam_ids))
        report["arms"][paths.arm] = {
            "subgenome": paths.subgenome,
            "final_pvar": str(paths.final_pvar),
            "final_pvar_compression": detect_compression(paths.final_pvar),
            "main_pvar_compression": detect_compression(paths.main_pvar),
            "final_psam_samples": len(final_ids),
            "main_v1_fam_samples": len(fam_ids),
            "main_v1_psam_samples": len(psam_ids),
            "core_missing_from_final_psam": absent_core,
            "tree_missing_from_main_v1": absent_tree,
        }
        if absent_core:
            raise Refusal(
                f"{paths.arm}: core samples absent from final PSAM: {absent_core[:5]}"
            )
        if absent_tree:
            raise Refusal(
                f"{paths.arm}: tree samples absent from main_v1 FAM: {absent_tree[:5]}"
            )
    if missing:
        raise Refusal(
            "missing input files (first 20): " + ", ".join(missing[:20])
        )
    report["arms_checked"] = len(arms)
    report["others_note"] = (
        "strict 4DTv SNPLIST covers segments 1-42 only; 000/043/044 are not tree arms"
    )
    return report


def _new_arm_result(
    paths: ArmPaths,
    group: SampleGroup,
    final_pvar_compression: str,
    counts: dict,
    outputs: dict,
    checks: list[dict],
    snapshot: RunSnapshot,
    input_fingerprints: dict,
) -> dict:
    return {
        "schema": ARM_SCHEMA,
        "status": "complete",
        "arm": paths.arm,
        "arm_number": paths.number,
        "subgenome": paths.subgenome,
        "final_pvar_compression": final_pvar_compression,
        "run_fingerprint": snapshot.fingerprint,
        "script_sha256": snapshot.script_sha256,
        "samples_fingerprint": snapshot.samples_fingerprint,
        "snplist_fingerprint": snapshot.snplist_fingerprint,
        "run_snapshot": snapshot.payload,
        "samples": {
            "core": len(group.core),
            "outgroup": len(group.outgroup),
            "tree": len(group.tree),
        },
        "counts": counts,
        "outputs": outputs,
        "checks": checks,
        "inputs": {
            "final_pvar": str(paths.final_pvar),
            "final_psam": str(paths.final_psam),
            "final_pgen": str(paths.final_pgen),
            "main_v1_bed": str(paths.main_bed),
            "main_v1_bim": str(paths.main_bim),
            "main_v1_pvar": str(paths.main_pvar),
            "main_v1_fam": str(paths.main_fam),
            "main_v1_psam": str(paths.main_psam),
        },
        "input_fingerprints": input_fingerprints,
    }


def process_arm(
    run_dir: Path,
    number: int,
    group: SampleGroup,
    pfile_dir: Path,
    main_v1_dir: Path,
    strict_positions: set[int],
    chunk_rows: int = DEFAULT_CHUNK_DECODED_ROWS,
    snapshot: RunSnapshot | None = None,
) -> dict:
    paths = resolve_arm_paths(arm_paths(number, run_dir, pfile_dir, main_v1_dir))
    arm_dir = _arm_dir(run_dir, number)
    if snapshot is None:
        snapshot = _build_run_snapshot(
            run_dir,
            pfile_dir,
            run_dir / "samples",
            main_v1_dir,
            DEFAULT_SNPLIST,
        )
    completed = _check_arm_completed(run_dir, number, snapshot)
    if completed is not None:
        return completed
    _ensure_empty_or_completed_dir(arm_dir, arm_dir / "done.json")
    for required in (
        paths.final_pgen,
        paths.final_pvar,
        paths.final_psam,
        paths.main_pvar,
        paths.main_psam,
        paths.main_bed,
        paths.main_bim,
        paths.main_fam,
    ):
        if not required.is_file():
            raise Refusal(f"input file is missing: {required}")
    input_fingerprints = _arm_input_fingerprints(paths)
    final_ids = read_psam_ids(paths.final_psam)
    final_set = set(final_ids)
    if len(final_set) != len(final_ids):
        raise Refusal(f"final PSAM has duplicate IDs: {paths.final_psam}")
    absent_core = sorted(group.core_set - final_set)
    if absent_core:
        raise Refusal(
            f"{paths.arm}: core samples absent from final PSAM: {absent_core[:5]}"
        )
    final_pvar_compression = detect_compression(paths.final_pvar)

    # Read and validate the final PVAR; keep only strict positions, one record per
    # position.  The final PVAR is expected to be pre-filtered for keep80, indels,
    # MAC and core-limited F/P; those filters are intentionally not re-applied.
    candidates: list[tuple[int, str, str]] = []
    seen_positions: set[int] = set()
    final_records = 0
    final_strict_hits = 0
    for pos, ref, alt in iter_final_pvar(paths.final_pvar, number):
        final_records += 1
        if pos not in strict_positions:
            continue
        if pos in seen_positions:
            raise Refusal(
                f"{paths.arm}: multiple final PVAR records at strict position {pos}; "
                "cannot choose a unique homologous REF/ALT"
            )
        seen_positions.add(pos)
        final_strict_hits += 1
        candidates.append((pos, ref, alt))
    candidates.sort(key=lambda item: item[0])
    strict_absent_final = len(strict_positions) - final_strict_hits
    if final_records == 0:
        raise Refusal(f"{paths.final_pvar}: no PVAR records")

    fam_ids, _, _ = _read_plink_samples(paths)
    fam_index = {sample: index for index, sample in enumerate(fam_ids)}
    tree_ids = group.tree
    missing_tree = [sample for sample in tree_ids if sample not in fam_index]
    if missing_tree:
        raise Refusal(
            f"{paths.arm}: tree samples absent from main_v1 FAM: {missing_tree[:5]}"
        )
    tree_fam_indices = np.array([fam_index[sample] for sample in tree_ids], dtype=np.int64)
    core_mask = np.array(
        [sample in group.core_set for sample in tree_ids], dtype=bool
    )
    outgroup_mask = ~core_mask
    if not core_mask.any() or not outgroup_mask.any():
        raise Refusal(f"{paths.arm}: core/outgroup sample masks are empty")
    n_core = int(core_mask.sum())
    n_outgroup = int(outgroup_mask.sum())
    sample_byte = (tree_fam_indices // 4).astype(np.int64)
    sample_shift = ((tree_fam_indices % 4) * 2).astype(np.uint8)
    n_samples = len(fam_ids)

    # Match each candidate uniquely to main_v1 on (arm, position, REF, ALT), and
    # capture its BED row.  Read PVAR and BIM in lockstep; both are row-aligned.
    candidate_by_pos = {pos: index for index, (pos, _, _) in enumerate(candidates)}
    cand_row = np.full(len(candidates), -1, dtype=np.int64)
    cand_a1_is_ref = np.zeros(len(candidates), dtype=bool)
    main_records = 0
    with open_text(paths.main_pvar, label=f"main_v1 PVAR {paths.main_pvar}") as pvar_handle, paths.main_bim.open(encoding="utf-8") as bim_handle:
        for line in pvar_handle:  # type: ignore[union-attr]
            if not line or line.isspace() or line.startswith("#"):
                continue
            bim_line = bim_handle.readline()
            if not bim_line:
                raise Refusal(f"{paths.main_bim}: fewer BIM rows than main_v1 PVAR rows")
            chrom_text, pos, variant_id, ref, alt = parse_pvar_line(line)
            if parse_arm_token(chrom_text) != number:
                raise Refusal(
                    f"{paths.main_pvar}: main_v1 chromosome {chrom_text!r} is not arm {number}"
                )
            row_index = main_records
            main_records += 1
            cand_index = candidate_by_pos.get(pos)
            if cand_index is None:
                continue
            expected_pos, expected_ref, expected_alt = candidates[cand_index]
            if ref != expected_ref or alt != expected_alt:
                continue
            if variant_id != f"{number}-{pos}":
                raise Refusal(
                    f"{paths.main_pvar}: matched ID {variant_id!r} != {number}-{pos}"
                )
            if cand_row[cand_index] != -1:
                raise Refusal(
                    f"{paths.arm}: duplicate main_v1 match for {number}-{pos} "
                    f"{expected_ref}/{expected_alt}"
                )
            bim_fields = bim_line.split()
            if len(bim_fields) < 6:
                raise Refusal(f"{paths.main_bim}: short BIM row at {row_index}")
            if (
                parse_arm_token(bim_fields[0]) != number
                or bim_fields[1] != variant_id
                or int(bim_fields[3]) != pos
            ):
                raise Refusal(
                    f"{paths.main_bim}: row {row_index} does not align with main_v1 PVAR"
                )
            a1, a2 = bim_fields[4], bim_fields[5]
            if len(a1) != 1 or len(a2) != 1 or {a1, a2} != {expected_ref, expected_alt}:
                raise Refusal(
                    f"{paths.main_bim}: row {row_index} alleles {a1}/{a2} do not match "
                    f"REF/ALT {expected_ref}/{expected_alt}"
                )
            cand_row[cand_index] = row_index
            cand_a1_is_ref[cand_index] = a1 == expected_ref
        extra_bim = bim_handle.readline()
        if extra_bim:
            raise Refusal(f"{paths.main_bim}: more BIM rows than main_v1 PVAR rows")
    missing_matches = [
        f"{number}-{pos}" for pos, index in candidate_by_pos.items() if cand_row[index] == -1
    ]
    if missing_matches:
        raise Refusal(
            f"{paths.arm}: final PVAR candidates not uniquely matched in main_v1: "
            f"{missing_matches[:10]}"
        )

    # Validate the BED magic and exact payload size before creating any output.
    # A corrupt/truncated BED must not leave an arm directory that is later
    # permanently refused as partial.
    bytes_per_sample, bed_size = _validate_bed(paths.main_bed, n_samples)
    expected_bed_size = 3 + main_records * bytes_per_sample
    if bed_size != expected_bed_size:
        raise Refusal(
            f"{paths.main_bed}: BED size {bed_size} != expected "
            f"{expected_bed_size} for {main_records} variants and {n_samples} samples"
        )

    _ensure_dir(arm_dir.parent)
    _ensure_dir(arm_dir)
    for name in ("sites.tsv", "sites.txt", "sample_audit.tsv", "tree.fa", "done.json"):
        if (arm_dir / name).exists():
            raise Refusal(f"refusing to overwrite existing output: {arm_dir / name}")

    sites_path = arm_dir / "sites.tsv"
    sites_list_path = arm_dir / "sites.txt"
    sample_audit_path = arm_dir / "sample_audit.tsv"
    fasta_path = arm_dir / "tree.fa"
    sites_handle = sites_path.open("x", newline="", encoding="utf-8")
    sites_writer = csv.writer(sites_handle, delimiter="\t", lineterminator="\n")
    sites_writer.writerow(SITE_COLUMNS)
    sites_list_handle = sites_list_path.open("x", encoding="utf-8")

    usable_indices: list[int] = []
    n_n_per_sample = np.zeros(len(tree_ids), dtype=np.int64)
    not_variable = 0
    call_rate_failed = 0
    ts_usable = 0
    tv_usable = 0
    with open_bed_rows(paths.main_bed, n_samples, main_records) as bed_rows:
        for start in range(0, len(candidates), chunk_rows):
            stop = min(start + chunk_rows, len(candidates))
            indices = np.arange(start, stop, dtype=np.int64)
            refs = [candidates[index][1] for index in indices]
            alts = [candidates[index][2] for index in indices]
            codes, bases = decode_chunk(
                bed_rows.rows(cand_row[indices]),
                refs,
                alts,
                cand_a1_is_ref[indices],
                sample_byte,
                sample_shift,
            )
            core_codes = codes[:, core_mask]
            out_codes = codes[:, outgroup_mask]
            core_h1 = (core_codes == 0).sum(axis=1)
            core_h2 = (core_codes == 3).sum(axis=1)
            core_het = (core_codes == 2).sum(axis=1)
            core_missing = (core_codes == 1).sum(axis=1)
            flags = cand_a1_is_ref[indices]
            core_hom_ref = np.where(flags, core_h1, core_h2)
            core_hom_alt = np.where(flags, core_h2, core_h1)
            core_hom_called = core_hom_ref + core_hom_alt
            core_variable = (core_hom_ref > 0) & (core_hom_alt > 0)
            core_usable = core_variable & (
                core_hom_called * 2 >= n_core
            )
            out_h1 = (out_codes == 0).sum(axis=1)
            out_h2 = (out_codes == 3).sum(axis=1)
            out_het = (out_codes == 2).sum(axis=1)
            out_missing = (out_codes == 1).sum(axis=1)
            out_hom_ref = np.where(flags, out_h1, out_h2)
            out_hom_alt = np.where(flags, out_h2, out_h1)
            if core_usable.any():
                n_n_per_sample += (
                    bases[core_usable] == MISSING
                ).sum(axis=0, dtype=np.int64)
            for offset, cand_index in enumerate(indices):
                pos, ref, alt = candidates[int(cand_index)]
                variable = bool(core_variable[offset])
                usable = bool(core_usable[offset])
                if not variable:
                    reason = "not_variable_core"
                    not_variable += 1
                elif not usable:
                    reason = "call_rate_below_0.5"
                    call_rate_failed += 1
                else:
                    reason = "usable"
                call_frac = (
                    float(core_hom_called[offset]) / n_core if n_core else 0.0
                )
                sites_writer.writerow(
                    (
                        paths.arm,
                        number,
                        pos,
                        f"{number}-{pos}",
                        ref,
                        alt,
                        transition_label(ref, alt),
                        n_core,
                        int(core_hom_ref[offset]),
                        int(core_het[offset]),
                        int(core_hom_alt[offset]),
                        int(core_missing[offset]),
                        int(core_hom_called[offset]),
                        f"{call_frac:.6f}",
                        int(variable),
                        n_outgroup,
                        int(out_hom_ref[offset]),
                        int(out_het[offset]),
                        int(out_hom_alt[offset]),
                        int(out_missing[offset]),
                        int(usable),
                        reason,
                    )
                )
                if usable:
                    usable_indices.append(int(cand_index))
                    sites_list_handle.write(f"{number}-{pos}\n")
                    if transition_label(ref, alt) == "Ts":
                        ts_usable += 1
                    else:
                        tv_usable += 1
    sites_handle.close()
    sites_list_handle.close()
    usable_count = len(usable_indices)

    # Second pass: write the per-arm FASTA at exact offsets, sample-major, using
    # only the usable rows.  The sparse file is sized before any base is written.
    fasta_meta: dict | None = None
    if usable_count:
        headers = [f">{sample}\n".encode("utf-8") for sample in tree_ids]
        header_offsets: list[int] = []
        seq_offsets: list[int] = []
        running = 0
        for header in headers:
            header_offsets.append(running)
            running += len(header)
            seq_offsets.append(running)
            running += usable_count + 1
        total_size = running
        fd = os.open(fasta_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
        try:
            os.ftruncate(fd, total_size)
            for sample, header, header_offset, seq_offset in zip(
                tree_ids, headers, header_offsets, seq_offsets
            ):
                _pwrite_all(
                    fd, header, header_offset, label=f"{fasta_path}: header {sample}"
                )
                _pwrite_all(
                    fd,
                    b"\n",
                    seq_offset + usable_count,
                    label=f"{fasta_path}: newline {sample}",
                )
            with open_bed_rows(paths.main_bed, n_samples, main_records) as bed_rows:
                processed = 0
                for start in range(0, len(usable_indices), chunk_rows):
                    stop = min(start + chunk_rows, len(usable_indices))
                    subset = usable_indices[start:stop]
                    indices = np.array(subset, dtype=np.int64)
                    refs = [candidates[index][1] for index in indices]
                    alts = [candidates[index][2] for index in indices]
                    _, bases = decode_chunk(
                        bed_rows.rows(cand_row[indices]),
                        refs,
                        alts,
                        cand_a1_is_ref[indices],
                        sample_byte,
                        sample_shift,
                    )
                    length = len(indices)
                    for sample_index, seq_offset in enumerate(seq_offsets):
                        _pwrite_all(
                            fd,
                            bases[:, sample_index].tobytes(),
                            seq_offset + processed,
                            label=(
                                f"{fasta_path}: sequence {tree_ids[sample_index]} "
                                f"chunk {processed}"
                            ),
                        )
                    processed += length
                if processed != usable_count:
                    raise Refusal(
                        f"{fasta_path}: wrote {processed} of {usable_count} sequences"
                    )
            os.fsync(fd)
            observed_size = os.fstat(fd).st_size
            if observed_size != total_size:
                raise Refusal(
                    f"{fasta_path}: file size {observed_size} != expected {total_size}"
                )
        finally:
            os.close(fd)
        fasta_meta = _verify_final_fasta(
            fasta_path,
            tree_ids,
            usable_count,
            [int(value) for value in n_n_per_sample],
            label=f"{paths.arm} tree.fa",
        )
    # Sample audit (per arm); all_N is relative to this arm only.
    with sample_audit_path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SAMPLE_ARM_COLUMNS)
        for order, sample in enumerate(tree_ids):
            n_n = int(n_n_per_sample[order])
            writer.writerow(
                (
                    paths.arm,
                    order,
                    sample,
                    usable_count,
                    n_n,
                    usable_count - n_n,
                    int(usable_count > 0 and n_n == usable_count),
                )
            )

    checks = [
        {
            "check": "final_pvar_records",
            "observed": final_records,
            "expected": ">0",
            "ok": final_records > 0,
            "detail": str(paths.final_pvar),
        },
        {
            "check": "strict_candidates",
            "observed": len(candidates),
            "expected": final_strict_hits,
            "ok": len(candidates) == final_strict_hits,
            "detail": f"strict positions absent from final PVAR: {strict_absent_final}",
        },
        {
            "check": "unique_main_v1_matches",
            "observed": int((cand_row >= 0).sum()),
            "expected": len(candidates),
            "ok": int((cand_row >= 0).sum()) == len(candidates),
            "detail": "arm+position+REF+ALT unique match",
        },
        {
            "check": "usable_plus_excluded",
            "observed": usable_count + not_variable + call_rate_failed,
            "expected": len(candidates),
            "ok": usable_count + not_variable + call_rate_failed == len(candidates),
            "detail": "no candidate silently dropped",
        },
        {
            "check": "fasta_usable_site_count",
            "observed": usable_count,
            "expected": sum(1 for _ in sites_list_path.open(encoding="utf-8")),
            "ok": usable_count
            == sum(1 for _ in sites_list_path.open(encoding="utf-8")),
            "detail": "sites.txt line count",
        },
        {
            "check": "tree_sample_count",
            "observed": len(tree_ids),
            "expected": len(group.tree),
            "ok": len(tree_ids) == len(group.tree),
            "detail": "tree order preserved",
        },
    ]
    if usable_count and fasta_meta is not None:
        checks.extend(
            [
                {
                    "check": "tree_fasta_length",
                    "observed": fasta_meta["bytes"],
                    "expected": total_size,
                    "ok": fasta_meta["bytes"] == total_size,
                    "detail": "final FASTA byte length",
                },
                {
                    "check": "tree_fasta_records",
                    "observed": fasta_meta["records"],
                    "expected": len(tree_ids),
                    "ok": fasta_meta["records"] == len(tree_ids),
                    "detail": "final FASTA sample count",
                },
                {
                    "check": "tree_fasta_acgtn",
                    "observed": "ACGTN",
                    "expected": "ACGTN",
                    "ok": fasta_meta["acgtn_check"],
                    "detail": "all final sequence bases are ACGTN",
                },
            ]
        )
    if not all(check["ok"] for check in checks):
        raise Refusal(f"{paths.arm}: internal reconciliation check failed: {checks}")

    outputs: dict[str, dict] = {}
    for name in ("sites.tsv", "sites.txt", "sample_audit.tsv"):
        target = arm_dir / name
        outputs[name] = {"bytes": target.stat().st_size, "sha256": sha256_file(target)}
    if usable_count:
        assert fasta_meta is not None
        outputs["tree.fa"] = {
            "bytes": fasta_meta["bytes"],
            "sha256": fasta_meta["sha256"],
        }
    final_input_fingerprints = _arm_input_fingerprints(paths)
    if final_input_fingerprints != input_fingerprints:
        raise Refusal(
            f"{paths.arm}: input files changed during arm processing; "
            "refusing to write done.json"
        )
    checks.append(
        {
            "check": "input_fingerprints_stable",
            "observed": "unchanged",
            "expected": "unchanged",
            "ok": True,
            "detail": "input fingerprints were identical at start and end of arm",
        }
    )
    counts = {
        "final_pvar_records": final_records,
        "strict_positions": len(strict_positions),
        "strict_present_in_final": final_strict_hits,
        "strict_absent_from_final": strict_absent_final,
        "unique_main_v1_matches": len(candidates),
        "usable_sites": usable_count,
        "not_variable_core": not_variable,
        "call_rate_below_0.5": call_rate_failed,
        "ts_usable": ts_usable,
        "tv_usable": tv_usable,
        "core_samples": n_core,
        "outgroup_samples": n_outgroup,
        "tree_samples": len(tree_ids),
    }
    result = _new_arm_result(
        paths,
        group,
        final_pvar_compression,
        counts,
        outputs,
        checks,
        snapshot,
        input_fingerprints,
    )
    _write_json_exclusive(arm_dir / "done.json", result)
    log(
        f"{paths.arm}: {len(candidates)} strict candidates, {usable_count} usable "
        f"(Ts {ts_usable}, Tv {tv_usable})"
    )
    return result


def _write_tsv_rows(path: Path, columns: Sequence[str], rows: Sequence[dict]) -> None:
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(columns), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _read_sample_audit(path: Path) -> tuple[list[str], list[int]]:
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        expected = {"arm", "order", "sample", "n_sites", "n_N", "n_acgt", "all_N"}
        if set(reader.fieldnames or []) != expected:
            raise Refusal(f"{path}: unexpected sample audit columns")
        samples: list[str] = []
        n_n: list[int] = []
        for row in reader:
            samples.append(row["sample"])
            n_n.append(int(row["n_N"]))
    return samples, n_n


def process_group(
    run_dir: Path,
    subgenome: str,
    group: SampleGroup,
    snapshot: RunSnapshot | None = None,
) -> dict:
    if snapshot is None:
        snapshot = _build_run_snapshot(
            run_dir,
            run_dir / "v1_phylo",
            run_dir / "samples",
            DEFAULT_MAIN_V1,
            DEFAULT_SNPLIST,
        )
    arms = SUBGENOME_ARMS[subgenome]
    dones: dict[int, dict] = {}
    for number in arms:
        done = _check_arm_completed(run_dir, number, snapshot)
        if done is None:
            raise Refusal(
                f"{subgenome}: arm {arm_name(number)} is not complete; run --stage arm first"
            )
        if done.get("subgenome") != subgenome:
            raise Refusal(f"{arm_name(number)} belongs to {done.get('subgenome')}")
        dones[number] = done
    arm_run_fingerprints = {
        arm_name(number): dones[number].get("run_fingerprint") for number in arms
    }
    if len(set(arm_run_fingerprints.values())) != 1 or next(
        iter(arm_run_fingerprints.values())
    ) != snapshot.fingerprint:
        raise Refusal(
            f"{subgenome}: the 14 arms do not all belong to the current run fingerprint"
        )
    group_inputs = _group_input_fingerprints(run_dir, arms, dones)
    completed = _check_group_completed(run_dir, subgenome, snapshot, dones)
    if completed is not None:
        return completed
    group_dir = _group_dir(run_dir, subgenome)
    _ensure_empty_or_completed_dir(group_dir, group_dir / "done.json")
    usable_by_arm = {number: int(dones[number]["counts"]["usable_sites"]) for number in arms}
    total_sites = sum(usable_by_arm.values())
    if total_sites == 0:
        raise Refusal(f"{subgenome}: no usable sites across 14 arms; refusing to build a tree FASTA")
    tree_ids = group.tree
    arm_sample_n: dict[int, list[int]] = {}
    for number in arms:
        audit = _arm_dir(run_dir, number) / "sample_audit.tsv"
        samples, n_n = _read_sample_audit(audit)
        if samples != list(tree_ids):
            raise Refusal(
                f"{arm_name(number)}: sample audit order differs from {subgenome}.tree.txt"
            )
        if len(n_n) != len(tree_ids):
            raise Refusal(f"{arm_name(number)}: sample audit row count mismatch")
        arm_sample_n[number] = n_n

    _ensure_dir(group_dir.parent)
    _ensure_dir(group_dir)
    output_names = (
        f"{subgenome}.4dtv.fa",
        f"{subgenome}.4dtv.sites.txt",
        f"{subgenome}.site_audit.tsv",
        f"{subgenome}.sample_audit.tsv",
        f"{subgenome}.checks.tsv",
        f"{subgenome}.summary.json",
        "done.json",
    )
    for name in output_names:
        if (group_dir / name).exists():
            raise Refusal(f"refusing to overwrite existing output: {group_dir / name}")

    fasta_path = group_dir / f"{subgenome}.4dtv.fa"
    headers = [f">{sample}\n".encode("utf-8") for sample in tree_ids]
    header_offsets: list[int] = []
    seq_offsets: list[int] = []
    running = 0
    for header in headers:
        header_offsets.append(running)
        running += len(header)
        seq_offsets.append(running)
        running += total_sites + 1
    group_sample_n: list[int] = []
    group_all_n: list[str] = []
    arm_handles: dict[int, object] = {}
    fasta_meta: dict | None = None
    try:
        for number in arms:
            if usable_by_arm[number] == 0:
                continue
            fasta = _arm_dir(run_dir, number) / "tree.fa"
            if not fasta.is_file():
                raise Refusal(f"{arm_name(number)}: tree.fa missing for {usable_by_arm[number]} sites")
            arm_handles[number] = fasta.open("rb")
        fd = os.open(fasta_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
        try:
            os.ftruncate(fd, running)
            for sample, header, header_offset, seq_offset in zip(
                tree_ids, headers, header_offsets, seq_offsets
            ):
                _pwrite_all(
                    fd, header, header_offset, label=f"{fasta_path}: header {sample}"
                )
                _pwrite_all(
                    fd,
                    b"\n",
                    seq_offset + total_sites,
                    label=f"{fasta_path}: newline {sample}",
                )
            for order, sample in enumerate(tree_ids):
                combined = bytearray()
                arm_n_sum = 0
                for number in arms:
                    count = usable_by_arm[number]
                    if count == 0:
                        continue
                    handle = arm_handles[number]
                    expected_header = f">{sample}\n".encode("utf-8")
                    observed_header = handle.readline()
                    if observed_header != expected_header:  # type: ignore[union-attr]
                        raise Refusal(
                            f"{arm_name(number)}: FASTA header/order mismatch, "
                            f"expected {expected_header!r}, got {observed_header!r}"
                        )
                    sequence_line = handle.readline()  # type: ignore[union-attr]
                    if not sequence_line.endswith(b"\n"):
                        raise Refusal(
                            f"{arm_name(number)}: sample {sample} FASTA sequence "
                            "is missing a newline terminator"
                        )
                    sequence = sequence_line[:-1]
                    if len(sequence) != count:
                        raise Refusal(
                            f"{arm_name(number)}: sample {sample} sequence length "
                            f"{len(sequence)} != {count}"
                        )
                    invalid = sequence.translate(None, ACGTN_BYTES)
                    if invalid:
                        raise Refusal(
                            f"{arm_name(number)}: sample {sample} contains non-ACGTN "
                            f"bytes {sorted(set(invalid))[:10]}"
                        )
                    n_n = sequence.count(b"N")
                    if n_n != arm_sample_n[number][order]:
                        raise Refusal(
                            f"{arm_name(number)}: sample {sample} N count {n_n} != "
                            f"sample_audit {arm_sample_n[number][order]}"
                        )
                    arm_n_sum += n_n
                    combined.extend(sequence)
                if len(combined) != total_sites:
                    raise Refusal(
                        f"{subgenome}: sample {sample} combined length {len(combined)} "
                        f"!= {total_sites}"
                    )
                observed_n = combined.count(b"N")
                if observed_n != arm_n_sum:
                    raise Refusal(
                        f"{subgenome}: sample {sample} N reconciliation {observed_n} != {arm_n_sum}"
                    )
                group_sample_n.append(observed_n)
                if observed_n == total_sites:
                    group_all_n.append(sample)
                _pwrite_all(
                    fd,
                    bytes(combined),
                    seq_offsets[order],
                    label=f"{fasta_path}: sequence {sample}",
                )
            os.fsync(fd)
            observed_size = os.fstat(fd).st_size
            if observed_size != running:
                raise Refusal(
                    f"{fasta_path}: file size {observed_size} != expected {running}"
                )
        finally:
            os.close(fd)
        for number, handle in arm_handles.items():
            extra = handle.readline()  # type: ignore[union-attr]
            if extra:
                raise Refusal(f"{arm_name(number)}: extra FASTA content after tree samples")
        fasta_meta = _verify_final_fasta(
            fasta_path,
            tree_ids,
            total_sites,
            group_sample_n,
            label=f"{subgenome} group FASTA",
        )
    finally:
        for handle in arm_handles.values():
            handle.close()  # type: ignore[union-attr]

    # Group site list.
    sites_list_path = group_dir / f"{subgenome}.4dtv.sites.txt"
    written = 0
    with sites_list_path.open("x", encoding="utf-8") as out:
        for number in arms:
            source = _arm_dir(run_dir, number) / "sites.txt"
            with source.open(encoding="utf-8") as handle:
                for line in handle:
                    if line.strip():
                        out.write(line if line.endswith("\n") else line + "\n")
                        written += 1
        if written != total_sites:
            raise Refusal(f"{subgenome}: site list length {written} != {total_sites}")

    # Group site audit: concatenate the per-arm candidate audits.
    site_audit_path = group_dir / f"{subgenome}.site_audit.tsv"
    with site_audit_path.open("x", encoding="utf-8") as out:
        out.write(SITE_HEADER)
        for number in arms:
            source = _arm_dir(run_dir, number) / "sites.tsv"
            with source.open(encoding="utf-8") as handle:
                header = handle.readline()
                if header != SITE_HEADER:
                    raise Refusal(f"{source}: unexpected site audit header")
                while True:
                    block = handle.read(1 << 20)
                    if not block:
                        break
                    out.write(block)

    # Group sample audit.
    sample_audit_path = group_dir / f"{subgenome}.sample_audit.tsv"
    with sample_audit_path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SAMPLE_GROUP_COLUMNS)
        for order, sample in enumerate(tree_ids):
            n_n = group_sample_n[order]
            writer.writerow(
                (
                    subgenome,
                    order,
                    sample,
                    total_sites,
                    n_n,
                    total_sites - n_n,
                    int(n_n == total_sites),
                )
            )

    checks = [
        {
            "check": "arms_complete",
            "observed": len(dones),
            "expected": len(arms),
            "ok": len(dones) == len(arms),
            "detail": ",".join(arm_name(number) for number in arms),
        },
        {
            "check": "site_count_sum",
            "observed": total_sites,
            "expected": sum(usable_by_arm.values()),
            "ok": total_sites == sum(usable_by_arm.values()),
            "detail": "sum of per-arm usable sites",
        },
        {
            "check": "tree_sample_count",
            "observed": len(tree_ids),
            "expected": len(group.tree),
            "ok": len(tree_ids) == len(group.tree),
            "detail": "tree file order preserved",
        },
        {
            "check": "all_N_leaves",
            "observed": len(group_all_n),
            "expected": 0,
            "ok": not group_all_n,
            "detail": ",".join(group_all_n[:10]),
        },
        {
            "check": "site_list_length",
            "observed": written,
            "expected": total_sites,
            "ok": written == total_sites,
            "detail": f"{subgenome}.4dtv.sites.txt",
        },
        {
            "check": "sample_N_reconciliation",
            "observed": sum(group_sample_n),
            "expected": sum(group_sample_n),
            "ok": True,
            "detail": "each sample's arm N counts sum to group N counts",
        },
    ]
    if fasta_meta is None:
        raise Refusal(f"{subgenome}: final FASTA was not validated")
    checks.extend(
        [
            {
                "check": "group_fasta_length",
                "observed": fasta_meta["bytes"],
                "expected": running,
                "ok": fasta_meta["bytes"] == running,
                "detail": "final group FASTA byte length",
            },
            {
                "check": "group_fasta_records",
                "observed": fasta_meta["records"],
                "expected": len(tree_ids),
                "ok": fasta_meta["records"] == len(tree_ids),
                "detail": "final group FASTA sample count",
            },
            {
                "check": "group_fasta_acgtn",
                "observed": "ACGTN",
                "expected": "ACGTN",
                "ok": fasta_meta["acgtn_check"],
                "detail": "all final group sequence bases are ACGTN",
            },
        ]
    )
    if group_all_n:
        raise Refusal(f"{subgenome}: all-N leaves detected: {group_all_n[:10]}")
    _write_tsv_rows(group_dir / f"{subgenome}.checks.tsv", CHECK_COLUMNS, checks)
    summary = {
        "schema": GROUP_SCHEMA + ".summary",
        "subgenome": subgenome,
        "arms": [arm_name(number) for number in arms],
        "usable_sites": total_sites,
        "sites_by_arm": {arm_name(number): usable_by_arm[number] for number in arms},
        "tree_samples": len(tree_ids),
        "core_samples": len(group.core),
        "outgroup_samples": len(group.outgroup),
        "all_N_leaves": group_all_n,
        "ts_usable": sum(int(dones[number]["counts"].get("ts_usable", 0)) for number in arms),
        "tv_usable": sum(int(dones[number]["counts"].get("tv_usable", 0)) for number in arms),
        "checks": checks,
    }
    summary_path = group_dir / f"{subgenome}.summary.json"
    _write_json_exclusive(summary_path, summary)

    outputs = {}
    fasta_output_name = f"{subgenome}.4dtv.fa"
    for name in (
        fasta_output_name,
        f"{subgenome}.4dtv.sites.txt",
        f"{subgenome}.site_audit.tsv",
        f"{subgenome}.sample_audit.tsv",
        f"{subgenome}.checks.tsv",
        f"{subgenome}.summary.json",
    ):
        target = group_dir / name
        if name == fasta_output_name:
            assert fasta_meta is not None
            outputs[name] = {
                "bytes": fasta_meta["bytes"],
                "sha256": fasta_meta["sha256"],
            }
        else:
            outputs[name] = {
                "bytes": target.stat().st_size,
                "sha256": sha256_file(target),
            }
    current_group_inputs = _group_input_fingerprints(run_dir, arms, dones)
    if current_group_inputs != group_inputs:
        raise Refusal(
            f"{subgenome}: group input snapshots changed during group processing; "
            "refusing to write done.json"
        )
    result = {
        "schema": GROUP_SCHEMA,
        "status": "complete",
        "subgenome": subgenome,
        "run_fingerprint": snapshot.fingerprint,
        "script_sha256": snapshot.script_sha256,
        "samples_fingerprint": snapshot.samples_fingerprint,
        "snplist_fingerprint": snapshot.snplist_fingerprint,
        "run_snapshot": snapshot.payload,
        "arms": [arm_name(number) for number in arms],
        "arm_run_fingerprints": arm_run_fingerprints,
        "usable_sites": total_sites,
        "tree_samples": len(tree_ids),
        "core_samples": len(group.core),
        "outgroup_samples": len(group.outgroup),
        "counts": {
            "usable_sites": total_sites,
            "ts_usable": summary["ts_usable"],
            "tv_usable": summary["tv_usable"],
            "all_N_leaves": len(group_all_n),
        },
        "outputs": outputs,
        "checks": checks,
        "input_fingerprints": group_inputs,
    }
    _write_json_exclusive(group_dir / "done.json", result)
    log(
        f"{subgenome}: {total_sites} sites, {len(tree_ids)} tips, "
        f"Ts {summary['ts_usable']}, Tv {summary['tv_usable']}, all_N 0"
    )
    return result


def validate_run_dir(run_dir: str | Path) -> Path:
    path = Path(run_dir)
    if not path.is_absolute():
        raise Refusal("--run-dir must be an absolute path")
    if path.is_symlink():
        raise Refusal("--run-dir must not be a symlink")
    try:
        resolved = path.resolve(strict=True)
    except FileNotFoundError as exc:
        raise Refusal(f"--run-dir does not exist: {path}") from exc
    if resolved != path:
        raise Refusal(f"--run-dir is not canonical: {path} -> {resolved}")
    if not resolved.is_dir():
        raise Refusal(f"--run-dir is not a directory: {resolved}")
    if resolved.stat().st_uid != os.getuid():
        raise Refusal(f"--run-dir owner differs from current uid: {resolved}")
    if not re.fullmatch(r"\d+run_v1_phylo", resolved.name):
        raise Refusal(f"--run-dir must be named NNrun_v1_phylo: {resolved.name!r}")
    return resolved


def _selected_arms(selector: str | None) -> tuple[int, ...]:
    if not selector:
        return TREE_ARMS
    values = [item.strip() for item in selector.split(",") if item.strip()]
    if not values:
        raise Refusal("--arms is empty")
    numbers = tuple(sorted({arm_number(item) for item in values}))
    return numbers


def run(args: argparse.Namespace) -> dict:
    run_dir = validate_run_dir(args.run_dir)
    pfile_dir = Path(args.pfile_dir) if args.pfile_dir else run_dir / "v1_phylo"
    samples_dir = Path(args.samples_dir) if args.samples_dir else run_dir / "samples"
    main_v1_dir = Path(args.main_v1)
    snplist = Path(args.snplist)
    if not pfile_dir.is_absolute() or not samples_dir.is_absolute():
        raise Refusal("--pfile-dir and --samples-dir must be absolute")
    if not main_v1_dir.is_absolute() or not snplist.is_absolute():
        raise Refusal("--main-v1 and --snplist must be absolute")
    _validate_output_root(run_dir)

    if args.stage == "preflight":
        arms = _selected_arms(args.arms)
        return preflight(run_dir, pfile_dir, samples_dir, main_v1_dir, snplist, arms)

    snapshot = _build_run_snapshot(
        run_dir,
        pfile_dir,
        samples_dir,
        main_v1_dir,
        snplist,
    )
    groups = load_sample_groups(samples_dir)
    if args.stage in ("arm", "all"):
        if args.stage == "all" and args.arms:
            raise Refusal("--arms is only valid with --stage arm")
        arms = _selected_arms(args.arms)
        needed: list[int] = []
        completed: dict[int, dict] = {}
        for number in arms:
            done = _check_arm_completed(run_dir, number, snapshot)
            if done is None:
                needed.append(number)
            else:
                completed[number] = done
        if needed:
            # Validate all requested inputs before writing any arm output.
            preflight(
                run_dir,
                pfile_dir,
                samples_dir,
                main_v1_dir,
                snplist,
                tuple(needed),
            )
            wanted = set(needed)
            seen: set[int] = set()
            for number, positions in iter_strict_blocks(snplist, wanted):
                if number not in wanted:
                    continue
                group = groups[ARM_SUBGENOME[number]]
                completed[number] = process_arm(
                    run_dir,
                    number,
                    group,
                    pfile_dir,
                    main_v1_dir,
                    positions,
                    snapshot=snapshot,
                )
                seen.add(number)
                if seen == wanted:
                    break
            missing_blocks = sorted(wanted - seen)
            if missing_blocks:
                raise Refusal(
                    "SNPLIST has no block for arm(s): "
                    + ",".join(arm_name(number) for number in missing_blocks)
                )
        report = {
            "status": "ok",
            "run_dir": str(run_dir),
            "run_fingerprint": snapshot.fingerprint,
            "script_sha256": snapshot.script_sha256,
            "arms": {
                arm_name(number): {
                    "usable_sites": completed[number]["counts"]["usable_sites"],
                    "subgenome": completed[number]["subgenome"],
                }
                for number in arms
            },
        }
        if args.stage == "arm":
            return report

    if args.stage in ("group", "all"):
        group_results: dict[str, dict] = {}
        for subgenome in SUBGENOMES:
            group_results[subgenome] = process_group(
                run_dir, subgenome, groups[subgenome], snapshot=snapshot
            )
        return {
            "status": "ok",
            "run_dir": str(run_dir),
            "run_fingerprint": snapshot.fingerprint,
            "script_sha256": snapshot.script_sha256,
            "groups": {
                subgenome: {
                    "usable_sites": result["counts"]["usable_sites"],
                    "tree_samples": result["tree_samples"],
                    "all_N_leaves": result["counts"]["all_N_leaves"],
                }
                for subgenome, result in group_results.items()
            },
        }
    raise Refusal(f"unknown stage: {args.stage}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, help="absolute NNrun_v1_phylo directory")
    parser.add_argument(
        "--stage",
        choices=("preflight", "arm", "group", "all"),
        default="preflight",
        help="pipeline stage (default: preflight, read-only)",
    )
    parser.add_argument(
        "--arms",
        help="comma-separated arm ids for --stage arm, e.g. chr001,chr002 or 1,2",
    )
    parser.add_argument(
        "--pfile-dir",
        help="final per-arm PFILE directory (default: <run>/v1_phylo)",
    )
    parser.add_argument(
        "--samples-dir",
        help="core/outgroup/tree sample-list directory (default: <run>/samples)",
    )
    parser.add_argument(
        "--main-v1",
        default=str(DEFAULT_MAIN_V1),
        help="main_v1 per-arm PLINK files",
    )
    parser.add_argument(
        "--snplist",
        default=str(DEFAULT_SNPLIST),
        help="canonical wap.fourfold.strict.snplist",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    os.nice(19)
    try:
        result = run(args)
    except (Refusal, OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
