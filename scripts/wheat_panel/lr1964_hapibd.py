#!/usr/bin/env python3
"""Single-chromosome hap-IBD execution and LR-1964 sharing aggregation.

Inputs for one of the 21 A/B/D chromosomes are the fully phased 1,964-sample
VCF, its same-site four-column marker map, the cohort LR ID list, and the
CsRe low-resolution gap index.  The caller is only the official hap-IBD jar
with its default thresholds, 8 threads, and a 32 GiB JVM heap.

`run` is gated by --approved-create-result-dir and exclusively creates
hapibd_v1/<chrom>/.  `aggregate` reuses caller outputs in an existing result
directory and writes only new aggregation tables.  Neither mode deletes or
cleans any output or external-sort temporary file.  `plan` and `dry` never
invoke the jar and never create files.

The network table keeps two views for every unordered sample pair:
  * whole: the union of all four haplotype-combination intervals in cM;
  * strict: the same union after whole raw segments that overlap a declared
    >2 Mb/>2 cM map gap or a computed marker hole are excluded.
All possible cohort nodes are retained, including isolated nodes.

The PH acceptance contract is `phase_v1/<chrom>/ACCEPTED.json`.  Its
`status=complete`, `chrom`, and the SHA-256 fields for the same-directory
`lr.vcf.gz`, `markers_v1/<chrom>/lr.map`, `markers_v1/<chrom>/lr.manifest.json`,
and `cohort_v1/lr.ids` must match the actual files.  `dry`, `run`, and
`aggregate` all fail closed when the sentinel is missing, malformed, or stale.
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import hashlib
import heapq
import json
import math
import os
import re
import resource
import shutil
import signal
import stat
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Iterator, Mapping, Sequence

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964")
JAVA = Path("/data/home/tusr1/miniconda3/envs/popstruct/bin/java")
TIME_BIN = Path("/usr/bin/time")
HAP_IBD_JAR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "44run_finescale_ibd_pilot/hap_ibd_official_a3fdd2d/hap-ibd.jar"
)
HAP_IBD_JAR_SHA256 = "88a9565c0499d9f6840d6cdef56fe2b052cc4ac0ebaaacfe52d7a9a5e2f2d9a0"

CHROMS = tuple(f"chr{i}{sg}" for i in range(1, 8) for sg in "ABD")
VALID_CHROMS = frozenset(CHROMS)
EXPECTED_SAMPLES = 1964

THREADS = 8
HEAP_GIB = 32
XMX = f"-Xmx{HEAP_GIB}g"
CALL_TIMEOUT_SECONDS = 43200
CALL_KILL_GRACE_SECONDS = 10
# JVM heap is 32 GiB; this child address-space ceiling leaves headroom for
# metaspace, thread stacks, GC, and the /usr/bin/time wrapper process.
MAX_ADDRESS_SPACE_BYTES = 48 * 1024**3

GAP_MAX_BP = 2_000_000
GAP_MAX_CM = 2.0
ACCEPTED_FILENAME = "ACCEPTED.json"
ACCEPTED_STATUS = "complete"
ACCEPTED_HASH_FIELDS = (
    "vcf_sha256",
    "map_sha256",
    "ids_sha256",
    "marker_manifest_sha256",
)
ACCEPTED_REQUIRED_FIELDS = ("status", "chrom", *ACCEPTED_HASH_FIELDS)
GAP_CM_TOLERANCE = 1e-3
HAP_CM_TOLERANCE = 0.0011
LENGTH_EPS = 1e-9
LOW_MARKER_SEGMENT_THRESHOLD = 100

MIN_FREE_BYTES = 128 * 1024**3
MIN_RUNTIME_FREE_BYTES = 32 * 1024**3
DISK_CHECK_PAIR_ROWS = 100_000

SORT_CHUNK_ROWS = 250_000
MERGE_FANIN = 64
DEFAULT_LENGTHS = (2.0, 4.0, 6.0, 8.0, 10.0)

ALLOWED_GT = frozenset(("0|0", "0|1", "1|0", "1|1"))
EXPECTED_VCF_COLUMNS = [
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
HAP_IBD_DEFAULTS = {
    "min-seed": 2.0,
    "max-gap": 1000,
    "min-extend": 1.0,
    "min-output": 2.0,
    "min-markers": 100,
    "min-mac": 2,
}
# The hidden HBD channel is a separate file and is never aggregated as an edge.
HBD_POLICY = "hap-IBD .hbd.gz rows are counted and excluded; self-sample IBD rows are filtered"
PAIR_TABLE_FIELDS = [
    "chrom",
    "pair1",
    "pair2",
    "hap_combos",
    "raw_segments",
    "whole_total_cm",
    "whole_union_intervals",
    "whole_max_segment_cm",
    "strict_segments",
    "strict_total_cm",
    "strict_union_intervals",
    "strict_removed_segments",
    "strict_removed_cm",
    "min_segment_markers",
    "low_marker_segments_lt100",
]
NODE_TABLE_FIELDS = [
    "chrom",
    "sample",
    "whole_degree",
    "whole_total_cm",
    "strict_degree",
    "strict_total_cm",
    "whole_isolated",
    "strict_isolated",
]
THRESHOLD_FIELDS = [
    "chrom",
    "scheme",
    "min_length_cm",
    "edges",
    "total_cm",
    "zero_edge_pairs",
    "isolated_nodes",
    "nodes_with_edge",
]
LENGTH_HISTOGRAM_FIELDS = [
    "chrom",
    "scheme",
    "range_label",
    "lower_cm",
    "upper_cm",
    "segments",
    "reported_cm_sum",
]
UNRELIABLE_FIELDS = [
    "chrom",
    "source",
    "start_bp",
    "end_bp",
    "start_cm",
    "end_cm",
    "delta_cm",
]

RESOURCE_LIMITS = {
    "threads": THREADS,
    "jvm_heap_gib": HEAP_GIB,
    "jvm_xmx": XMX,
    "child_address_space_bytes": MAX_ADDRESS_SPACE_BYTES,
    "call_timeout_seconds": CALL_TIMEOUT_SECONDS,
    "kill_grace_seconds": CALL_KILL_GRACE_SECONDS,
    "java": str(JAVA),
    "time_binary": str(TIME_BIN),
    "jar": str(HAP_IBD_JAR),
    "jar_sha256": HAP_IBD_JAR_SHA256,
    "disk_preflight_floor_bytes": MIN_FREE_BYTES,
    "disk_runtime_floor_bytes": MIN_RUNTIME_FREE_BYTES,
    "external_sort_chunk_rows": SORT_CHUNK_ROWS,
    "external_sort_merge_fanin": MERGE_FANIN,
    "no_cleanup": True,
}


class Refusal(ValueError):
    """Fail-closed validation or safety refusal."""


# ---------------------------------------------------------------------------
# Generic safety and hashing helpers


def _absolute(path: Path, label: str = "path") -> Path:
    path = Path(path)
    if not path.is_absolute():
        raise Refusal(f"{label} must be absolute: {path}")
    return path


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def command_sha256(command: Sequence[str]) -> str:
    return hashlib.sha256("\0".join(str(x) for x in command).encode("utf-8")).hexdigest()


def verify_run_root(root: Path = ROOT, require_write: bool = False) -> Path:
    root = _absolute(root, "run root")
    if os.path.islink(root) or os.path.realpath(root) != str(root):
        raise Refusal(f"run root is a link or resolves elsewhere: {root}")
    try:
        status = root.lstat()
    except FileNotFoundError as exc:
        raise Refusal(f"missing run root: {root}") from exc
    if not stat.S_ISDIR(status.st_mode):
        raise Refusal(f"run root is not a directory: {root}")
    if status.st_uid != os.geteuid():
        raise Refusal(f"run root is not owned by current user: {root}")
    if require_write and not os.access(root, os.W_OK | os.X_OK):
        raise Refusal(f"run root is not writable: {root}")
    return root


def verify_input_file(path: Path, root: Path, role: str) -> Path:
    path = _absolute(path, role)
    root = _absolute(root, "run root")
    if os.path.islink(path) or os.path.realpath(path) != str(path):
        raise Refusal(f"{role} is a link or resolves elsewhere: {path}")
    try:
        status = path.lstat()
    except FileNotFoundError as exc:
        raise Refusal(f"missing {role}: {path}") from exc
    if not stat.S_ISREG(status.st_mode):
        raise Refusal(f"{role} is not a regular file: {path}")
    if status.st_uid != os.geteuid():
        raise Refusal(f"{role} is not owned by current user: {path}")
    real_root = os.path.realpath(root)
    if os.path.commonpath([os.path.realpath(path), real_root]) != real_root:
        raise Refusal(f"{role} is outside the verified run root: {path}")
    current = path.parent
    while True:
        if os.path.islink(current) or os.path.realpath(current) != str(current):
            raise Refusal(f"{role} parent is a link or resolves elsewhere: {current}")
        parent_status = current.lstat()
        if not stat.S_ISDIR(parent_status.st_mode):
            raise Refusal(f"{role} parent is not a directory: {current}")
        if parent_status.st_uid != os.geteuid():
            raise Refusal(f"{role} parent is not owned by current user: {current}")
        if current == root:
            break
        if current.parent == current:
            raise Refusal(f"{role} does not descend from {root}")
        current = current.parent
    return path


def verify_toolchain() -> dict:
    for label, path, executable in (
        ("java", JAVA, True),
        ("time", TIME_BIN, True),
    ):
        if not path.is_file():
            raise Refusal(f"missing {label}: {path}")
        if executable and not os.access(path, os.X_OK):
            raise Refusal(f"{label} is not executable: {path}")
    if not HAP_IBD_JAR.is_file():
        raise Refusal(f"missing hap-IBD jar: {HAP_IBD_JAR}")
    return {
        "java": str(JAVA),
        "java_realpath": os.path.realpath(JAVA),
        "time": str(TIME_BIN),
        "jar": str(HAP_IBD_JAR),
    }


def verify_jar(path: Path = HAP_IBD_JAR, expected: str = HAP_IBD_JAR_SHA256) -> dict:
    path = _absolute(Path(path), "hap-IBD jar")
    if os.path.islink(path) or os.path.realpath(path) != str(path):
        raise Refusal(f"hap-IBD jar is a link or resolves elsewhere: {path}")
    if not path.is_file():
        raise Refusal(f"missing hap-IBD jar: {path}")
    status = path.lstat()
    if status.st_uid != os.geteuid():
        raise Refusal(f"hap-IBD jar is not owned by current user: {path}")
    actual = sha256_file(path)
    if actual != expected:
        raise Refusal(f"hap-IBD jar SHA-256 mismatch: {actual} != {expected}")
    return {
        "path": str(path),
        "sha256": actual,
        "bytes": status.st_size,
        "expected_sha256": expected,
        "matches_expected": True,
    }


def _expected_hashes_from_json_manifest(
    target: Path, manifest: Path
) -> Iterable[tuple[str, str]]:
    try:
        obj = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise Refusal(f"cannot read hash manifest {manifest}: {exc}") from exc
    if not isinstance(obj, dict):
        return
    for section in ("outputs", "inputs"):
        block = obj.get(section)
        if not isinstance(block, dict):
            continue
        for key, meta in block.items():
            if not isinstance(meta, dict):
                continue
            digest = meta.get("sha256")
            if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
                continue
            path_value = meta.get("path")
            matches = False
            if isinstance(path_value, str) and path_value:
                candidate = Path(path_value)
                if not candidate.is_absolute():
                    candidate = manifest.parent / candidate
                matches = os.path.abspath(str(candidate)) == os.path.abspath(str(target))
            else:
                if str(key) == target.name:
                    matches = True
                else:
                    try:
                        matches = str(key) == os.path.relpath(
                            os.path.abspath(str(target)),
                            os.path.abspath(str(manifest.parent)),
                        )
                    except ValueError:
                        matches = False
            if matches:
                yield digest, f"{manifest}:{section}.{key}"


def _expected_hashes_from_sums(target: Path, manifest: Path) -> Iterable[tuple[str, str]]:
    try:
        lines = manifest.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise Refusal(f"cannot read {manifest}: {exc}") from exc
    wanted = os.path.abspath(str(target))
    for lineno, line in enumerate(lines, 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split(None, 1)
        if len(fields) != 2 or not re.fullmatch(r"[0-9a-f]{64}", fields[0]):
            continue
        name = fields[1].strip()
        if name.startswith("*"):
            name = name[1:]
        candidate = Path(name)
        if not candidate.is_absolute():
            candidate = manifest.parent / candidate
        if os.path.abspath(str(candidate)) == wanted:
            yield fields[0], f"{manifest}:{lineno}"


def _expected_hashes_from_tsv_manifest(
    target: Path, manifest: Path
) -> Iterable[tuple[str, str]]:
    try:
        lines = manifest.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise Refusal(f"cannot read {manifest}: {exc}") from exc
    if not lines:
        return
    header = lines[0].split("\t")
    if "sha256" not in header or "path" not in header:
        return
    hash_index = header.index("sha256")
    path_index = header.index("path")
    wanted = os.path.abspath(str(target))
    for lineno, line in enumerate(lines[1:], 2):
        if not line:
            continue
        fields = line.split("\t")
        if max(hash_index, path_index) >= len(fields):
            continue
        digest = fields[hash_index]
        if not re.fullmatch(r"[0-9a-f]{64}", digest):
            continue
        candidate = Path(fields[path_index])
        if not candidate.is_absolute():
            candidate = manifest.parent / candidate
        if os.path.abspath(str(candidate)) == wanted:
            yield digest, f"{manifest}:{lineno}"


def find_expected_hashes(target: Path, root: Path) -> list[tuple[str, str]]:
    """Find upstream expected hashes without modifying any manifest."""
    target = _absolute(Path(target), "hashed target")
    root = _absolute(Path(root), "run root")
    directories: list[Path] = []
    current = target.parent
    while True:
        if current not in directories:
            directories.append(current)
        if current == root or current.parent == current:
            break
        current = current.parent
    results: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for directory in directories:
        for name in ("lr.manifest.json", "manifest.json"):
            manifest = directory / name
            if manifest.is_file() and not manifest.is_symlink():
                for item in _expected_hashes_from_json_manifest(target, manifest):
                    if item not in seen:
                        seen.add(item)
                        results.append(item)
        for name in ("SHA256SUMS", "sha256sums.txt"):
            manifest = directory / name
            if manifest.is_file() and not manifest.is_symlink():
                for item in _expected_hashes_from_sums(target, manifest):
                    if item not in seen:
                        seen.add(item)
                        results.append(item)
        manifest = directory / "hashes.tsv"
        if manifest.is_file() and not manifest.is_symlink():
            for item in _expected_hashes_from_tsv_manifest(target, manifest):
                if item not in seen:
                    seen.add(item)
                    results.append(item)
    return results


def hash_check(
    path: Path,
    root: Path,
    role: str,
    require_expected: bool,
    *,
    extra_expected: Sequence[tuple[str, str]] = (),
    actual_sha256: str | None = None,
) -> dict:
    actual = sha256_file(path) if actual_sha256 is None else actual_sha256
    status = path.stat()
    expected = list(find_expected_hashes(path, root))
    seen = {item for item in expected}
    for item in extra_expected:
        if item not in seen:
            seen.add(item)
            expected.append(item)
    if require_expected and not expected:
        raise Refusal(
            f"no upstream expected SHA-256 provenance found for {role}: {path}"
        )
    for expected_sha, origin in expected:
        if actual != expected_sha:
            raise Refusal(
                f"{role} SHA-256 mismatch: actual {actual} != {expected_sha} "
                f"from {origin}"
            )
    return {
        "path": str(path),
        "sha256": actual,
        "bytes": status.st_size,
        "expected": [
            {"sha256": digest, "origin": origin} for digest, origin in expected
        ],
        "verified_against_upstream": bool(expected),
    }


# ---------------------------------------------------------------------------
# Inputs, map, gaps, and VCF validation


@dataclass(frozen=True)
class GeneticMap:
    chrom: str
    bps: tuple[int, ...]
    cms: tuple[float, ...]
    ids: tuple[str, ...]

    @property
    def n_markers(self) -> int:
        return len(self.bps)

    def cm_at(self, position: int) -> float:
        position = int(position)
        index = bisect.bisect_left(self.bps, position)
        if index < len(self.bps) and self.bps[index] == position:
            return self.cms[index]
        if index == 0 or index == len(self.bps):
            raise Refusal(f"position {position} outside map range for {self.chrom}")
        left_bp, right_bp = self.bps[index - 1], self.bps[index]
        left_cm, right_cm = self.cms[index - 1], self.cms[index]
        return left_cm + (right_cm - left_cm) * (position - left_bp) / (right_bp - left_bp)

    def has_position(self, position: int) -> bool:
        index = bisect.bisect_left(self.bps, position)
        return index < len(self.bps) and self.bps[index] == position


@dataclass(frozen=True)
class Gap:
    chrom: str
    start_bp: int
    end_bp: int
    delta_cm: float
    source: str
    delta_verified: bool = True


@dataclass(frozen=True)
class GapSet:
    chrom: str
    declared: tuple[Gap, ...]
    marker_holes: tuple[Gap, ...]
    merged_starts: tuple[int, ...]
    merged_ends: tuple[int, ...]

    def overlaps(self, start_bp: int, end_bp: int) -> bool:
        """Half-open overlap test; touching a gap anchor is not crossing it."""
        if not self.merged_ends:
            return False
        index = bisect.bisect_right(self.merged_ends, start_bp)
        return index < len(self.merged_ends) and self.merged_starts[index] < end_bp

    @property
    def merged(self) -> tuple[tuple[int, int], ...]:
        return tuple(zip(self.merged_starts, self.merged_ends))


@dataclass(frozen=True)
class Segment:
    pair1: str
    pair2: str
    start_bp: int
    end_bp: int
    cm_start: float
    cm_end: float
    reported_cm: float
    combo: int
    marker_count: int


@dataclass(frozen=True)
class InputBundle:
    chrom: str
    root: Path
    paths: Mapping[str, Path]
    ids: tuple[str, ...]
    gamap: GeneticMap
    gaps: GapSet
    vcf_stats: Mapping[str, object]
    hash_checks: Mapping[str, Mapping[str, object]]
    accepted_sentinel: Mapping[str, object] | None = None


@dataclass
class ParseStats:
    raw_lines: int = 0
    self_pairs_removed: int = 0
    kept_segments: int = 0
    low_marker_segments: int = 0
    marker_count_sum: int = 0
    min_marker_count: int | None = None

    def add_marker_count(self, value: int) -> None:
        self.marker_count_sum += value
        if self.min_marker_count is None or value < self.min_marker_count:
            self.min_marker_count = value
        if value < LOW_MARKER_SEGMENT_THRESHOLD:
            self.low_marker_segments += 1


def source_paths(root: Path, chrom: str) -> dict[str, Path]:
    root = _absolute(Path(root), "run root")
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    return {
        "vcf": root / "phase_v1" / chrom / "lr.vcf.gz",
        "map": root / "markers_v1" / chrom / "lr.map",
        "ids": root / "cohort_v1" / "lr.ids",
        "gaps": root / "maps_v1" / f"{chrom}.gaps.tsv",
    }


def accepted_path(root: Path, chrom: str) -> Path:
    root = _absolute(Path(root), "run root")
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    return root / "phase_v1" / chrom / ACCEPTED_FILENAME


def _unique_json_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            raise Refusal(f"duplicate JSON key in {ACCEPTED_FILENAME}: {key}")
        result[key] = value
    return result


def _validate_sha256_field(label: str, value: object) -> str:
    if not isinstance(value, str) or re.fullmatch(r"[0-9a-f]{64}", value) is None:
        raise Refusal(f"{ACCEPTED_FILENAME} {label} is not a lowercase SHA-256")
    return value


def verify_accepted_sentinel(
    chrom: str,
    root: Path,
    paths: Mapping[str, Path] | None = None,
) -> dict:
    root = verify_run_root(root)
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    source = source_paths(root, chrom) if paths is None else paths
    accepted = accepted_path(root, chrom)
    verify_input_file(accepted, root, f"{ACCEPTED_FILENAME}")

    # The sentinel must name the fixed PH layout; its hashes then bind the
    # files rather than arbitrary paths supplied by a caller.
    contract_paths = {
        "vcf": accepted.parent / "lr.vcf.gz",
        "map": root / "markers_v1" / chrom / "lr.map",
        "ids": root / "cohort_v1" / "lr.ids",
        "marker_manifest": root / "markers_v1" / chrom / "lr.manifest.json",
    }
    for role in ("vcf", "map", "ids"):
        if _absolute(Path(source[role]), role) != _absolute(contract_paths[role], role):
            raise Refusal(f"PH contract path mismatch for {role}: {source[role]}")
    for role, path in contract_paths.items():
        verify_input_file(path, root, f"ACCEPTED {role}")

    try:
        raw = accepted.read_bytes()
    except OSError as exc:
        raise Refusal(f"cannot read {ACCEPTED_FILENAME}: {accepted}: {exc}") from exc
    try:
        obj = json.loads(
            raw.decode("utf-8"), object_pairs_hook=_unique_json_object
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise Refusal(f"invalid {ACCEPTED_FILENAME}: {accepted}: {exc}") from exc
    if not isinstance(obj, dict):
        raise Refusal(f"{ACCEPTED_FILENAME} is not a JSON object: {accepted}")
    missing = [field for field in ACCEPTED_REQUIRED_FIELDS if field not in obj]
    if missing:
        raise Refusal(
            f"{ACCEPTED_FILENAME} lacks required fields: {', '.join(missing)}"
        )
    if obj["status"] != ACCEPTED_STATUS:
        raise Refusal(
            f"{ACCEPTED_FILENAME} status is not {ACCEPTED_STATUS!r}: {obj['status']!r}"
        )
    if obj["chrom"] != chrom:
        raise Refusal(
            f"{ACCEPTED_FILENAME} chrom mismatch: {obj['chrom']!r} != {chrom!r}"
        )
    fields: dict[str, str] = {
        "status": ACCEPTED_STATUS,
        "chrom": chrom,
    }
    for field in ACCEPTED_HASH_FIELDS:
        fields[field] = _validate_sha256_field(field, obj[field])
    actual_sha256 = {
        role: sha256_file(path) for role, path in contract_paths.items()
    }
    actual_bytes = {
        role: path.stat().st_size for role, path in contract_paths.items()
    }
    role_fields = {
        "vcf": "vcf_sha256",
        "map": "map_sha256",
        "ids": "ids_sha256",
        "marker_manifest": "marker_manifest_sha256",
    }
    for role, field in role_fields.items():
        if fields[field] != actual_sha256[role]:
            raise Refusal(
                f"{ACCEPTED_FILENAME} {field} mismatch: "
                f"declared {fields[field]} != actual {actual_sha256[role]}"
            )
    return {
        "path": str(accepted),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
        "fields": fields,
        "actual_sha256": actual_sha256,
        "actual_bytes": actual_bytes,
        "marker_manifest_path": str(contract_paths["marker_manifest"]),
        "verified": True,
    }


def result_root(root: Path, chrom: str) -> Path:
    root = _absolute(Path(root), "run root")
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    return root / "hapibd_v1" / chrom


def result_prefix(root: Path, chrom: str) -> Path:
    return result_root(root, chrom) / "lr1964"


def expected_caller_outputs(prefix: Path) -> dict[str, Path]:
    prefix = _absolute(Path(prefix), "caller prefix")
    return {
        "ibd": Path(str(prefix) + ".ibd.gz"),
        "hbd": Path(str(prefix) + ".hbd.gz"),
        "log": Path(str(prefix) + ".log"),
    }


def build_command(root: Path, chrom: str) -> list[str]:
    paths = source_paths(root, chrom)
    prefix = result_prefix(root, chrom)
    return [
        str(JAVA),
        XMX,
        f"-XX:ActiveProcessorCount={THREADS}",
        "-jar",
        str(HAP_IBD_JAR),
        f"gt={paths['vcf']}",
        f"map={paths['map']}",
        f"out={prefix}",
        f"nthreads={THREADS}",
    ]


def read_ids(path: Path, expected: int = EXPECTED_SAMPLES) -> tuple[str, ...]:
    text = Path(path).read_text(encoding="utf-8")
    lines = text.splitlines()
    ids: list[str] = []
    for lineno, line in enumerate(lines, 1):
        if line == "" or any(ch.isspace() for ch in line):
            raise Refusal(f"lr.ids line {lineno} is blank, padded, or multi-column: {path}")
        if line.startswith("#"):
            raise Refusal(f"lr.ids must be headerless: {path}")
        ids.append(line)
    if len(ids) != expected:
        raise Refusal(f"lr.ids has {len(ids)} IDs; expected {expected}: {path}")
    if len(set(ids)) != len(ids):
        raise Refusal(f"lr.ids contains duplicate IDs: {path}")
    return tuple(ids)


def _merge_numeric_intervals(intervals: Iterable[tuple[float, float]]) -> tuple[tuple[float, float], ...]:
    cleaned: list[tuple[float, float]] = []
    for start, end in intervals:
        a, b = float(start), float(end)
        if not (math.isfinite(a) and math.isfinite(b)):
            raise Refusal("non-finite interval")
        if b < a:
            raise Refusal("interval end before start")
        if b > a:
            cleaned.append((a, b))
    cleaned.sort()
    merged: list[list[float]] = []
    for a, b in cleaned:
        if not merged or a > merged[-1][1]:
            merged.append([a, b])
        elif b > merged[-1][1]:
            merged[-1][1] = b
    return tuple((a, b) for a, b in merged)


def merge_intervals(intervals: Iterable[tuple[float, float]]) -> tuple[tuple[float, float], ...]:
    return _merge_numeric_intervals(intervals)


def union_length(intervals: Iterable[tuple[float, float]]) -> float:
    return sum(end - start for start, end in _merge_numeric_intervals(intervals))


def read_map(path: Path, chrom: str) -> GeneticMap:
    bps: list[int] = []
    cms: list[float] = []
    ids: list[str] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.strip():
                raise Refusal(f"blank map line {lineno}: {path}")
            fields = line.split()
            if len(fields) != 4:
                raise Refusal(f"map line {lineno} does not have 4 columns: {path}")
            c, marker_id, cm_text, bp_text = fields
            if c != chrom:
                raise Refusal(f"map chromosome mismatch at line {lineno}: {c} != {chrom}")
            if not marker_id:
                raise Refusal(f"empty map marker ID at line {lineno}: {path}")
            try:
                cm = float(cm_text)
                bp = int(bp_text)
            except ValueError as exc:
                raise Refusal(f"invalid map cM/bp at line {lineno}: {path}") from exc
            if not math.isfinite(cm):
                raise Refusal(f"non-finite map cM at line {lineno}: {path}")
            if bp <= 0:
                raise Refusal(f"non-positive map bp at line {lineno}: {path}")
            if bps:
                if bp <= bps[-1]:
                    raise Refusal(f"map bp not strictly increasing at line {lineno}: {path}")
                if cm < cms[-1]:
                    raise Refusal(f"map cM decreases at line {lineno}: {path}")
            bps.append(bp)
            cms.append(cm)
            ids.append(marker_id)
    if not bps:
        raise Refusal(f"empty map: {path}")
    if len(set(ids)) != len(ids):
        raise Refusal(f"duplicate map marker ID: {path}")
    return GeneticMap(chrom, tuple(bps), tuple(cms), tuple(ids))


def read_gaps(path: Path, chrom: str, gamap: GeneticMap) -> GapSet:
    with Path(path).open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n")
        if header != "chrom\tstart_bp\tend_bp\tdelta_cm":
            raise Refusal(f"unexpected gaps header: {path}")
        declared: list[Gap] = []
        for lineno, line in enumerate(handle, 2):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4:
                raise Refusal(f"gaps line {lineno} does not have 4 columns: {path}")
            c, start_text, end_text, delta_text = fields
            if c != chrom:
                raise Refusal(f"gaps chromosome mismatch at line {lineno}: {c} != {chrom}")
            try:
                start_bp = int(start_text)
                end_bp = int(end_text)
                delta_cm = float(delta_text)
            except ValueError as exc:
                raise Refusal(f"invalid gaps row at line {lineno}: {path}") from exc
            if start_bp >= end_bp or not math.isfinite(delta_cm) or delta_cm < 0:
                raise Refusal(f"invalid gaps interval at line {lineno}: {path}")
            # Only re-check against the caller map when both gap anchors are
            # retained as selected markers.  Otherwise the selected-marker map
            # interpolates across anchor breakpoints and cannot reproduce the
            # anchor-map delta_cm; the supplied gap index stays authoritative.
            marker_endpoints = gamap.has_position(start_bp) and gamap.has_position(end_bp)
            delta_verified = marker_endpoints
            if marker_endpoints:
                checked_delta = gamap.cm_at(end_bp) - gamap.cm_at(start_bp)
                if abs(checked_delta - delta_cm) > GAP_CM_TOLERANCE:
                    raise Refusal(
                        f"gaps delta_cm does not match the map at line {lineno}: "
                        f"{delta_cm} != {checked_delta}"
                    )
                effective_delta = checked_delta
            else:
                effective_delta = delta_cm
            if not (
                end_bp - start_bp > GAP_MAX_BP or effective_delta > GAP_MAX_CM
            ):
                raise Refusal(
                    f"gaps row at line {lineno} is not a >2 Mb/>2 cM interval: {path}"
                )
            declared.append(
                Gap(
                    chrom,
                    start_bp,
                    end_bp,
                    effective_delta,
                    "declared",
                    delta_verified,
                )
            )
    return _build_gap_set(chrom, gamap, tuple(declared))


def _marker_holes(chrom: str, gamap: GeneticMap) -> tuple[Gap, ...]:
    holes: list[Gap] = []
    for index in range(1, len(gamap.bps)):
        bp_delta = gamap.bps[index] - gamap.bps[index - 1]
        cm_delta = gamap.cms[index] - gamap.cms[index - 1]
        if bp_delta > GAP_MAX_BP or cm_delta > GAP_MAX_CM:
            holes.append(
                Gap(
                    chrom,
                    gamap.bps[index - 1],
                    gamap.bps[index],
                    cm_delta,
                    "marker_hole",
                )
            )
    return tuple(holes)


def _build_gap_set(chrom: str, gamap: GeneticMap, declared: tuple[Gap, ...]) -> GapSet:
    holes = _marker_holes(chrom, gamap)
    merged = _merge_numeric_intervals(
        (gap.start_bp, gap.end_bp) for gap in (*declared, *holes)
    )
    # Clip the unreliable mask to the marker map span; there is no map outside it.
    lo, hi = gamap.bps[0], gamap.bps[-1]
    clipped: list[tuple[int, int]] = []
    for start, end in merged:
        a, b = max(int(start), lo), min(int(end), hi)
        if b > a:
            clipped.append((a, b))
    starts = tuple(a for a, _ in clipped)
    ends = tuple(b for _, b in clipped)
    return GapSet(chrom, declared, holes, starts, ends)


def validate_vcf(path: Path, chrom: str, ids: Sequence[str], gamap: GeneticMap) -> dict:
    n = len(ids)
    known = set(ids)
    samples: tuple[str, ...] | None = None
    records = 0
    map_index = 0
    last_pos = -1
    marker_id_mismatches = 0
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for lineno, line in enumerate(handle, 1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                if samples is not None:
                    raise Refusal(f"duplicate #CHROM header: {path}")
                columns = line.rstrip("\r\n").split("\t")
                if columns[:9] != EXPECTED_VCF_COLUMNS:
                    raise Refusal(f"unexpected VCF header columns: {path}")
                samples = tuple(columns[9:])
                if len(samples) != n or len(set(samples)) != n:
                    raise Refusal(f"VCF sample count/unique mismatch: {path}")
                if set(samples) != known:
                    raise Refusal(f"VCF sample set differs from cohort lr.ids: {path}")
                continue
            if line.startswith("#"):
                raise Refusal(f"unexpected VCF header line {lineno}: {path}")
            if samples is None:
                raise Refusal(f"VCF record precedes #CHROM header: {path}")
            if not line.strip():
                raise Refusal(f"blank VCF line {lineno}: {path}")
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9 + n:
                raise Refusal(
                    f"VCF record width mismatch at line {lineno}: {len(fields)} != {9 + n}"
                )
            if fields[0] != chrom:
                raise Refusal(f"VCF chromosome mismatch at line {lineno}: {fields[0]}")
            try:
                pos = int(fields[1])
            except ValueError as exc:
                raise Refusal(f"invalid VCF position at line {lineno}: {path}") from exc
            if pos <= last_pos:
                raise Refusal(f"VCF positions are not strictly increasing at line {lineno}")
            if map_index >= len(gamap.bps):
                raise Refusal(f"VCF has more markers than the map: {path}")
            if pos != gamap.bps[map_index]:
                raise Refusal(
                    f"VCF/map position mismatch at line {lineno}: "
                    f"{pos} != {gamap.bps[map_index]}"
                )
            if fields[2] != gamap.ids[map_index]:
                marker_id_mismatches += 1
            ref, alt = fields[3], fields[4]
            if not ref or not alt or alt == "." or "," in alt:
                raise Refusal(f"non-biallelic VCF marker at line {lineno}: {path}")
            for allele in (ref, alt):
                if allele.startswith("<") or allele == "*" or not re.fullmatch(
                    r"[ACGTacgtN]+", allele
                ):
                    raise Refusal(f"non-ACGT biallelic allele at line {lineno}: {path}")
            format_fields = fields[8].split(":")
            if "GT" not in format_fields:
                raise Refusal(f"VCF record lacks GT at line {lineno}: {path}")
            gt_index = format_fields.index("GT")
            genotype_fields = fields[9:]
            if gt_index == 0 and len(format_fields) == 1:
                if not set(genotype_fields) <= ALLOWED_GT:
                    raise Refusal(
                        f"VCF has missing/unphased/non-biallelic GT at line {lineno}: {path}"
                    )
            else:
                for sample_field in genotype_fields:
                    parts = sample_field.split(":")
                    if gt_index >= len(parts) or parts[gt_index] not in ALLOWED_GT:
                        raise Refusal(
                            f"VCF has missing/unphased/non-biallelic GT at line {lineno}: {path}"
                        )
            records += 1
            map_index += 1
            last_pos = pos
    if samples is None:
        raise Refusal(f"missing #CHROM header: {path}")
    if map_index != len(gamap.bps):
        raise Refusal(
            f"VCF marker count differs from map at end of file: "
            f"{map_index} != {len(gamap.bps)}"
        )
    if records == 0:
        raise Refusal(f"VCF has no marker records: {path}")
    return {
        "records": records,
        "samples": len(samples),
        "sample_order_matches_ids": tuple(samples) == tuple(ids),
        "marker_id_mismatches": marker_id_mismatches,
        "fully_phased_biallelic_complete": True,
        "map_position_reference": "VCF positions equal map positions one-to-one",
    }


def load_inputs(
    chrom: str,
    root: Path = ROOT,
    require_expected_hashes: bool = True,
) -> InputBundle:
    root = verify_run_root(root)
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    paths = source_paths(root, chrom)
    acceptance = verify_accepted_sentinel(chrom, root, paths)
    for role, path in paths.items():
        verify_input_file(path, root, role)
    ids = read_ids(paths["ids"])
    gamap = read_map(paths["map"], chrom)
    gaps = read_gaps(paths["gaps"], chrom, gamap)
    vcf_stats = validate_vcf(paths["vcf"], chrom, ids, gamap)
    accepted = acceptance["path"]
    sentinel_expected = {
        "vcf": [
            (acceptance["fields"]["vcf_sha256"], f"{accepted}:vcf_sha256")
        ],
        "map": [
            (acceptance["fields"]["map_sha256"], f"{accepted}:map_sha256")
        ],
        "ids": [
            (acceptance["fields"]["ids_sha256"], f"{accepted}:ids_sha256")
        ],
    }
    actual_by_role = {
        "vcf": acceptance["actual_sha256"]["vcf"],
        "map": acceptance["actual_sha256"]["map"],
        "ids": acceptance["actual_sha256"]["ids"],
    }
    hash_checks = {
        role: hash_check(
            path,
            root,
            role,
            require_expected_hashes,
            extra_expected=sentinel_expected.get(role, ()),
            actual_sha256=actual_by_role.get(role),
        )
        for role, path in paths.items()
    }
    return InputBundle(
        chrom=chrom,
        root=root,
        paths=paths,
        ids=ids,
        gamap=gamap,
        gaps=gaps,
        vcf_stats=vcf_stats,
        hash_checks=hash_checks,
        accepted_sentinel=acceptance,
    )


# ---------------------------------------------------------------------------
# hap-IBD log and caller output validation


def parse_hapibd_log(text: str) -> dict:
    lines = text.splitlines()
    program = None
    start_time = None
    end_time = None
    wallclock = None
    max_memory_mb = None
    parameters: dict[str, str] = {}
    statistics: dict[str, str] = {}
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("Program"):
            match = re.match(r"Program\s*:\s*(.+)$", line)
            if match:
                program = match.group(1).strip()
        elif stripped.startswith("Start Time"):
            start_time = stripped.split(":", 1)[1].strip() if ":" in stripped else None
        elif stripped.startswith("End Time"):
            end_time = stripped.split(":", 1)[1].strip() if ":" in stripped else None
        elif stripped.startswith("Wallclock Time"):
            wallclock = stripped.split(":")[-1].strip()
        elif stripped.startswith("Max Memory"):
            match = re.search(r"(\d+)\s*MB", line)
            if match:
                max_memory_mb = int(match.group(1))
    section = None
    for line in lines:
        stripped = line.strip()
        if stripped == "Parameters":
            section = "parameters"
            continue
        if stripped == "Statistics":
            section = "statistics"
            continue
        if section == "parameters":
            if not stripped:
                section = None
                continue
            if ":" not in line:
                continue
            key, value = line.split(":", 1)
            parameters[key.strip()] = value.strip()
        elif section == "statistics":
            if not stripped:
                section = None
                continue
            if ":" not in line:
                continue
            key, value = line.split(":", 1)
            statistics[key.strip()] = value.strip()
    if program is None:
        raise Refusal("hap-IBD log lacks Program line")
    if not parameters:
        raise Refusal("hap-IBD log lacks Parameters section")
    if not statistics:
        raise Refusal("hap-IBD log lacks Statistics section")
    if "samples" not in statistics or "markers" not in statistics:
        raise Refusal("hap-IBD log lacks sample/marker statistics")
    try:
        parsed = {
            "program": program,
            "start_time": start_time,
            "end_time": end_time,
            "wallclock_time": wallclock,
            "max_memory_mb": max_memory_mb,
            "parameters": parameters,
            "statistics": statistics,
            "samples": int(statistics["samples"]),
            "markers": int(statistics["markers"]),
            "ibd_segments": int(statistics["IBD segments"]),
            "hbd_segments": int(statistics["HBD segments"]),
            "ibd_segments_per_sample": statistics.get("IBD segs/sample"),
            "hbd_segments_per_sample": statistics.get("HBD segs/sample"),
            "completed": bool(end_time and wallclock),
        }
    except (KeyError, ValueError) as exc:
        raise Refusal(f"malformed hap-IBD statistics: {exc}") from exc
    return parsed


def validate_hapibd_log(
    log: Mapping[str, object],
    *,
    gt: Path,
    map_path: Path,
    out_prefix: Path,
    samples: int,
    markers: int,
    nthreads: int,
    heap_gib: int = HEAP_GIB,
) -> dict:
    parameters = log["parameters"]
    if not isinstance(parameters, dict):
        raise Refusal("hap-IBD log parameters are not a mapping")
    expected_strings = {
        "gt": str(gt),
        "map": str(map_path),
        "out": str(out_prefix),
    }
    for key, expected in expected_strings.items():
        if parameters.get(key) != expected:
            raise Refusal(
                f"hap-IBD log parameter {key} mismatch: "
                f"{parameters.get(key)!r} != {expected!r}"
            )
    for key, expected in HAP_IBD_DEFAULTS.items():
        if key not in parameters:
            raise Refusal(f"hap-IBD log lacks default parameter {key}")
        if isinstance(expected, int):
            try:
                actual = int(parameters[key])
            except ValueError as exc:
                raise Refusal(f"hap-IBD log parameter {key} is not an integer") from exc
        else:
            try:
                actual = float(parameters[key])
            except ValueError as exc:
                raise Refusal(f"hap-IBD log parameter {key} is not a number") from exc
        if isinstance(expected, int):
            if actual != expected:
                raise Refusal(f"hap-IBD log {key}={actual} != default {expected}")
        elif abs(actual - expected) > 1e-9:
            raise Refusal(f"hap-IBD log {key}={actual} != default {expected}")
    if int(parameters.get("nthreads", -1)) != nthreads:
        raise Refusal(f"hap-IBD log nthreads != {nthreads}")
    if log.get("samples") != samples:
        raise Refusal(f"hap-IBD log samples {log.get('samples')} != {samples}")
    if log.get("markers") != markers:
        raise Refusal(f"hap-IBD log markers {log.get('markers')} != {markers}")
    if log.get("max_memory_mb") is None or abs(int(log["max_memory_mb"]) - heap_gib * 1024) > 1:
        raise Refusal(
            f"hap-IBD log max memory {log.get('max_memory_mb')} != {heap_gib * 1024} MB"
        )
    if not log.get("completed"):
        raise Refusal("hap-IBD log lacks End Time/Wallclock Time completion lines")
    if int(log["ibd_segments"]) < 0 or int(log["hbd_segments"]) < 0:
        raise Refusal("hap-IBD log reports negative segment counts")
    return {
        "parameters_match_defaults": True,
        "gt_map_out_match": True,
        "nthreads_match": True,
        "samples_match": True,
        "markers_match": True,
        "max_memory_match": True,
        "completed": True,
    }


def count_gzip_lines(path: Path) -> int:
    path = _absolute(Path(path), "gzip file")
    if os.path.islink(path) or not path.is_file():
        raise Refusal(f"missing or linked gzip file: {path}")
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return sum(1 for line in handle if line.strip())


# ---------------------------------------------------------------------------
# Pair aggregation and external sorting


def _pair_metrics(
    segments: Sequence[Segment],
    gaps: GapSet,
    thresholds: Sequence[float],
) -> dict:
    raw = len(segments)
    if raw == 0:
        raise Refusal("cannot summarize an empty pair segment list")
    whole_intervals = _merge_numeric_intervals(
        (segment.cm_start, segment.cm_end) for segment in segments
    )
    kept = [segment for segment in segments if not gaps.overlaps(segment.start_bp, segment.end_bp)]
    strict_intervals = _merge_numeric_intervals(
        (segment.cm_start, segment.cm_end) for segment in kept
    )
    whole_total = sum(b - a for a, b in whole_intervals)
    strict_total = sum(b - a for a, b in strict_intervals)
    combos = 0
    for segment in segments:
        combos |= 1 << segment.combo
    threshold_cm: dict[str, dict[float, float]] = {"whole": {}, "strict": {}}
    for scheme, relevant in (("whole", segments), ("strict", kept)):
        for threshold in thresholds:
            selected = [
                segment
                for segment in relevant
                if segment.reported_cm + LENGTH_EPS >= threshold
            ]
            threshold_cm[scheme][threshold] = union_length(
                (segment.cm_start, segment.cm_end) for segment in selected
            )
    return {
        "raw_segments": raw,
        "hap_combos": bin(combos).count("1"),
        "whole_total_cm": whole_total,
        "whole_union_intervals": len(whole_intervals),
        "whole_max_segment_cm": max(segment.reported_cm for segment in segments),
        "strict_segments": len(kept),
        "strict_total_cm": strict_total,
        "strict_union_intervals": len(strict_intervals),
        "strict_removed_segments": raw - len(kept),
        "strict_removed_cm": max(0.0, whole_total - strict_total),
        "min_segment_markers": min(segment.marker_count for segment in segments),
        "low_marker_segments_lt100": sum(
            1
            for segment in segments
            if segment.marker_count < LOW_MARKER_SEGMENT_THRESHOLD
        ),
        "threshold_cm": threshold_cm,
    }


def pair_metrics(
    segments: Sequence[Segment],
    gaps: GapSet,
    thresholds: Sequence[float],
) -> dict:
    """Public single-pair summary, order-independent for intervals."""
    return _pair_metrics(segments, gaps, thresholds)


def aggregate_sorted_segments(
    sorted_segments: Iterable[Segment],
    ids: Sequence[str],
    chrom: str,
    thresholds: Sequence[float],
    gaps: GapSet,
    on_pair: Callable[[dict], None] | None = None,
    disk_guard: "DiskGuard | None" = None,
) -> dict:
    """Aggregate segments already ordered by (pair1, pair2).

    The four hap-IBD haplotype combinations are folded into one unordered
    sample pair; interval union never depends on within-pair arrival order.
    """
    n = len(ids)
    index = {sample: i for i, sample in enumerate(ids)}
    if len(index) != n:
        raise Refusal("duplicate cohort IDs")
    thresholds = tuple(sorted(thresholds))
    bin_count = len(thresholds) + 1
    histogram_count = {
        (scheme, index_cm): 0
        for scheme in ("whole", "strict")
        for index_cm in range(bin_count)
    }
    histogram_length = {
        (scheme, index_cm): 0.0
        for scheme in ("whole", "strict")
        for index_cm in range(bin_count)
    }
    whole_degree = [0] * n
    strict_degree = [0] * n
    whole_node_cm = [0.0] * n
    strict_node_cm = [0.0] * n
    threshold_degree = {
        (scheme, threshold): [0] * n
        for scheme in ("whole", "strict")
        for threshold in thresholds
    }
    threshold_edges = {
        (scheme, threshold): 0
        for scheme in ("whole", "strict")
        for threshold in thresholds
    }
    threshold_total = {
        (scheme, threshold): 0.0
        for scheme in ("whole", "strict")
        for threshold in thresholds
    }
    pairs_with_whole_cm = 0
    pairs_with_strict_cm = 0
    pair_rows = 0
    whole_total_cm = 0.0
    strict_total_cm = 0.0
    current_key: tuple[str, str] | None = None
    current_segments: list[Segment] = []

    def flush() -> None:
        nonlocal current_key, current_segments
        nonlocal pairs_with_whole_cm, pairs_with_strict_cm
        nonlocal pair_rows, whole_total_cm, strict_total_cm
        if current_key is None:
            return
        metrics = _pair_metrics(current_segments, gaps, thresholds)
        for segment in current_segments:
            bin_index = bisect.bisect_right(thresholds, segment.reported_cm)
            histogram_count[("whole", bin_index)] += 1
            histogram_length[("whole", bin_index)] += segment.reported_cm
            if not gaps.overlaps(segment.start_bp, segment.end_bp):
                histogram_count[("strict", bin_index)] += 1
                histogram_length[("strict", bin_index)] += segment.reported_cm
        row = {
            "chrom": chrom,
            "pair1": current_key[0],
            "pair2": current_key[1],
            "hap_combos": metrics["hap_combos"],
            "raw_segments": metrics["raw_segments"],
            "whole_total_cm": metrics["whole_total_cm"],
            "whole_union_intervals": metrics["whole_union_intervals"],
            "whole_max_segment_cm": metrics["whole_max_segment_cm"],
            "strict_segments": metrics["strict_segments"],
            "strict_total_cm": metrics["strict_total_cm"],
            "strict_union_intervals": metrics["strict_union_intervals"],
            "strict_removed_segments": metrics["strict_removed_segments"],
            "strict_removed_cm": metrics["strict_removed_cm"],
            "min_segment_markers": metrics["min_segment_markers"],
            "low_marker_segments_lt100": metrics["low_marker_segments_lt100"],
        }
        pair_rows += 1
        if on_pair is not None:
            on_pair(row)
        if disk_guard is not None:
            disk_guard.update(1)
        if metrics["whole_total_cm"] > LENGTH_EPS:
            pairs_with_whole_cm += 1
            whole_total_cm += metrics["whole_total_cm"]
            i1 = index[current_key[0]]
            i2 = index[current_key[1]]
            whole_degree[i1] += 1
            whole_degree[i2] += 1
            whole_node_cm[i1] += metrics["whole_total_cm"]
            whole_node_cm[i2] += metrics["whole_total_cm"]
        if metrics["strict_total_cm"] > LENGTH_EPS:
            pairs_with_strict_cm += 1
            strict_total_cm += metrics["strict_total_cm"]
            i1 = index[current_key[0]]
            i2 = index[current_key[1]]
            strict_degree[i1] += 1
            strict_degree[i2] += 1
            strict_node_cm[i1] += metrics["strict_total_cm"]
            strict_node_cm[i2] += metrics["strict_total_cm"]
        for threshold in thresholds:
            for scheme in ("whole", "strict"):
                value = metrics["threshold_cm"][scheme][threshold]
                if value > LENGTH_EPS:
                    threshold_edges[(scheme, threshold)] += 1
                    threshold_total[(scheme, threshold)] += value
                    i1 = index[current_key[0]]
                    i2 = index[current_key[1]]
                    threshold_degree[(scheme, threshold)][i1] += 1
                    threshold_degree[(scheme, threshold)][i2] += 1
        current_key = None
        current_segments = []

    previous_key: tuple[str, str] | None = None
    for segment in sorted_segments:
        if segment.pair1 not in index or segment.pair2 not in index:
            raise Refusal("segment sample ID is not in cohort")
        if segment.pair1 >= segment.pair2:
            raise Refusal("segment sample pair is not normalized/sorted")
        key = (segment.pair1, segment.pair2)
        if previous_key is not None and key < previous_key:
            raise Refusal("segments are not sorted by unordered sample pair")
        previous_key = key
        if current_key is None:
            current_key = key
        elif key != current_key:
            flush()
            current_key = key
        current_segments.append(segment)
    flush()

    possible_pairs = n * (n - 1) // 2
    node_rows = []
    for i, sample in enumerate(ids):
        node_rows.append(
            {
                "chrom": chrom,
                "sample": sample,
                "whole_degree": whole_degree[i],
                "whole_total_cm": whole_node_cm[i],
                "strict_degree": strict_degree[i],
                "strict_total_cm": strict_node_cm[i],
                "whole_isolated": 1 if whole_degree[i] == 0 else 0,
                "strict_isolated": 1 if strict_degree[i] == 0 else 0,
            }
        )
    threshold_rows = []
    for threshold in thresholds:
        for scheme in ("whole", "strict"):
            degrees = threshold_degree[(scheme, threshold)]
            edges = threshold_edges[(scheme, threshold)]
            threshold_rows.append(
                {
                    "chrom": chrom,
                    "scheme": scheme,
                    "min_length_cm": threshold,
                    "edges": edges,
                    "total_cm": threshold_total[(scheme, threshold)],
                    "zero_edge_pairs": possible_pairs - edges,
                    "isolated_nodes": sum(1 for value in degrees if value == 0),
                    "nodes_with_edge": sum(1 for value in degrees if value > 0),
                }
            )
    histogram_rows = []
    for scheme in ("whole", "strict"):
        for bin_index in range(bin_count):
            lower = 0.0 if bin_index == 0 else thresholds[bin_index - 1]
            if bin_index < len(thresholds):
                upper = thresholds[bin_index]
                label = f"[{lower:g},{upper:g})"
                upper_value: float | str = upper
            else:
                label = f"[{lower:g},inf)"
                upper_value = ""
            histogram_rows.append(
                {
                    "chrom": chrom,
                    "scheme": scheme,
                    "range_label": label,
                    "lower_cm": lower,
                    "upper_cm": upper_value,
                    "segments": histogram_count[(scheme, bin_index)],
                    "reported_cm_sum": histogram_length[(scheme, bin_index)],
                }
            )
    return {
        "pair_rows": pair_rows,
        "pairs_with_whole_cm": pairs_with_whole_cm,
        "pairs_with_strict_cm": pairs_with_strict_cm,
        "whole_total_cm": whole_total_cm,
        "strict_total_cm": strict_total_cm,
        "whole_edges": pairs_with_whole_cm,
        "strict_edges": pairs_with_strict_cm,
        "possible_pairs": possible_pairs,
        "node_rows": node_rows,
        "threshold_rows": threshold_rows,
        "length_histogram_rows": histogram_rows,
        "whole_isolated_nodes": sum(1 for value in whole_degree if value == 0),
        "strict_isolated_nodes": sum(1 for value in strict_degree if value == 0),
    }


def _open_exclusive(path: Path, binary: bool = False):
    path = _absolute(Path(path), "exclusive output")
    if os.path.islink(path) or path.exists():
        raise FileExistsError(f"refusing to overwrite or follow a link: {path}")
    flags = os.O_CREAT | os.O_EXCL | os.O_WRONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    descriptor = os.open(path, flags, 0o600)
    if binary:
        return os.fdopen(descriptor, "wb")
    return os.fdopen(descriptor, "w", encoding="utf-8", newline="")


def _write_json_exclusive(path: Path, payload: object) -> None:
    with _open_exclusive(path) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _write_text_exclusive(path: Path, text: str) -> None:
    with _open_exclusive(path) as handle:
        handle.write(text)


def _tsv_value(value: object) -> str:
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _write_tsv_exclusive(path: Path, fields: Sequence[str], rows: Sequence[Mapping[str, object]]) -> None:
    with _open_exclusive(path) as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(_tsv_value(row[field]) for field in fields) + "\n")


def write_sort_run(path: Path, segments: Iterable[Segment]) -> None:
    path = _absolute(Path(path), "sort run")
    with _open_exclusive(path, binary=True) as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=1, mtime=0) as gz:
            for segment in segments:
                line = (
                    f"{segment.pair1}\t{segment.pair2}\t{segment.start_bp}\t"
                    f"{segment.end_bp}\t{segment.cm_start!r}\t{segment.cm_end!r}\t"
                    f"{segment.reported_cm!r}\t{segment.combo}\t"
                    f"{segment.marker_count}\n"
                )
                gz.write(line.encode("utf-8"))


def iter_sort_run(path: Path) -> Iterator[Segment]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise Refusal(f"malformed external-sort row: {path}")
            yield Segment(
                pair1=fields[0],
                pair2=fields[1],
                start_bp=int(fields[2]),
                end_bp=int(fields[3]),
                cm_start=float(fields[4]),
                cm_end=float(fields[5]),
                reported_cm=float(fields[6]),
                combo=int(fields[7]),
                marker_count=int(fields[8]),
            )


def _merge_sort_runs(run_paths: Sequence[Path]) -> Iterator[Segment]:
    if not run_paths:
        return iter(())
    generators = [iter_sort_run(path) for path in run_paths]
    return heapq.merge(*generators, key=lambda segment: (segment.pair1, segment.pair2))


class DiskGuard:
    def __init__(
        self,
        path: Path,
        floor_bytes: int = MIN_RUNTIME_FREE_BYTES,
        check_every: int = DISK_CHECK_PAIR_ROWS,
    ) -> None:
        self.path = Path(path)
        self.floor_bytes = int(floor_bytes)
        self.check_every = max(1, int(check_every))
        self.counter = 0
        self.checks = 0

    def check(self) -> int:
        free = shutil.disk_usage(self.path).free
        self.checks += 1
        if free < self.floor_bytes:
            raise Refusal(
                f"disk free {free} below runtime floor {self.floor_bytes}: {self.path}"
            )
        return free

    def update(self, rows: int = 1) -> None:
        self.counter += rows
        if self.counter >= self.check_every:
            self.check()
            self.counter = 0


def external_sort_runs(
    segments: Iterable[Segment],
    temp_dir: Path,
    chunk_rows: int = SORT_CHUNK_ROWS,
    fanin: int = MERGE_FANIN,
    disk_guard: DiskGuard | None = None,
) -> tuple[list[Path], list[Path]]:
    """Chunk-sort, spool compressed runs, and multi-pass merge into <= fanin.

    All temporary files are retained; no unlink or cleanup is performed.
    """
    temp_dir = _absolute(Path(temp_dir), "external sort temp directory")
    if not temp_dir.is_dir() or os.path.islink(temp_dir):
        raise Refusal(f"external sort temp is not a real directory: {temp_dir}")
    if chunk_rows < 1:
        raise Refusal("sort chunk rows must be positive")
    if fanin < 2:
        raise Refusal("merge fan-in must be at least 2")
    all_runs: list[Path] = []
    active: list[Path] = []
    chunk: list[Segment] = []
    run_number = 0

    def write_chunk(values: list[Segment]) -> None:
        nonlocal run_number
        run_number += 1
        path = temp_dir / f"sort_run_{run_number:06d}.tsv.gz"
        values.sort(key=lambda segment: (segment.pair1, segment.pair2))
        write_sort_run(path, values)
        all_runs.append(path)
        active.append(path)
        if disk_guard is not None:
            disk_guard.check()

    for segment in segments:
        chunk.append(segment)
        if len(chunk) >= chunk_rows:
            write_chunk(chunk)
            chunk = []
    if chunk:
        write_chunk(chunk)

    merge_number = 0
    while len(active) > fanin:
        next_active: list[Path] = []
        for start in range(0, len(active), fanin):
            group = active[start : start + fanin]
            merge_number += 1
            path = temp_dir / f"sort_merge_{merge_number:06d}.tsv.gz"
            write_sort_run(path, _merge_sort_runs(group))
            all_runs.append(path)
            next_active.append(path)
            if disk_guard is not None:
                disk_guard.check()
        active = next_active
    return active, all_runs


def iter_ibd_segments(
    lines: Iterable[str],
    chrom: str,
    ids: Sequence[str],
    gamap: GeneticMap,
    stats: ParseStats,
) -> Iterator[Segment]:
    known = set(ids)
    for lineno, line in enumerate(lines, 1):
        if not line.strip():
            continue
        stats.raw_lines += 1
        fields = line.split()
        if len(fields) != 8:
            raise Refusal(f"hap-IBD IBD row {lineno} does not have 8 columns")
        s1, h1, s2, h2, chr_out, start_text, end_text, length_text = fields
        if chr_out != chrom:
            raise Refusal(f"hap-IBD IBD row {lineno} chromosome mismatch: {chr_out}")
        if s1 not in known or s2 not in known:
            raise Refusal(f"hap-IBD IBD row {lineno} has an unknown sample")
        if s1 == s2:
            stats.self_pairs_removed += 1
            continue
        if h1 not in ("1", "2") or h2 not in ("1", "2"):
            raise Refusal(f"hap-IBD IBD row {lineno} has non-1/2 hap index")
        try:
            start_bp = int(start_text)
            end_bp = int(end_text)
            reported_cm = float(length_text)
        except ValueError as exc:
            raise Refusal(f"hap-IBD IBD row {lineno} has malformed coordinates") from exc
        if start_bp >= end_bp or not math.isfinite(reported_cm) or reported_cm <= 0:
            raise Refusal(f"hap-IBD IBD row {lineno} has invalid interval/length")
        if not gamap.has_position(start_bp) or not gamap.has_position(end_bp):
            raise Refusal(f"hap-IBD IBD row {lineno} endpoint is not a marker")
        cm_start = gamap.cm_at(start_bp)
        cm_end = gamap.cm_at(end_bp)
        if abs(reported_cm - (cm_end - cm_start)) > HAP_CM_TOLERANCE:
            raise Refusal(
                f"hap-IBD IBD row {lineno} cM length differs from the map: "
                f"{reported_cm} vs {cm_end - cm_start}"
            )
        if s1 < s2:
            pair1, pair2 = s1, s2
            hap_a, hap_b = int(h1), int(h2)
        else:
            pair1, pair2 = s2, s1
            hap_a, hap_b = int(h2), int(h1)
        combo = (hap_a - 1) * 2 + (hap_b - 1)
        marker_count = (
            bisect.bisect_right(gamap.bps, end_bp)
            - bisect.bisect_left(gamap.bps, start_bp)
        )
        stats.kept_segments += 1
        stats.add_marker_count(marker_count)
        yield Segment(
            pair1=pair1,
            pair2=pair2,
            start_bp=start_bp,
            end_bp=end_bp,
            cm_start=cm_start,
            cm_end=cm_end,
            reported_cm=reported_cm,
            combo=combo,
            marker_count=marker_count,
        )


def low_resolution_summary(inputs: InputBundle, stats: ParseStats) -> dict:
    gamap = inputs.gamap
    gaps = inputs.gaps
    span_bp = gamap.bps[-1] - gamap.bps[0]
    span_cm = gamap.cms[-1] - gamap.cms[0]
    mask_bp = sum(end - start for start, end in gaps.merged)
    mask_cm = sum(
        gamap.cm_at(end) - gamap.cm_at(start) for start, end in gaps.merged
    )
    return {
        "markers": gamap.n_markers,
        "map_span_bp": span_bp,
        "map_span_cm": span_cm,
        "markers_per_cm": gamap.n_markers / span_cm if span_cm > 0 else None,
        "markers_per_mb": gamap.n_markers / (span_bp / 1_000_000) if span_bp > 0 else None,
        "declared_gap_intervals": len(gaps.declared),
        "declared_delta_verified_against_marker_map": sum(
            1 for gap in gaps.declared if gap.delta_verified
        ),
        "declared_delta_unverifiable_outside_marker_map": sum(
            1 for gap in gaps.declared if not gap.delta_verified
        ),
        "computed_marker_holes": len(gaps.marker_holes),
        "merged_unreliable_intervals": len(gaps.merged),
        "unreliable_mask_bp": mask_bp,
        "unreliable_mask_cm": mask_cm,
        "usable_bp": span_bp - mask_bp,
        "usable_cm": span_cm - mask_cm,
        "max_unreliable_gap_bp": max((end - start for start, end in gaps.merged), default=0),
        "max_unreliable_gap_cm": max(
            (gamap.cm_at(end) - gamap.cm_at(start) for start, end in gaps.merged),
            default=0.0,
        ),
        "gap_thresholds": {"bp_strictly_greater_than": GAP_MAX_BP, "cm_strictly_greater_than": GAP_MAX_CM},
        "segment_marker_threshold": LOW_MARKER_SEGMENT_THRESHOLD,
        "segments_fewer_than_100_markers": stats.low_marker_segments,
        "minimum_segment_markers": stats.min_marker_count,
        "mean_segment_markers": (
            stats.marker_count_sum / stats.kept_segments if stats.kept_segments else None
        ),
    }


# ---------------------------------------------------------------------------
# Aggregation driver for an existing caller output


def _unreliable_rows(inputs: InputBundle) -> list[dict]:
    rows = []
    lo, hi = inputs.gamap.bps[0], inputs.gamap.bps[-1]
    for gap in (*inputs.gaps.declared, *inputs.gaps.marker_holes):
        start_bp = max(gap.start_bp, lo)
        end_bp = min(gap.end_bp, hi)
        if end_bp <= start_bp:
            continue
        rows.append(
            {
                "chrom": gap.chrom,
                "source": gap.source,
                "start_bp": start_bp,
                "end_bp": end_bp,
                "start_cm": inputs.gamap.cm_at(start_bp),
                "end_cm": inputs.gamap.cm_at(end_bp),
                "delta_cm": inputs.gamap.cm_at(end_bp)
                - inputs.gamap.cm_at(start_bp),
            }
        )
    return rows


def aggregate_caller_output(
    inputs: InputBundle,
    prefix: Path,
    result_dir: Path,
    log: Mapping[str, object],
    hbd_rows: int,
    *,
    thresholds: Sequence[float],
    chunk_rows: int,
    fanin: int,
    timeout_seconds: int,
) -> dict:
    result_dir = _absolute(Path(result_dir), "result directory")
    outputs = expected_caller_outputs(prefix)
    ibd_path = outputs["ibd"]
    hbd_path = outputs["hbd"]
    for role, path in outputs.items():
        if os.path.islink(path) or not path.is_file():
            raise Refusal(f"missing or linked caller {role}: {path}")
    if int(log["hbd_segments"]) != hbd_rows:
        raise Refusal(
            f"hap-IBD log HBD segments {log['hbd_segments']} != actual {hbd_rows}"
        )
    disk_guard = DiskGuard(result_dir)
    disk_guard.check()
    temp_dir = Path(
        tempfile.mkdtemp(prefix="external_sort_", dir=str(result_dir))
    )
    parse_stats = ParseStats()
    all_runs: list[Path] = []
    active_runs: list[Path] = []
    with gzip.open(ibd_path, "rt", encoding="utf-8", newline="") as handle:
        segments = iter_ibd_segments(
            handle, inputs.chrom, inputs.ids, inputs.gamap, parse_stats
        )
        active_runs, all_runs = external_sort_runs(
            segments,
            temp_dir,
            chunk_rows=chunk_rows,
            fanin=fanin,
            disk_guard=disk_guard,
        )
    if parse_stats.raw_lines != int(log["ibd_segments"]):
        raise Refusal(
            f"hap-IBD log IBD segments {log['ibd_segments']} != actual rows "
            f"{parse_stats.raw_lines}"
        )
    pair_path = result_dir / "pair_table.tsv"
    with _open_exclusive(pair_path) as pair_handle:
        pair_handle.write("\t".join(PAIR_TABLE_FIELDS) + "\n")

        def on_pair(row: dict) -> None:
            pair_handle.write(
                "\t".join(_tsv_value(row[field]) for field in PAIR_TABLE_FIELDS) + "\n"
            )
            disk_guard.update(1)

        grouped = aggregate_sorted_segments(
            _merge_sort_runs(active_runs),
            inputs.ids,
            inputs.chrom,
            thresholds,
            inputs.gaps,
            on_pair=on_pair,
            disk_guard=disk_guard,
        )
    _write_tsv_exclusive(result_dir / "node_table.tsv", NODE_TABLE_FIELDS, grouped["node_rows"])
    _write_tsv_exclusive(
        result_dir / "threshold_summary.tsv",
        THRESHOLD_FIELDS,
        grouped["threshold_rows"],
    )
    _write_tsv_exclusive(
        result_dir / "length_histogram.tsv",
        LENGTH_HISTOGRAM_FIELDS,
        grouped["length_histogram_rows"],
    )
    _write_tsv_exclusive(
        result_dir / "unreliable_intervals.tsv",
        UNRELIABLE_FIELDS,
        _unreliable_rows(inputs),
    )
    low_resolution = low_resolution_summary(inputs, parse_stats)
    summary = {
        "schema": "lr1964_hapibd_summary_v1",
        "status": "complete",
        "chrom": inputs.chrom,
        "run_root": str(inputs.root),
        "accepted_sentinel": inputs.accepted_sentinel,
        "cohort_samples": len(inputs.ids),
        "possible_unordered_pairs": len(inputs.ids) * (len(inputs.ids) - 1) // 2,
        "hap_combo_relations": 4 * (len(inputs.ids) * (len(inputs.ids) - 1) // 2),
        "counts": {
            "raw_ibd_rows": parse_stats.raw_lines,
            "self_pairs_removed": parse_stats.self_pairs_removed,
            "kept_segments": parse_stats.kept_segments,
            "hbd_rows_excluded": hbd_rows,
            "pair_table_rows": grouped["pair_rows"],
            "whole_edges": grouped["whole_edges"],
            "strict_edges": grouped["strict_edges"],
            "zero_edge_pairs_whole": grouped["possible_pairs"] - grouped["whole_edges"],
            "zero_edge_pairs_strict": grouped["possible_pairs"] - grouped["strict_edges"],
            "isolated_nodes_whole": grouped["whole_isolated_nodes"],
            "isolated_nodes_strict": grouped["strict_isolated_nodes"],
            "nodes_total": len(inputs.ids),
        },
        "total_cm": {
            "whole": grouped["whole_total_cm"],
            "strict": grouped["strict_total_cm"],
            "definition": (
                "sum over unordered sample pairs of the union of haplotype-combination "
                "intervals in cM; not double-counted across the four combinations"
            ),
        },
        "thresholds_cm": list(thresholds),
        "threshold_summary": grouped["threshold_rows"],
        "segment_length_histogram": grouped["length_histogram_rows"],
        "low_resolution": low_resolution,
        "strict_rule": (
            "Exclude a whole raw hap-IBD segment if its [start_bp,end_bp) overlaps "
            "any declared >2 Mb/>2 cM gap or any computed marker hole; segment "
            "endpoints exactly touching a gap anchor are retained. Union the "
            "remaining intervals per unordered pair separately for each length cutoff."
        ),
        "hbd_policy": HBD_POLICY,
        "caller_log": {
            "samples": log["samples"],
            "markers": log["markers"],
            "ibd_segments": log["ibd_segments"],
            "hbd_segments": log["hbd_segments"],
            "program": log["program"],
        },
        "aggregation": {
            "temp_directory": str(temp_dir),
            "sort_chunk_rows": chunk_rows,
            "merge_fanin": fanin,
            "temporary_runs_retained": len(all_runs),
            "temporary_run_bytes": sum(path.stat().st_size for path in all_runs),
            "no_cleanup": True,
            "disk_checks": disk_guard.checks,
        },
    }
    _write_json_exclusive(result_dir / "summary.json", summary)
    output_names = [
        "pair_table.tsv",
        "node_table.tsv",
        "threshold_summary.tsv",
        "length_histogram.tsv",
        "unreliable_intervals.tsv",
        "summary.json",
    ]
    return {
        "grouped": grouped,
        "parse_stats": parse_stats,
        "temp_dir": temp_dir,
        "all_runs": all_runs,
        "active_runs": active_runs,
        "summary": summary,
        "output_names": output_names,
        "low_resolution": low_resolution,
    }


# ---------------------------------------------------------------------------
# Caller execution helpers


def _read_time_report(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
    elapsed = re.search(r"Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)", text)
    if not rss or not elapsed:
        return {"error": "incomplete /usr/bin/time report"}
    return {
        "max_rss_kb": int(rss.group(1)),
        "elapsed_time_text": elapsed.group(1),
    }


def _terminate_process_group(proc: subprocess.Popen) -> int:
    try:
        os.killpg(proc.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    returncode = None
    try:
        returncode = proc.wait(timeout=CALL_KILL_GRACE_SECONDS)
    except subprocess.TimeoutExpired:
        pass
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    if returncode is None:
        return proc.wait()
    return returncode


def _child_limits() -> None:
    resource.setrlimit(
        resource.RLIMIT_AS,
        (MAX_ADDRESS_SPACE_BYTES, MAX_ADDRESS_SPACE_BYTES),
    )


def _run_bounded(
    wrapper: Sequence[str],
    stdout_handle,
    stderr_handle,
    *,
    timeout_seconds: int,
    cwd: Path,
) -> tuple[int, bool]:
    proc = subprocess.Popen(
        [str(value) for value in wrapper],
        stdin=subprocess.DEVNULL,
        stdout=stdout_handle,
        stderr=stderr_handle,
        env=os.environ.copy(),
        cwd=str(cwd),
        start_new_session=True,
        preexec_fn=_child_limits,
    )
    try:
        return proc.wait(timeout=timeout_seconds), False
    except subprocess.TimeoutExpired:
        return _terminate_process_group(proc), True


def _run_caller(
    root: Path,
    chrom: str,
    prefix: Path,
    result_dir: Path,
    command: Sequence[str],
    timeout_seconds: int,
) -> dict:
    outputs = expected_caller_outputs(prefix)
    stdout_path = Path(str(prefix) + ".stdout")
    stderr_path = Path(str(prefix) + ".stderr")
    time_path = Path(str(prefix) + ".time")
    for path in (*outputs.values(), stdout_path, stderr_path, time_path):
        if os.path.islink(path) or path.exists():
            raise FileExistsError(f"pre-existing caller path: {path}")
    wrapper = [str(TIME_BIN), "-v", "-o", str(time_path), *[str(x) for x in command]]
    started = time.monotonic()
    with _open_exclusive(stdout_path, binary=True) as out, _open_exclusive(
        stderr_path, binary=True
    ) as err:
        returncode, timed_out = _run_bounded(
            wrapper, out, err, timeout_seconds=timeout_seconds, cwd=result_dir
        )
    elapsed = time.monotonic() - started
    resource = _read_time_report(time_path) if time_path.is_file() else {}
    record: dict = {
        "run_id": f"{chrom}.lr1964.hap_ibd",
        "caller": "hap_ibd",
        "chrom": chrom,
        "command": [str(x) for x in command],
        "command_sha256": command_sha256(command),
        "wrapper_command": [str(x) for x in wrapper],
        "exit_code": returncode,
        "timed_out": timed_out,
        "timeout_seconds": timeout_seconds,
        "elapsed_seconds": elapsed,
        "resource": resource,
        "stdout": str(stdout_path),
        "stderr": str(stderr_path),
        "time_report": str(time_path),
        "input_vcf": str(source_paths(root, chrom)["vcf"]),
        "map": str(source_paths(root, chrom)["map"]),
        "out_prefix": str(prefix),
    }
    if timed_out:
        record["status"] = "failed_timeout"
    elif returncode != 0:
        record["status"] = "failed"
    elif not all(
        path.is_file() and not os.path.islink(path) for path in outputs.values()
    ):
        record["status"] = "failed_missing_output"
    else:
        record["status"] = "ok"
    return record


def _file_info(path: Path) -> dict:
    status = path.stat()
    return {
        "path": str(path),
        "bytes": status.st_size,
        "sha256": sha256_file(path),
    }


def _verify_caller_files(prefix: Path) -> dict[str, Path]:
    outputs = expected_caller_outputs(prefix)
    for role, path in outputs.items():
        if os.path.islink(path) or not path.is_file():
            raise Refusal(f"missing or linked caller {role}: {path}")
    return outputs


def _pre_call_verify(inputs: InputBundle, jar_info: Mapping[str, object]) -> dict:
    jar_actual = sha256_file(HAP_IBD_JAR)
    if jar_actual != jar_info["sha256"]:
        raise Refusal(f"hap-IBD jar changed before call: {jar_actual}")
    if inputs.accepted_sentinel is None:
        raise Refusal("ACCEPTED.json was not verified during input loading")
    acceptance = verify_accepted_sentinel(inputs.chrom, inputs.root, inputs.paths)
    if acceptance != inputs.accepted_sentinel:
        raise Refusal("ACCEPTED.json or its contract files changed before call")
    checks = {
        "jar": jar_actual,
        "accepted_sentinel": acceptance["sha256"],
        "marker_manifest": acceptance["actual_sha256"]["marker_manifest"],
    }
    for role, path in inputs.paths.items():
        verify_input_file(path, inputs.root, role)
        if role in ("vcf", "map", "ids"):
            actual = acceptance["actual_sha256"][role]
        else:
            actual = sha256_file(path)
        expected = inputs.hash_checks[role]["sha256"]
        if actual != expected:
            raise Refusal(f"{role} changed before call: {actual} != {expected}")
        checks[role] = actual
    return checks


def _collect_caller_record(
    record: dict,
    inputs: InputBundle,
    prefix: Path,
    jar_info: Mapping[str, object],
    pre_call_hashes: Mapping[str, str],
) -> dict:
    record = dict(record)
    record["selected_fields"] = "official hap-IBD defaults; no threshold parameters passed"
    jar_post = sha256_file(HAP_IBD_JAR)
    if jar_post != jar_info["sha256"] or jar_post != HAP_IBD_JAR_SHA256:
        raise Refusal(f"hap-IBD jar changed during the call: {jar_post}")
    record["jar"] = {
        "path": str(HAP_IBD_JAR),
        "sha256_pre": jar_info["sha256"],
        "sha256_post": jar_post,
        "expected_sha256": HAP_IBD_JAR_SHA256,
    }
    record["input_hashes"] = {
        role: info["sha256"] for role, info in inputs.hash_checks.items()
    }
    record["pre_call_hashes"] = dict(pre_call_hashes)
    record["accepted_sentinel"] = inputs.accepted_sentinel
    record["defaults"] = dict(HAP_IBD_DEFAULTS)
    record["hbd_policy"] = HBD_POLICY
    outputs = expected_caller_outputs(prefix)
    if record.get("status") == "ok":
        record["outputs"] = {role: _file_info(path) for role, path in outputs.items()}
    return record


# ---------------------------------------------------------------------------
# Result directory and run/aggregate flows


def _ensure_result_parent(root: Path) -> Path:
    parent = Path(root) / "hapibd_v1"
    if os.path.islink(parent):
        raise Refusal(f"result parent is a link: {parent}")
    if parent.exists():
        status = parent.lstat()
        if not stat.S_ISDIR(status.st_mode):
            raise Refusal(f"result parent is not a directory: {parent}")
        if status.st_uid != os.geteuid():
            raise Refusal(f"result parent is not owned by current user: {parent}")
    else:
        os.mkdir(parent, 0o700)
    return parent


def _create_result_directory(root: Path, chrom: str) -> Path:
    parent = _ensure_result_parent(root)
    target = parent / chrom
    if os.path.islink(target) or target.exists():
        raise FileExistsError(f"refusing to reuse result directory: {target}")
    os.mkdir(target, 0o700)
    return target


def _verify_existing_result_directory(root: Path, chrom: str) -> Path:
    target = result_root(root, chrom)
    parent = target.parent
    if os.path.islink(parent) or os.path.realpath(parent) != str(parent):
        raise Refusal(f"result parent is a link or resolves elsewhere: {parent}")
    parent_status = parent.lstat()
    if not stat.S_ISDIR(parent_status.st_mode):
        raise Refusal(f"result parent is not a directory: {parent}")
    if parent_status.st_uid != os.geteuid():
        raise Refusal(f"result parent is not owned by current user: {parent}")
    if os.path.islink(target) or os.path.realpath(target) != str(target):
        raise Refusal(f"result directory is a link or resolves elsewhere: {target}")
    status = target.lstat()
    if not stat.S_ISDIR(status.st_mode):
        raise Refusal(f"result directory is not a directory: {target}")
    if status.st_uid != os.geteuid():
        raise Refusal(f"result directory is not owned by current user: {target}")
    root_real = os.path.realpath(root)
    if os.path.commonpath([os.path.realpath(target), root_real]) != root_real:
        raise Refusal(f"result directory is outside the run root: {target}")
    return target


def _write_failure(result_dir: Path, stage: str, error: str, record: dict | None = None) -> None:
    path = result_dir / "failure.json"
    if os.path.islink(path) or path.exists():
        return
    payload = {
        "schema": "lr1964_hapibd_failure_v1",
        "status": "failed",
        "stage": stage,
        "error": error,
        "caller_record": record,
    }
    try:
        _write_json_exclusive(path, payload)
    except FileExistsError:
        pass


def plan_payload(chrom: str, root: Path = ROOT) -> dict:
    root = verify_run_root(root)
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    toolchain = verify_toolchain()
    jar = verify_jar()
    paths = source_paths(root, chrom)
    presence = {}
    sizes = {}
    for role, path in paths.items():
        presence[role] = path.is_file() and not os.path.islink(path)
        sizes[role] = path.stat().st_size if presence[role] else None
    free = shutil.disk_usage(root).free
    command = build_command(root, chrom)
    result_dir = result_root(root, chrom)
    accepted = accepted_path(root, chrom)
    return {
        "schema": "lr1964_hapibd_plan_v1",
        "mode": "plan",
        "caller_invoked": False,
        "result_created": False,
        "chrom": chrom,
        "run_root": str(root),
        "result_root": str(result_dir),
        "result_root_exists": os.path.lexists(result_dir),
        "toolchain": toolchain,
        "jar": jar,
        "input_paths": {role: str(path) for role, path in paths.items()},
        "input_present": presence,
        "input_bytes": sizes,
        "accepted_sentinel": {
            "path": str(accepted),
            "present": accepted.is_file() and not os.path.islink(accepted),
            "is_symlink": os.path.islink(accepted),
            "note": "dry/run/aggregate verify this PH sentinel and actual hashes",
        },
        "disk": {
            "free_bytes": free,
            "preflight_floor_bytes": MIN_FREE_BYTES,
            "runtime_floor_bytes": MIN_RUNTIME_FREE_BYTES,
            "passes_preflight": free >= MIN_FREE_BYTES,
        },
        "resources": RESOURCE_LIMITS,
        "caller_defaults": dict(HAP_IBD_DEFAULTS),
        "length_thresholds_cm": list(DEFAULT_LENGTHS),
        "command": command,
        "command_sha256": command_sha256(command),
        "expected_outputs": {
            "caller": [
                str(path)
                for path in expected_caller_outputs(result_prefix(root, chrom)).values()
            ],
            "aggregation": [
                str(result_dir / name)
                for name in (
                    "prepared_manifest.json",
                    "caller_record.json",
                    "pair_table.tsv",
                    "node_table.tsv",
                    "threshold_summary.tsv",
                    "length_histogram.tsv",
                    "unreliable_intervals.tsv",
                    "summary.json",
                    "manifest.json",
                )
            ],
        },
        "output_scale_risk": output_scale_risk(EXPECTED_SAMPLES),
        "notes": [
            "plan is read-only; it never reads genotype records and never invokes the jar",
            "dry/run/aggregate require a complete ACCEPTED.json bound to actual file hashes",
            "run requires --approved-create-result-dir and an absent hapibd_v1/<chrom>",
            "aggregation temp files are retained; no cleanup is implemented",
        ],
    }


def dry_payload(
    chrom: str,
    root: Path = ROOT,
    thresholds: Sequence[float] = DEFAULT_LENGTHS,
    chunk_rows: int = SORT_CHUNK_ROWS,
    fanin: int = MERGE_FANIN,
) -> dict:
    root = verify_run_root(root)
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    toolchain = verify_toolchain()
    jar = verify_jar()
    inputs = load_inputs(chrom, root, require_expected_hashes=True)
    command = build_command(root, chrom)
    prefix = result_prefix(root, chrom)
    result_dir = result_root(root, chrom)
    free = shutil.disk_usage(root).free
    return {
        "schema": "lr1964_hapibd_dry_v1",
        "mode": "dry",
        "caller_invoked": False,
        "result_created": False,
        "chrom": chrom,
        "run_root": str(root),
        "result_root": str(result_dir),
        "result_root_exists": os.path.lexists(result_dir),
        "toolchain": toolchain,
        "jar": jar,
        "input_paths": {role: str(path) for role, path in inputs.paths.items()},
        "input_hashes": dict(inputs.hash_checks),
        "accepted_sentinel": inputs.accepted_sentinel,
        "validation": {
            "ids": len(inputs.ids),
            "unique_ids": len(set(inputs.ids)),
            "vcf": inputs.vcf_stats,
            "map_markers": inputs.gamap.n_markers,
            "map_span_bp": inputs.gamap.bps[-1] - inputs.gamap.bps[0],
            "map_span_cm": inputs.gamap.cms[-1] - inputs.gamap.cms[0],
            "declared_gap_rows": len(inputs.gaps.declared),
            "declared_delta_verified_against_marker_map": sum(
                1 for gap in inputs.gaps.declared if gap.delta_verified
            ),
            "declared_delta_unverifiable_outside_marker_map": sum(
                1 for gap in inputs.gaps.declared if not gap.delta_verified
            ),
            "computed_marker_holes": len(inputs.gaps.marker_holes),
            "merged_unreliable_intervals": len(inputs.gaps.merged),
            "hash_provenance_complete": all(
                info["verified_against_upstream"]
                for info in inputs.hash_checks.values()
            ),
        },
        "low_resolution": low_resolution_summary(inputs, ParseStats()),
        "command": command,
        "command_sha256": command_sha256(command),
        "expected_outputs": {
            "caller": [str(path) for path in expected_caller_outputs(prefix).values()],
            "aggregation": [
                str(result_dir / name)
                for name in (
                    "prepared_manifest.json",
                    "caller_record.json",
                    "pair_table.tsv",
                    "node_table.tsv",
                    "threshold_summary.tsv",
                    "length_histogram.tsv",
                    "unreliable_intervals.tsv",
                    "summary.json",
                    "manifest.json",
                )
            ],
        },
        "resources": RESOURCE_LIMITS,
        "caller_defaults": dict(HAP_IBD_DEFAULTS),
        "length_thresholds_cm": list(thresholds),
        "external_sort": {
            "chunk_rows": chunk_rows,
            "merge_fanin": fanin,
            "temporary_files_retained": True,
            "cleanup": False,
        },
        "disk": {
            "free_bytes": free,
            "preflight_floor_bytes": MIN_FREE_BYTES,
            "runtime_floor_bytes": MIN_RUNTIME_FREE_BYTES,
            "passes_preflight": free >= MIN_FREE_BYTES,
        },
        "output_scale_risk": output_scale_risk(EXPECTED_SAMPLES),
        "notes": [
            "dry validates inputs and prints the caller command; it never invokes the jar",
            "no output directory or temporary file is created by dry",
            "only the four hap-IBD haplotype combinations are unioned per unordered pair",
        ],
    }


def output_scale_risk(sample_count: int) -> dict:
    pairs = sample_count * (sample_count - 1) // 2
    return {
        "samples": sample_count,
        "unordered_sample_pairs": pairs,
        "hap_combo_relations": 4 * pairs,
        "pair_table_max_rows": pairs,
        "node_table_rows": sample_count,
        "pair_table_rough_bytes_upper_estimate": pairs * 260,
        "caller_output_rows": (
            "4 hap-combination rows per emitted segment; total is data-dependent "
            "and not bounded by the pair count"
        ),
        "reference_caller_outputs": {
            "56run_chr1A_24_sample_hapibd": {
                "unordered_pairs": 276,
                "ibd_rows_range": [32, 232],
                "ibd_gz_bytes_range": [389, 1684],
                "hbd_rows": 24,
                "compressed_bytes_per_ibd_row_range": [7.3, 12.2],
            },
            "52run_chr1A_donor24_hapibd": {
                "unordered_pairs": 276,
                "ibd_rows": 32,
                "ibd_gz_bytes": 388,
                "hbd_rows": 24,
                "compressed_bytes_per_ibd_row": 12.1,
            },
        },
        "risk_notes": [
            f"{pairs} unordered pairs versus 276 pairs in the 24-sample 56run/52run "
            "hap-IBD references; pair count scales about 6,984x",
            "hap-IBD emits a row per haplotype combination; rows per pair are not "
            "bounded by 4, and more than one disjoint segment per combination is possible",
            "the 56run 24-sample calls contained 32-232 IBD rows and 24 HBD rows; a "
            "linear row-rate scaling would be roughly 0.22-1.62 million IBD rows, but "
            "sharing rate and multi-segment structure need not scale linearly",
            "if every one of the 1,927,666 pairs had one four-combination segment, that "
            "alone is 7,710,664 IBD rows; compressed caller output would be roughly "
            "55-94 MB at the 24-sample reference bytes/row, before external-sort copies",
            "the pair table is bounded by one row per unordered pair (about 0.5 GB at "
            "260 bytes/row); compressed external-sort runs retain the full caller row count",
            "strict masking removes whole segments crossing >2 Mb/>2 cM gaps; large "
            "strict losses produce zero-edge pairs and isolated nodes",
            "all temporary and partial files are retained and must fit the free-space budget",
            "the JVM heap is 32 GiB; no marker-count-dependent memory prediction is made",
            "merge of the seven chromosomes per subgenome is a separate later step",
        ],
    }


def run_chrom(
    chrom: str,
    root: Path = ROOT,
    *,
    approved: bool,
    timeout_seconds: int = CALL_TIMEOUT_SECONDS,
    thresholds: Sequence[float] = DEFAULT_LENGTHS,
    chunk_rows: int = SORT_CHUNK_ROWS,
    fanin: int = MERGE_FANIN,
) -> dict:
    if not approved:
        raise PermissionError("--approved-create-result-dir is required")
    if timeout_seconds <= 0:
        raise Refusal("timeout must be positive")
    root = verify_run_root(root, require_write=True)
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    toolchain = verify_toolchain()
    jar = verify_jar()
    result_dir = result_root(root, chrom)
    if os.path.islink(result_dir) or result_dir.exists():
        raise FileExistsError(f"refusing to reuse result directory: {result_dir}")
    inputs = load_inputs(chrom, root, require_expected_hashes=True)
    pre_call_hashes = _pre_call_verify(inputs, jar)
    free = shutil.disk_usage(root).free
    if free < MIN_FREE_BYTES:
        raise Refusal(f"disk free {free} below preflight floor {MIN_FREE_BYTES}")
    command = build_command(root, chrom)
    prefix = result_prefix(root, chrom)
    runner_path = Path(__file__).resolve()
    prepared = {
        "schema": "lr1964_hapibd_prepared_v1",
        "status": "prepared",
        "chrom": chrom,
        "run_root": str(root),
        "result_root": str(result_dir),
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runner": {"path": str(runner_path), "sha256": sha256_file(runner_path)},
        "toolchain": toolchain,
        "jar": jar,
        "input_paths": {role: str(path) for role, path in inputs.paths.items()},
        "input_hashes": dict(inputs.hash_checks),
        "pre_call_hashes": pre_call_hashes,
        "accepted_sentinel": inputs.accepted_sentinel,
        "vcf_validation": inputs.vcf_stats,
        "map": {
            "markers": inputs.gamap.n_markers,
            "span_bp": inputs.gamap.bps[-1] - inputs.gamap.bps[0],
            "span_cm": inputs.gamap.cms[-1] - inputs.gamap.cms[0],
        },
        "gaps": {
            "declared": len(inputs.gaps.declared),
            "marker_holes": len(inputs.gaps.marker_holes),
            "merged": len(inputs.gaps.merged),
            "thresholds": {
                "bp_strictly_greater_than": GAP_MAX_BP,
                "cm_strictly_greater_than": GAP_MAX_CM,
            },
        },
        "command": command,
        "command_sha256": command_sha256(command),
        "expected_outputs": [str(path) for path in expected_caller_outputs(prefix).values()],
        "resources": {
            **RESOURCE_LIMITS,
            "call_timeout_seconds": timeout_seconds,
        },
        "caller_defaults": dict(HAP_IBD_DEFAULTS),
        "length_thresholds_cm": list(thresholds),
        "external_sort": {
            "chunk_rows": chunk_rows,
            "fanin": fanin,
            "temporary_files_retained": True,
            "cleanup": False,
        },
        "disk": {
            "free_bytes_before": free,
            "preflight_floor_bytes": MIN_FREE_BYTES,
            "runtime_floor_bytes": MIN_RUNTIME_FREE_BYTES,
        },
        "hbd_policy": HBD_POLICY,
        "no_cleanup": True,
        "exclusive_result_directory": True,
    }
    created = _create_result_directory(root, chrom)
    try:
        _write_json_exclusive(result_dir / "prepared_manifest.json", prepared)
        record = _run_caller(
            root, chrom, prefix, result_dir, command, timeout_seconds
        )
        record = _collect_caller_record(
            record, inputs, prefix, jar, pre_call_hashes
        )
        if record.get("status") != "ok":
            _write_json_exclusive(result_dir / "caller_record.json", record)
            _write_failure(result_dir, "caller", record.get("status", "failed"), record)
            raise RuntimeError(
                f"hap-IBD caller failed: {record.get('status')} "
                f"exit={record.get('exit_code')} timed_out={record.get('timed_out')}"
            )
        log_path = expected_caller_outputs(prefix)["log"]
        log = parse_hapibd_log(log_path.read_text(encoding="utf-8"))
        log_validation = validate_hapibd_log(
            log,
            gt=inputs.paths["vcf"],
            map_path=inputs.paths["map"],
            out_prefix=prefix,
            samples=EXPECTED_SAMPLES,
            markers=inputs.gamap.n_markers,
            nthreads=THREADS,
        )
        hbd_rows = count_gzip_lines(expected_caller_outputs(prefix)["hbd"])
        record["log"] = log
        record["log_validation"] = log_validation
        record["hbd_rows_excluded"] = hbd_rows
        if int(log["hbd_segments"]) != hbd_rows:
            raise Refusal(
                f"hap-IBD log HBD segments {log['hbd_segments']} != actual {hbd_rows}"
            )
        record["status"] = "ok"
        _write_json_exclusive(result_dir / "caller_record.json", record)
        aggregation = aggregate_caller_output(
            inputs,
            prefix,
            result_dir,
            log,
            hbd_rows,
            thresholds=thresholds,
            chunk_rows=chunk_rows,
            fanin=fanin,
            timeout_seconds=timeout_seconds,
        )
        created_utc = prepared["created_utc"]
        finished_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        final_outputs = {}
        for name in (
            "prepared_manifest.json",
            "caller_record.json",
            "pair_table.tsv",
            "node_table.tsv",
            "threshold_summary.tsv",
            "length_histogram.tsv",
            "unreliable_intervals.tsv",
            "summary.json",
        ):
            final_outputs[name] = _file_info(result_dir / name)
        manifest = {
            "schema": "lr1964_hapibd_manifest_v1",
            "status": "complete",
            "chrom": chrom,
            "run_root": str(root),
            "result_root": str(result_dir),
            "created_utc": created_utc,
            "finished_utc": finished_utc,
            "runner": prepared["runner"],
            "toolchain": toolchain,
            "jar": jar,
            "input_paths": prepared["input_paths"],
            "input_hashes": prepared["input_hashes"],
            "pre_call_hashes": pre_call_hashes,
            "accepted_sentinel": prepared["accepted_sentinel"],
            "vcf_validation": prepared["vcf_validation"],
            "map": prepared["map"],
            "gaps": prepared["gaps"],
            "caller": record,
            "aggregation": {
                "temp_directory": str(aggregation["temp_dir"]),
                "temporary_runs": len(aggregation["all_runs"]),
                "temporary_run_bytes": sum(
                    path.stat().st_size for path in aggregation["all_runs"]
                ),
                "active_runs": [str(path) for path in aggregation["active_runs"]],
                "chunk_rows": chunk_rows,
                "fanin": fanin,
                "no_cleanup": True,
            },
            "summary": aggregation["summary"],
            "outputs": final_outputs,
            "duration_seconds": record.get("elapsed_seconds"),
            "result_directory_exclusive": True,
            "caller_defaults": dict(HAP_IBD_DEFAULTS),
            "hbd_policy": HBD_POLICY,
        }
        _write_json_exclusive(result_dir / "manifest.json", manifest)
        return {
            "status": "complete",
            "chrom": chrom,
            "result_root": str(result_dir),
            "summary": str(result_dir / "summary.json"),
            "manifest": str(result_dir / "manifest.json"),
            "caller_exit": record["exit_code"],
            "caller_timed_out": record["timed_out"],
        }
    except Exception as exc:
        if created is not None:
            _write_failure(result_dir, "run", f"{type(exc).__name__}: {exc}")
        raise


def _verify_prepared_manifest(result_dir: Path, inputs: InputBundle) -> None:
    path = result_dir / "prepared_manifest.json"
    if not path.exists():
        return
    if os.path.islink(path):
        raise Refusal(f"prepared manifest is a link: {path}")
    obj = json.loads(path.read_text(encoding="utf-8"))
    recorded = obj.get("input_hashes")
    if not isinstance(recorded, dict):
        raise Refusal(f"prepared manifest lacks input_hashes: {path}")
    for role, info in inputs.hash_checks.items():
        entry = recorded.get(role)
        if not isinstance(entry, dict) or entry.get("sha256") != info["sha256"]:
            raise Refusal(f"inputs changed since prepared manifest for role {role}")
    if "accepted_sentinel" in obj:
        if obj.get("accepted_sentinel") != inputs.accepted_sentinel:
            raise Refusal("ACCEPTED.json contract changed since prepared manifest")


def aggregate_chrom(
    chrom: str,
    root: Path = ROOT,
    *,
    thresholds: Sequence[float] = DEFAULT_LENGTHS,
    chunk_rows: int = SORT_CHUNK_ROWS,
    fanin: int = MERGE_FANIN,
) -> dict:
    root = verify_run_root(root)
    if chrom not in VALID_CHROMS:
        raise Refusal(f"unsupported chromosome: {chrom}")
    result_dir = _verify_existing_result_directory(root, chrom)
    target_names = [
        "pair_table.tsv",
        "node_table.tsv",
        "threshold_summary.tsv",
        "length_histogram.tsv",
        "unreliable_intervals.tsv",
        "summary.json",
        "manifest.json",
        "aggregation_manifest.json",
    ]
    for name in target_names:
        if os.path.lexists(result_dir / name):
            raise FileExistsError(f"refusing to reuse aggregation output: {result_dir / name}")
    inputs = load_inputs(chrom, root, require_expected_hashes=True)
    free = shutil.disk_usage(root).free
    if free < MIN_FREE_BYTES:
        raise Refusal(f"disk free {free} below preflight floor {MIN_FREE_BYTES}")
    _verify_prepared_manifest(result_dir, inputs)
    prefix = result_prefix(root, chrom)
    outputs = _verify_caller_files(prefix)
    caller_record_path = result_dir / "caller_record.json"
    if caller_record_path.exists():
        if os.path.islink(caller_record_path):
            raise Refusal(f"caller record is a link: {caller_record_path}")
        caller_record = json.loads(caller_record_path.read_text(encoding="utf-8"))
        if caller_record.get("status") != "ok":
            raise Refusal(f"caller record is not ok: {caller_record.get('status')}")
    log = parse_hapibd_log(outputs["log"].read_text(encoding="utf-8"))
    validate_hapibd_log(
        log,
        gt=inputs.paths["vcf"],
        map_path=inputs.paths["map"],
        out_prefix=prefix,
        samples=EXPECTED_SAMPLES,
        markers=inputs.gamap.n_markers,
        nthreads=THREADS,
    )
    hbd_rows = count_gzip_lines(outputs["hbd"])
    if int(log["hbd_segments"]) != hbd_rows:
        raise Refusal(
            f"hap-IBD log HBD segments {log['hbd_segments']} != actual {hbd_rows}"
        )
    try:
        aggregation = aggregate_caller_output(
            inputs,
            prefix,
            result_dir,
            log,
            hbd_rows,
            thresholds=thresholds,
            chunk_rows=chunk_rows,
            fanin=fanin,
            timeout_seconds=CALL_TIMEOUT_SECONDS,
        )
        payload = {
            "schema": "lr1964_hapibd_aggregation_manifest_v1",
            "status": "complete",
            "chrom": chrom,
            "run_root": str(root),
            "result_root": str(result_dir),
            "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "input_hashes": {role: info["sha256"] for role, info in inputs.hash_checks.items()},
            "accepted_sentinel": inputs.accepted_sentinel,
            "caller_log": {
                "samples": log["samples"],
                "markers": log["markers"],
                "ibd_segments": log["ibd_segments"],
                "hbd_segments": log["hbd_segments"],
            },
            "aggregation": {
                "temp_directory": str(aggregation["temp_dir"]),
                "temporary_runs": len(aggregation["all_runs"]),
                "temporary_run_bytes": sum(
                    path.stat().st_size for path in aggregation["all_runs"]
                ),
                "chunk_rows": chunk_rows,
                "fanin": fanin,
                "no_cleanup": True,
            },
            "disk": {
                "free_bytes_before": free,
                "preflight_floor_bytes": MIN_FREE_BYTES,
                "runtime_floor_bytes": MIN_RUNTIME_FREE_BYTES,
            },
            "summary": aggregation["summary"],
            "outputs": {
                name: _file_info(result_dir / name)
                for name in aggregation["output_names"]
            },
            "hbd_policy": HBD_POLICY,
        }
        _write_json_exclusive(result_dir / "aggregation_manifest.json", payload)
        return {
            "status": "complete",
            "chrom": chrom,
            "result_root": str(result_dir),
            "summary": str(result_dir / "summary.json"),
            "aggregation_manifest": str(result_dir / "aggregation_manifest.json"),
        }
    except Exception as exc:
        failure = result_dir / "aggregation_failure.json"
        if not os.path.lexists(failure):
            try:
                _write_json_exclusive(
                    failure,
                    {
                        "schema": "lr1964_hapibd_aggregation_failure_v1",
                        "status": "failed",
                        "chrom": chrom,
                        "error": f"{type(exc).__name__}: {exc}",
                    },
                )
            except FileExistsError:
                pass
        raise


# ---------------------------------------------------------------------------
# CLI


def _parse_thresholds(text: str) -> tuple[float, ...]:
    values: list[float] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        try:
            value = float(part)
        except ValueError as exc:
            raise Refusal(f"invalid length threshold: {part}") from exc
        if not math.isfinite(value) or value <= 0:
            raise Refusal(f"length threshold must be positive and finite: {part}")
        values.append(value)
    if not values:
        raise Refusal("at least one length threshold is required")
    if len(set(values)) != len(values):
        raise Refusal("duplicate length threshold")
    return tuple(sorted(values))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (
        ("plan", "read-only resource/command plan for one chromosome"),
        ("dry", "validate inputs and print the plan without writing or calling"),
        (
            "aggregate",
            "aggregate existing caller outputs into new tables in hapibd_v1/<chrom>",
        ),
    ):
        command = sub.add_parser(name, help=help_text)
        command.add_argument("--chrom", default="chr6D", choices=CHROMS)
        command.add_argument(
            "--run-root",
            default=str(ROOT),
            help="verified 57run_wheat_lr1964 root; defaults to the shared run root",
        )
        if name != "plan":
            command.add_argument(
                "--lengths",
                default="2,4,6,8,10",
                help="comma-separated minimum segment lengths in cM",
            )
            command.add_argument(
                "--sort-chunk-rows",
                type=int,
                default=SORT_CHUNK_ROWS,
                help="external-sort chunk size",
            )
            command.add_argument(
                "--merge-fanin",
                type=int,
                default=MERGE_FANIN,
                help="maximum simultaneous merge runs",
            )
    run_parser = sub.add_parser(
        "run", help="exclusively run hap-IBD and aggregate into hapibd_v1/<chrom>"
    )
    run_parser.add_argument("--chrom", default="chr6D", choices=CHROMS)
    run_parser.add_argument(
        "--run-root",
        default=str(ROOT),
        help="verified 57run_wheat_lr1964 root; defaults to the shared run root",
    )
    run_parser.add_argument(
        "--approved-create-result-dir",
        action="store_true",
        help="required explicit gate before creating hapibd_v1/<chrom> and invoking hap-IBD",
    )
    run_parser.add_argument(
        "--timeout-seconds",
        type=int,
        default=CALL_TIMEOUT_SECONDS,
        help="caller timeout in seconds",
    )
    run_parser.add_argument(
        "--lengths", default="2,4,6,8,10", help="comma-separated minimum segment lengths in cM"
    )
    run_parser.add_argument("--sort-chunk-rows", type=int, default=SORT_CHUNK_ROWS)
    run_parser.add_argument("--merge-fanin", type=int, default=MERGE_FANIN)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "plan":
        print(
            json.dumps(
                plan_payload(args.chrom, root=Path(args.run_root)),
                indent=2,
                sort_keys=True,
            )
        )
        return 0
    thresholds = _parse_thresholds(args.lengths)
    if args.sort_chunk_rows < 1:
        parser.error("--sort-chunk-rows must be positive")
    if args.merge_fanin < 2:
        parser.error("--merge-fanin must be at least 2")
    if args.command == "dry":
        print(
            json.dumps(
                dry_payload(
                    args.chrom,
                    root=Path(args.run_root),
                    thresholds=thresholds,
                    chunk_rows=args.sort_chunk_rows,
                    fanin=args.merge_fanin,
                ),
                indent=2,
                sort_keys=True,
            )
        )
        return 0
    if args.command == "aggregate":
        result = aggregate_chrom(
            args.chrom,
            root=Path(args.run_root),
            thresholds=thresholds,
            chunk_rows=args.sort_chunk_rows,
            fanin=args.merge_fanin,
        )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if args.command == "run":
        if not args.approved_create_result_dir:
            parser.error("explicit --approved-create-result-dir is required")
        result = run_chrom(
            args.chrom,
            root=Path(args.run_root),
            approved=True,
            timeout_seconds=args.timeout_seconds,
            thresholds=thresholds,
            chunk_rows=args.sort_chunk_rows,
            fanin=args.merge_fanin,
        )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    raise ValueError(f"unknown command: {args.command}")


if __name__ == "__main__":
    raise SystemExit(main())
