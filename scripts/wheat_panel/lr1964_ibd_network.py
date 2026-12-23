#!/usr/bin/env python3
"""Aggregate verified LR1964 hap-IBD chromosome outputs into SG networks.

This is the network aggregation layer, not a caller.  It consumes the actual
per-chromosome files written by lr1964_hapibd.py.  In particular the strict
network is the union of the already-computed ``strict_total_cm`` values, not a
separately rerun caller branch.  All possible unordered pairs are emitted,
including zero-sharing pairs, and isolates remain in the node table.

Each source hap-IBD manifest must bind the current
``phase_v1/<chrom>/ACCEPTED.json`` plus the map, IDs, marker manifest, VCF and
gap index by current SHA-256.  The network is a hap-IBD network only; A, B and D
are independent subgenomes and this network does not replace CP.

Side-effecting CLI commands require an explicit ``--execute``.  By default the
script only writes under ``<run_root>/network_v2/<sg>/`` and never deletes or
cleans files.  A failed attempt remains terminal: its short ``failure.json``,
exclusive ``leiden_claim.json``, and final ``manifest.json`` are never reusable.
An explicitly requested numbered attempt writes to
``<run_root>/network_v2_attempt_<NN>/<sg>/`` instead.  Metadata labels are
deliberately not read here.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import stat
import subprocess
import sys
import time
from array import array
from contextlib import ExitStack, contextmanager
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964")
RSCRIPT = Path("/data/home/tusr1/miniconda3/envs/stats_r/bin/Rscript")
TASKSET = Path("/usr/bin/taskset")
ENV = Path("/usr/bin/env")
PYTHON = Path("/data/home/tusr1/miniconda3/envs/stats/bin/python")
LEIDEN_SCRIPT = Path(__file__).resolve().parent / "lr1964_leiden.R"
SELF_SCRIPT = Path(__file__).resolve()

EXPECTED_SAMPLES = 1964
EXPECTED_PAIRS = EXPECTED_SAMPLES * (EXPECTED_SAMPLES - 1) // 2  # 1,927,666
LENGTH_EPS = 1e-9
MAP_SPAN_TOL = 1e-9
COUNT_TOL = 1e-6
FLOAT64_UNIT_ROUNDOFF = 2.0**-53

SG_CHROMS = {
    "A": tuple(f"chr{i}A" for i in range(1, 8)),
    "B": tuple(f"chr{i}B" for i in range(1, 8)),
    "D": tuple(f"chr{i}D" for i in range(1, 8)),
}
SGS = tuple(SG_CHROMS)
EXPECTED_LENGTHS = (2.0, 4.0, 6.0, 8.0, 10.0)
THRESHOLD_LABELS = ("0.01", "0.05", "0.10")
THRESHOLDS = (0.01, 0.05, 0.10)
RESOLUTION_LABELS = ("0.5", "1", "2")
RESOLUTIONS = (0.5, 1.0, 2.0)
BASE_SEEDS = (4101, 4102)
PRIMARY_SEEDS = tuple(range(4101, 4111))
PRIMARY_THRESHOLD = 0.01
PRIMARY_RESOLUTION = 1.0
NEAR_EQUIVALENT_ARI = 0.9999
PHASE_ACCEPTED_FILENAME = "ACCEPTED.json"
ACCEPTED_STATUS = "complete"
ACCEPTED_HASH_FIELDS = (
    "vcf_sha256",
    "map_sha256",
    "ids_sha256",
    "marker_manifest_sha256",
)
ACCEPTED_REQUIRED_FIELDS = ("status", "chrom", *ACCEPTED_HASH_FIELDS)
ACCEPTED_ROLE_FIELDS = {
    "vcf": "vcf_sha256",
    "map": "map_sha256",
    "ids": "ids_sha256",
    "marker_manifest": "marker_manifest_sha256",
}
SOURCE_INPUT_ROLES = ("vcf", "map", "ids", "gaps")
# Floors are deliberately conservative; failed runs retain partial files and
# therefore need free-space headroom before the first output is created.
SUMMARY_MIN_FREE_BYTES = 8 * 1024**3
LEIDEN_MIN_FREE_BYTES = 1 * 1024**3
DEFAULT_R_TIMEOUT_SECONDS = 6 * 60 * 60
FAILURE_FILENAME = "failure.json"
MAX_STATUS_ERROR_CHARS = 1200

SOURCE_PAIR_FIELDS = (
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
)
SOURCE_NODE_FIELDS = (
    "chrom",
    "sample",
    "whole_degree",
    "whole_total_cm",
    "strict_degree",
    "strict_total_cm",
    "whole_isolated",
    "strict_isolated",
)
SOURCE_THRESHOLD_FIELDS = (
    "chrom",
    "scheme",
    "min_length_cm",
    "edges",
    "total_cm",
    "zero_edge_pairs",
    "isolated_nodes",
    "nodes_with_edge",
)

# The complete network table intentionally contains no per-pair length-cutoff
# fields.  The supplied length summaries are global per chromosome only.
NETWORK_PAIR_FIELDS = (
    "pair_index",
    "sample1",
    "sample2",
    "raw_cm",
    "strict_cm",
    "raw_sharing_fraction",
    "strict_sharing_fraction",
)
NETWORK_NODE_FIELDS = (
    "sample",
    "raw_total_cm",
    "strict_total_cm",
    "raw_positive_degree",
    "strict_positive_degree",
    "raw_positive_isolated",
    "strict_positive_isolated",
)
SEGMENT_CHROM_FIELDS = (
    "sg",
    "chrom",
    "scheme",
    "min_length_cm",
    "edges",
    "total_cm",
    "zero_edge_pairs",
    "isolated_nodes",
    "nodes_with_edge",
    "scope",
)
SEGMENT_TOTAL_FIELDS = (
    "sg",
    "scheme",
    "min_length_cm",
    "chromosomes",
    "sum_chromosome_edges_NOT_DEDUPLICATED",
    "sum_chromosome_total_cm",
    "sum_chromosome_zero_edge_pairs_NOT_PAIRS",
    "sum_chromosome_isolated_nodes_NOT_UNIQUE",
    "sum_chromosome_nodes_with_edge_NOT_UNIQUE",
    "note",
)
EDGE_FIELDS = ("sample1", "sample2", "weight_cm", "sharing_fraction")
CONFIG_FIELDS = ("run_id", "mode", "threshold", "resolution", "seed", "primary", "edge_file")

R_OUTPUTS = (
    "leiden_membership.tsv.gz",
    "leiden_summary.tsv",
    "leiden_community_sizes.tsv",
    "leiden_ari.tsv",
    "leiden_representative.tsv",
    "leiden_node_metrics.tsv",
    "leiden_metadata.tsv",
)
R_OUTPUT_FIELDS = {
    "leiden_membership.tsv.gz": ("run_id", "sample", "community"),
    "leiden_summary.tsv": (
        "run_id",
        "mode",
        "threshold",
        "resolution",
        "seed",
        "primary",
        "edge_count",
        "n_nodes",
        "nonisolated_nodes",
        "nonisolated_communities",
        "isolated_nodes",
        "largest_community",
        "empty_graph",
        "degenerate_partition",
        "seed_count_in_setting",
        "n_valid_ari_others",
        "mean_ari_others",
        "max_ari_others",
        "near_equivalent_repeat",
        "representative",
        "flags",
    ),
    "leiden_community_sizes.tsv": ("run_id", "community", "size"),
    "leiden_ari.tsv": (
        "mode",
        "threshold",
        "resolution",
        "seed_a",
        "seed_b",
        "common_nonisolated",
        "n_nodes",
        "ari",
        "near_equivalent",
        "primary_setting",
    ),
    "leiden_representative.tsv": (
        "mode",
        "threshold",
        "resolution",
        "seed",
        "selected",
        "mean_ari_others",
        "max_ari_others",
        "n_valid_ari_others",
        "seed_count_in_setting",
        "tie_count",
        "tied_seeds",
        "empty_graph",
        "degenerate_partition",
        "near_equivalent_repeat",
        "flags",
    ),
    "leiden_node_metrics.tsv": (
        "mode",
        "threshold",
        "edge_count",
        "sample",
        "degree",
        "strength_cm",
        "component",
        "component_size",
        "isolated",
    ),
    "leiden_metadata.tsv": ("key", "value"),
}
R_METADATA_KEYS = (
    "r_version",
    "igraph_version",
    "community_algorithm",
    "leiden_objective",
    "leiden_n_iterations",
    "seed_handling",
    "near_equivalent_ari_threshold",
    "primary_seeds",
    "primary_threshold",
    "primary_resolution",
    "ari_common_filter",
    "representative_rule",
    "node_count",
    "config_run_count",
    "loco",
    "k10_geography",
)
R_METADATA_EXPECTED = {
    "community_algorithm": "igraph::cluster_leiden",
    "leiden_objective": "modularity",
    "leiden_n_iterations": "2",
    "seed_handling": "set.seed(seed) immediately before each run",
    "near_equivalent_ari_threshold": "0.9999",
    "primary_seeds": ",".join(str(seed) for seed in PRIMARY_SEEDS),
    "primary_threshold": "0.01",
    "primary_resolution": "1",
    "ari_common_filter": "common non-isolated sample IDs (membership NA on isolates)",
    "representative_rule": (
        "max mean ARI to other primary seeds, self excluded; "
        "ties reported and broken by lowest seed"
    ),
    "node_count": str(EXPECTED_SAMPLES),
    "config_run_count": str(
        2 * (len(THRESHOLDS) * len(RESOLUTIONS) * len(BASE_SEEDS) + len(PRIMARY_SEEDS) - len(BASE_SEEDS))
    ),
    "loco": "deferred",
    "k10_geography": "not used for graph/clustering; deferred",
}
EXPECTED_LEIDEN_RUNS = int(R_METADATA_EXPECTED["config_run_count"])
LEIDEN_CLAIM_FILENAME = "leiden_claim.json"
LEIDEN_CLAIM_SCHEMA = "lr1964_ibd_network_leiden_claim_v1"
NEAR_TIE_TOL = 1e-12


class Refusal(RuntimeError):
    """An input or output contract was not satisfied."""


def _absolute(value: os.PathLike[str] | str, label: str) -> Path:
    path = Path(value)
    if not path.is_absolute():
        raise Refusal(f"{label} must be an absolute path: {path}")
    return path


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _short_text(value: object, limit: int = MAX_STATUS_ERROR_CHARS) -> str:
    text = str(value).strip()
    if len(text) <= limit:
        return text
    return text[:limit] + "...(truncated)"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _file_info(path: Path) -> dict[str, Any]:
    path = Path(path)
    return {
        "path": str(path),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


@contextmanager
def _open_exclusive(path: Path, binary: bool = False):
    path = _absolute(path, "exclusive output")
    if os.path.lexists(path):
        raise FileExistsError(f"refusing to overwrite or follow a link: {path}")
    flags = os.O_CREAT | os.O_EXCL | os.O_WRONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    descriptor = os.open(path, flags, 0o600)
    if binary:
        with os.fdopen(descriptor, "wb") as handle:
            yield handle
    else:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as handle:
            yield handle


@contextmanager
def _open_gzip_exclusive(path: Path):
    path = _absolute(path, "exclusive gzip output")
    with _open_exclusive(path, binary=True) as raw:
        gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
        text = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        try:
            yield text
        finally:
            text.close()


def _write_json_exclusive(path: Path, payload: object) -> None:
    with _open_exclusive(path) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _tsv_value(value: object) -> str:
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        return repr(value)
    if value is None:
        return "NA"
    return str(value)


def _write_tsv_exclusive(path: Path, fields: Sequence[str], rows: Iterable[Mapping[str, object]]) -> None:
    with _open_exclusive(path) as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(_tsv_value(row[field]) for field in fields) + "\n")


def _verify_real_path(root: Path, target: Path, kind: str) -> Path:
    """Verify every component beneath root is a real, current-user path."""
    root = _absolute(root, "run root")
    target = _absolute(target, kind)
    if os.path.realpath(root) != str(root):
        raise Refusal(f"run root is a link or resolves elsewhere: {root}")
    root_status = root.lstat()
    if not stat.S_ISDIR(root_status.st_mode):
        raise Refusal(f"run root is not a directory: {root}")
    if root_status.st_uid != os.geteuid():
        raise Refusal(f"run root is not owned by current user: {root}")
    try:
        relative = target.relative_to(root)
    except ValueError as exc:
        raise Refusal(f"{kind} is outside the verified run root: {target}") from exc
    current = root
    for index, part in enumerate(relative.parts):
        current = current / part
        if os.path.islink(current) or os.path.realpath(current) != str(current):
            raise Refusal(f"{kind} path component is a link or resolves elsewhere: {current}")
        status = current.lstat()
        if status.st_uid != os.geteuid():
            raise Refusal(f"{kind} path component is not owned by current user: {current}")
        is_last = index == len(relative.parts) - 1
        if not is_last:
            if not stat.S_ISDIR(status.st_mode):
                raise Refusal(f"{kind} parent is not a directory: {current}")
        elif kind == "directory" or kind.endswith(" directory"):
            if not stat.S_ISDIR(status.st_mode):
                raise Refusal(f"{kind} is not a directory: {current}")
        elif not stat.S_ISREG(status.st_mode):
            raise Refusal(f"{kind} is not a regular file: {current}")
    return target


def _verify_run_root(root: Path) -> Path:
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
    return root


def _verify_file_under(root: Path, path: Path, kind: str) -> Path:
    try:
        _verify_real_path(root, path, kind)
    except FileNotFoundError as exc:
        raise Refusal(f"missing {kind}: {path}") from exc
    status = path.lstat()
    if not stat.S_ISREG(status.st_mode):
        raise Refusal(f"{kind} is not a regular file: {path}")
    if status.st_uid != os.geteuid():
        raise Refusal(f"{kind} is not owned by current user: {path}")
    if os.path.islink(path) or os.path.realpath(path) != str(path):
        raise Refusal(f"{kind} is a link or resolves elsewhere: {path}")
    return path


def _read_bytes_checked(path: Path, info: Mapping[str, Any]) -> bytes:
    data = path.read_bytes()
    if len(data) != int(info["bytes"]):
        raise Refusal(f"size changed for {path}: {len(data)} != {info['bytes']}")
    digest = _sha256_bytes(data)
    if digest != info["sha256"]:
        raise Refusal(f"sha256 changed for {path}: {digest} != {info['sha256']}")
    return data


def _parse_json_bytes(data: bytes, path: Path) -> Any:
    try:
        return json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise Refusal(f"invalid JSON: {path}") from exc


def _unique_json_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            raise Refusal(f"duplicate JSON key in {PHASE_ACCEPTED_FILENAME}: {key}")
        result[key] = value
    return result


def _parse_json_bytes_unique(data: bytes, path: Path) -> Any:
    try:
        return json.loads(
            data.decode("utf-8"),
            object_pairs_hook=_unique_json_object,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, Refusal) as exc:
        raise Refusal(f"invalid {PHASE_ACCEPTED_FILENAME}: {path}: {exc}") from exc


def _is_sha256(value: object) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdef" for character in value)
    )


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise Refusal(message)


def _as_float(value: object, label: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise Refusal(f"invalid numeric value for {label}: {value!r}") from exc
    if not math.isfinite(result):
        raise Refusal(f"non-finite numeric value for {label}: {value!r}")
    return result


def _as_int(value: object, label: str) -> int:
    if isinstance(value, bool):
        raise Refusal(f"invalid integer value for {label}: {value!r}")
    try:
        number = int(value)
    except (TypeError, ValueError) as exc:
        raise Refusal(f"invalid integer value for {label}: {value!r}") from exc
    if isinstance(value, float) and number != value:
        raise Refusal(f"non-integral numeric value for {label}: {value!r}")
    if isinstance(value, str) and str(number) != value.strip():
        raise Refusal(f"non-integral text value for {label}: {value!r}")
    return number


def _close(a: float, b: float, *, abs_tol: float, rel_tol: float = 1e-12) -> bool:
    return math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol)


def _naive_sum_relative_error_bound(term_count: int) -> float:
    """Return a binary64 worst-case relative error bound for a naive sum.

    The source TSV fields are emitted with ``repr(float)`` and the source JSON
    numbers are parsed as binary64, so reading the fields introduces no loss.
    What remains is ordinary left-to-right binary64 accumulation of positive
    terms.  With ``u = 2**-53``, a naive sum of ``n`` terms has the standard
    bound ``gamma_(n-1) = (n-1)u / (1-(n-1)u)``.  Using one fewer operation
    than the term count accounts for the exact addition of the first term to
    zero.  This is a precision bound derived from the fields themselves rather
    than an arbitrary decimal fudge factor.
    """

    additions = max(0, int(term_count) - 1)
    if additions == 0:
        return 0.0
    numerator = additions * FLOAT64_UNIT_ROUNDOFF
    if numerator >= 1.0:
        return 1.0
    return numerator / (1.0 - numerator)


def _undirected_strength_evidence(
    label: str,
    *,
    node_sum: float,
    pair_sum: float,
    node_degree_sum: int,
    edge_count: int,
    max_node_degree: int,
) -> dict[str, Any]:
    """Check the undirected double-count identity and return its evidence.

    Each unordered pair contributes its cM weight once to each endpoint.  Thus
    ``sum(node_strength)`` must be twice ``sum(unordered-pair cM)``.  Comparing
    the two totals directly would accept a graph that counts every edge only
    once.  ``node_sum`` and ``pair_sum`` are expected to be ``math.fsum`` sums of
    the parsed fields; the only remaining uncertainty is the source's
    per-node/source-total naive accumulation.  For the node table the bound is
    driven by the maximum node degree.  A small ULP term covers the final
    correctly-rounded fsum.  Degrees are integers and are checked exactly.
    """

    if edge_count < 0 or node_degree_sum < 0 or max_node_degree < 0:
        raise Refusal(f"negative undirected strength evidence for {label}")
    expected_degree_sum = 2 * edge_count
    if node_degree_sum != expected_degree_sum:
        raise Refusal(
            f"degree double-count mismatch for {label}: "
            f"{node_degree_sum} != 2 * {edge_count}"
        )
    expected_node_sum = 2.0 * pair_sum
    relative_bound = _naive_sum_relative_error_bound(max_node_degree)
    fsum_scale = max(abs(node_sum), abs(expected_node_sum))
    fsum_ulp_allowance = 8.0 * math.ulp(fsum_scale) if fsum_scale else 0.0
    allowed_difference = abs(expected_node_sum) * relative_bound + fsum_ulp_allowance
    difference = abs(node_sum - expected_node_sum)
    if difference > allowed_difference:
        raise Refusal(
            f"undirected strength double-count mismatch for {label}: "
            f"sum(node)={node_sum!r}, 2*sum(pair)={expected_node_sum!r}, "
            f"difference={difference!r}, allowed={allowed_difference!r}, "
            f"max_degree={max_node_degree}, edges={edge_count}"
        )
    return {
        "node_sum_cm": node_sum,
        "pair_sum_cm": pair_sum,
        "expected_node_sum_cm": expected_node_sum,
        "difference_cm": difference,
        "allowed_difference_cm": allowed_difference,
        "relative_error_bound": relative_bound,
        "float64_unit_roundoff": FLOAT64_UNIT_ROUNDOFF,
        "max_node_degree": max_node_degree,
        "edge_count": edge_count,
        "node_degree_sum": node_degree_sum,
        "degree_check": f"{node_degree_sum} == 2 * {edge_count}",
    }


def chromosomes_for_sg(sg: str) -> tuple[str, ...]:
    if sg not in SG_CHROMS:
        raise Refusal(f"unsupported subgenome: {sg}")
    return SG_CHROMS[sg]


def _source_chromosome_scope(
    sg: str,
    chrom_scope: Sequence[str] | None = None,
    *,
    allow_partial: bool = False,
) -> tuple[str, ...]:
    """Resolve production (all seven) versus explicit read-only audit scope."""

    all_chroms = chromosomes_for_sg(sg)
    if chrom_scope is None:
        if allow_partial:
            raise Refusal("a partial source scope must name one chromosome explicitly")
        return all_chroms
    selected = tuple(chrom_scope)
    if not allow_partial:
        raise Refusal(
            "a partial chromosome scope is only allowed for read-only verification"
        )
    if len(selected) != 1 or selected[0] not in all_chroms:
        raise Refusal(
            f"read-only verification requires exactly one SG chromosome, got: {selected}"
        )
    return selected


def _pair_index(i: int, j: int, n: int) -> int:
    if i < 0 or j < 0 or i >= n or j >= n or i == j:
        raise Refusal(f"invalid pair positions: ({i},{j}) for n={n}")
    if i > j:
        i, j = j, i
    return i * (2 * n - i - 1) // 2 + (j - i - 1)


class PairAccumulator:
    """Upper-triangle accumulators indexed in the cohort's original order."""

    def __init__(self, ids: Sequence[str]):
        self.ids = tuple(ids)
        if len(self.ids) != len(set(self.ids)):
            raise Refusal("cohort IDs are not unique")
        self.n = len(self.ids)
        self.position = {sample: index for index, sample in enumerate(self.ids)}
        self.n_pairs = self.n * (self.n - 1) // 2
        self.raw = array("d", [0.0]) * self.n_pairs
        self.strict = array("d", [0.0]) * self.n_pairs
        self.seen = bytearray(self.n_pairs)

    def begin_chromosome(self) -> None:
        self.seen = bytearray(self.n_pairs)

    def index_for(self, sample1: str, sample2: str) -> int:
        if sample1 == sample2:
            raise Refusal(f"self-pair in source table: {sample1}")
        try:
            i = self.position[sample1]
            j = self.position[sample2]
        except KeyError as exc:
            raise Refusal(f"source pair contains sample outside cohort: {sample1}, {sample2}") from exc
        return _pair_index(i, j, self.n)

    def add(self, sample1: str, sample2: str, raw_cm: float, strict_cm: float) -> int:
        raw_cm = _as_float(raw_cm, "raw_cm")
        strict_cm = _as_float(strict_cm, "strict_cm")
        if raw_cm < 0.0 or strict_cm < 0.0:
            raise Refusal(f"negative cM for pair {sample1}/{sample2}")
        if strict_cm > raw_cm + LENGTH_EPS:
            raise Refusal(
                f"strict cM exceeds raw cM for pair {sample1}/{sample2}: "
                f"{strict_cm} > {raw_cm}"
            )
        index = self.index_for(sample1, sample2)
        if self.seen[index]:
            raise Refusal(f"duplicate pair within one chromosome: {sample1}, {sample2}")
        self.seen[index] = 1
        self.raw[index] += raw_cm
        self.strict[index] += strict_cm
        return index

    def positive_counts(self) -> tuple[int, int]:
        raw_edges = sum(1 for value in self.raw if value > LENGTH_EPS)
        strict_edges = sum(1 for value in self.strict if value > LENGTH_EPS)
        return raw_edges, strict_edges

    def total_cm(self) -> tuple[float, float]:
        # LENGTH_EPS defines an edge in both the source and the network.  Do
        # not let sub-epsilon residuals enter node strengths or edge totals
        # while degrees correctly ignore them.
        return (
            math.fsum(value for value in self.raw if value > LENGTH_EPS),
            math.fsum(value for value in self.strict if value > LENGTH_EPS),
        )

    def node_totals(self) -> tuple[list[float], list[float]]:
        raw_nodes = [0.0] * self.n
        strict_nodes = [0.0] * self.n
        index = 0
        for i in range(self.n - 1):
            for j in range(i + 1, self.n):
                raw_value = self.raw[index]
                strict_value = self.strict[index]
                if raw_value > LENGTH_EPS:
                    raw_nodes[i] += raw_value
                    raw_nodes[j] += raw_value
                if strict_value > LENGTH_EPS:
                    strict_nodes[i] += strict_value
                    strict_nodes[j] += strict_value
                index += 1
        return raw_nodes, strict_nodes

    def node_degrees(self) -> tuple[list[int], list[int]]:
        raw_degrees = [0] * self.n
        strict_degrees = [0] * self.n
        index = 0
        for i in range(self.n - 1):
            for j in range(i + 1, self.n):
                if self.raw[index] > LENGTH_EPS:
                    raw_degrees[i] += 1
                    raw_degrees[j] += 1
                if self.strict[index] > LENGTH_EPS:
                    strict_degrees[i] += 1
                    strict_degrees[j] += 1
                index += 1
        return raw_degrees, strict_degrees

    def iter_pairs(self):
        index = 0
        for i in range(self.n - 1):
            for j in range(i + 1, self.n):
                yield index, self.ids[i], self.ids[j], self.raw[index], self.strict[index]
                index += 1


def _canonical_pair_parts(line: bytes, path: Path, lineno: int) -> list[str]:
    try:
        text = line.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise Refusal(f"non-UTF-8 line {lineno}: {path}") from exc
    return text.rstrip("\r\n").split("\t")


def _validate_threshold_rows(
    rows: Iterable[Mapping[str, object]],
    chrom: str,
    *,
    possible_pairs: int = EXPECTED_PAIRS,
) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    for row in rows:
        fields = tuple(row.keys())
        if fields != SOURCE_THRESHOLD_FIELDS:
            raise Refusal(f"threshold row for {chrom} has unexpected fields: {fields}")
        if row["chrom"] != chrom:
            raise Refusal(f"threshold table chromosome mismatch for {chrom}: {row['chrom']}")
        scheme = str(row["scheme"])
        if scheme not in ("whole", "strict"):
            raise Refusal(f"unknown threshold scheme for {chrom}: {scheme}")
        minimum = _as_float(row["min_length_cm"], f"{chrom} threshold")
        edges = _as_int(row["edges"], f"{chrom} threshold edges")
        total_cm = _as_float(row["total_cm"], f"{chrom} threshold total_cm")
        zero_pairs = _as_int(row["zero_edge_pairs"], f"{chrom} threshold zero_edge_pairs")
        isolated = _as_int(row["isolated_nodes"], f"{chrom} threshold isolated_nodes")
        with_edge = _as_int(row["nodes_with_edge"], f"{chrom} threshold nodes_with_edge")
        if edges < 0 or total_cm < 0.0 or zero_pairs < 0:
            raise Refusal(f"negative threshold statistic for {chrom}")
        if not _close(total_cm, 0.0, abs_tol=0.0) and edges == 0:
            raise Refusal(f"threshold {chrom} has cM but no edges")
        if zero_pairs != possible_pairs - edges:
            raise Refusal(f"threshold zero_edge_pairs inconsistent for {chrom}")
        if isolated < 0 or with_edge < 0 or isolated + with_edge != EXPECTED_SAMPLES:
            raise Refusal(f"threshold node counts inconsistent for {chrom}")
        normalized.append(
            {
                "chrom": chrom,
                "scheme": scheme,
                "min_length_cm": minimum,
                "edges": edges,
                "total_cm": total_cm,
                "zero_edge_pairs": zero_pairs,
                "isolated_nodes": isolated,
                "nodes_with_edge": with_edge,
            }
        )
    expected = {(scheme, value) for scheme in ("whole", "strict") for value in EXPECTED_LENGTHS}
    if len(normalized) != len(expected):
        raise Refusal(f"threshold table for {chrom} must have {len(expected)} rows")
    keys = [_threshold_key(row["scheme"], row["min_length_cm"]) for row in normalized]
    if len(set(keys)) != len(keys) or set(keys) != expected:
        raise Refusal(f"threshold table for {chrom} does not cover the exact 2x5 grid")
    normalized.sort(
        key=lambda row: (row["min_length_cm"], 0 if row["scheme"] == "whole" else 1)
    )
    return normalized


def _threshold_key(scheme: str, value: float) -> tuple[str, float]:
    return (scheme, float(value))


def _threshold_label(value: float) -> str:
    for label, number in zip(THRESHOLD_LABELS, THRESHOLDS):
        if _close(value, number, abs_tol=1e-12):
            return label
    raise Refusal(f"threshold value outside the configured set: {value}")


def _resolution_label(value: float) -> str:
    for label, number in zip(RESOLUTION_LABELS, RESOLUTIONS):
        if _close(value, number, abs_tol=1e-12):
            return label
    raise Refusal(f"resolution outside the configured set: {value}")


def _edge_filename(mode: str, threshold_label: str) -> str:
    return f"graph_edges_{mode}_{threshold_label}.tsv.gz"


def graph_edge_names() -> tuple[str, ...]:
    return tuple(
        _edge_filename(mode, threshold_label)
        for mode in ("raw", "strict")
        for threshold_label in THRESHOLD_LABELS
    )


def build_leiden_config(result_dir: Path) -> list[dict[str, Any]]:
    """Return the fixed full sensitivity grid plus the 4103--4110 repeats."""
    rows: list[dict[str, Any]] = []
    for mode in ("raw", "strict"):
        for threshold, threshold_label in zip(THRESHOLDS, THRESHOLD_LABELS):
            edge_file = result_dir / _edge_filename(mode, threshold_label)
            for resolution, resolution_label in zip(RESOLUTIONS, RESOLUTION_LABELS):
                for seed in BASE_SEEDS:
                    primary = int(
                        _close(threshold, PRIMARY_THRESHOLD, abs_tol=1e-12)
                        and _close(resolution, PRIMARY_RESOLUTION, abs_tol=1e-12)
                    )
                    rows.append(
                        {
                            "run_id": f"{mode}_t{threshold_label}_r{resolution_label}_s{seed}",
                            "mode": mode,
                            "threshold": threshold,
                            "resolution": resolution,
                            "seed": seed,
                            "primary": primary,
                            "edge_file": str(edge_file),
                        }
                    )
        for seed in PRIMARY_SEEDS:
            if seed in BASE_SEEDS:
                continue
            rows.append(
                {
                    "run_id": f"{mode}_t0.01_r1_s{seed}",
                    "mode": mode,
                    "threshold": PRIMARY_THRESHOLD,
                    "resolution": PRIMARY_RESOLUTION,
                    "seed": seed,
                    "primary": 1,
                    "edge_file": str(result_dir / _edge_filename(mode, "0.01")),
                }
            )
    return rows


def parse_source_paths(root: Path, chrom: str) -> dict[str, Path]:
    return {
        "vcf": root / "phase_v1" / chrom / "lr.vcf.gz",
        "map": root / "markers_v1" / chrom / "lr.map",
        "ids": root / "cohort_v1" / "lr.ids",
        "gaps": root / "maps_v1" / f"{chrom}.gaps.tsv",
    }


def phase_accepted_path(root: Path, chrom: str) -> Path:
    return root / "phase_v1" / chrom / PHASE_ACCEPTED_FILENAME


def marker_manifest_path(root: Path, chrom: str) -> Path:
    return root / "markers_v1" / chrom / "lr.manifest.json"


def _stable_source_hash(root: Path, path: Path, kind: str) -> tuple[str, int]:
    _verify_file_under(root, path, kind)
    before = path.lstat()
    digest = sha256_file(path)
    after = path.lstat()
    if (
        before.st_size != after.st_size
        or before.st_mtime_ns != after.st_mtime_ns
        or before.st_ino != after.st_ino
        or before.st_dev != after.st_dev
    ):
        raise Refusal(f"{kind} changed while hashing: {path}")
    return digest, before.st_size


def _validate_accepted_fields(
    obj: object,
    chrom: str,
    actual_sha256: Mapping[str, str],
) -> dict[str, str]:
    if not isinstance(obj, dict):
        raise Refusal(f"{PHASE_ACCEPTED_FILENAME} is not a JSON object")
    missing = [field for field in ACCEPTED_REQUIRED_FIELDS if field not in obj]
    if missing:
        raise Refusal(
            f"{PHASE_ACCEPTED_FILENAME} lacks required fields: {', '.join(missing)}"
        )
    if obj.get("status") != ACCEPTED_STATUS:
        raise Refusal(
            f"{PHASE_ACCEPTED_FILENAME} status is not {ACCEPTED_STATUS!r}: "
            f"{obj.get('status')!r}"
        )
    if obj.get("chrom") != chrom:
        raise Refusal(
            f"{PHASE_ACCEPTED_FILENAME} chrom mismatch: {obj.get('chrom')!r} != {chrom!r}"
        )
    fields: dict[str, str] = {"status": ACCEPTED_STATUS, "chrom": chrom}
    for field in ACCEPTED_HASH_FIELDS:
        value = obj.get(field)
        if not _is_sha256(value):
            raise Refusal(f"{PHASE_ACCEPTED_FILENAME} {field} is not a lowercase SHA-256")
        fields[field] = str(value)
    for role, field in ACCEPTED_ROLE_FIELDS.items():
        actual = actual_sha256.get(role)
        if not _is_sha256(actual):
            raise Refusal(f"actual SHA-256 for {role} is not a lowercase SHA-256")
        if fields[field] != actual:
            raise Refusal(
                f"{PHASE_ACCEPTED_FILENAME} {field} mismatch: declared "
                f"{fields[field]} != actual {actual}"
            )
    return fields


def _verify_current_phase_contract(
    root: Path,
    chrom: str,
) -> tuple[dict[str, object], dict[str, str], dict[str, Path]]:
    root = _verify_run_root(root)
    paths = parse_source_paths(root, chrom)
    accepted = phase_accepted_path(root, chrom)
    marker_manifest = marker_manifest_path(root, chrom)
    _verify_file_under(root, accepted, "phase ACCEPTED.json")
    before = accepted.lstat()
    accepted_bytes = accepted.read_bytes()
    after = accepted.lstat()
    if (
        before.st_size != after.st_size
        or before.st_mtime_ns != after.st_mtime_ns
        or before.st_ino != after.st_ino
    ):
        raise Refusal(f"phase ACCEPTED.json changed while reading: {accepted}")
    obj = _parse_json_bytes_unique(accepted_bytes, accepted)
    contract_paths = {
        "vcf": paths["vcf"],
        "map": paths["map"],
        "ids": paths["ids"],
        "marker_manifest": marker_manifest,
    }
    actual_sha256: dict[str, str] = {}
    actual_bytes: dict[str, int] = {}
    for role, path in contract_paths.items():
        digest, size = _stable_source_hash(root, path, f"phase contract {role}")
        actual_sha256[role] = digest
        actual_bytes[role] = size
    fields = _validate_accepted_fields(obj, chrom, actual_sha256)
    acceptance = {
        "path": str(accepted),
        "sha256": _sha256_bytes(accepted_bytes),
        "bytes": len(accepted_bytes),
        "fields": fields,
        "actual_sha256": actual_sha256,
        "actual_bytes": actual_bytes,
        "marker_manifest_path": str(marker_manifest),
        "verified": True,
    }
    gaps_sha, _gaps_size = _stable_source_hash(
        root, paths["gaps"], f"{chrom} gap index"
    )
    input_hashes = {
        "vcf": actual_sha256["vcf"],
        "map": actual_sha256["map"],
        "ids": actual_sha256["ids"],
        "gaps": gaps_sha,
    }
    return acceptance, input_hashes, paths


def _manifest_input_hashes(
    manifest: Mapping[str, Any],
    chrom: str,
    expected_paths: Mapping[str, Path] | None,
) -> tuple[str, dict[str, str]]:
    raw = manifest.get("input_hashes")
    if not isinstance(raw, dict):
        raise Refusal(f"hap-IBD manifest lacks input_hashes for {chrom}")
    if set(raw) != set(SOURCE_INPUT_ROLES):
        raise Refusal(
            f"hap-IBD manifest input_hashes roles mismatch for {chrom}: "
            f"{sorted(raw)}"
        )
    values = list(raw.values())
    if all(isinstance(value, str) for value in values):
        mapping = {role: str(raw[role]) for role in SOURCE_INPUT_ROLES}
        style = "sha256"
    elif all(isinstance(value, dict) for value in values):
        mapping = {}
        for role in SOURCE_INPUT_ROLES:
            entry = raw.get(role)
            if not isinstance(entry, dict):
                raise Refusal(f"hap-IBD input_hashes entry is malformed for {chrom}: {role}")
            digest = entry.get("sha256")
            if not _is_sha256(digest):
                raise Refusal(
                    f"hap-IBD input_hashes sha256 is malformed for {chrom}: {role}"
                )
            path_value = entry.get("path")
            if expected_paths is not None:
                if path_value != str(expected_paths[role]):
                    raise Refusal(
                        f"hap-IBD input_hashes path mismatch for {chrom}: {role}"
                    )
            mapping[role] = str(digest)
        style = "info"
    else:
        raise Refusal(f"hap-IBD input_hashes has mixed value types for {chrom}")
    for role, digest in mapping.items():
        if not _is_sha256(digest):
            raise Refusal(f"hap-IBD input_hashes sha256 is malformed for {chrom}: {role}")
    return style, mapping


def _validate_source_provenance(
    manifest: Mapping[str, Any],
    chrom: str,
    acceptance: Mapping[str, Any],
    actual_input_hashes: Mapping[str, str],
    expected_paths: Mapping[str, Path] | None = None,
) -> dict[str, Any]:
    sentinel = manifest.get("accepted_sentinel")
    if not isinstance(sentinel, dict):
        raise Refusal(f"hap-IBD manifest lacks accepted_sentinel for {chrom}")
    if sentinel != dict(acceptance):
        raise Refusal(
            f"hap-IBD manifest accepted_sentinel does not match current phase "
            f"ACCEPTED.json contract for {chrom}"
        )
    if acceptance.get("verified") is not True:
        raise Refusal(f"current phase ACCEPTED.json was not verified for {chrom}")
    style, declared = _manifest_input_hashes(manifest, chrom, expected_paths)
    if set(actual_input_hashes) != set(SOURCE_INPUT_ROLES):
        raise Refusal(f"actual phase input hashes have wrong roles for {chrom}")
    for role in SOURCE_INPUT_ROLES:
        actual = actual_input_hashes.get(role)
        if not _is_sha256(actual):
            raise Refusal(f"actual phase input hash is malformed for {chrom}: {role}")
        if declared[role] != actual:
            raise Refusal(
                f"hap-IBD manifest input_hashes mismatch for {chrom}: {role}"
            )
    return {
        "input_hash_style": style,
        "input_hashes": declared,
        "accepted_sentinel_sha256": sentinel.get("sha256"),
        "accepted_sentinel_path": sentinel.get("path"),
    }


def _read_ids(path: Path) -> tuple[str, ...]:
    text = path.read_text(encoding="utf-8")
    ids: list[str] = []
    for lineno, line in enumerate(text.splitlines(), 1):
        if line == "" or any(ch.isspace() for ch in line):
            raise Refusal(f"lr.ids line {lineno} is blank, padded, or multi-column: {path}")
        if line.startswith("#"):
            raise Refusal(f"lr.ids must be headerless: {path}")
        ids.append(line)
    if len(ids) != EXPECTED_SAMPLES:
        raise Refusal(f"lr.ids has {len(ids)} IDs; expected {EXPECTED_SAMPLES}: {path}")
    if len(set(ids)) != len(ids):
        raise Refusal(f"lr.ids contains duplicate IDs: {path}")
    return tuple(ids)


def _read_map_endpoints(path: Path, chrom: str) -> tuple[float, int, float, int]:
    """Read first/last map records without loading the marker map into memory."""
    with path.open("rb") as handle:
        first_raw = handle.readline()
        handle.seek(0, os.SEEK_END)
        end = handle.tell()
        take = min(end, 1 << 20)
        handle.seek(end - take)
        tail = handle.read()
    if not first_raw:
        raise Refusal(f"empty map: {path}")
    lines = [line for line in tail.splitlines() if line.strip()]
    if not lines:
        raise Refusal(f"map has no final record: {path}")
    first = _parse_map_record(first_raw, path, chrom, "first")
    last = _parse_map_record(lines[-1], path, chrom, "last")
    if last[2] < first[2]:
        raise Refusal(f"map cM decreases between first and last records: {path}")
    if last[1] < first[1]:
        raise Refusal(f"map bp decreases between first and last records: {path}")
    return first[2], first[1], last[2], last[1]


def _parse_map_record(raw: bytes, path: Path, chrom: str, which: str) -> tuple[str, int, float, str]:
    try:
        fields = raw.decode("utf-8").rstrip("\r\n").split()
    except UnicodeDecodeError as exc:
        raise Refusal(f"non-UTF-8 map {which} record: {path}") from exc
    if len(fields) != 4:
        raise Refusal(f"map {which} record does not have 4 columns: {path}")
    c, marker_id, cm_text, bp_text = fields
    if c != chrom:
        raise Refusal(f"map {which} chromosome mismatch: {c} != {chrom}: {path}")
    cm = _as_float(cm_text, f"map {which} cM")
    bp = _as_int(bp_text, f"map {which} bp")
    return c, bp, cm, marker_id


def _load_source_manifest(root: Path, result_dir: Path, chrom: str) -> tuple[Path, dict[str, Any], bytes]:
    candidates = [result_dir / "aggregation_manifest.json", result_dir / "manifest.json"]
    chosen: Path | None = None
    for candidate in candidates:
        if os.path.lexists(candidate):
            chosen = candidate
            break
    if chosen is None:
        raise Refusal(f"no complete hap-IBD manifest for {chrom}: {result_dir}")
    _verify_file_under(root, chosen, f"{chrom} hap-IBD manifest")
    data = chosen.read_bytes()
    manifest = _parse_json_bytes(data, chosen)
    if not isinstance(manifest, dict):
        raise Refusal(f"manifest is not an object: {chosen}")
    schema = manifest.get("schema")
    if schema not in (
        "lr1964_hapibd_aggregation_manifest_v1",
        "lr1964_hapibd_manifest_v1",
    ):
        raise Refusal(f"unexpected source manifest schema for {chrom}: {schema!r}")
    if manifest.get("status") != "complete":
        raise Refusal(f"source manifest is not complete for {chrom}: {chosen}")
    if manifest.get("chrom") != chrom:
        raise Refusal(f"source manifest chromosome mismatch for {chrom}: {chosen}")
    if manifest.get("run_root") != str(root):
        raise Refusal(f"source manifest run_root mismatch for {chrom}: {chosen}")
    if manifest.get("result_root") not in (None, str(result_dir)):
        raise Refusal(f"source manifest result_root mismatch for {chrom}: {chosen}")
    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal(f"source manifest has no outputs mapping for {chrom}: {chosen}")
    required = {
        "pair_table.tsv",
        "node_table.tsv",
        "threshold_summary.tsv",
        "summary.json",
    }
    if not required.issubset(outputs):
        raise Refusal(f"source manifest lacks required outputs for {chrom}: {chosen}")
    for name, info in outputs.items():
        _require(isinstance(info, dict), f"source output metadata is malformed for {chrom}: {name}")
        expected = result_dir / name
        if Path(str(info.get("path"))) != expected:
            raise Refusal(f"source output path mismatch for {chrom}: {name}")
        _verify_file_under(root, expected, f"{chrom} source output {name}")
        if expected.stat().st_size != _as_int(info.get("bytes"), f"{chrom} {name} bytes"):
            raise Refusal(f"source output size mismatch for {chrom}: {expected}")
        if name == "pair_table.tsv":
            # The streamed, hashed read below is the independent check.
            continue
        digest = sha256_file(expected)
        if digest != info.get("sha256"):
            raise Refusal(f"source output sha256 mismatch for {chrom}: {expected}")
    return chosen, manifest, data


def _source_manifest_summary(manifest: Mapping[str, Any]) -> Mapping[str, Any]:
    summary = manifest.get("summary")
    if not isinstance(summary, dict):
        raise Refusal("source manifest lacks its embedded summary object")
    return summary


def _validate_source_summary(
    summary: Mapping[str, Any],
    root: Path,
    chrom: str,
    manifest_path: Path,
) -> dict[str, Any]:
    if summary.get("schema") != "lr1964_hapibd_summary_v1":
        raise Refusal(f"source summary schema mismatch for {chrom}: {manifest_path}")
    if summary.get("status") != "complete":
        raise Refusal(f"source summary is not complete for {chrom}: {manifest_path}")
    if summary.get("chrom") != chrom:
        raise Refusal(f"source summary chromosome mismatch for {chrom}: {manifest_path}")
    if summary.get("run_root") != str(root):
        raise Refusal(f"source summary run_root mismatch for {chrom}: {manifest_path}")
    if _as_int(summary.get("cohort_samples"), f"{chrom} cohort_samples") != EXPECTED_SAMPLES:
        raise Refusal(f"source summary sample count mismatch for {chrom}")
    if _as_int(
        summary.get("possible_unordered_pairs"), f"{chrom} possible_unordered_pairs"
    ) != EXPECTED_PAIRS:
        raise Refusal(f"source summary possible pair count mismatch for {chrom}")
    thresholds = summary.get("thresholds_cm")
    if not isinstance(thresholds, list) or len(thresholds) != len(EXPECTED_LENGTHS):
        raise Refusal(f"source summary has wrong threshold list for {chrom}")
    parsed_thresholds = sorted(
        _as_float(value, f"{chrom} summary threshold") for value in thresholds
    )
    if not all(
        _close(a, b, abs_tol=1e-12)
        for a, b in zip(parsed_thresholds, sorted(EXPECTED_LENGTHS))
    ):
        raise Refusal(f"source summary thresholds are not the expected set for {chrom}")
    counts = summary.get("counts")
    if not isinstance(counts, dict):
        raise Refusal(f"source summary lacks counts for {chrom}")
    total_cm = summary.get("total_cm")
    if not isinstance(total_cm, dict):
        raise Refusal(f"source summary lacks total_cm for {chrom}")
    low = summary.get("low_resolution")
    if not isinstance(low, dict):
        raise Refusal(f"source summary lacks low_resolution for {chrom}")
    if _as_float(low.get("map_span_cm"), f"{chrom} map_span_cm") <= 0.0:
        raise Refusal(f"non-positive map span for {chrom}")
    embedded = summary.get("threshold_summary")
    if not isinstance(embedded, list):
        raise Refusal(f"source summary lacks embedded threshold_summary for {chrom}")
    return {
        "pair_rows": _as_int(counts.get("pair_table_rows"), f"{chrom} pair_rows"),
        "whole_edges": _as_int(counts.get("whole_edges"), f"{chrom} whole_edges"),
        "strict_edges": _as_int(counts.get("strict_edges"), f"{chrom} strict_edges"),
        "whole_total_cm": _as_float(total_cm.get("whole"), f"{chrom} whole total_cm"),
        "strict_total_cm": _as_float(total_cm.get("strict"), f"{chrom} strict total_cm"),
        "zero_edge_pairs_whole": _as_int(
            counts.get("zero_edge_pairs_whole"), f"{chrom} zero_edge_pairs_whole"
        ),
        "zero_edge_pairs_strict": _as_int(
            counts.get("zero_edge_pairs_strict"), f"{chrom} zero_edge_pairs_strict"
        ),
        "isolated_nodes_whole": _as_int(
            counts.get("isolated_nodes_whole"), f"{chrom} isolated_nodes_whole"
        ),
        "isolated_nodes_strict": _as_int(
            counts.get("isolated_nodes_strict"), f"{chrom} isolated_nodes_strict"
        ),
        "nodes_total": _as_int(counts.get("nodes_total"), f"{chrom} nodes_total"),
        "possible_unordered_pairs": EXPECTED_PAIRS,
        "map_span_cm": _as_float(low.get("map_span_cm"), f"{chrom} summary map_span_cm"),
        "map_span_bp": _as_float(low.get("map_span_bp"), f"{chrom} summary map_span_bp"),
        "markers": _as_int(low.get("markers"), f"{chrom} summary markers"),
        "embedded_threshold_summary": embedded,
    }


def _compare_embedded_thresholds(
    embedded: Sequence[Mapping[str, Any]],
    verified_rows: Sequence[Mapping[str, Any]],
    chrom: str,
) -> None:
    if len(embedded) != len(verified_rows):
        raise Refusal(f"embedded threshold summary row count mismatch for {chrom}")
    keyed: dict[tuple[str, float], Mapping[str, Any]] = {}
    for row in embedded:
        if row.get("chrom") != chrom:
            raise Refusal(f"embedded threshold summary chromosome mismatch for {chrom}")
        try:
            key = _threshold_key(
                str(row.get("scheme")), _as_float(row.get("min_length_cm"), f"{chrom} embedded threshold")
            )
        except (KeyError, Refusal) as exc:
            raise Refusal(f"malformed embedded threshold summary for {chrom}") from exc
        if key in keyed:
            raise Refusal(f"duplicate embedded threshold summary row for {chrom}")
        keyed[key] = row
    for row in verified_rows:
        key = _threshold_key(row["scheme"], row["min_length_cm"])
        if key not in keyed:
            raise Refusal(f"embedded threshold summary lacks {key} for {chrom}")
        other = keyed[key]
        for name in ("edges", "zero_edge_pairs", "isolated_nodes", "nodes_with_edge"):
            if _as_int(other.get(name), f"{chrom} embedded {name}") != row[name]:
                raise Refusal(f"embedded threshold {name} mismatch for {chrom}: {key}")
        if not _close(
            _as_float(other.get("total_cm"), f"{chrom} embedded total_cm"),
            row["total_cm"],
            abs_tol=COUNT_TOL,
        ):
            raise Refusal(f"embedded threshold total_cm mismatch for {chrom}: {key}")


def _parse_tsv_rows(data: bytes, path: Path, fields: Sequence[str]) -> list[dict[str, str]]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise Refusal(f"non-UTF-8 TSV: {path}") from exc
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if tuple(reader.fieldnames or ()) != tuple(fields):
        raise Refusal(f"unexpected TSV fields for {path}: {reader.fieldnames}")
    return [dict(row) for row in reader]


def _parse_node_table(
    data: bytes,
    path: Path,
    chrom: str,
    cohort: Sequence[str],
) -> dict[str, Any]:
    rows = _parse_tsv_rows(data, path, SOURCE_NODE_FIELDS)
    if len(rows) != EXPECTED_SAMPLES:
        raise Refusal(f"node table for {chrom} has {len(rows)} rows")
    seen: set[str] = set()
    whole_values: list[float] = []
    strict_values: list[float] = []
    whole_isolated = 0
    strict_isolated = 0
    whole_degree_sum = 0
    strict_degree_sum = 0
    whole_max_degree = 0
    strict_max_degree = 0
    for row in rows:
        if row["chrom"] != chrom:
            raise Refusal(f"node table chromosome mismatch for {chrom}")
        sample = row["sample"]
        if sample in seen:
            raise Refusal(f"duplicate node sample for {chrom}: {sample}")
        seen.add(sample)
        whole_degree = _as_int(row["whole_degree"], f"{chrom} node whole_degree")
        strict_degree = _as_int(row["strict_degree"], f"{chrom} node strict_degree")
        whole_cm = _as_float(row["whole_total_cm"], f"{chrom} node whole_total_cm")
        strict_cm = _as_float(row["strict_total_cm"], f"{chrom} node strict_total_cm")
        if whole_degree < 0 or strict_degree < 0 or whole_cm < 0.0 or strict_cm < 0.0:
            raise Refusal(f"negative node statistic for {chrom}: {sample}")
        whole_flag = _as_int(row["whole_isolated"], f"{chrom} node whole_isolated")
        strict_flag = _as_int(row["strict_isolated"], f"{chrom} node strict_isolated")
        if whole_flag not in (0, 1) or strict_flag not in (0, 1):
            raise Refusal(f"non-binary isolated flag for {chrom}: {sample}")
        if (whole_degree == 0) != (whole_flag == 1):
            raise Refusal(f"whole isolated flag contradicts degree for {chrom}: {sample}")
        if (strict_degree == 0) != (strict_flag == 1):
            raise Refusal(f"strict isolated flag contradicts degree for {chrom}: {sample}")
        if (whole_degree == 0 and whole_cm != 0.0) or (
            strict_degree == 0 and strict_cm != 0.0
        ):
            raise Refusal(f"isolated node has positive strength for {chrom}: {sample}")
        whole_isolated += whole_flag
        strict_isolated += strict_flag
        whole_degree_sum += whole_degree
        strict_degree_sum += strict_degree
        whole_max_degree = max(whole_max_degree, whole_degree)
        strict_max_degree = max(strict_max_degree, strict_degree)
        whole_values.append(whole_cm)
        strict_values.append(strict_cm)
    if seen != set(cohort):
        raise Refusal(f"node table sample roster differs from cohort for {chrom}")
    return {
        "whole_total_cm": math.fsum(whole_values),
        "strict_total_cm": math.fsum(strict_values),
        "whole_isolated": whole_isolated,
        "strict_isolated": strict_isolated,
        "whole_degree_sum": whole_degree_sum,
        "strict_degree_sum": strict_degree_sum,
        "whole_max_degree": whole_max_degree,
        "strict_max_degree": strict_max_degree,
    }


def _stream_pair_table(
    path: Path,
    expected_info: Mapping[str, Any],
    accumulator: PairAccumulator,
    chrom: str,
) -> dict[str, Any]:
    before = path.stat()
    digest = hashlib.sha256()
    rows = 0
    whole_edges = 0
    strict_edges = 0
    whole_values = array("d")
    strict_values = array("d")
    accumulator.begin_chromosome()
    with path.open("rb") as handle:
        header_raw = handle.readline()
        if not header_raw:
            raise Refusal(f"empty pair table: {path}")
        digest.update(header_raw)
        header_fields = _canonical_pair_parts(header_raw, path, 1)
        if tuple(header_fields) != SOURCE_PAIR_FIELDS:
            raise Refusal(f"unexpected pair table fields for {chrom}: {header_fields}")
        for lineno, raw in enumerate(handle, 2):
            digest.update(raw)
            fields = _canonical_pair_parts(raw, path, lineno)
            if len(fields) != len(SOURCE_PAIR_FIELDS):
                raise Refusal(f"pair table line {lineno} has {len(fields)} fields: {path}")
            row = dict(zip(SOURCE_PAIR_FIELDS, fields))
            if row["chrom"] != chrom:
                raise Refusal(f"pair table chromosome mismatch at line {lineno}: {path}")
            if row["pair1"] >= row["pair2"]:
                raise Refusal(f"pair table line {lineno} is not normalized/sorted: {path}")
            hap_combos = _as_int(row["hap_combos"], f"{chrom} line {lineno} hap_combos")
            raw_segments = _as_int(row["raw_segments"], f"{chrom} line {lineno} raw_segments")
            strict_segments = _as_int(
                row["strict_segments"], f"{chrom} line {lineno} strict_segments"
            )
            removed_segments = _as_int(
                row["strict_removed_segments"],
                f"{chrom} line {lineno} strict_removed_segments",
            )
            whole_intervals = _as_int(
                row["whole_union_intervals"], f"{chrom} line {lineno} whole_union_intervals"
            )
            strict_intervals = _as_int(
                row["strict_union_intervals"],
                f"{chrom} line {lineno} strict_union_intervals",
            )
            whole_max = _as_float(
                row["whole_max_segment_cm"], f"{chrom} line {lineno} whole_max_segment_cm"
            )
            removed_cm = _as_float(
                row["strict_removed_cm"], f"{chrom} line {lineno} strict_removed_cm"
            )
            min_markers = _as_int(
                row["min_segment_markers"], f"{chrom} line {lineno} min_segment_markers"
            )
            low_markers = _as_int(
                row["low_marker_segments_lt100"],
                f"{chrom} line {lineno} low_marker_segments_lt100",
            )
            values = (
                hap_combos,
                raw_segments,
                strict_segments,
                removed_segments,
                whole_intervals,
                strict_intervals,
                whole_max,
                removed_cm,
                min_markers,
                low_markers,
            )
            if min(values) < 0:
                raise Refusal(f"negative pair-table statistic at line {lineno}: {path}")
            if raw_segments < strict_segments or hap_combos > 4:
                raise Refusal(f"inconsistent segment counts at line {lineno}: {path}")
            raw_cm = _as_float(row["whole_total_cm"], f"{chrom} line {lineno} whole_total_cm")
            strict_cm = _as_float(row["strict_total_cm"], f"{chrom} line {lineno} strict_total_cm")
            if strict_cm > raw_cm + LENGTH_EPS:
                raise Refusal(f"strict cM exceeds whole cM at line {lineno}: {path}")
            if raw_cm > LENGTH_EPS and whole_intervals == 0:
                raise Refusal(f"positive whole cM without intervals at line {lineno}: {path}")
            if strict_cm > LENGTH_EPS and strict_intervals == 0:
                raise Refusal(f"positive strict cM without intervals at line {lineno}: {path}")
            accumulator.add(row["pair1"], row["pair2"], raw_cm, strict_cm)
            rows += 1
            if raw_cm > LENGTH_EPS:
                whole_edges += 1
                whole_values.append(raw_cm)
            if strict_cm > LENGTH_EPS:
                strict_edges += 1
                strict_values.append(strict_cm)
    after = path.stat()
    if (
        before.st_size != after.st_size
        or before.st_mtime_ns != after.st_mtime_ns
        or before.st_ino != after.st_ino
    ):
        raise Refusal(f"pair table changed during verified read: {path}")
    actual_digest = digest.hexdigest()
    if actual_digest != expected_info["sha256"]:
        raise Refusal(
            f"pair table sha256 mismatch for {chrom}: {actual_digest} != {expected_info['sha256']}"
        )
    return {
        "rows": rows,
        "whole_edges": whole_edges,
        "strict_edges": strict_edges,
        "whole_total_cm": math.fsum(whole_values),
        "strict_total_cm": math.fsum(strict_values),
        "sha256": actual_digest,
    }


def _read_map_and_verify(
    root: Path,
    chrom: str,
    summary_values: Mapping[str, Any],
) -> dict[str, Any]:
    map_path = parse_source_paths(root, chrom)["map"]
    _verify_file_under(root, map_path, f"{chrom} marker map")
    before = map_path.stat()
    first_cm, first_bp, last_cm, last_bp = _read_map_endpoints(map_path, chrom)
    after = map_path.stat()
    if (
        before.st_size != after.st_size
        or before.st_mtime_ns != after.st_mtime_ns
        or before.st_ino != after.st_ino
    ):
        raise Refusal(f"marker map changed during endpoint read: {map_path}")
    span_cm = last_cm - first_cm
    span_bp = last_bp - first_bp
    if span_cm <= 0.0 or span_bp <= 0:
        raise Refusal(f"non-positive actual marker-map span for {chrom}")
    if not _close(span_cm, summary_values["map_span_cm"], abs_tol=MAP_SPAN_TOL):
        raise Refusal(
            f"marker-map span and source summary disagree for {chrom}: "
            f"{span_cm} != {summary_values['map_span_cm']}"
        )
    if not _close(span_bp, summary_values["map_span_bp"], abs_tol=1.0):
        raise Refusal(f"marker-map bp span and source summary disagree for {chrom}")
    return {
        "path": str(map_path),
        "first_bp": first_bp,
        "last_bp": last_bp,
        "first_cm": first_cm,
        "last_cm": last_cm,
        "map_span_bp": span_bp,
        "map_span_cm": span_cm,
        "markers": summary_values["markers"],
    }


def prepare_sources(
    sg: str,
    root: Path,
    *,
    chrom_scope: Sequence[str] | None = None,
    allow_partial: bool = False,
) -> dict[str, Any]:
    """Read and verify all seven source chromosomes before any output exists.

    ``allow_partial``/``chrom_scope`` are reserved for the explicit read-only
    single-chromosome interface audit.  Every production command must call this
    function with its defaults and therefore still verifies all seven sources.
    """
    root = _verify_run_root(root)
    chroms = _source_chromosome_scope(
        sg, chrom_scope=chrom_scope, allow_partial=allow_partial
    )
    cohort_path = parse_source_paths(root, chroms[0])["ids"]
    _verify_file_under(root, cohort_path, "cohort ID file")
    cohort_before = cohort_path.stat()
    cohort = _read_ids(cohort_path)
    cohort_after = cohort_path.stat()
    if (
        cohort_before.st_size != cohort_after.st_size
        or cohort_before.st_mtime_ns != cohort_after.st_mtime_ns
        or cohort_before.st_ino != cohort_after.st_ino
    ):
        raise Refusal("cohort ID file changed during read")
    accumulator = PairAccumulator(cohort)
    source_summaries: list[dict[str, Any]] = []
    threshold_rows: list[dict[str, Any]] = []
    map_rows: list[dict[str, Any]] = []
    source_records: list[dict[str, Any]] = []

    for chrom in chroms:
        source_dir = root / "hapibd_v1" / chrom
        _verify_real_path(root, source_dir, "source result directory")
        manifest_path, manifest, manifest_bytes = _load_source_manifest(root, source_dir, chrom)
        phase_acceptance, phase_input_hashes, source_paths = _verify_current_phase_contract(
            root, chrom
        )
        provenance = _validate_source_provenance(
            manifest,
            chrom,
            phase_acceptance,
            phase_input_hashes,
            source_paths,
        )
        embedded_summary = _source_manifest_summary(manifest)
        summary_path = source_dir / "summary.json"
        summary_info = manifest["outputs"]["summary.json"]
        summary_bytes = _read_bytes_checked(summary_path, summary_info)
        summary = _parse_json_bytes(summary_bytes, summary_path)
        if not isinstance(summary, dict):
            raise Refusal(f"source summary is not an object: {summary_path}")
        if summary != embedded_summary:
            raise Refusal(f"source summary differs from its manifest copy: {summary_path}")
        summary_values = _validate_source_summary(summary, root, chrom, manifest_path)

        node_path = source_dir / "node_table.tsv"
        node_info = manifest["outputs"]["node_table.tsv"]
        node_bytes = _read_bytes_checked(node_path, node_info)
        node_values = _parse_node_table(node_bytes, node_path, chrom, cohort)

        threshold_path = source_dir / "threshold_summary.tsv"
        threshold_info = manifest["outputs"]["threshold_summary.tsv"]
        threshold_bytes = _read_bytes_checked(threshold_path, threshold_info)
        threshold_raw_rows = _parse_tsv_rows(
            threshold_bytes, threshold_path, SOURCE_THRESHOLD_FIELDS
        )
        verified_threshold_rows = _validate_threshold_rows(threshold_raw_rows, chrom)
        _compare_embedded_thresholds(
            summary_values["embedded_threshold_summary"],
            verified_threshold_rows,
            chrom,
        )
        threshold_rows.extend(verified_threshold_rows)

        map_values = _read_map_and_verify(root, chrom, summary_values)
        pair_path = source_dir / "pair_table.tsv"
        pair_info = manifest["outputs"]["pair_table.tsv"]
        pair_values = _stream_pair_table(pair_path, pair_info, accumulator, chrom)

        if pair_values["rows"] != summary_values["pair_rows"]:
            raise Refusal(f"pair row count mismatch for {chrom}")
        if pair_values["whole_edges"] != summary_values["whole_edges"]:
            raise Refusal(f"whole edge count mismatch for {chrom}")
        if pair_values["strict_edges"] != summary_values["strict_edges"]:
            raise Refusal(f"strict edge count mismatch for {chrom}")
        if not _close(
            pair_values["whole_total_cm"],
            summary_values["whole_total_cm"],
            abs_tol=COUNT_TOL,
            rel_tol=1e-11,
        ):
            raise Refusal(f"whole total cm mismatch for {chrom}")
        if not _close(
            pair_values["strict_total_cm"],
            summary_values["strict_total_cm"],
            abs_tol=COUNT_TOL,
            rel_tol=1e-11,
        ):
            raise Refusal(f"strict total cm mismatch for {chrom}")
        if summary_values["zero_edge_pairs_whole"] != EXPECTED_PAIRS - pair_values["whole_edges"]:
            raise Refusal(f"whole zero-pair count mismatch for {chrom}")
        if summary_values["zero_edge_pairs_strict"] != EXPECTED_PAIRS - pair_values["strict_edges"]:
            raise Refusal(f"strict zero-pair count mismatch for {chrom}")
        if len(threshold_raw_rows) != 10:
            raise Refusal(f"threshold table for {chrom} has the wrong length")
        if node_values["whole_isolated"] != summary_values["isolated_nodes_whole"]:
            raise Refusal(f"whole isolated-node count mismatch for {chrom}")
        if node_values["strict_isolated"] != summary_values["isolated_nodes_strict"]:
            raise Refusal(f"strict isolated-node count mismatch for {chrom}")
        whole_strength = _undirected_strength_evidence(
            f"{chrom} whole",
            node_sum=node_values["whole_total_cm"],
            pair_sum=pair_values["whole_total_cm"],
            node_degree_sum=node_values["whole_degree_sum"],
            edge_count=pair_values["whole_edges"],
            max_node_degree=node_values["whole_max_degree"],
        )
        strict_strength = _undirected_strength_evidence(
            f"{chrom} strict",
            node_sum=node_values["strict_total_cm"],
            pair_sum=pair_values["strict_total_cm"],
            node_degree_sum=node_values["strict_degree_sum"],
            edge_count=pair_values["strict_edges"],
            max_node_degree=node_values["strict_max_degree"],
        )

        source_summaries.append(
            {
                "chrom": chrom,
                "chrom_source_dir": str(source_dir),
                "manifest_path": str(manifest_path),
                "manifest_schema": manifest["schema"],
                "manifest_sha256": _sha256_bytes(manifest_bytes),
                "phase_acceptance": phase_acceptance,
                "input_hashes": phase_input_hashes,
                "manifest_provenance": provenance,
                "summary_path": str(summary_path),
                "summary_sha256": summary_info["sha256"],
                "pair_table_sha256": pair_values["sha256"],
                "map": map_values,
                "source_counts": {
                    "pair_table_rows": summary_values["pair_rows"],
                    "whole_edges": summary_values["whole_edges"],
                    "strict_edges": summary_values["strict_edges"],
                    "zero_edge_pairs_whole": summary_values["zero_edge_pairs_whole"],
                    "zero_edge_pairs_strict": summary_values["zero_edge_pairs_strict"],
                    "isolated_nodes_whole": summary_values["isolated_nodes_whole"],
                    "isolated_nodes_strict": summary_values["isolated_nodes_strict"],
                    "nodes_total": summary_values["nodes_total"],
                },
                "source_total_cm": {
                    "whole": summary_values["whole_total_cm"],
                    "strict": summary_values["strict_total_cm"],
                },
                "pair_table_total_cm": {
                    "whole": pair_values["whole_total_cm"],
                    "strict": pair_values["strict_total_cm"],
                },
                "undirected_strength": {
                    "whole": whole_strength,
                    "strict": strict_strength,
                },
            }
        )
        map_rows.append(
            {
                "chrom": chrom,
                "map_path": map_values["path"],
                "markers": map_values["markers"],
                "map_span_bp": map_values["map_span_bp"],
                "map_span_cm": map_values["map_span_cm"],
                "source": "first and last records of verified marker map",
            }
        )
        source_records.append(
            {
                "chrom": chrom,
                "pair_rows": pair_values["rows"],
                "whole_edges": pair_values["whole_edges"],
                "strict_edges": pair_values["strict_edges"],
                "whole_total_cm": pair_values["whole_total_cm"],
                "strict_total_cm": pair_values["strict_total_cm"],
                "pair_sha256": pair_values["sha256"],
            }
        )

    if len(source_summaries) != len(chroms):
        raise Refusal(
            f"SG {sg} does not have the requested {len(chroms)} verified source "
            f"chromosomes: {chroms}"
        )
    if not allow_partial and chroms != chromosomes_for_sg(sg):
        raise Refusal(f"SG {sg} production scope must contain all seven chromosomes")
    denominator_cm = math.fsum(row["map_span_cm"] for row in map_rows)
    if denominator_cm <= 0.0:
        raise Refusal("non-positive SG denominator")
    raw_edges, strict_edges = accumulator.positive_counts()
    raw_total, strict_total = accumulator.total_cm()
    raw_nodes, strict_nodes = accumulator.node_totals()
    raw_degrees, strict_degrees = accumulator.node_degrees()
    aggregate_strength = {
        "whole": _undirected_strength_evidence(
            f"SG {sg} aggregated whole",
            node_sum=math.fsum(raw_nodes),
            pair_sum=raw_total,
            node_degree_sum=sum(raw_degrees),
            edge_count=raw_edges,
            max_node_degree=max(raw_degrees, default=0),
        ),
        "strict": _undirected_strength_evidence(
            f"SG {sg} aggregated strict",
            node_sum=math.fsum(strict_nodes),
            pair_sum=strict_total,
            node_degree_sum=sum(strict_degrees),
            edge_count=strict_edges,
            max_node_degree=max(strict_degrees, default=0),
        ),
    }
    return {
        "sg": sg,
        "root": root,
        "chroms": chroms,
        "partial_source_scope": allow_partial,
        "cohort": cohort,
        "cohort_path": str(cohort_path),
        "cohort_sha256": _sha256_bytes(cohort_path.read_bytes()),
        "accumulator": accumulator,
        "source_summaries": source_summaries,
        "threshold_rows": threshold_rows,
        "map_rows": map_rows,
        "source_records": source_records,
        "denominator_cm": denominator_cm,
        "raw_edges": raw_edges,
        "strict_edges": strict_edges,
        "raw_total_cm": raw_total,
        "strict_total_cm": strict_total,
        "raw_nodes": raw_nodes,
        "strict_nodes": strict_nodes,
        "raw_degrees": raw_degrees,
        "strict_degrees": strict_degrees,
        "aggregate_strength": aggregate_strength,
    }


def _read_hapibd_aux_json(
    root: Path,
    source_dir: Path,
    manifest: Mapping[str, Any],
    chrom: str,
    name: str,
) -> tuple[dict[str, Any], Path, bytes]:
    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal(f"hap-IBD manifest lacks outputs for {chrom}")
    info = outputs.get(name)
    if not isinstance(info, dict):
        raise Refusal(f"hap-IBD manifest lacks {name} for {chrom}")
    path = source_dir / name
    if Path(str(info.get("path"))) != path:
        raise Refusal(f"hap-IBD output path mismatch for {chrom}: {name}")
    _verify_file_under(root, path, f"{chrom} hap-IBD {name}")
    data = _read_bytes_checked(path, info)
    obj = _parse_json_bytes_unique(data, path)
    if not isinstance(obj, dict):
        raise Refusal(f"hap-IBD {name} is not a JSON object for {chrom}")
    return obj, path, data


def _validate_pre_call_hashes(
    label: str,
    obj: Mapping[str, Any],
    manifest: Mapping[str, Any],
    acceptance: Mapping[str, Any],
    input_hashes: Mapping[str, str],
) -> dict[str, str]:
    pre_call = obj.get("pre_call_hashes")
    if not isinstance(pre_call, dict):
        raise Refusal(f"{label} lacks pre_call_hashes")
    required = {
        "accepted_sentinel": acceptance.get("sha256"),
        "vcf": input_hashes.get("vcf"),
        "map": input_hashes.get("map"),
        "ids": input_hashes.get("ids"),
        "gaps": input_hashes.get("gaps"),
        "marker_manifest": acceptance.get("actual_sha256", {}).get("marker_manifest"),
    }
    for role, expected in required.items():
        if not isinstance(expected, str) or pre_call.get(role) != expected:
            raise Refusal(f"{label} pre_call_hashes mismatch for {role}")
    if "jar" in pre_call:
        jar = manifest.get("jar")
        jar_sha = jar.get("sha256") if isinstance(jar, dict) else None
        if not isinstance(jar_sha, str) or pre_call["jar"] != jar_sha:
            raise Refusal(f"{label} pre_call_hashes mismatch for jar")
    return {str(key): str(value) for key, value in pre_call.items()}


def _validate_time_space_records(
    root: Path,
    source_dir: Path,
    chrom: str,
    manifest: Mapping[str, Any],
    caller: Mapping[str, Any],
    prepared: Mapping[str, Any],
) -> dict[str, Any]:
    if caller.get("status") != "ok":
        raise Refusal(f"caller_record status is not ok for {chrom}")
    if caller.get("chrom") != chrom:
        raise Refusal(f"caller_record chromosome mismatch for {chrom}")
    if caller.get("exit_code") != 0 or caller.get("timed_out") is not False:
        raise Refusal(f"caller did not finish normally for {chrom}")
    if prepared.get("schema") != "lr1964_hapibd_prepared_v1":
        raise Refusal(f"prepared manifest schema mismatch for {chrom}")
    if prepared.get("status") != "prepared" or prepared.get("chrom") != chrom:
        raise Refusal(f"prepared manifest status/chrom mismatch for {chrom}")
    if prepared.get("run_root") != str(root) or prepared.get("result_root") != str(source_dir):
        raise Refusal(f"prepared manifest roots mismatch for {chrom}")
    elapsed = _as_float(caller.get("elapsed_seconds"), f"{chrom} caller elapsed_seconds")
    timeout = _as_float(caller.get("timeout_seconds"), f"{chrom} caller timeout_seconds")
    if elapsed < 0.0 or timeout <= 0.0 or elapsed > timeout:
        raise Refusal(f"caller elapsed/timeout measurements are inconsistent for {chrom}")
    duration = _as_float(manifest.get("duration_seconds"), f"{chrom} duration_seconds")
    if not _close(duration, elapsed, abs_tol=1e-9):
        raise Refusal(f"manifest duration differs from caller elapsed for {chrom}")
    created = manifest.get("created_utc")
    finished = manifest.get("finished_utc")
    if (
        not isinstance(created, str)
        or not created
        or not isinstance(finished, str)
        or not finished
        or finished < created
        or prepared.get("created_utc") != created
    ):
        raise Refusal(f"manifest created/finished timestamps are inconsistent for {chrom}")
    disk = prepared.get("disk")
    resources = prepared.get("resources")
    if not isinstance(disk, dict) or not isinstance(resources, dict):
        raise Refusal(f"prepared manifest lacks disk/resources measurements for {chrom}")
    free_before = _as_int(disk.get("free_bytes_before"), f"{chrom} disk free_bytes_before")
    preflight_floor = _as_int(
        disk.get("preflight_floor_bytes"), f"{chrom} disk preflight_floor_bytes"
    )
    runtime_floor = _as_int(
        disk.get("runtime_floor_bytes"), f"{chrom} disk runtime_floor_bytes"
    )
    if (
        preflight_floor <= 0
        or runtime_floor <= 0
        or free_before < preflight_floor
        or free_before < runtime_floor
    ):
        raise Refusal(f"prepared disk measurements are inconsistent for {chrom}")
    if (
        _as_int(resources.get("disk_preflight_floor_bytes"), f"{chrom} resource preflight floor")
        != preflight_floor
        or _as_int(
            resources.get("disk_runtime_floor_bytes"), f"{chrom} resource runtime floor"
        )
        != runtime_floor
    ):
        raise Refusal(f"prepared resource/disk floors disagree for {chrom}")
    if _as_int(
        resources.get("call_timeout_seconds"), f"{chrom} resource call_timeout_seconds"
    ) != int(timeout):
        raise Refusal(f"prepared/caller timeout measurements differ for {chrom}")
    aggregation = manifest.get("aggregation")
    if not isinstance(aggregation, dict):
        raise Refusal(f"manifest lacks aggregation measurements for {chrom}")
    run_bytes = _as_int(
        aggregation.get("temporary_run_bytes"), f"{chrom} temporary_run_bytes"
    )
    temporary_runs = _as_int(aggregation.get("temporary_runs"), f"{chrom} temporary_runs")
    if run_bytes < 0 or temporary_runs < 0:
        raise Refusal(f"negative aggregation space measurement for {chrom}")
    if aggregation.get("no_cleanup") is not True or prepared.get("no_cleanup") is not True:
        raise Refusal(f"no-cleanup contract missing from source measurements for {chrom}")
    return {
        "caller_elapsed_seconds": elapsed,
        "caller_timeout_seconds": timeout,
        "manifest_duration_seconds": duration,
        "created_utc": created,
        "finished_utc": finished,
        "disk_free_bytes_before": free_before,
        "disk_preflight_floor_bytes": preflight_floor,
        "disk_runtime_floor_bytes": runtime_floor,
        "temporary_runs": temporary_runs,
        "temporary_run_bytes": run_bytes,
        "no_cleanup": True,
        "timeout_measured_against_clock": elapsed <= timeout,
    }


def _validate_hapibd_auxiliary_interfaces(
    root: Path,
    source_dir: Path,
    chrom: str,
    manifest: Mapping[str, Any],
    acceptance: Mapping[str, Any],
    input_hashes: Mapping[str, str],
    source_paths: Mapping[str, Path],
) -> dict[str, Any]:
    """Verify the complete source interface without changing any source file."""

    caller, caller_path, caller_data = _read_hapibd_aux_json(
        root, source_dir, manifest, chrom, "caller_record.json"
    )
    prepared, prepared_path, prepared_data = _read_hapibd_aux_json(
        root, source_dir, manifest, chrom, "prepared_manifest.json"
    )
    if caller != manifest.get("caller"):
        raise Refusal(f"caller_record differs from the manifest caller copy for {chrom}")
    caller_provenance = _validate_source_provenance(
        caller, chrom, acceptance, input_hashes, source_paths
    )
    prepared_provenance = _validate_source_provenance(
        prepared, chrom, acceptance, input_hashes, source_paths
    )
    manifest_pre_call = _validate_pre_call_hashes(
        f"{chrom} manifest", manifest, manifest, acceptance, input_hashes
    )
    caller_pre_call = _validate_pre_call_hashes(
        f"{chrom} caller_record", caller, manifest, acceptance, input_hashes
    )
    prepared_pre_call = _validate_pre_call_hashes(
        f"{chrom} prepared_manifest", prepared, manifest, acceptance, input_hashes
    )
    if caller_pre_call != manifest_pre_call or prepared_pre_call != manifest_pre_call:
        raise Refusal(f"pre_call_hashes copies disagree for {chrom}")
    time_space = _validate_time_space_records(
        root, source_dir, chrom, manifest, caller, prepared
    )
    return {
        "caller_record": {
            "path": str(caller_path),
            "bytes": len(caller_data),
            "sha256": _sha256_bytes(caller_data),
            "verified": True,
            "provenance": caller_provenance,
        },
        "prepared_manifest": {
            "path": str(prepared_path),
            "bytes": len(prepared_data),
            "sha256": _sha256_bytes(prepared_data),
            "verified": True,
            "provenance": prepared_provenance,
        },
        "pre_call_hashes": manifest_pre_call,
        "time_space_measurements": time_space,
    }


def _audit_source_output_evidence(manifest: Mapping[str, Any]) -> dict[str, Any]:
    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal("source manifest lacks outputs")
    evidence: dict[str, Any] = {}
    total_bytes = 0
    for name, info in outputs.items():
        if not isinstance(info, dict):
            raise Refusal(f"malformed source output evidence: {name}")
        size = _as_int(info.get("bytes"), f"source output bytes {name}")
        digest = info.get("sha256")
        if not isinstance(digest, str) or not _is_sha256(digest):
            raise Refusal(f"malformed source output sha256: {name}")
        evidence[str(name)] = {
            "path": str(info.get("path")),
            "bytes": size,
            "sha256": digest,
            "sha256_verified": True,
        }
        total_bytes += size
    return {"files": evidence, "count": len(evidence), "verified_bytes": total_bytes}


def command_verify_source(
    sg: str, chrom: str, root: Path, attempt: int | None = None
) -> None:
    """Read-only one-chromosome consumer audit; never creates network output."""

    started_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    started_mono = time.monotonic()
    started_cpu = time.process_time()
    root = _verify_run_root(root)
    if chrom not in chromosomes_for_sg(sg):
        raise Refusal(f"chromosome {chrom} does not belong to SG {sg}")
    network_root = _network_base(root, attempt)
    network_exists_before = os.path.lexists(network_root)
    disk_free_before = shutil.disk_usage(root).free
    prepared = prepare_sources(
        sg, root, chrom_scope=(chrom,), allow_partial=True
    )
    source = prepared["source_summaries"][0]
    source_record = prepared["source_records"][0]
    source_dir = Path(source["chrom_source_dir"])
    manifest_path = Path(source["manifest_path"])
    _verify_file_under(root, manifest_path, f"{chrom} hap-IBD manifest")
    manifest_bytes = manifest_path.read_bytes()
    if _sha256_bytes(manifest_bytes) != source["manifest_sha256"]:
        raise Refusal(f"hap-IBD manifest changed after verification: {manifest_path}")
    manifest = _parse_json_bytes_unique(manifest_bytes, manifest_path)
    if not isinstance(manifest, dict):
        raise Refusal(f"hap-IBD manifest is not an object: {manifest_path}")
    source_paths = parse_source_paths(root, chrom)
    aux = _validate_hapibd_auxiliary_interfaces(
        root,
        source_dir,
        chrom,
        manifest,
        source["phase_acceptance"],
        source["input_hashes"],
        source_paths,
    )
    manifest_map = manifest.get("map")
    if not isinstance(manifest_map, dict):
        raise Refusal(f"hap-IBD manifest lacks map measurements for {chrom}")
    if (
        _as_int(manifest_map.get("markers"), f"{chrom} manifest markers")
        != source["map"]["markers"]
        or not _close(
            _as_float(manifest_map.get("span_cm"), f"{chrom} manifest span_cm"),
            source["map"]["map_span_cm"],
            abs_tol=MAP_SPAN_TOL,
        )
        or _as_int(manifest_map.get("span_bp"), f"{chrom} manifest span_bp")
        != source["map"]["map_span_bp"]
    ):
        raise Refusal(f"manifest map measurements disagree with the marker map for {chrom}")
    outputs = _audit_source_output_evidence(manifest)
    if outputs["files"]["pair_table.tsv"]["sha256"] != source_record["pair_sha256"]:
        raise Refusal(f"pair table output evidence disagrees for {chrom}")
    gaps_path = source_paths["gaps"]
    phase_input_bytes = sum(
        int(size) for size in source["phase_acceptance"]["actual_bytes"].values()
    ) + gaps_path.stat().st_size
    disk_free_after = shutil.disk_usage(root).free
    network_exists_after = os.path.lexists(network_root)
    finished_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    elapsed = time.monotonic() - started_mono
    cpu_elapsed = time.process_time() - started_cpu
    pair_rows = source["source_counts"]["pair_table_rows"]
    report = {
        "status": "audit_complete",
        "scope": "single_chromosome_read_only_consumer_audit",
        "read_only": True,
        "network_outputs_written": False,
        "network_output_root": {
            "path": str(network_root),
            "exists_before": network_exists_before,
            "exists_after": network_exists_after,
            "unchanged": network_exists_before == network_exists_after,
        },
        "production_scope": {
            "production_network_eligible": False,
            "required_chromosomes_per_sg": len(chromosomes_for_sg(sg)),
            "verified_chromosomes": len(prepared["chroms"]),
            "explicit_partial_source_scope": prepared["partial_source_scope"],
            "note": "one chromosome cannot satisfy the seven-chromosome SG production contract",
        },
        "sg": sg,
        "chrom": chrom,
        "run_root": str(root),
        "source_manifest": {
            "path": str(manifest_path),
            "schema": manifest.get("schema"),
            "sha256": source["manifest_sha256"],
            "bytes": len(manifest_bytes),
            "verified": True,
        },
        "phase_acceptance": source["phase_acceptance"],
        "input_hashes": source["input_hashes"],
        "manifest_provenance": source["manifest_provenance"],
        "source_outputs": outputs,
        "pair_table": {
            "path": str(source_dir / "pair_table.tsv"),
            "sha256": source_record["pair_sha256"],
            "rows_streamed": source_record["pair_rows"],
            "whole_edges": source_record["whole_edges"],
            "strict_edges": source_record["strict_edges"],
            "whole_total_cm": source["pair_table_total_cm"]["whole"],
            "strict_total_cm": source["pair_table_total_cm"]["strict"],
            "source_summary_whole_total_cm": source["source_total_cm"]["whole"],
            "source_summary_strict_total_cm": source["source_total_cm"]["strict"],
            "full_table_streamed": True,
        },
        "node_strength": source["undirected_strength"],
        "isolated_nodes": {
            "whole": source["source_counts"]["isolated_nodes_whole"],
            "strict": source["source_counts"]["isolated_nodes_strict"],
        },
        "threshold_rows_verified": len(prepared["threshold_rows"]),
        "map": {
            **source["map"],
            "physical_span_bp": source["map"]["map_span_bp"],
            "genetic_span_cm": source["map"]["map_span_cm"],
            "first_to_last_endpoints_verified": True,
        },
        "auxiliary_source_interfaces": aux,
        "network_aggregate_scope_strength": prepared["aggregate_strength"],
        "time_space": {
            "started_utc": started_utc,
            "finished_utc": finished_utc,
            "audit_wall_seconds": elapsed,
            "audit_cpu_seconds": cpu_elapsed,
            "disk_free_bytes_before": disk_free_before,
            "disk_free_bytes_after": disk_free_after,
            "disk_free_delta_bytes": disk_free_after - disk_free_before,
            "phase_input_bytes_verified": phase_input_bytes,
            "source_output_bytes_verified": outputs["verified_bytes"],
            "pair_table_bytes_streamed": outputs["files"]["pair_table.tsv"]["bytes"],
            "pair_rows": pair_rows,
            "process_max_rss_bytes": _process_max_rss_bytes(),
        },
    }
    print(json.dumps(report, indent=2, sort_keys=True))


def _process_max_rss_bytes() -> int | None:
    try:
        import resource
    except ImportError:  # pragma: no cover - Linux has resource
        return None
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) * 1024


def _network_base_name(attempt: int | None) -> str:
    if attempt is None:
        return "network_v2"
    if isinstance(attempt, bool) or not isinstance(attempt, int) or attempt <= 0:
        raise Refusal(f"attempt number must be a positive integer: {attempt!r}")
    return f"network_v2_attempt_{attempt:02d}"


def _network_base(root: Path, attempt: int | None = None) -> Path:
    return root / _network_base_name(attempt)


def _network_result_dir(root: Path, sg: str, attempt: int | None = None) -> Path:
    return _network_base(root, attempt) / sg


def _ensure_network_parent(root: Path, attempt: int | None = None) -> Path:
    base = _network_base(root, attempt)
    if os.path.lexists(base):
        _verify_real_path(root, base, f"{base.name} directory")
    else:
        try:
            os.mkdir(base, 0o700)
        except FileExistsError:
            pass
        _verify_real_path(root, base, f"{base.name} directory")
    return base


def _refuse_terminal_reentry(root: Path, result_dir: Path) -> None:
    _verify_real_path(root, result_dir, "network SG directory")
    for name, kind in (
        (FAILURE_FILENAME, "network failure status"),
        ("manifest.json", "final network manifest"),
        (LEIDEN_CLAIM_FILENAME, "Leiden exclusive claim"),
    ):
        path = result_dir / name
        if os.path.lexists(path):
            _verify_file_under(root, path, kind)
            raise FileExistsError(
                f"refusing to reenter terminal network attempt ({name}): {path}"
            )


def _check_summary_target_absent(
    root: Path, sg: str, attempt: int | None = None
) -> Path:
    base = _network_base(root, attempt)
    if os.path.lexists(base):
        _verify_real_path(root, base, f"{base.name} directory")
    result_dir = base / sg
    if os.path.lexists(result_dir):
        _refuse_terminal_reentry(root, result_dir)
        raise FileExistsError(f"refusing to reuse SG network directory: {result_dir}")
    return result_dir


def _claim_leiden_stage(result_dir: Path, stage: str, sg: str) -> Path:
    for name, kind in (
        (FAILURE_FILENAME, "network failure status"),
        ("manifest.json", "final network manifest"),
    ):
        path = result_dir / name
        if os.path.lexists(path):
            raise FileExistsError(
                f"refusing to claim terminal network attempt ({name}): {path}"
            )
    target = result_dir / LEIDEN_CLAIM_FILENAME
    if os.path.lexists(target):
        raise FileExistsError(f"Leiden stage is already claimed: {target}")
    _write_json_exclusive(
        target,
        {
            "schema": LEIDEN_CLAIM_SCHEMA,
            "status": "claimed",
            "stage": stage,
            "sg": sg,
            "result_root": str(result_dir),
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "pid": os.getpid(),
            "no_cleanup": True,
        },
    )
    return target


def _single_core_cpu() -> int:
    try:
        available = sorted(int(cpu) for cpu in os.sched_getaffinity(0))
    except (AttributeError, OSError):
        available = list(range(os.cpu_count() or 1))
    if not available:
        raise Refusal("no CPU is available in this process affinity mask")
    nonzero = [cpu for cpu in available if cpu != 0]
    return (nonzero or available)[0]


def _single_core_prefix() -> list[str]:
    return [str(TASKSET), "-c", str(_single_core_cpu())]


def _check_free_space(path: Path, required_bytes: int, label: str) -> dict[str, Any]:
    usage = shutil.disk_usage(path)
    if usage.free < required_bytes:
        raise Refusal(
            f"insufficient free space for {label}: {usage.free} bytes < "
            f"required {required_bytes} bytes"
        )
    return {
        "path": str(path),
        "free_bytes": int(usage.free),
        "required_bytes": int(required_bytes),
        "passes": True,
    }


def _failure_status_payload(
    stage: str,
    sg: str,
    result_dir: Path,
    error: BaseException,
) -> dict[str, Any]:
    return {
        "schema": "lr1964_ibd_network_failure_v1",
        "status": "failed",
        "stage": stage,
        "sg": sg,
        "result_root": str(result_dir),
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "error_type": type(error).__name__,
        "error": _short_text(f"{type(error).__name__}: {error}"),
        "partial_files_retained": True,
        "no_cleanup": True,
    }


def _write_failure_status(
    result_dir: Path,
    stage: str,
    sg: str,
    error: BaseException,
) -> Path | None:
    if not os.path.lexists(result_dir):
        return None
    target = result_dir / FAILURE_FILENAME
    if os.path.lexists(target):
        return target
    try:
        _write_json_exclusive(
            target,
            _failure_status_payload(stage, sg, result_dir, error),
        )
    except Exception:
        return None
    return target


def _summary_output_names() -> tuple[str, ...]:
    return (
        "pair_table.tsv.gz",
        "node_table.tsv",
        "segment_length_summary.tsv",
        "segment_length_summary_totals.tsv",
        "map_spans.tsv",
        *graph_edge_names(),
        "leiden_config.tsv",
        "summary.json",
    )


def _write_summary_files(prepared: Mapping[str, Any], result_dir: Path) -> dict[str, Any]:
    sg = prepared["sg"]
    accumulator: PairAccumulator = prepared["accumulator"]
    denominator = prepared["denominator_cm"]
    raw_degrees = prepared["raw_degrees"]
    strict_degrees = prepared["strict_degrees"]
    raw_nodes = prepared["raw_nodes"]
    strict_nodes = prepared["strict_nodes"]

    with ExitStack() as stack:
        edge_handles: dict[tuple[str, str], io.TextIOWrapper] = {}
        for mode in ("raw", "strict"):
            for threshold, threshold_label in zip(THRESHOLDS, THRESHOLD_LABELS):
                edge_path = result_dir / _edge_filename(mode, threshold_label)
                handle = stack.enter_context(_open_gzip_exclusive(edge_path))
                handle.write("\t".join(EDGE_FIELDS) + "\n")
                edge_handles[(mode, threshold_label)] = handle

        pair_path = result_dir / "pair_table.tsv.gz"
        pair_handle = stack.enter_context(_open_gzip_exclusive(pair_path))
        pair_handle.write("\t".join(NETWORK_PAIR_FIELDS) + "\n")
        for index, sample1, sample2, raw_cm, strict_cm in accumulator.iter_pairs():
            raw_fraction = raw_cm / denominator if raw_cm > 0.0 else 0.0
            strict_fraction = strict_cm / denominator if strict_cm > 0.0 else 0.0
            pair_handle.write(
                "\t".join(
                    (
                        str(index),
                        sample1,
                        sample2,
                        _tsv_value(raw_cm),
                        _tsv_value(strict_cm),
                        _tsv_value(raw_fraction),
                        _tsv_value(strict_fraction),
                    )
                )
                + "\n"
            )
            for mode, weight, fraction in (
                ("raw", raw_cm, raw_fraction),
                ("strict", strict_cm, strict_fraction),
            ):
                for threshold, threshold_label in zip(THRESHOLDS, THRESHOLD_LABELS):
                    if fraction >= threshold:
                        edge_handles[(mode, threshold_label)].write(
                            "\t".join(
                                (
                                    sample1,
                                    sample2,
                                    _tsv_value(weight),
                                    _tsv_value(fraction),
                                )
                            )
                            + "\n"
                        )

    node_rows = []
    raw_positive_isolated = 0
    strict_positive_isolated = 0
    for i, sample in enumerate(accumulator.ids):
        raw_isolated = 1 if raw_degrees[i] <= 0 else 0
        strict_isolated = 1 if strict_degrees[i] <= 0 else 0
        raw_positive_isolated += raw_isolated
        strict_positive_isolated += strict_isolated
        node_rows.append(
            {
                "sample": sample,
                "raw_total_cm": raw_nodes[i],
                "strict_total_cm": strict_nodes[i],
                "raw_positive_degree": raw_degrees[i],
                "strict_positive_degree": strict_degrees[i],
                "raw_positive_isolated": raw_isolated,
                "strict_positive_isolated": strict_isolated,
            }
        )
    _write_tsv_exclusive(result_dir / "node_table.tsv", NETWORK_NODE_FIELDS, node_rows)

    segment_rows = [
        {**row, "sg": sg, "scope": "chromosome_global"}
        for row in prepared["threshold_rows"]
    ]
    _write_tsv_exclusive(
        result_dir / "segment_length_summary.tsv",
        SEGMENT_CHROM_FIELDS,
        segment_rows,
    )
    totals: dict[tuple[str, float], dict[str, float | int]] = {}
    for row in prepared["threshold_rows"]:
        key = (row["scheme"], row["min_length_cm"])
        item = totals.setdefault(
            key,
            {
                "edges": 0,
                "total_cm": 0.0,
                "zero_edge_pairs": 0,
                "isolated_nodes": 0,
                "nodes_with_edge": 0,
            },
        )
        item["edges"] += row["edges"]
        item["total_cm"] += row["total_cm"]
        item["zero_edge_pairs"] += row["zero_edge_pairs"]
        item["isolated_nodes"] += row["isolated_nodes"]
        item["nodes_with_edge"] += row["nodes_with_edge"]
    total_rows = []
    for (scheme, minimum), item in sorted(totals.items()):
        total_rows.append(
            {
                "sg": sg,
                "scheme": scheme,
                "min_length_cm": minimum,
                "chromosomes": len(prepared["chroms"]),
                "sum_chromosome_edges_NOT_DEDUPLICATED": item["edges"],
                "sum_chromosome_total_cm": item["total_cm"],
                "sum_chromosome_zero_edge_pairs_NOT_PAIRS": item["zero_edge_pairs"],
                "sum_chromosome_isolated_nodes_NOT_UNIQUE": item["isolated_nodes"],
                "sum_chromosome_nodes_with_edge_NOT_UNIQUE": item["nodes_with_edge"],
                "note": "sum of supplied per-chromosome global statistics; not a deduplicated SG edge count and not per-pair cutoffs",
            }
        )
    _write_tsv_exclusive(
        result_dir / "segment_length_summary_totals.tsv",
        SEGMENT_TOTAL_FIELDS,
        total_rows,
    )
    _write_tsv_exclusive(
        result_dir / "map_spans.tsv",
        ("chrom", "map_path", "markers", "map_span_bp", "map_span_cm", "source"),
        prepared["map_rows"],
    )

    config_rows = build_leiden_config(result_dir)
    _write_tsv_exclusive(result_dir / "leiden_config.tsv", CONFIG_FIELDS, config_rows)
    return {
        "raw_positive_isolated": raw_positive_isolated,
        "strict_positive_isolated": strict_positive_isolated,
        "config_rows": config_rows,
    }


def _write_summary_json_and_manifest(
    prepared: Mapping[str, Any],
    result_dir: Path,
    summary_extra: Mapping[str, Any],
    created_utc: str,
) -> tuple[dict[str, Any], dict[str, Any]]:
    sg = prepared["sg"]
    accumulator: PairAccumulator = prepared["accumulator"]
    summary = {
        "schema": "lr1964_ibd_network_summary_v1",
        "status": "complete",
        "network_role": (
            "hap-IBD sharing network only; A, B and D are independent subgenomes; "
            "this network does not replace CP"
        ),
        "disk_preflight": prepared.get("disk_preflight"),
        "sg": sg,
        "run_root": str(prepared["root"]),
        "result_root": str(result_dir),
        "chromosomes": list(prepared["chroms"]),
        "cohort_samples": len(prepared["cohort"]),
        "possible_unordered_pairs": EXPECTED_PAIRS,
        "cohort_path": prepared["cohort_path"],
        "cohort_sha256": prepared["cohort_sha256"],
        "sources": prepared["source_summaries"],
        "denominator_cm": {
            "map_span_cm_sum": prepared["denominator_cm"],
            "chromosomes": 7,
            "definition": (
                "sum of actual marker-map cM spans of the seven verified chromosomes; "
                "sharing fraction = summed cM across chromosome unions divided by this sum"
            ),
            "cross_chromosome_interval_merging": False,
        },
        "counts": {
            "pair_table_rows": EXPECTED_PAIRS,
            "raw_positive_pairs": prepared["raw_edges"],
            "strict_positive_pairs": prepared["strict_edges"],
            "raw_zero_pairs": EXPECTED_PAIRS - prepared["raw_edges"],
            "strict_zero_pairs": EXPECTED_PAIRS - prepared["strict_edges"],
            "raw_positive_isolated_nodes": summary_extra["raw_positive_isolated"],
            "strict_positive_isolated_nodes": summary_extra["strict_positive_isolated"],
            "source_pair_rows_sum": sum(row["pair_rows"] for row in prepared["source_records"]),
            "nodes_total": len(accumulator.ids),
        },
        "total_cm": {
            "raw": prepared["raw_total_cm"],
            "strict": prepared["strict_total_cm"],
            "definition": (
                "sum over SG unordered pairs of per-pair cM summed across seven "
                "chromosome-scale base unions; no merging of intervals across chromosomes"
            ),
        },
        "thresholds_cm": list(EXPECTED_LENGTHS),
        "segment_length_policy": {
            "allowed_lengths_cm": list(EXPECTED_LENGTHS),
            "scope": "per-chromosome supplied global threshold_summary only",
            "pairwise_threshold_cm": False,
            "fabricated_per_edge_length": False,
            "per_chromosome_file": "segment_length_summary.tsv",
            "non_deduplicated_totals_file": "segment_length_summary_totals.tsv",
        },
        "strict_rule": (
            "Use the same caller's per-chromosome strict_total_cm (single combined caller "
            "output). A whole raw segment overlapping a declared >2 Mb/>2 cM gap or "
            "computed marker hole is removed; remaining intervals are unioned per pair "
            "and per cutoff. No separate strict-marked caller run is used."
        ),
        "graph": {
            "primary": {
                "mode": ["raw", "strict"],
                "sharing_fraction_threshold": PRIMARY_THRESHOLD,
                "resolution": PRIMARY_RESOLUTION,
                "seeds": list(PRIMARY_SEEDS),
                "representative_rule": (
                    "for each mode choose an actually computed primary partition whose mean "
                    "ARI to the other primary seeds (common non-isolated samples, self excluded) "
                    "is maximal; ties reported and broken by ascending seed"
                ),
                "near_equivalent_ari_threshold": NEAR_EQUIVALENT_ARI,
            },
            "sensitivity": {
                "sharing_fraction_thresholds": list(THRESHOLDS),
                "resolutions": list(RESOLUTIONS),
                "base_seeds": list(BASE_SEEDS),
                "full_factorial": True,
                "seeds_4103_4110_only_for_primary_setting": True,
            },
            "isolates": "retained as vertices with community NA",
            "weight": "cM; eligibility threshold uses raw/strict sharing fraction",
            "community_algorithm": "igraph cluster_leiden modularity, n_iterations=2",
            "loco": "deferred to a separate module",
            "k10_geography": "not used for graph or clustering; post-hoc annotation deferred",
        },
        "verification": {
            "seven_source_chromosomes_required": True,
            "source_manifest_and_output_hashes_checked": True,
            "hapibd_manifest_accepted_sentinel_checked": True,
            "hapibd_manifest_input_hashes_checked": True,
            "current_phase_accepted_and_hashes_checked": True,
            "current_marker_manifest_hash_checked": True,
            "actual_marker_map_endpoint_spans_checked": True,
            "complete_pair_zero_fill": True,
            "no_metadata_labels_read": True,
        },
        "outputs": {
            "pair_table": "pair_table.tsv.gz",
            "node_table": "node_table.tsv",
            "segment_lengths": "segment_length_summary.tsv",
            "segment_length_sums": "segment_length_summary_totals.tsv",
            "map_spans": "map_spans.tsv",
            "leiden_config": "leiden_config.tsv",
        },
        "created_utc": created_utc,
    }
    _write_json_exclusive(result_dir / "summary.json", summary)
    summary_info = _file_info(result_dir / "summary.json")
    output_info = {
        name: _file_info(result_dir / name)
        for name in _summary_output_names()
    }
    summary_manifest = {
        "schema": "lr1964_ibd_network_summary_manifest_v1",
        "status": "complete",
        "sg": sg,
        "run_root": str(prepared["root"]),
        "result_root": str(result_dir),
        "created_utc": created_utc,
        "sources": prepared["source_summaries"],
        "denominator_cm": summary["denominator_cm"],
        "counts": summary["counts"],
        "total_cm": summary["total_cm"],
        "outputs": output_info,
        "summary_json": summary_info,
    }
    _write_json_exclusive(result_dir / "summary_manifest.json", summary_manifest)
    return summary, summary_manifest


def _write_summary_stage(
    prepared: Mapping[str, Any],
    root: Path,
    attempt: int | None = None,
    claim_stage: str | None = None,
) -> tuple[Path, dict[str, Any], dict[str, Any]]:
    sg = prepared["sg"]
    result_dir = _check_summary_target_absent(root, sg, attempt)
    _ensure_network_parent(root, attempt)
    os.mkdir(result_dir, 0o700)
    try:
        _verify_real_path(root, result_dir, "network SG directory")
        target_names = _summary_output_names() + ("summary_manifest.json",)
        for name in target_names:
            if os.path.lexists(result_dir / name):
                raise FileExistsError(f"refusing to reuse summary output: {result_dir / name}")
        if claim_stage is not None:
            _claim_leiden_stage(result_dir, claim_stage, sg)
        created_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        extra = _write_summary_files(prepared, result_dir)
        summary, summary_manifest = _write_summary_json_and_manifest(
            prepared, result_dir, extra, created_utc
        )
        return result_dir, summary, summary_manifest
    except Exception as exc:
        _write_failure_status(result_dir, "summary", sg, exc)
        raise


def _load_summary_stage(
    root: Path, sg: str, attempt: int | None = None
) -> tuple[Path, dict[str, Any], dict[str, Any]]:
    base = _network_base(root, attempt)
    _verify_real_path(root, base, f"{base.name} directory")
    result_dir = base / sg
    _verify_real_path(root, result_dir, "network SG directory")
    manifest_path = result_dir / "summary_manifest.json"
    _verify_file_under(root, manifest_path, "network summary manifest")
    manifest = _parse_json_bytes(manifest_path.read_bytes(), manifest_path)
    if not isinstance(manifest, dict):
        raise Refusal("network summary manifest is not an object")
    if manifest.get("schema") != "lr1964_ibd_network_summary_manifest_v1":
        raise Refusal("network summary manifest schema mismatch")
    if manifest.get("status") != "complete":
        raise Refusal("network summary manifest is not complete")
    if manifest.get("sg") != sg or manifest.get("run_root") != str(root):
        raise Refusal("network summary manifest root/SG mismatch")
    if manifest.get("result_root") != str(result_dir):
        raise Refusal("network summary manifest result_root mismatch")
    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise Refusal("network summary manifest lacks outputs")
    for name, info in outputs.items():
        _verify_file_under(root, result_dir / name, f"verified SG summary output {name}")
        if result_dir / name == result_dir / "summary.json":
            continue
        if sha256_file(result_dir / name) != info.get("sha256"):
            raise Refusal(f"SG summary output hash mismatch: {result_dir / name}")
    summary_path = result_dir / "summary.json"
    summary_info = outputs.get("summary.json")
    if not isinstance(summary_info, dict):
        raise Refusal("network summary manifest lacks summary.json file info")
    summary = _parse_json_bytes(_read_bytes_checked(summary_path, summary_info), summary_path)
    if not isinstance(summary, dict) or summary.get("schema") != "lr1964_ibd_network_summary_v1":
        raise Refusal("network summary JSON schema mismatch")
    if summary.get("status") != "complete":
        raise Refusal("network summary JSON is not complete")
    return result_dir, manifest, summary


def _r_command(config_path: Path, node_path: Path, result_dir: Path) -> list[str]:
    return [
        *_single_core_prefix(),
        str(ENV),
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "NUMEXPR_NUM_THREADS=1",
        "NUMBA_NUM_THREADS=1",
        str(RSCRIPT),
        "--vanilla",
        str(LEIDEN_SCRIPT),
        "run",
        str(config_path),
        str(node_path),
        str(result_dir),
    ]


def _invoke_leiden(
    root: Path,
    result_dir: Path,
    config_path: Path,
    node_path: Path,
    timeout_seconds: int,
) -> dict[str, Any]:
    if timeout_seconds <= 0:
        raise Refusal("R timeout must be positive")
    for name in R_OUTPUTS:
        if os.path.lexists(result_dir / name):
            raise FileExistsError(f"refusing to reuse Leiden output: {result_dir / name}")
    command = _r_command(config_path, node_path, result_dir)
    started_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    try:
        completed = subprocess.run(
            command,
            check=False,
            text=True,
            capture_output=True,
            timeout=timeout_seconds,
            env={
                **os.environ,
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
                "NUMEXPR_NUM_THREADS": "1",
                "NUMBA_NUM_THREADS": "1",
            },
        )
    except subprocess.TimeoutExpired as exc:
        raise Refusal(
            f"Leiden R stage timed out after {timeout_seconds} seconds; "
            "partial outputs retained"
        ) from exc
    if completed.returncode != 0:
        raise Refusal(
            f"Leiden R stage failed with exit {completed.returncode}: "
            f"{_short_text(completed.stderr)}"
        )
    for name in R_OUTPUTS:
        _verify_file_under(root, result_dir / name, f"Leiden output {name}")
    return {
        "command": command,
        "returncode": completed.returncode,
        "stdout": _short_text(completed.stdout, 4000),
        "stderr": _short_text(completed.stderr, 4000),
        "started_utc": started_utc,
        "timeout_seconds": timeout_seconds,
    }


def _parse_r_bool(value: object, label: str) -> bool:
    if value == "TRUE":
        return True
    if value == "FALSE":
        return False
    raise Refusal(f"invalid R logical value for {label}: {value!r}")


def _optional_r_float(value: object, label: str) -> float | None:
    if value == "NA":
        return None
    return _as_float(value, label)


def _read_exact_tsv(
    path: Path,
    fields: Sequence[str],
    label: str,
    *,
    compressed: bool = False,
) -> list[dict[str, str]]:
    path = Path(path)
    if compressed:
        context = gzip.open(path, "rt", encoding="utf-8", newline="")
    else:
        context = path.open(encoding="utf-8", newline="")
    with context as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = tuple(reader.fieldnames or ())
        expected = tuple(fields)
        if fieldnames != expected:
            missing = [field for field in expected if field not in fieldnames]
            extra = [field for field in fieldnames if field not in expected]
            raise Refusal(
                f"{label} fields differ from required schema; "
                f"missing={','.join(missing) or '<none>'} "
                f"unused={','.join(extra) or '<none>'} "
                f"expected_order={','.join(expected)}"
            )
        rows: list[dict[str, str]] = []
        for row_number, row in enumerate(reader, 2):
            if None in row or any(row.get(field) is None for field in expected):
                raise Refusal(f"{label} has a malformed row {row_number}: {path}")
            rows.append(dict(row))
        return rows


def _validate_fixed_leiden_config(
    result_dir: Path,
    config_rows: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    expected_rows = build_leiden_config(result_dir)
    if len(config_rows) != len(expected_rows):
        raise Refusal(
            f"Leiden config must contain exactly {len(expected_rows)} rows; "
            f"found {len(config_rows)}"
        )
    actual_by_id: dict[str, dict[str, Any]] = {}
    expected_fields = set(CONFIG_FIELDS)
    for row in config_rows:
        if set(row.keys()) != expected_fields:
            raise Refusal("Leiden config row fields differ from the exact schema")
        run_id = str(row["run_id"])
        if run_id in actual_by_id:
            raise Refusal(f"duplicate Leiden config run_id: {run_id}")
        primary = _as_int(row["primary"], f"Leiden config primary flag {run_id}")
        if primary not in (0, 1):
            raise Refusal(f"Leiden config primary flag must be 0/1: {run_id}")
        actual_by_id[run_id] = {
            "run_id": run_id,
            "mode": str(row["mode"]),
            "threshold": _as_float(
                row["threshold"], f"Leiden config threshold {run_id}"
            ),
            "resolution": _as_float(
                row["resolution"], f"Leiden config resolution {run_id}"
            ),
            "seed": _as_int(row["seed"], f"Leiden config seed {run_id}"),
            "primary": primary,
            "edge_file": str(row["edge_file"]),
        }
    expected_by_id = {str(row["run_id"]): row for row in expected_rows}
    missing = sorted(set(expected_by_id) - set(actual_by_id))
    extra = sorted(set(actual_by_id) - set(expected_by_id))
    if missing or extra:
        raise Refusal(
            "Leiden config run IDs do not match the fixed grid; "
            f"missing={','.join(missing) or '<none>'} "
            f"unused={','.join(extra) or '<none>'}"
        )
    normalized: list[dict[str, Any]] = []
    for expected in expected_rows:
        run_id = str(expected["run_id"])
        actual = actual_by_id[run_id]
        problems = []
        if actual["mode"] != expected["mode"]:
            problems.append("mode")
        if not _close(actual["threshold"], expected["threshold"], abs_tol=1e-12):
            problems.append("threshold")
        if not _close(actual["resolution"], expected["resolution"], abs_tol=1e-12):
            problems.append("resolution")
        if actual["seed"] != int(expected["seed"]):
            problems.append("seed")
        if actual["primary"] != int(expected["primary"]):
            problems.append("primary")
        if actual["edge_file"] != str(expected["edge_file"]):
            problems.append("edge_file")
        if problems:
            raise Refusal(
                f"Leiden config row disagrees with fixed grid for {run_id}: "
                f"{','.join(problems)}"
            )
        normalized.append(actual)
    return normalized


def _validate_node_rows(node_rows: Sequence[Mapping[str, Any]]) -> list[str]:
    if len(node_rows) != EXPECTED_SAMPLES:
        raise Refusal(
            f"network node table must contain {EXPECTED_SAMPLES} rows; "
            f"found {len(node_rows)}"
        )
    expected_fields = set(NETWORK_NODE_FIELDS)
    ids: list[str] = []
    seen: set[str] = set()
    degree_sums = {"raw": 0, "strict": 0}
    for row in node_rows:
        if set(row.keys()) != expected_fields:
            raise Refusal("network node table row fields differ from the exact schema")
        sample = str(row["sample"])
        if sample == "" or sample in seen:
            raise Refusal("network node table has an empty or duplicate sample ID")
        seen.add(sample)
        ids.append(sample)
        for mode in ("raw", "strict"):
            total = _as_float(
                row[f"{mode}_total_cm"], f"{sample} {mode} positive total"
            )
            degree = _as_int(
                row[f"{mode}_positive_degree"], f"{sample} {mode} positive degree"
            )
            isolated = _as_int(
                row[f"{mode}_positive_isolated"],
                f"{sample} {mode} positive isolated flag",
            )
            if total < 0.0 or degree < 0:
                raise Refusal(f"network node table has a negative value for {sample}")
            if isolated not in (0, 1):
                raise Refusal(f"network node isolated flag must be 0/1 for {sample}")
            if (degree == 0) != (isolated == 1):
                raise Refusal(f"network node isolated flag disagrees with degree for {sample}")
            if degree == 0 and total != 0.0:
                raise Refusal(f"isolated network node has nonzero total for {sample}")
            if degree > 0 and total <= 0.0:
                raise Refusal(f"positive-degree network node has nonpositive total for {sample}")
            degree_sums[mode] += degree
    for mode in ("raw", "strict"):
        if degree_sums[mode] % 2 != 0:
            raise Refusal(f"network node {mode} degree sum is odd")
    return ids


def _load_graph_evidence(
    node_ids: Sequence[str],
    configs: Sequence[Mapping[str, Any]],
    result_dir: Path,
) -> dict[tuple[str, str], dict[str, Any]]:
    node_index = {sample: index for index, sample in enumerate(node_ids)}
    groups: dict[tuple[str, str], Path] = {}
    for config in configs:
        threshold_label = _threshold_label(float(config["threshold"]))
        key = (str(config["mode"]), threshold_label)
        expected_path = result_dir / _edge_filename(*key)
        actual_path = Path(str(config["edge_file"]))
        if actual_path != expected_path:
            raise Refusal(
                f"Leiden config edge_file disagrees with the fixed path for {key}: "
                f"{actual_path}"
            )
        if key in groups and groups[key] != actual_path:
            raise Refusal(f"Leiden config maps {key} to multiple edge files")
        groups[key] = actual_path
    expected_groups = {
        (mode, threshold_label)
        for mode in ("raw", "strict")
        for threshold_label in THRESHOLD_LABELS
    }
    if set(groups) != expected_groups:
        raise Refusal("Leiden config does not cover the six required graph settings")
    evidence: dict[tuple[str, str], dict[str, Any]] = {}
    n = len(node_ids)
    for (mode, threshold_label), edge_path in sorted(groups.items()):
        rows = _read_exact_tsv(
            edge_path,
            EDGE_FIELDS,
            f"graph edge file {mode} threshold {threshold_label}",
            compressed=True,
        )
        degree = [0] * n
        strength = [0.0] * n
        parent = list(range(n))
        rank = [0] * n

        def find(index: int) -> int:
            while parent[index] != index:
                parent[index] = parent[parent[index]]
                index = parent[index]
            return index

        def union(left: int, right: int) -> None:
            left_root = find(left)
            right_root = find(right)
            if left_root == right_root:
                return
            if rank[left_root] < rank[right_root]:
                left_root, right_root = right_root, left_root
            parent[right_root] = left_root
            if rank[left_root] == rank[right_root]:
                rank[left_root] += 1

        seen_pairs: set[int] = set()
        threshold_value = float(
            dict(zip(THRESHOLD_LABELS, THRESHOLDS))[threshold_label]
        )
        for row_number, row in enumerate(rows, 1):
            sample1 = str(row["sample1"])
            sample2 = str(row["sample2"])
            if sample1 not in node_index or sample2 not in node_index:
                raise Refusal(
                    f"graph edge file row {row_number} contains a sample outside "
                    f"the node table: {edge_path}"
                )
            left = node_index[sample1]
            right = node_index[sample2]
            if left == right:
                raise Refusal(f"graph edge file has a self-loop at row {row_number}")
            weight = _as_float(row["weight_cm"], f"edge weight row {row_number}")
            if weight <= 0.0:
                raise Refusal(f"graph edge file has a nonpositive weight at row {row_number}")
            fraction = _as_float(
                row["sharing_fraction"], f"edge sharing_fraction row {row_number}"
            )
            if fraction < threshold_value - 1e-12:
                raise Refusal(
                    f"graph edge file has a pair below its threshold at row {row_number}"
                )
            pair_key = left * n + right if left < right else right * n + left
            if pair_key in seen_pairs:
                raise Refusal(
                    f"graph edge file has a duplicate unordered pair at row {row_number}"
                )
            seen_pairs.add(pair_key)
            degree[left] += 1
            degree[right] += 1
            strength[left] += weight
            strength[right] += weight
            union(left, right)
        components: dict[int, list[str]] = {}
        for index, sample in enumerate(node_ids):
            components.setdefault(find(index), []).append(sample)
        component_groups = {
            tuple(sorted(members)) for members in components.values()
        }
        component_size_by_sample: dict[str, int] = {}
        for members in components.values():
            for sample in members:
                component_size_by_sample[sample] = len(members)
        evidence[(mode, threshold_label)] = {
            "edge_file": str(edge_path),
            "edge_count": len(rows),
            "degree": {
                sample: degree[index] for index, sample in enumerate(node_ids)
            },
            "strength": {
                sample: strength[index] for index, sample in enumerate(node_ids)
            },
            "component_groups": component_groups,
            "component_size": component_size_by_sample,
            "isolated": {
                sample for index, sample in enumerate(node_ids) if degree[index] == 0
            },
        }
    return evidence


def _load_r_output_payload(result_dir: Path) -> dict[str, list[dict[str, str]]]:
    payload: dict[str, list[dict[str, str]]] = {}
    for name in R_OUTPUTS:
        payload[name] = _read_exact_tsv(
            result_dir / name,
            R_OUTPUT_FIELDS[name],
            f"Leiden output {name}",
            compressed=name.endswith(".gz"),
        )
    return payload


def _build_r_validation_context(
    result_dir: Path,
    config_rows: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    configs = _validate_fixed_leiden_config(result_dir, config_rows)
    node_rows = _read_exact_tsv(
        result_dir / "node_table.tsv",
        NETWORK_NODE_FIELDS,
        "network node table",
    )
    node_ids = _validate_node_rows(node_rows)
    graph = _load_graph_evidence(node_ids, configs, result_dir)
    payload = _load_r_output_payload(result_dir)
    return {
        "result_dir": result_dir,
        "config_rows": list(config_rows),
        "configs": configs,
        "node_rows": node_rows,
        "node_ids": node_ids,
        "graph": graph,
        "payload": payload,
    }


def _check_payload_fields(
    payload: Mapping[str, Sequence[Mapping[str, Any]]]
) -> None:
    if set(payload) != set(R_OUTPUTS):
        raise Refusal("Leiden output file set does not match the seven required files")
    for name in R_OUTPUTS:
        rows = payload[name]
        expected = set(R_OUTPUT_FIELDS[name])
        for row in rows:
            if set(row.keys()) != expected:
                raise Refusal(f"Leiden output {name} row fields differ from exact schema")


def _validate_r_payload(
    context: Mapping[str, Any],
    *,
    invocation: Mapping[str, Any] | None = None,
) -> None:
    result_dir = Path(context["result_dir"])
    configs = _validate_fixed_leiden_config(
        result_dir, context["config_rows"]
    )
    node_ids = _validate_node_rows(context["node_rows"])
    node_set = set(node_ids)
    n_nodes = len(node_ids)
    graph = context["graph"]
    payload = context["payload"]
    _check_payload_fields(payload)

    metadata_rows = payload["leiden_metadata.tsv"]
    metadata = {}
    for row in metadata_rows:
        key = str(row["key"])
        if key in metadata:
            raise Refusal(f"Leiden metadata has a duplicate key: {key}")
        metadata[key] = str(row["value"])
    if len(metadata_rows) != len(R_METADATA_KEYS) or tuple(
        str(row["key"]) for row in metadata_rows
    ) != R_METADATA_KEYS:
        raise Refusal("Leiden metadata keys/order do not match the fixed schema")
    for key, expected in R_METADATA_EXPECTED.items():
        if metadata.get(key) != expected:
            raise Refusal(
                f"Leiden metadata {key} mismatch: {metadata.get(key)!r} != {expected!r}"
            )
    if not metadata.get("r_version", "").strip():
        raise Refusal("Leiden metadata lacks r_version")
    if not metadata.get("igraph_version", "").strip():
        raise Refusal("Leiden metadata lacks igraph_version")

    config_by_run_id = {str(config["run_id"]): config for config in configs}
    settings: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    run_by_setting_seed: dict[tuple[str, str, str, int], str] = {}
    for config in configs:
        threshold_label = _threshold_label(float(config["threshold"]))
        resolution_label = _resolution_label(float(config["resolution"]))
        key = (str(config["mode"]), threshold_label, resolution_label)
        settings.setdefault(key, []).append(config)
        run_by_setting_seed[key + (int(config["seed"]),)] = str(config["run_id"])
    for key, rows in settings.items():
        rows.sort(key=lambda row: int(row["seed"]))
        if len({int(row["seed"]) for row in rows}) != len(rows):
            raise Refusal(f"Leiden config has duplicate seeds for setting {key}")
    primary_keys = {
        key
        for key in settings
        if _close(float(dict(zip(THRESHOLD_LABELS, THRESHOLDS))[key[1]]), PRIMARY_THRESHOLD, abs_tol=1e-12)
        and _close(float(dict(zip(RESOLUTION_LABELS, RESOLUTIONS))[key[2]]), PRIMARY_RESOLUTION, abs_tol=1e-12)
    }

    membership_rows = payload["leiden_membership.tsv.gz"]
    if len(membership_rows) != len(configs) * n_nodes:
        raise Refusal(
            f"Leiden membership must contain {len(configs) * n_nodes} rows; "
            f"found {len(membership_rows)}"
        )
    membership_by_run = {str(config["run_id"]): {} for config in configs}
    for row in membership_rows:
        run_id = str(row["run_id"])
        sample = str(row["sample"])
        if run_id not in membership_by_run:
            raise Refusal(f"Leiden membership has an unknown run_id: {run_id}")
        if sample not in node_set:
            raise Refusal(f"Leiden membership has an unknown sample: {sample}")
        target = membership_by_run[run_id]
        if sample in target:
            raise Refusal(f"Leiden membership repeats {run_id}/{sample}")
        target[sample] = str(row["community"])
    community_maps: dict[str, dict[str, int | None]] = {}
    community_counts: dict[str, dict[int, int]] = {}
    nonisolated_by_run: dict[str, set[str]] = {}
    for config in configs:
        run_id = str(config["run_id"])
        values = membership_by_run[run_id]
        if set(values) != node_set:
            raise Refusal(f"Leiden membership node IDs do not match for {run_id}")
        key = (
            str(config["mode"]),
            _threshold_label(float(config["threshold"])),
        )
        graph_evidence = graph[key]
        parsed: dict[str, int | None] = {}
        counts: dict[int, int] = {}
        nonisolated: set[str] = set()
        for sample in node_ids:
            text = values[sample]
            if sample in graph_evidence["isolated"]:
                if text != "NA":
                    raise Refusal(
                        f"Leiden membership assigns a community to isolated node "
                        f"{sample} in {run_id}"
                    )
                parsed[sample] = None
                continue
            if text == "NA":
                raise Refusal(
                    f"Leiden membership leaves nonisolated node {sample} unassigned in {run_id}"
                )
            community = _as_int(text, f"Leiden membership community {run_id}/{sample}")
            if community <= 0:
                raise Refusal(
                    f"Leiden membership has a nonpositive community for {run_id}/{sample}"
                )
            parsed[sample] = community
            counts[community] = counts.get(community, 0) + 1
            nonisolated.add(sample)
        community_maps[run_id] = parsed
        community_counts[run_id] = counts
        nonisolated_by_run[run_id] = nonisolated

    community_rows = payload["leiden_community_sizes.tsv"]
    expected_communities = {
        (run_id, community): size
        for run_id, counts in community_counts.items()
        for community, size in counts.items()
    }
    if len(community_rows) != len(expected_communities):
        raise Refusal(
            f"Leiden community_sizes must contain {len(expected_communities)} rows; "
            f"found {len(community_rows)}"
        )
    seen_communities: set[tuple[str, int]] = set()
    for row in community_rows:
        run_id = str(row["run_id"])
        if run_id not in community_counts:
            raise Refusal(f"Leiden community_sizes has an unknown run_id: {run_id}")
        community = _as_int(row["community"], f"community_sizes community {run_id}")
        size = _as_int(row["size"], f"community_sizes size {run_id}/{community}")
        if community <= 0 or size <= 0:
            raise Refusal(f"Leiden community_sizes has a nonpositive value for {run_id}")
        key = (run_id, community)
        if key in seen_communities:
            raise Refusal(f"Leiden community_sizes repeats {run_id}/{community}")
        if expected_communities.get(key) != size:
            raise Refusal(
                f"Leiden community_sizes disagrees with membership for {run_id}/{community}"
            )
        seen_communities.add(key)
    if seen_communities != set(expected_communities):
        raise Refusal("Leiden community_sizes does not match membership communities")

    metrics_rows = payload["leiden_node_metrics.tsv"]
    if len(metrics_rows) != len(graph) * n_nodes:
        raise Refusal(
            f"Leiden node_metrics must contain {len(graph) * n_nodes} rows; "
            f"found {len(metrics_rows)}"
        )
    metrics_by_group: dict[tuple[str, str], dict[str, dict[str, Any]]] = {
        key: {} for key in graph
    }
    for row in metrics_rows:
        mode = str(row["mode"])
        threshold_label = _threshold_label(float(row["threshold"]))
        key = (mode, threshold_label)
        if key not in graph:
            raise Refusal(f"Leiden node_metrics has an unknown graph setting: {key}")
        sample = str(row["sample"])
        if sample not in node_set:
            raise Refusal(f"Leiden node_metrics has an unknown sample: {sample}")
        target = metrics_by_group[key]
        if sample in target:
            raise Refusal(f"Leiden node_metrics repeats {key}/{sample}")
        edge_count = _as_int(row["edge_count"], f"node_metrics edge_count {key}")
        if edge_count != graph[key]["edge_count"]:
            raise Refusal(f"Leiden node_metrics edge_count disagrees with edge file for {key}")
        degree = _as_int(row["degree"], f"node_metrics degree {key}/{sample}")
        if degree != graph[key]["degree"][sample]:
            raise Refusal(f"Leiden node_metrics degree disagrees with edge file for {key}/{sample}")
        strength = _as_float(row["strength_cm"], f"node_metrics strength {key}/{sample}")
        if not _close(
            strength,
            graph[key]["strength"][sample],
            abs_tol=1e-9,
            rel_tol=1e-11,
        ):
            raise Refusal(f"Leiden node_metrics strength disagrees with edge file for {key}/{sample}")
        component = _as_int(row["component"], f"node_metrics component {key}/{sample}")
        component_size = _as_int(
            row["component_size"], f"node_metrics component_size {key}/{sample}"
        )
        isolated = _as_int(row["isolated"], f"node_metrics isolated {key}/{sample}")
        if component <= 0 or component_size <= 0:
            raise Refusal(f"Leiden node_metrics has nonpositive component data for {key}/{sample}")
        if isolated not in (0, 1):
            raise Refusal(f"Leiden node_metrics isolated flag must be 0/1 for {key}/{sample}")
        if (degree == 0) != (isolated == 1):
            raise Refusal(f"Leiden node_metrics isolated flag disagrees with degree for {key}/{sample}")
        if component_size != graph[key]["component_size"][sample]:
            raise Refusal(f"Leiden node_metrics component_size disagrees with edge file for {key}/{sample}")
        target[sample] = {
            "edge_count": edge_count,
            "degree": degree,
            "strength": strength,
            "component": component,
            "component_size": component_size,
            "isolated": isolated,
        }
    for key, rows in metrics_by_group.items():
        if set(rows) != node_set:
            raise Refusal(f"Leiden node_metrics sample IDs do not match for {key}")
        by_component: dict[int, set[str]] = {}
        for sample, row in rows.items():
            by_component.setdefault(int(row["component"]), set()).add(sample)
        r_groups = {
            tuple(sorted(samples)) for samples in by_component.values()
        }
        if r_groups != graph[key]["component_groups"]:
            raise Refusal(f"Leiden node_metrics component partition disagrees with edge file for {key}")
        for samples in by_component.values():
            if len(samples) == 0:
                raise Refusal(f"Leiden node_metrics has an empty component for {key}")

    ari_rows = payload["leiden_ari.tsv"]
    expected_pairs: set[tuple[tuple[str, str, str], int, int]] = set()
    for key, rows in settings.items():
        seeds = [int(row["seed"]) for row in rows]
        for left_index, seed_a in enumerate(seeds):
            for seed_b in seeds[left_index + 1 :]:
                expected_pairs.add((key, seed_a, seed_b))
    if len(ari_rows) != len(expected_pairs):
        raise Refusal(
            f"Leiden ARI must contain {len(expected_pairs)} rows; "
            f"found {len(ari_rows)}"
        )
    ari_by_pair: dict[tuple[tuple[str, str, str], int, int], float | None] = {}
    for row in ari_rows:
        key = (
            str(row["mode"]),
            _threshold_label(float(row["threshold"])),
            _resolution_label(float(row["resolution"])),
        )
        if key not in settings:
            raise Refusal(f"Leiden ARI has an unknown setting: {key}")
        seed_a = _as_int(row["seed_a"], f"ARI seed_a {key}")
        seed_b = _as_int(row["seed_b"], f"ARI seed_b {key}")
        if (key, seed_a, seed_b) not in expected_pairs:
            raise Refusal(f"Leiden ARI pair is not an expected pair: {key}/{seed_a}/{seed_b}")
        if (key, seed_a, seed_b) in ari_by_pair:
            raise Refusal(f"Leiden ARI repeats pair {key}/{seed_a}/{seed_b}")
        n_metric_nodes = _as_int(row["n_nodes"], f"ARI n_nodes {key}")
        if n_metric_nodes != n_nodes:
            raise Refusal(f"Leiden ARI n_nodes mismatch for {key}")
        run_a = run_by_setting_seed[key + (seed_a,)]
        run_b = run_by_setting_seed[key + (seed_b,)]
        common_expected = len(nonisolated_by_run[run_a] & nonisolated_by_run[run_b])
        common = _as_int(
            row["common_nonisolated"], f"ARI common_nonisolated {key}/{seed_a}/{seed_b}"
        )
        if common != common_expected:
            raise Refusal(
                f"Leiden ARI common_nonisolated disagrees with membership for "
                f"{key}/{seed_a}/{seed_b}"
            )
        ari_value = _optional_r_float(
            row["ari"], f"ARI value {key}/{seed_a}/{seed_b}"
        )
        if ari_value is not None and (
            ari_value < -1.0 - 1e-12 or ari_value > 1.0 + 1e-12
        ):
            raise Refusal(f"Leiden ARI value outside [-1,1]: {ari_value}")
        near = _parse_r_bool(
            row["near_equivalent"], f"ARI near_equivalent {key}/{seed_a}/{seed_b}"
        )
        expected_near = ari_value is not None and ari_value >= NEAR_EQUIVALENT_ARI
        if near != expected_near:
            raise Refusal(f"Leiden ARI near_equivalent disagrees with ARI value for {key}/{seed_a}/{seed_b}")
        primary_setting = _as_int(
            row["primary_setting"], f"ARI primary_setting {key}"
        )
        if primary_setting not in (0, 1) or bool(primary_setting) != (key in primary_keys):
            raise Refusal(f"Leiden ARI primary_setting mismatch for {key}")
        ari_by_pair[(key, seed_a, seed_b)] = ari_value
    if set(ari_by_pair) != expected_pairs:
        raise Refusal("Leiden ARI pair set does not match the configured seed pairs")

    ari_stats: dict[str, dict[str, Any]] = {}
    for key, rows in settings.items():
        seeds = [int(row["seed"]) for row in rows]
        for seed in seeds:
            values: list[float] = []
            for other_seed in seeds:
                if other_seed == seed:
                    continue
                pair = (key, min(seed, other_seed), max(seed, other_seed))
                value = ari_by_pair[pair]
                if value is not None:
                    values.append(value)
            if values:
                mean_value: float | None = sum(values) / len(values)
                max_value: float | None = max(values)
            else:
                mean_value = None
                max_value = None
            run_id = run_by_setting_seed[key + (seed,)]
            ari_stats[run_id] = {
                "n_valid": len(values),
                "mean": mean_value,
                "max": max_value,
                "near": max_value is not None and max_value >= NEAR_EQUIVALENT_ARI,
            }

    primary_selection: dict[str, dict[str, Any]] = {}
    for key in sorted(primary_keys):
        seeds = [int(row["seed"]) for row in settings[key]]
        run_ids = {seed: run_by_setting_seed[key + (seed,)] for seed in seeds}
        means = {seed: ari_stats[run_ids[seed]]["mean"] for seed in seeds}
        if all(value is None for value in means.values()):
            tied = sorted(seeds)
            calibration = None
        else:
            best = max(value for value in means.values() if value is not None)
            tied = sorted(
                seed
                for seed, value in means.items()
                if value is not None and best - value <= NEAR_TIE_TOL
            )
            calibration = best
        selected = min(tied)
        for seed in seeds:
            primary_selection[run_ids[seed]] = {
                "selected": int(seed == selected),
                "tie_count": len(tied),
                "tied_seeds": ",".join(str(item) for item in tied),
                "all_na": all(value is None for value in means.values()),
                "calibration": calibration,
            }

    summary_rows = payload["leiden_summary.tsv"]
    if len(summary_rows) != len(configs):
        raise Refusal(
            f"Leiden summary must contain {len(configs)} rows; found {len(summary_rows)}"
        )
    seen_summary_ids: set[str] = set()
    for row in summary_rows:
        run_id = str(row["run_id"])
        if run_id not in config_by_run_id:
            raise Refusal(f"Leiden summary has an unknown run_id: {run_id}")
        if run_id in seen_summary_ids:
            raise Refusal(f"Leiden summary repeats run_id: {run_id}")
        seen_summary_ids.add(run_id)
        config = config_by_run_id[run_id]
        if str(row["mode"]) != str(config["mode"]):
            raise Refusal(f"Leiden summary mode mismatch for {run_id}")
        if not _close(
            _as_float(row["threshold"], f"summary threshold {run_id}"),
            float(config["threshold"]),
            abs_tol=1e-12,
        ):
            raise Refusal(f"Leiden summary threshold mismatch for {run_id}")
        if not _close(
            _as_float(row["resolution"], f"summary resolution {run_id}"),
            float(config["resolution"]),
            abs_tol=1e-12,
        ):
            raise Refusal(f"Leiden summary resolution mismatch for {run_id}")
        if _as_int(row["seed"], f"summary seed {run_id}") != int(config["seed"]):
            raise Refusal(f"Leiden summary seed mismatch for {run_id}")
        if _as_int(row["primary"], f"summary primary {run_id}") != int(config["primary"]):
            raise Refusal(f"Leiden summary primary mismatch for {run_id}")
        key = (
            str(config["mode"]),
            _threshold_label(float(config["threshold"])),
            _resolution_label(float(config["resolution"])),
        )
        graph_key = (key[0], key[1])
        graph_evidence = graph[graph_key]
        if _as_int(row["edge_count"], f"summary edge_count {run_id}") != graph_evidence["edge_count"]:
            raise Refusal(f"Leiden summary edge_count disagrees with edge file for {run_id}")
        if _as_int(row["n_nodes"], f"summary n_nodes {run_id}") != n_nodes:
            raise Refusal(f"Leiden summary n_nodes mismatch for {run_id}")
        nonisolated = len(nonisolated_by_run[run_id])
        if _as_int(row["nonisolated_nodes"], f"summary nonisolated_nodes {run_id}") != nonisolated:
            raise Refusal(f"Leiden summary nonisolated_nodes disagrees with membership for {run_id}")
        if _as_int(row["isolated_nodes"], f"summary isolated_nodes {run_id}") != n_nodes - nonisolated:
            raise Refusal(f"Leiden summary isolated_nodes disagrees with membership for {run_id}")
        counts = community_counts[run_id]
        if _as_int(
            row["nonisolated_communities"], f"summary nonisolated_communities {run_id}"
        ) != len(counts):
            raise Refusal(f"Leiden summary nonisolated_communities disagrees with membership for {run_id}")
        largest = max(counts.values(), default=0)
        if _as_int(row["largest_community"], f"summary largest_community {run_id}") != largest:
            raise Refusal(f"Leiden summary largest_community disagrees with membership for {run_id}")
        empty = graph_evidence["edge_count"] == 0
        degenerate = nonisolated == 0 or len(counts) <= 1
        if _parse_r_bool(row["empty_graph"], f"summary empty_graph {run_id}") != empty:
            raise Refusal(f"Leiden summary empty_graph mismatch for {run_id}")
        if _parse_r_bool(
            row["degenerate_partition"], f"summary degenerate_partition {run_id}"
        ) != degenerate:
            raise Refusal(f"Leiden summary degenerate_partition mismatch for {run_id}")
        if _as_int(
            row["seed_count_in_setting"], f"summary seed_count_in_setting {run_id}"
        ) != len(settings[key]):
            raise Refusal(f"Leiden summary seed_count_in_setting mismatch for {run_id}")
        stats = ari_stats[run_id]
        if _as_int(
            row["n_valid_ari_others"], f"summary n_valid_ari_others {run_id}"
        ) != stats["n_valid"]:
            raise Refusal(f"Leiden summary n_valid_ari_others disagrees with ARI for {run_id}")
        summary_mean = _optional_r_float(
            row["mean_ari_others"], f"summary mean_ari_others {run_id}"
        )
        summary_max = _optional_r_float(
            row["max_ari_others"], f"summary max_ari_others {run_id}"
        )
        if not _same_optional_float(summary_mean, stats["mean"], abs_tol=1e-12, rel_tol=1e-12):
            raise Refusal(f"Leiden summary mean_ari_others disagrees with ARI for {run_id}")
        if not _same_optional_float(summary_max, stats["max"], abs_tol=1e-12, rel_tol=1e-12):
            raise Refusal(f"Leiden summary max_ari_others disagrees with ARI for {run_id}")
        if _parse_r_bool(
            row["near_equivalent_repeat"], f"summary near_equivalent_repeat {run_id}"
        ) != stats["near"]:
            raise Refusal(f"Leiden summary near_equivalent_repeat disagrees with ARI for {run_id}")
        representative = _as_int(row["representative"], f"summary representative {run_id}")
        if representative not in (0, 1):
            raise Refusal(f"Leiden summary representative must be 0/1 for {run_id}")
        expected_selected = 0
        if key in primary_keys:
            expected_selected = primary_selection[run_id]["selected"]
        if representative != expected_selected:
            raise Refusal(f"Leiden summary representative flag disagrees with selection for {run_id}")

        flags: list[str] = []
        if empty:
            flags.append("empty_graph")
        if degenerate:
            flags.append("degenerate_partition")
        if stats["near"]:
            flags.append("near_equivalent_repeat")
        if stats["n_valid"] == 0:
            flags.append("no_valid_ari_pair")
        if key in primary_keys:
            if primary_selection[run_id]["all_na"]:
                flags.extend(["all_mean_ari_na", "mean_ari_tie"])
            elif primary_selection[run_id]["tie_count"] > 1:
                flags.append("mean_ari_tie")
            if expected_selected == 1:
                flags.append("representative")
        unique_flags: list[str] = []
        for flag in flags:
            if flag not in unique_flags:
                unique_flags.append(flag)
        if str(row["flags"]) != ";".join(unique_flags):
            raise Refusal(f"Leiden summary flags disagree with derived state for {run_id}")
    if seen_summary_ids != set(config_by_run_id):
        raise Refusal("Leiden summary run IDs do not match the fixed config")

    rep_rows = payload["leiden_representative.tsv"]
    expected_rep_keys: set[tuple[str, str, str, int]] = set()
    for key in primary_keys:
        for row in settings[key]:
            expected_rep_keys.add((key[0], key[1], key[2], int(row["seed"])))
    if len(rep_rows) != len(expected_rep_keys):
        raise Refusal(
            f"Leiden representative must contain {len(expected_rep_keys)} rows; "
            f"found {len(rep_rows)}"
        )
    seen_rep_keys: set[tuple[str, str, str, int]] = set()
    for row in rep_rows:
        mode = str(row["mode"])
        threshold_label = _threshold_label(float(row["threshold"]))
        resolution_label = _resolution_label(float(row["resolution"]))
        seed = _as_int(row["seed"], f"representative seed {mode}/{threshold_label}/{resolution_label}")
        key = (mode, threshold_label, resolution_label)
        if (key, seed) not in {
            ((item[0], item[1], item[2]), item[3]) for item in expected_rep_keys
        }:
            raise Refusal(
                f"Leiden representative row is not a primary seed: {key}/{seed}"
            )
        rep_key = key + (seed,)
        if rep_key in seen_rep_keys:
            raise Refusal(f"Leiden representative repeats primary row: {key}/{seed}")
        seen_rep_keys.add(rep_key)
        run_id = run_by_setting_seed[rep_key]
        stats = ari_stats[run_id]
        selection = primary_selection[run_id]
        if not _same_optional_float(
            _optional_r_float(
                row["mean_ari_others"], f"representative mean_ari_others {run_id}"
            ),
            stats["mean"],
            abs_tol=1e-12,
            rel_tol=1e-12,
        ):
            raise Refusal(f"Leiden representative mean_ari_others disagrees with ARI for {run_id}")
        if not _same_optional_float(
            _optional_r_float(
                row["max_ari_others"], f"representative max_ari_others {run_id}"
            ),
            stats["max"],
            abs_tol=1e-12,
            rel_tol=1e-12,
        ):
            raise Refusal(f"Leiden representative max_ari_others disagrees with ARI for {run_id}")
        if _as_int(
            row["n_valid_ari_others"], f"representative n_valid_ari_others {run_id}"
        ) != stats["n_valid"]:
            raise Refusal(f"Leiden representative n_valid_ari_others disagrees with ARI for {run_id}")
        if _as_int(
            row["seed_count_in_setting"], f"representative seed_count_in_setting {run_id}"
        ) != len(settings[key]):
            raise Refusal(f"Leiden representative seed_count_in_setting mismatch for {run_id}")
        selected = _as_int(row["selected"], f"representative selected {run_id}")
        if selected != selection["selected"]:
            raise Refusal(f"Leiden representative selection disagrees with ARI rule for {run_id}")
        if _as_int(row["tie_count"], f"representative tie_count {run_id}") != selection["tie_count"]:
            raise Refusal(f"Leiden representative tie_count mismatch for {run_id}")
        if str(row["tied_seeds"]) != selection["tied_seeds"]:
            raise Refusal(f"Leiden representative tied_seeds mismatch for {run_id}")
        graph_key = (key[0], key[1])
        empty = graph[graph_key]["edge_count"] == 0
        nonisolated = len(nonisolated_by_run[run_id])
        counts = community_counts[run_id]
        degenerate = nonisolated == 0 or len(counts) <= 1
        if _parse_r_bool(row["empty_graph"], f"representative empty_graph {run_id}") != empty:
            raise Refusal(f"Leiden representative empty_graph mismatch for {run_id}")
        if _parse_r_bool(
            row["degenerate_partition"], f"representative degenerate_partition {run_id}"
        ) != degenerate:
            raise Refusal(f"Leiden representative degenerate_partition mismatch for {run_id}")
        if _parse_r_bool(
            row["near_equivalent_repeat"], f"representative near_equivalent_repeat {run_id}"
        ) != stats["near"]:
            raise Refusal(f"Leiden representative near_equivalent_repeat disagrees with ARI for {run_id}")
        flags = []
        if selection["all_na"]:
            flags.extend(["all_mean_ari_na", "mean_ari_tie"])
        elif selection["tie_count"] > 1:
            flags.append("mean_ari_tie")
        if empty:
            flags.append("empty_graph")
        if degenerate:
            flags.append("degenerate_partition")
        if stats["near"]:
            flags.append("near_equivalent_repeat")
        unique_flags = []
        for flag in flags:
            if flag not in unique_flags:
                unique_flags.append(flag)
        if str(row["flags"]) != ";".join(unique_flags):
            raise Refusal(f"Leiden representative flags disagree with derived state for {run_id}")
    if seen_rep_keys != expected_rep_keys:
        raise Refusal("Leiden representative primary seed rows are incomplete")

    if invocation is not None:
        return_code = _as_int(
            invocation.get("returncode"), "Leiden invocation returncode"
        )
        if return_code != 0:
            raise Refusal(f"Leiden R stage returncode is not zero: {return_code}")
        stdout = str(invocation.get("stdout") or "")
        matches = re.findall(
            r"(?m)^LEIDEN_OK runs=(\d+) membership_rows=(\d+) "
            r"community_rows=(\d+) ari_rows=(\d+)\s*$",
            stdout,
        )
        if len(matches) != 1:
            raise Refusal("Leiden completion log is missing or ambiguous")
        runs, membership_count, community_count, ari_count = (
            int(value) for value in matches[0]
        )
        expected_counts = (
            len(configs),
            len(membership_rows),
            len(community_rows),
            len(ari_rows),
        )
        if (runs, membership_count, community_count, ari_count) != expected_counts:
            raise Refusal(
                "Leiden completion log counts disagree with retained outputs"
            )


def _same_optional_float(
    left: float | None,
    right: float | None,
    *,
    abs_tol: float,
    rel_tol: float,
) -> bool:
    if left is None or right is None:
        return left is None and right is None
    return math.isclose(left, right, rel_tol=rel_tol, abs_tol=abs_tol)


def _validate_r_outputs(
    result_dir: Path,
    config_rows: Sequence[Mapping[str, Any]],
    *,
    invocation: Mapping[str, Any] | None = None,
) -> None:
    context = _build_r_validation_context(result_dir, config_rows)
    _validate_r_payload(context, invocation=invocation)


def _write_final_manifest(
    root: Path,
    result_dir: Path,
    summary: Mapping[str, Any],
    summary_manifest: Mapping[str, Any],
    summary_manifest_path: Path,
    invocation: Mapping[str, Any],
    stage: str,
    created_utc: str,
) -> dict[str, Any]:
    outputs: dict[str, dict[str, Any]] = {}
    for name in _summary_output_names():
        outputs[name] = _file_info(result_dir / name)
    outputs["summary_manifest.json"] = _file_info(summary_manifest_path)
    for name in R_OUTPUTS:
        outputs[name] = _file_info(result_dir / name)
    manifest = {
        "schema": "lr1964_ibd_network_manifest_v1",
        "status": "complete",
        "stage": stage,
        "sg": summary.get("sg"),
        "run_root": str(root),
        "result_root": str(result_dir),
        "created_utc": created_utc,
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "denominator_cm": summary.get("denominator_cm"),
        "counts": summary.get("counts"),
        "total_cm": summary.get("total_cm"),
        "graph": summary.get("graph"),
        "code": {
            "driver": {"path": str(SELF_SCRIPT), "sha256": sha256_file(SELF_SCRIPT)},
            "leiden": {"path": str(LEIDEN_SCRIPT), "sha256": sha256_file(LEIDEN_SCRIPT)},
        },
        "sources": summary_manifest.get("sources"),
        "leiden_invocation": dict(invocation),
        "outputs": outputs,
        "immutable_summary_manifest": "summary_manifest.json",
        "no_cleanup": True,
    }
    _write_json_exclusive(result_dir / "manifest.json", manifest)
    return manifest


def _read_config_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != CONFIG_FIELDS:
            raise Refusal(f"unexpected Leiden config fields: {path}")
        return [dict(row) for row in reader]


def _print_plan(
    prepared: Mapping[str, Any],
    root: Path,
    attempt: int | None = None,
) -> None:
    result_dir = _network_result_dir(root, str(prepared["sg"]), attempt)
    plan = {
        "mode": "plan",
        "scope": "summary + primary Leiden 4101-4110 + sensitivity grid .05/.10 and resolution .5/2; LOCO/K10/geography deferred",
        "network_role": "hap-IBD network only; A/B/D independent; not a substitute for CP",
        "sg": prepared["sg"],
        "run_root": str(root),
        "attempt": attempt,
        "network_output_base": _network_base_name(attempt),
        "result_root": str(result_dir),
        "result_root_exists": os.path.lexists(result_dir),
        "chromosomes": list(prepared["chroms"]),
        "source_results": [
            {
                "chrom": row["chrom"],
                "manifest_path": row["manifest_path"],
                "phase_accepted_path": row["phase_acceptance"]["path"],
                "phase_accepted_sha256": row["phase_acceptance"]["sha256"],
                "marker_manifest_sha256": row["phase_acceptance"]["actual_sha256"][
                    "marker_manifest"
                ],
                "input_hashes": row["input_hashes"],
                "map_span_cm": row["map"]["map_span_cm"],
                "pair_rows": row["source_counts"]["pair_table_rows"],
            }
            for row in prepared["source_summaries"]
        ],
        "denominator_cm": prepared["denominator_cm"],
        "network_counts": {
            "possible_pairs": EXPECTED_PAIRS,
            "raw_positive_pairs": prepared["raw_edges"],
            "strict_positive_pairs": prepared["strict_edges"],
            "raw_total_cm": prepared["raw_total_cm"],
            "strict_total_cm": prepared["strict_total_cm"],
        },
        "disk": {
            "free_bytes": int(shutil.disk_usage(root).free),
            "summary_min_free_bytes": SUMMARY_MIN_FREE_BYTES,
            "leiden_min_free_bytes": LEIDEN_MIN_FREE_BYTES,
        },
        "single_core_cpu": _single_core_cpu(),
        "r_timeout_seconds_default": DEFAULT_R_TIMEOUT_SECONDS,
        "leiden_runs": len(build_leiden_config(result_dir)),
        "primary_runs_per_mode": len(PRIMARY_SEEDS),
        "writes_performed": False,
    }
    print(json.dumps(plan, indent=2, sort_keys=True))


def command_plan(
    sg: str, root: Path, attempt: int | None = None
) -> None:
    root = _verify_run_root(root)
    prepared = prepare_sources(sg, root)
    _print_plan(prepared, root, attempt)


def command_summary_or_all(
    sg: str,
    root: Path,
    stage: str,
    *,
    r_timeout_seconds: int = DEFAULT_R_TIMEOUT_SECONDS,
    attempt: int | None = None,
) -> None:
    root = _verify_run_root(root)
    disk_preflight = _check_free_space(
        root, SUMMARY_MIN_FREE_BYTES, "network summary output"
    )
    _check_summary_target_absent(root, sg, attempt)
    prepared = prepare_sources(sg, root)
    prepared["disk_preflight"] = disk_preflight
    result_dir, summary, summary_manifest = _write_summary_stage(
        prepared,
        root,
        attempt,
        claim_stage="all" if stage == "all" else None,
    )
    if stage == "summary":
        print(
            json.dumps(
                {
                    "status": "summary_complete",
                    "sg": sg,
                    "result_root": str(result_dir),
                    "summary": str(result_dir / "summary.json"),
                    "summary_manifest": str(result_dir / "summary_manifest.json"),
                    "summary_output_files": len(summary_manifest.get("outputs", {})),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return
    config_path = result_dir / "leiden_config.tsv"
    node_path = result_dir / "node_table.tsv"
    summary_manifest_path = result_dir / "summary_manifest.json"
    try:
        leiden_disk_preflight = _check_free_space(
            root, LEIDEN_MIN_FREE_BYTES, "Leiden output"
        )
        for name in ("leiden_config.tsv", "node_table.tsv"):
            _verify_file_under(root, result_dir / name, f"summary-stage input {name}")
        config_rows = _read_config_rows(config_path)
        configs = _validate_fixed_leiden_config(result_dir, config_rows)
        for edge_path in sorted(
            {str(config["edge_file"]) for config in configs}
        ):
            _verify_file_under(root, Path(edge_path), "graph edge file")
        invocation = _invoke_leiden(
            root,
            result_dir,
            config_path,
            node_path,
            timeout_seconds=r_timeout_seconds,
        )
        _validate_r_outputs(result_dir, config_rows, invocation=invocation)
        invocation["disk_preflight"] = leiden_disk_preflight
        created_utc = str(summary.get("created_utc") or "")
        _write_final_manifest(
            root,
            result_dir,
            summary,
            summary_manifest,
            summary_manifest_path,
            invocation,
            stage,
            created_utc,
        )
    except Exception as exc:
        _write_failure_status(result_dir, stage, sg, exc)
        raise
    print(
        json.dumps(
            {
                "status": "complete",
                "sg": sg,
                "result_root": str(result_dir),
                "manifest": str(result_dir / "manifest.json"),
                "runs": len(config_rows),
                "denominator_cm": summary["denominator_cm"]["map_span_cm_sum"],
            },
            indent=2,
            sort_keys=True,
        )
    )


def command_leiden(
    sg: str,
    root: Path,
    *,
    r_timeout_seconds: int = DEFAULT_R_TIMEOUT_SECONDS,
    attempt: int | None = None,
) -> None:
    root = _verify_run_root(root)
    result_dir = _network_result_dir(root, sg, attempt)
    if os.path.lexists(result_dir):
        _refuse_terminal_reentry(root, result_dir)
    result_dir, summary_manifest, summary = _load_summary_stage(root, sg, attempt)
    try:
        _claim_leiden_stage(result_dir, "leiden", sg)
    except FileExistsError:
        raise
    except Exception as exc:
        _write_failure_status(result_dir, "leiden", sg, exc)
        raise
    config_path = result_dir / "leiden_config.tsv"
    node_path = result_dir / "node_table.tsv"
    try:
        leiden_disk_preflight = _check_free_space(
            root, LEIDEN_MIN_FREE_BYTES, "Leiden output"
        )
        for name in ("leiden_config.tsv", "node_table.tsv"):
            _verify_file_under(root, result_dir / name, f"summary-stage input {name}")
        config_rows = _read_config_rows(config_path)
        configs = _validate_fixed_leiden_config(result_dir, config_rows)
        for edge_path in sorted(
            {str(config["edge_file"]) for config in configs}
        ):
            _verify_file_under(root, Path(edge_path), "graph edge file")
        invocation = _invoke_leiden(
            root,
            result_dir,
            config_path,
            node_path,
            timeout_seconds=r_timeout_seconds,
        )
        _validate_r_outputs(result_dir, config_rows, invocation=invocation)
        invocation["disk_preflight"] = leiden_disk_preflight
        _write_final_manifest(
            root,
            result_dir,
            summary,
            summary_manifest,
            result_dir / "summary_manifest.json",
            invocation,
            "leiden",
            str(summary.get("created_utc") or ""),
        )
    except Exception as exc:
        _write_failure_status(result_dir, "leiden", sg, exc)
        raise
    print(
        json.dumps(
            {
                "status": "complete",
                "sg": sg,
                "result_root": str(result_dir),
                "manifest": str(result_dir / "manifest.json"),
                "runs": len(config_rows),
            },
            indent=2,
            sort_keys=True,
        )
    )


def _positive_int(text: str) -> int:
    try:
        value = int(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"invalid integer: {text!r}") from exc
    if value <= 0:
        raise argparse.ArgumentTypeError(f"must be positive: {value}")
    return value


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Aggregate verified 7-chromosome LR1964 hap-IBD output per subgenome "
            "and run the igraph Leiden network comparisons."
        )
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (
        ("plan", "verify sources and print the execution plan without writing"),
        ("summary", "write the verified pair/node/length summaries only"),
        ("leiden", "run the R stage against a completed summary directory"),
        ("all", "write the summaries and run the R stage"),
    ):
        sub = subparsers.add_parser(name, help=help_text)
        sub.add_argument("--sg", required=True, choices=SGS)
        sub.add_argument("--run-root", default=str(ROOT))
        sub.add_argument(
            "--attempt",
            type=_positive_int,
            default=None,
            help=(
                "optional new numbered attempt directory "
                "network_v2_attempt_<NN>; default remains network_v2"
            ),
        )
        if name != "plan":
            sub.add_argument(
                "--execute",
                action="store_true",
                help="explicit permission required for any side-effecting command",
            )
        if name in ("leiden", "all"):
            sub.add_argument(
                "--r-timeout-seconds",
                type=_positive_int,
                default=DEFAULT_R_TIMEOUT_SECONDS,
                help="R Leiden stage timeout in seconds (default: 21600)",
            )
    audit = subparsers.add_parser(
        "verify-source",
        help=(
            "read-only consumer audit of one explicitly named chromosome; "
            "never writes network output or substitutes for the seven-chromosome "
            "production contract"
        ),
    )
    audit.add_argument("--sg", required=True, choices=SGS)
    audit.add_argument("--chrom", required=True)
    audit.add_argument("--run-root", default=str(ROOT))
    audit.add_argument(
        "--attempt",
        type=_positive_int,
        default=None,
        help=(
            "optional numbered attempt directory to report; "
            "default remains network_v2"
        ),
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    if args.command not in ("plan", "verify-source") and not getattr(
        args, "execute", False
    ):
        print(
            "ERROR: --execute is required for side-effecting commands "
            f"(got {args.command})",
            file=sys.stderr,
        )
        return 2
    root = _absolute(args.run_root, "run root")
    try:
        if args.command == "plan":
            command_plan(args.sg, root, args.attempt)
        elif args.command == "verify-source":
            command_verify_source(args.sg, args.chrom, root, args.attempt)
        elif args.command == "summary":
            command_summary_or_all(args.sg, root, "summary", attempt=args.attempt)
        elif args.command == "leiden":
            command_leiden(
                args.sg,
                root,
                r_timeout_seconds=args.r_timeout_seconds,
                attempt=args.attempt,
            )
        elif args.command == "all":
            command_summary_or_all(
                args.sg,
                root,
                "all",
                r_timeout_seconds=args.r_timeout_seconds,
                attempt=args.attempt,
            )
        else:
            parser.error(f"unknown command: {args.command}")
    except (Refusal, FileExistsError, FileNotFoundError, OSError, subprocess.TimeoutExpired) as exc:
        print(
            f"ERROR: {type(exc).__name__}: {_short_text(exc)}",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
