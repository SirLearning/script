#!/usr/bin/env python3
"""Summarize completed 1964-individual three-stage fineSTRUCTURE chains.

This is a read-only metrics layer over completed ``wheat_lr1964_fs_chain_status_v1``
chains.  It never invokes fineSTRUCTURE and never adds the ``probability``
extraction stage.  XML-stored posterior values are kept strictly as within-chain
trajectory diagnostics because they can be stale after hyperparameter-only moves.

The full-run mode requires six completed chains per subgenome, checks chain
identity, completion state, source IDs and recorded SHA values, and writes its
tables only into a new exclusive output directory.  A single-chain inspection
mode is provided for the completed timing fixture and remains read-only.
The expected full-run layout is ``run_root/<SG>/<chain>/status.json`` for
SG in A, B, D; controller extras such as ``_controller`` and top-level logs
are not chain candidates.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import statistics
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

try:
    from . import lr1964_fs as fs
except ImportError:  # Running as scripts/wheat_panel/lr1964_fs_metrics.py
    import lr1964_fs as fs


SCHEMA = "wheat_lr1964_fs_extended_metrics_v1"
N_INDIVIDUALS = fs.N_INDIVIDUALS
SUBGENOMES = tuple(fs.SUBGENOMES)
SEEDS_BY_MODE = {
    "balanced": (4201, 4202, 4203),
    "one": (4204, 4205, 4206),
}
EXPECTED_BURNIN = 50000
EXPECTED_SAMPLES = 10000
EXPECTED_THIN = 100
STABLE_JACCARD = 0.90
STABLE_MIN_SIZE = 20
REPRESENTATIVE_TIE_TOL = 1e-12
REQUIRED_STAGES = frozenset({"mcmc", "meancoincidence", "maxstate"})
POSTERIOR_SOURCE = "xml_stored_values_only"
POSTERIOR_SCOPE = "within_chain_trajectory_diagnostic_only"
POSTERIOR_INTERPRETATION = (
    "XML-stored values are retained for within-chain trajectory diagnostics "
    "only. They are not recomputed posterior probabilities, can remain stale "
    "after hyperparameter-only moves, and are not comparable across chains or "
    "subgenomes."
)
REPRESENTATIVE_LIMITATION = (
    "Representative chain is the highest mean pairwise maxstate-ARI chain "
    "within its subgenome (ties: lower seed), descriptive and non-formal. It is "
    "not a consensus partition, K estimate, convergence result, or biological "
    "cluster truth; ARI can be high in degenerate, constant, or poorly mixed "
    "chains."
)
SET_LIMITATION = (
    "Each subgenome has three balanced seeds (4201-4203) and three one-group "
    "seeds (4204-4206); seed and initial-mode effects are therefore confounded "
    "and are not separated by this six-chain design."
)
STABLE_LIMITATION = (
    "Stable candidates are representative maxstate clusters with size at least "
    "20 and best-match Jaccard at least 0.90 in every chain of that subgenome. "
    "They are descriptive only, not a forced K, consensus partition, or formal "
    "result."
)


class MetricsRefusal(ValueError):
    """Raised for an unsafe input, incomplete chain set, or invalid output."""


def _refuse(message: str) -> None:
    raise MetricsRefusal(message)


def _sha256_file(path: Path) -> str:
    return fs._sha256_file(path)


def _sha_cached(path: Path, cache: dict[str, str], label: str) -> str:
    real = fs._assert_real_file(path, label)
    key = str(real)
    if key not in cache:
        cache[key] = _sha256_file(real)
    return cache[key]


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _window(values: Sequence[float]) -> float | None:
    if not values:
        return None
    return float(statistics.median(values))


def _mean(values: Sequence[float]) -> float | None:
    if not values:
        return None
    return float(sum(values) / len(values))


def _mode(values: Sequence[int]) -> int | None:
    if not values:
        return None
    counts = Counter(values)
    return min(counts, key=lambda key: (-counts[key], key))


def _format_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return f"{value:.15g}"
    if isinstance(value, (list, tuple, dict)):
        return json.dumps(value, ensure_ascii=True, sort_keys=True)
    return str(value)


def _tsv(columns: Sequence[str], rows: Sequence[Mapping[str, Any]]) -> str:
    handle = io.StringIO()
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    for row in rows:
        writer.writerow([_format_value(row.get(column)) for column in columns])
    return handle.getvalue()


def _write_exclusive(path: Path, text: str) -> str:
    descriptor = os.open(
        path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
    )
    with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as handle:
        handle.write(text)
        handle.flush()
        os.fsync(handle.fileno())
    return _sha256_text(text)


def adjusted_rand(labels_a: Sequence[int], labels_b: Sequence[int]) -> float:
    """Label-invariant adjusted Rand index for two equal-length partitions."""
    if len(labels_a) != len(labels_b) or len(labels_a) < 2:
        _refuse("ARI requires two equally sized partitions of at least two items")
    n = len(labels_a)
    counts_a = Counter(labels_a)
    counts_b = Counter(labels_b)
    contingency = Counter(zip(labels_a, labels_b))
    pair_total = n * (n - 1) / 2.0
    sum_comb = sum(value * (value - 1) / 2.0 for value in contingency.values())
    sum_a = sum(value * (value - 1) / 2.0 for value in counts_a.values())
    sum_b = sum(value * (value - 1) / 2.0 for value in counts_b.values())
    expected = sum_a * sum_b / pair_total
    denominator = (sum_a + sum_b) / 2.0 - expected
    if abs(denominator) < 1e-15:
        if sum_a == 0.0 and sum_b == 0.0:
            return 1.0
        if sum_a == pair_total and sum_b == pair_total:
            return 1.0
        return 0.0
    return float((sum_comb - expected) / denominator)


def _jaccard(left: set[int], right: set[int]) -> tuple[float, int, int]:
    intersection = len(left & right)
    union = len(left | right)
    return (intersection / union if union else 0.0), intersection, union


def _label_groups(labels: Sequence[int]) -> dict[int, set[int]]:
    groups: dict[int, set[int]] = {}
    for index, label in enumerate(labels):
        groups.setdefault(int(label), set()).add(index)
    return groups


def _best_match(
    representative: set[int], groups: Mapping[int, set[int]]
) -> tuple[int, float, int, int, bool, int]:
    scored: list[tuple[float, int, int, int]] = []
    for label, members in groups.items():
        jaccard, intersection, union = _jaccard(representative, members)
        scored.append((jaccard, intersection, len(members), int(label)))
    if not scored:
        _refuse("a maxstate partition has no clusters")
    best_jaccard = max(item[0] for item in scored)
    best_intersection = max(item[1] for item in scored if item[0] == best_jaccard)
    best_size = max(
        item[2]
        for item in scored
        if item[0] == best_jaccard and item[1] == best_intersection
    )
    chosen_row = min(
        item
        for item in scored
        if item[0] == best_jaccard
        and item[1] == best_intersection
        and item[2] == best_size
    )
    chosen = chosen_row[3]
    tied = sum(
        1
        for item in scored
        if item[0] == best_jaccard
        and item[1] == best_intersection
        and item[2] == best_size
    )
    return chosen, chosen_row[0], chosen_row[1], chosen_row[2], tied > 1, tied


@dataclass(frozen=True)
class RunDesign:
    """Expected long-chain design; overridable only for synthetic tests."""

    expected_individuals: int = N_INDIVIDUALS
    expected_burnin: int = EXPECTED_BURNIN
    expected_samples: int = EXPECTED_SAMPLES
    expected_thin: int = EXPECTED_THIN
    subgenomes: tuple[str, ...] = SUBGENOMES
    seeds_by_mode: Mapping[str, tuple[int, ...]] = field(
        default_factory=lambda: dict(SEEDS_BY_MODE)
    )

    def validate(self) -> None:
        if self.expected_individuals < fs.BALANCED_INITIAL_GROUPS:
            _refuse(
                "expected_individuals must be at least the balanced initial "
                "group count"
            )
        if self.expected_burnin < 0:
            _refuse("expected burnin must be nonnegative")
        if self.expected_samples <= 0 or self.expected_thin <= 0:
            _refuse("expected samples and thin must be positive")
        if not self.subgenomes:
            _refuse("at least one subgenome is required")
        if len(set(self.subgenomes)) != len(self.subgenomes):
            _refuse("subgenomes must be unique")
        if any(sg not in SUBGENOMES for sg in self.subgenomes):
            _refuse("subgenomes must be A, B, or D")
        if set(self.seeds_by_mode) != {"balanced", "one"}:
            _refuse("seeds_by_mode must contain exactly balanced and one")
        all_seeds: list[int] = []
        for mode in ("balanced", "one"):
            seeds = self.seeds_by_mode[mode]
            if len(seeds) != 3:
                _refuse("each initial mode must have exactly three seeds")
            if any(seed <= 0 for seed in seeds):
                _refuse("seeds must be positive")
            all_seeds.extend(seeds)
        if len(set(all_seeds)) != len(all_seeds):
            _refuse("all seeds in the design must be unique")

    def identities(self) -> list[tuple[str, str, int]]:
        self.validate()
        return [
            (sg, mode, seed)
            for sg in self.subgenomes
            for mode in ("balanced", "one")
            for seed in self.seeds_by_mode[mode]
        ]

    def expected_iterations(self) -> int:
        return len(fs._expected_iteration_numbers(self.expected_samples, self.expected_thin))

    def as_dict(self) -> dict[str, Any]:
        return {
            "expected_individuals": self.expected_individuals,
            "burnin": self.expected_burnin,
            "samples": self.expected_samples,
            "thin": self.expected_thin,
            "subgenomes": list(self.subgenomes),
            "seeds_by_mode": {
                mode: list(seeds) for mode, seeds in self.seeds_by_mode.items()
            },
            "expected_chains": len(self.identities()),
            "expected_xml_iterations": self.expected_iterations(),
        }


DEFAULT_DESIGN = RunDesign()


def _load_ids(path: Path, expected: int) -> tuple[tuple[str, ...], str]:
    ids, sha, _bytes = fs._read_ids(path, expected)
    return ids, sha


def _identity(status: Mapping[str, Any], label: str) -> tuple[str, str, int]:
    subgenome = fs._require_str(status.get("subgenome"), f"{label}.subgenome")
    parameters = fs._require_dict(status.get("parameters"), f"{label}.parameters")
    start_mode = fs._require_str(
        parameters.get("start_mode"), f"{label}.parameters.start_mode"
    )
    seed = fs._require_int(parameters.get("seed"), f"{label}.parameters.seed")
    if fs._require_int(status.get("seed"), f"{label}.seed") != seed:
        _refuse(f"{label} has inconsistent seed fields")
    return subgenome, start_mode, seed


def _reread_status(path: Path) -> tuple[dict[str, Any], str]:
    real = fs._assert_real_file(path, "chain status")
    try:
        payload = json.loads(real.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        _refuse(f"chain status is not valid JSON: {real}")
    status = fs._require_dict(payload, "chain status")
    return status, _sha256_file(real)


def _scan_chain_candidates(
    run_root: Path, subgenomes: Sequence[str] | None = None
) -> list[Path]:
    """Return real chain directories under ``root/<subgenome>/<chain>``.

    Only requested subgenome containers and direct chain children are scanned.
    Top-level controller files and ``_controller`` are deliberately ignored.
    Symlinked containers, entries, and status files are refused.
    """
    root = fs._assert_real_dir(run_root, "run root")
    containers = tuple(subgenomes) if subgenomes is not None else SUBGENOMES
    if not containers or len(set(containers)) != len(containers):
        _refuse("chain container subgenomes must be nonempty and unique")
    if any(subgenome not in SUBGENOMES for subgenome in containers):
        _refuse("chain container subgenomes must be A, B, or D")
    candidates: list[Path] = []
    for subgenome in containers:
        container = fs._assert_real_dir(
            root / subgenome, f"subgenome {subgenome} chain container"
        )
        for entry in sorted(container.iterdir(), key=lambda item: item.name):
            if entry.is_symlink():
                _refuse(f"symlink is not a real chain directory: {entry}")
            if not entry.is_dir():
                continue
            status_path = entry / "status.json"
            if status_path.is_symlink():
                _refuse(f"chain status is a symlink: {status_path}")
            if not status_path.exists():
                continue
            if not status_path.is_file():
                _refuse(f"chain status is not a regular file: {status_path}")
            candidates.append(entry)
    return candidates


def _discover_chains(
    run_root: Path, design: RunDesign
) -> tuple[list[Path], dict[tuple[str, str, int], Path]]:
    expected = design.identities()
    expected_set = set(expected)
    identities: dict[tuple[str, str, int], Path] = {}
    duplicate: list[tuple[str, str, int]] = []
    unexpected: list[tuple[str, str, int]] = []
    for chain_dir in _scan_chain_candidates(run_root, design.subgenomes):
        status_path = chain_dir / "status.json"
        status, _status_sha = _reread_status(status_path)
        identity = _identity(status, f"status {status_path}")
        if identity in identities:
            duplicate.append(identity)
            continue
        identities[identity] = chain_dir
        if identity not in expected_set:
            unexpected.append(identity)
    missing = sorted(expected_set - set(identities))
    if duplicate:
        _refuse(f"duplicate chain identities: {duplicate}")
    if unexpected:
        _refuse(f"unexpected chain identities: {unexpected}")
    if missing:
        _refuse(f"missing expected chain identities: {missing}")
    if len(identities) != len(expected):
        _refuse("chain discovery did not produce exactly the expected chain set")
    return expected, identities


def _validate_stage(
    status: Mapping[str, Any],
    chain_dir: Path,
    name: str,
    hash_cache: dict[str, str],
) -> dict[str, Any]:
    commands = fs._require_dict(status.get("commands"), "chain status commands")
    if set(commands) != set(REQUIRED_STAGES):
        _refuse(
            "chain status commands must be exactly the reviewed three-stage "
            f"set {sorted(REQUIRED_STAGES)}, found {sorted(commands)}"
        )
    stage = fs._require_dict(commands.get(name), f"status commands.{name}")
    if fs._require_int(stage.get("exit"), f"status commands.{name}.exit") != 0:
        _refuse(f"stage {name} did not exit zero")
    if fs._require_bool(stage.get("success"), f"status commands.{name}.success") is not True:
        _refuse(f"stage {name} was not successful")
    if fs._require_bool(stage.get("timed_out"), f"status commands.{name}.timed_out") is not False:
        _refuse(f"stage {name} timed out")
    if fs._require_list(
        stage.get("failure_reasons"), f"status commands.{name}.failure_reasons"
    ):
        _refuse(f"stage {name} recorded failure reasons")
    if fs._require_bool(
        stage.get("stdout_success_marker"),
        f"status commands.{name}.stdout_success_marker",
    ) is not True:
        _refuse(f"stage {name} has no success marker")
    for marker in ("stdout_error_marker", "stderr_error_marker"):
        if fs._require_bool(stage.get(marker), f"status commands.{name}.{marker}") is not False:
            _refuse(f"stage {name} recorded an error marker")
    stdout = Path(fs._require_str(stage.get("stdout_path"), f"stage {name} stdout path"))
    stderr = Path(fs._require_str(stage.get("stderr_path"), f"stage {name} stderr path"))
    stdout_text = fs._assert_real_file(stdout, f"stage {name} stdout").read_text(
        encoding="utf-8"
    )
    stderr_text = fs._assert_real_file(stderr, f"stage {name} stderr").read_text(
        encoding="utf-8"
    )
    if fs.FS_SUCCESS_MARKER not in stdout_text:
        _refuse(f"stage {name} stdout lacks the fineSTRUCTURE success marker")
    if fs.FS_ERROR_PATTERN.search(stdout_text) or fs.FS_ERROR_PATTERN.search(stderr_text):
        _refuse(f"stage {name} output contains an error marker")
    if _sha_cached(stdout, hash_cache, f"stage {name} stdout") != fs._require_str(
        stage.get("stdout_sha256"), f"stage {name} stdout sha256"
    ):
        _refuse(f"stage {name} stdout SHA differs from status")
    if _sha_cached(stderr, hash_cache, f"stage {name} stderr") != fs._require_str(
        stage.get("stderr_sha256"), f"stage {name} stderr sha256"
    ):
        _refuse(f"stage {name} stderr SHA differs from status")
    return stage


def _read_coincidence_matrix(
    path: Path, expected_ids: tuple[str, ...]
) -> np.ndarray:
    real = fs._assert_real_file(path, "meancoincidence CSV")
    count = len(expected_ids)
    matrix = np.empty((count, count), dtype=np.float64)
    with real.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, skipinitialspace=True)
        header = next(reader)
        if len(header) != count + 1 or header[0].strip().lower() != "coincidence":
            _refuse("meancoincidence CSV header width/name is invalid")
        if tuple(part.strip() for part in header[1:]) != expected_ids:
            _refuse("meancoincidence CSV header IDs differ from the cohort")
        for row_index in range(count):
            row = next(reader)
            if len(row) != count + 1 or row[0].strip() != expected_ids[row_index]:
                _refuse(f"meancoincidence CSV row {row_index} is invalid")
            matrix[row_index, :] = np.fromiter(
                (float(part.strip()) for part in row[1:]),
                dtype=np.float64,
                count=count,
            )
        try:
            next(reader)
        except StopIteration:
            pass
        else:
            _refuse("meancoincidence CSV has extra rows")
    if not np.isfinite(matrix).all():
        _refuse("meancoincidence CSV contains non-finite values")
    return matrix


def _load_chain(
    chain_dir: Path,
    ids: tuple[str, ...],
    ids_sha: str,
    expected_ids_path: Path,
    hash_cache: dict[str, str],
    *,
    expected_individuals: int,
    expected_subgenome: str | None = None,
    expected_start_mode: str | None = None,
    expected_seed: int | None = None,
    expected_burnin: int | None = None,
    expected_samples: int | None = None,
    expected_thin: int | None = None,
) -> dict[str, Any]:
    chain_dir = fs._assert_real_dir(chain_dir, "chain directory")
    status_path = chain_dir / "status.json"
    status, status_sha = _reread_status(status_path)
    label = f"chain {chain_dir}"
    if fs._require_str(status.get("schema"), f"{label}.schema") != fs.FS_STATUS_SCHEMA:
        _refuse(f"{label} has an unexpected status schema")
    if fs._require_str(status.get("status"), f"{label}.status") != "complete":
        _refuse(f"{label} status is not complete")
    if fs._require_bool(
        status.get("timing_complete"), f"{label}.timing_complete"
    ) is not True:
        _refuse(f"{label} timing_complete is not true")
    if fs._require_list(status.get("errors"), f"{label}.errors"):
        _refuse(f"{label} has errors")
    if fs._require_bool(status.get("fs_invoked"), f"{label}.fs_invoked") is not True:
        _refuse(f"{label} does not record an FS invocation")
    if fs._require_str(status.get("output_dir"), f"{label}.output_dir") != str(chain_dir):
        _refuse(f"{label} status output_dir differs from its directory")
    for key in (
        "formal_result",
        "formal_analysis_allowed",
        "formal_convergence_supported",
        "formal_eligible",
        "k10_used",
        "geography_used",
        "legacy_24_c_used",
    ):
        if fs._require_bool(status.get(key), f"{label}.{key}") is not False:
            _refuse(f"{label} must not set {key}=true")
    if fs._require_bool(
        status.get("multi_chain_aggregation"), f"{label}.multi_chain_aggregation"
    ) is not False:
        _refuse(f"{label} must not claim multi-chain aggregation")
    status_degenerate = fs._require_bool(status.get("degenerate"), f"{label}.degenerate")
    if fs._require_bool(status.get("single_chain"), f"{label}.single_chain") is not True:
        _refuse(f"{label} must be a single-chain status")

    parameters = fs._require_dict(status.get("parameters"), f"{label}.parameters")
    subgenome, start_mode, seed = _identity(status, label)
    if expected_subgenome is not None and subgenome != expected_subgenome:
        _refuse(f"{label} subgenome {subgenome} differs from {expected_subgenome}")
    if expected_start_mode is not None and start_mode != expected_start_mode:
        _refuse(f"{label} start mode {start_mode} differs from {expected_start_mode}")
    if expected_seed is not None and seed != expected_seed:
        _refuse(f"{label} seed {seed} differs from {expected_seed}")
    if start_mode not in ("balanced", "one"):
        _refuse(f"{label} uses unsupported start mode {start_mode!r}")
    if fs._require_str(parameters.get("initial_state"), f"{label}.parameters.initial_state") != start_mode:
        _refuse(f"{label} initial-state fields disagree")
    if fs._require_str(parameters.get("initial_state_file"), f"{label}.parameters.initial_state_file") != str(chain_dir / "initial_state.txt"):
        _refuse(f"{label} initial-state path is not the chain's initial_state.txt")
    if expected_burnin is not None and fs._require_int(parameters.get("burnin"), f"{label}.parameters.burnin") != expected_burnin:
        _refuse(f"{label} burnin differs from the design")
    if expected_samples is not None and fs._require_int(parameters.get("samples"), f"{label}.parameters.samples") != expected_samples:
        _refuse(f"{label} samples differ from the design")
    if expected_thin is not None and fs._require_int(parameters.get("thin"), f"{label}.parameters.thin") != expected_thin:
        _refuse(f"{label} thin differs from the design")
    burnin = fs._require_int(parameters.get("burnin"), f"{label}.parameters.burnin")
    samples = fs._require_int(parameters.get("samples"), f"{label}.parameters.samples")
    thin = fs._require_int(parameters.get("thin"), f"{label}.parameters.thin")

    input_record = fs._require_dict(status.get("input"), f"{label}.input")
    if fs._require_int(input_record.get("individuals"), f"{label}.input.individuals") != expected_individuals:
        _refuse(f"{label} input individual count differs from the cohort")
    source_ids = fs._require_list(input_record.get("ids"), f"{label}.input.ids")
    if tuple(source_ids) != ids:
        _refuse(f"{label} source IDs or order differ from the supplied cohort IDs")
    if fs._require_str(input_record.get("ids_sha256"), f"{label}.input.ids_sha256") != ids_sha:
        _refuse(f"{label} source ID SHA differs from the supplied cohort IDs")
    source_ids_path = fs._assert_real_file(
        Path(fs._require_str(input_record.get("ids_path"), f"{label}.input.ids_path")),
        f"{label} source IDs path",
    )
    if source_ids_path != expected_ids_path:
        _refuse(f"{label} source IDs path differs from the supplied IDs file")
    matrix_path = fs._assert_real_file(
        Path(fs._require_str(input_record.get("matrix_path"), f"{label}.input.matrix_path")),
        f"{label} source matrix",
    )
    matrix_sha = _sha_cached(matrix_path, hash_cache, f"{label} source matrix")
    if matrix_sha != fs._require_str(
        input_record.get("matrix_sha256"), f"{label}.input.matrix_sha256"
    ):
        _refuse(f"{label} source matrix SHA differs from status")
    if matrix_path.stat().st_size != fs._require_int(
        input_record.get("matrix_bytes"), f"{label}.input.matrix_bytes"
    ):
        _refuse(f"{label} source matrix byte size differs from status")
    c_factor = fs._require_number(
        input_record.get("c_factor"), f"{label}.input.c_factor"
    )
    source_provenance: dict[str, dict[str, str]] = {}
    for provenance_name in (
        "plan",
        "status",
        "statistics",
        "formal_diagnostics",
    ):
        source_path = fs._assert_real_file(
            Path(
                fs._require_str(
                    input_record.get(f"{provenance_name}_path"),
                    f"{label}.input.{provenance_name}_path",
                )
            ),
            f"{label} source {provenance_name}",
        )
        source_sha = _sha_cached(
            source_path, hash_cache, f"{label} source {provenance_name}"
        )
        if source_sha != fs._require_str(
            input_record.get(f"{provenance_name}_sha256"),
            f"{label}.input.{provenance_name}_sha256",
        ):
            _refuse(f"{label} source {provenance_name} SHA differs from status")
        source_provenance[provenance_name] = {
            "path": str(source_path),
            "sha256": source_sha,
        }
    runtime_fs_path = fs._assert_real_file(
        Path(fs._require_str(input_record.get("runtime_fs_path"), f"{label}.input.runtime_fs_path")),
        f"{label} runtime fs",
    )
    runtime_fs_sha = _sha_cached(runtime_fs_path, hash_cache, f"{label} runtime fs")
    fs_record = fs._require_dict(status.get("fs"), f"{label}.fs")
    if fs._require_str(fs_record.get("path"), f"{label}.fs.path") != str(runtime_fs_path):
        _refuse(f"{label} fs path differs from input provenance")
    if _sha_cached(Path(fs._require_str(fs_record.get("path"), f"{label}.fs.path")), hash_cache, f"{label} fs path") != fs._require_str(fs_record.get("sha256"), f"{label}.fs.sha256"):
        _refuse(f"{label} fs SHA differs from status")
    if runtime_fs_sha != fs._require_str(
        input_record.get("runtime_fs_sha256"), f"{label}.input.runtime_fs_sha256"
    ):
        _refuse(f"{label} runtime fs SHA differs from status")
    if runtime_fs_sha != fs._require_str(
        fs_record.get("expected_sha256"), f"{label}.fs.expected_sha256"
    ):
        _refuse(f"{label} runtime fs SHA differs from the chain's expected fs SHA")

    stage_statuses = {
        name: _validate_stage(status, chain_dir, name, hash_cache)
        for name in sorted(REQUIRED_STAGES)
    }
    del stage_statuses

    outputs = fs._require_dict(status.get("outputs"), f"{label}.outputs")
    expected_outputs = {
        "mcmc_xml": ("mcmc.xml", "xml_sha256"),
        "maxstate": ("maxstate.txt", "text_sha256"),
        "meancoincidence": ("meancoincidence.csv", "csv_sha256"),
    }
    readback = fs._require_dict(status.get("readback"), f"{label}.readback")
    for output_key, (filename, readback_sha_key) in expected_outputs.items():
        record = fs._require_dict(outputs.get(output_key), f"{label}.outputs.{output_key}")
        expected_path = chain_dir / filename
        if fs._require_str(record.get("path"), f"{label}.outputs.{output_key}.path") != str(expected_path):
            _refuse(f"{label} {output_key} path differs from the expected chain file")
        actual_sha = _sha_cached(expected_path, hash_cache, f"{label} {output_key}")
        if actual_sha != fs._require_str(
            record.get("sha256"), f"{label}.outputs.{output_key}.sha256"
        ):
            _refuse(f"{label} {output_key} SHA differs from status")
        if expected_path.stat().st_size != fs._require_int(
            record.get("bytes"), f"{label}.outputs.{output_key}.bytes"
        ):
            _refuse(f"{label} {output_key} byte size differs from status")
        readback_record = fs._require_dict(
            readback.get("mcmc" if output_key == "mcmc_xml" else output_key),
            f"{label}.readback.{output_key}",
        )
        if fs._require_str(
            readback_record.get(readback_sha_key),
            f"{label}.readback.{output_key}.{readback_sha_key}",
        ) != actual_sha:
            _refuse(f"{label} {output_key} readback SHA differs from status")

    initial_record = fs._require_dict(status.get("initial_state"), f"{label}.initial_state")
    initial_path = fs._assert_real_file(
        Path(fs._require_str(initial_record.get("file"), f"{label}.initial_state.file")),
        f"{label} initial state",
    )
    if initial_path != chain_dir / "initial_state.txt":
        _refuse(f"{label} initial-state file is not the generated chain file")
    initial_parsed = fs.parse_initial_state(initial_path, ids)
    initial_sha = _sha_cached(initial_path, hash_cache, f"{label} initial state")
    if initial_sha != fs._require_str(
        initial_record.get("sha256"), f"{label}.initial_state.sha256"
    ):
        _refuse(f"{label} initial-state SHA differs from status")
    initial_readback = fs._require_dict(
        readback.get("initial_state"), f"{label}.readback.initial_state"
    )
    if fs._require_str(
        initial_readback.get("sha256"), f"{label}.readback.initial_state.sha256"
    ) != initial_sha:
        _refuse(f"{label} initial-state readback SHA differs from status")
    initial_k = fs._require_int(
        initial_record.get("cluster_count"), f"{label}.initial_state.cluster_count"
    )
    if initial_parsed["cluster_count"] != initial_k:
        _refuse(f"{label} initial-state cluster count differs from status")
    if fs._require_int(
        initial_readback.get("initial_k"), f"{label}.readback.initial_state.initial_k"
    ) != initial_k:
        _refuse(f"{label} initial-state readback K differs from status")
    expected_initial_k = 1 if start_mode == "one" else fs.BALANCED_INITIAL_GROUPS
    if initial_k != expected_initial_k:
        _refuse(f"{label} initial K={initial_k} differs from {start_mode} expectation")
    expected_groups = fs.initial_state_groups(ids, start_mode, seed)
    if {frozenset(group) for group in initial_parsed["groups"]} != {
        frozenset(group) for group in expected_groups
    }:
        _refuse(f"{label} initial-state groups differ from the fixed-seed generator")
    if start_mode == "balanced":
        if initial_record.get("generator_seed") != seed or initial_record.get("seed") != seed:
            _refuse(f"{label} balanced initial state is not bound to its chain seed")
    start_record = fs._require_dict(status.get("start"), f"{label}.start")
    if fs._require_str(start_record.get("mode"), f"{label}.start.mode") != start_mode:
        _refuse(f"{label} start record mode differs")
    if fs._require_int(start_record.get("initial_k"), f"{label}.start.initial_k") != initial_k:
        _refuse(f"{label} start record initial K differs")

    mcmc_xml = chain_dir / "mcmc.xml"
    mcmc = fs.parse_mcmc_xml(
        mcmc_xml,
        ids,
        expected_cfactor=c_factor,
        expected_burnin=burnin,
        expected_samples=samples,
        expected_thin=thin,
        expected_matrix_path=matrix_path,
        expected_state_path=initial_path,
        expected_seed=seed,
    )
    maxstate_path = chain_dir / "maxstate.txt"
    maxstate = fs.parse_maxstate(maxstate_path, ids)
    mean_path = chain_dir / "meancoincidence.csv"
    mean_readback = fs.parse_meancoincidence(mean_path, ids)
    mean_matrix = _read_coincidence_matrix(mean_path, ids)

    mcmc_readback = fs._require_dict(readback.get("mcmc"), f"{label}.readback.mcmc")
    if fs._require_int(
        mcmc_readback.get("iterations"), f"{label}.readback.mcmc.iterations"
    ) != mcmc["iterations"]:
        _refuse(f"{label} MCMC readback iteration count differs")
    if fs._require_int(mcmc_readback.get("mode_k"), f"{label}.readback.mcmc.mode_k") != mcmc["mode_k"]:
        _refuse(f"{label} MCMC readback mode K differs")
    if mcmc_readback.get("k_counts") != mcmc["k_counts"]:
        _refuse(f"{label} MCMC readback K counts differ")
    max_readback = fs._require_dict(
        readback.get("maxstate"), f"{label}.readback.maxstate"
    )
    if fs._require_int(
        max_readback.get("cluster_count"), f"{label}.readback.maxstate.cluster_count"
    ) != maxstate["cluster_count"]:
        _refuse(f"{label} maxstate readback K differs")
    if fs._require_int(mean_readback.get("rows"), f"{label}.meancoincidence.rows") != expected_individuals:
        _refuse(f"{label} meancoincidence row count differs")
    if mean_readback.get("columns") != expected_individuals or not mean_readback.get("symmetric") or not mean_readback.get("diagonal_unit"):
        _refuse(f"{label} meancoincidence matrix failed validation")

    initial_labels = tuple(initial_parsed["labels"])
    k_trace: list[int] = []
    numbers: list[int] = []
    posterior_values: list[float] = []
    partition_shas: list[str] = []
    initial_matches = 0
    for iteration in mcmc["iterations_detail"]:
        k_trace.append(int(iteration["k"]))
        numbers.append(int(iteration["number"]))
        posterior_values.append(float(iteration["posterior"]))
        partition_shas.append(str(iteration["partition_sha256"]))
        if tuple(iteration["labels"]) == initial_labels:
            initial_matches += 1
    flags = {
        "single_group_initial": initial_k == 1,
        "extreme_initial": initial_k in (1, expected_individuals),
        "singleton_initial": initial_k == expected_individuals,
        "any_sampled_single_group": min(k_trace) == 1,
        "all_saved_states_single_group": max(k_trace) == 1,
        "constant_k_in_saved_states": len(set(k_trace)) == 1,
        "no_observed_partition_change": len(set(partition_shas)) == 1,
        "all_saved_states_equal_initial_partition": initial_matches == len(k_trace),
        "status_degenerate": status_degenerate,
    }
    warnings: list[str] = []
    if flags["single_group_initial"]:
        warnings.append("initial_state_is_single_group")
    if flags["singleton_initial"]:
        warnings.append("initial_state_is_all_singletons")
    if flags["all_saved_states_single_group"]:
        warnings.append("all_saved_states_are_single_group")
    if flags["constant_k_in_saved_states"]:
        warnings.append("constant_K_in_saved_states")
    if flags["no_observed_partition_change"]:
        warnings.append("no_observed_partition_change_limited_mixing_evidence")
    if flags["all_saved_states_equal_initial_partition"]:
        warnings.append("all_saved_states_equal_initial_partition")
    if status_degenerate:
        warnings.append("status_degenerate")
    warnings.extend(
        f"status_degenerate_reason:{reason}"
        for reason in fs._require_list(status.get("degenerate_reasons"), f"{label}.degenerate_reasons")
    )

    return {
        "chain_id": f"{subgenome}_{start_mode}_s{seed}",
        "subgenome": subgenome,
        "start_mode": start_mode,
        "seed": seed,
        "chain_dir": chain_dir,
        "status_path": status_path,
        "status_sha256": status_sha,
        "status_result_class": fs._require_str(status.get("result_class"), f"{label}.result_class"),
        "timing_only": status.get("timing_only"),
        "matrix_path": matrix_path,
        "matrix_sha256": matrix_sha,
        "source_provenance": source_provenance,
        "c_factor": c_factor,
        "run_dir": fs._require_str(input_record.get("run_dir"), f"{label}.input.run_dir"),
        "runtime_fs_path": runtime_fs_path,
        "runtime_fs_sha256": runtime_fs_sha,
        "ids_sha256": ids_sha,
        "initial_k": initial_k,
        "initial_sha256": initial_sha,
        "burnin": burnin,
        "samples": samples,
        "thin": thin,
        "mcmc": {
            "numbers": numbers,
            "k": k_trace,
            "posterior": posterior_values,
            "partition_shas": partition_shas,
            "iterations": mcmc["iterations"],
            "mode_k": mcmc["mode_k"],
            "mode_fraction": mcmc["mode_fraction"],
            "k_counts": mcmc["k_counts"],
            "min_k": mcmc["min_k"],
            "max_k": mcmc["max_k"],
            "k_distinct": len(set(k_trace)),
            "k_changes": sum(a != b for a, b in zip(k_trace, k_trace[1:])),
            "unique_partitions": len(set(partition_shas)),
            "duplicate_saved_states": len(partition_shas) - len(set(partition_shas)),
            "initial_partition_matches": initial_matches,
        },
        "maxstate": {
            "labels": maxstate["labels"],
            "groups": maxstate["groups"],
            "cluster_count": maxstate["cluster_count"],
            "labels_sha256": _sha256_text(
                ",".join(str(label) for label in maxstate["labels"])
            ),
        },
        "meancoincidence": {
            "matrix": mean_matrix,
            "sha256": fs._require_str(
                output_record_sha(outputs, "meancoincidence"), f"{label}.mean output sha"
            ),
        },
        "flags": flags,
        "warnings": warnings,
    }


def output_record_sha(outputs: Mapping[str, Any], key: str) -> str:
    record = fs._require_dict(outputs.get(key), f"status outputs.{key}")
    return fs._require_str(record.get("sha256"), f"status outputs.{key}.sha256")


def _chain_metrics(chain: Mapping[str, Any]) -> dict[str, Any]:
    mcmc = chain["mcmc"]
    k_values = mcmc["k"]
    count = len(k_values)
    cut = count // 2
    early_posteriors = mcmc["posterior"][:cut]
    late_posteriors = mcmc["posterior"][cut:]
    early_k_mode = _mode(k_values[:cut])
    late_k_mode = _mode(k_values[cut:])
    maxstate = chain["maxstate"]
    return {
        "sg": chain["subgenome"],
        "chain_id": chain["chain_id"],
        "seed": chain["seed"],
        "start_mode": chain["start_mode"],
        "status": "complete",
        "timing_only": chain["timing_only"],
        "iterations": count,
        "first_number": mcmc["numbers"][0],
        "last_number": mcmc["numbers"][-1],
        "initial_k": chain["initial_k"],
        "first_k": k_values[0],
        "last_k": k_values[-1],
        "mode_k": mcmc["mode_k"],
        "mode_fraction": mcmc["mode_fraction"],
        "k_min": min(k_values),
        "k_max": max(k_values),
        "k_distinct": mcmc["k_distinct"],
        "k_changes": mcmc["k_changes"],
        "early_n": len(early_posteriors),
        "late_n": len(late_posteriors),
        "early_k_mode": early_k_mode,
        "late_k_mode": late_k_mode,
        "unique_partitions": mcmc["unique_partitions"],
        "duplicate_saved_states": mcmc["duplicate_saved_states"],
        "all_saved_states_equal_initial_partition": chain["flags"][
            "all_saved_states_equal_initial_partition"
        ],
        "xml_posterior_first": mcmc["posterior"][0],
        "xml_posterior_last": mcmc["posterior"][-1],
        "xml_posterior_early_mean": _mean(early_posteriors),
        "xml_posterior_early_median": _window(early_posteriors),
        "xml_posterior_late_mean": _mean(late_posteriors),
        "xml_posterior_late_median": _window(late_posteriors),
        "xml_posterior_late_minus_early_mean": (
            _mean(late_posteriors) - _mean(early_posteriors)
            if late_posteriors and early_posteriors
            else None
        ),
        "maxstate_k": maxstate["cluster_count"],
        "maxstate_labels_sha256": maxstate["labels_sha256"],
        "degenerate": chain["flags"]["status_degenerate"],
        "flags": chain["flags"],
        "warnings": chain["warnings"],
        "status_sha256": chain["status_sha256"],
    }


def _pair_relation(start_a: str, start_b: str) -> str:
    if start_a == start_b:
        return "within_balanced" if start_a == "balanced" else "within_one"
    return "cross_start_mode"


def _summary_stats(values: Sequence[float]) -> dict[str, Any]:
    if not values:
        return {"count": 0, "mean": None, "min": None, "max": None}
    return {
        "count": len(values),
        "mean": float(sum(values) / len(values)),
        "min": float(min(values)),
        "max": float(max(values)),
    }


def _cluster_support_rows(
    chains: Sequence[Mapping[str, Any]],
    representative: Mapping[str, Any],
) -> tuple[list[dict[str, Any]], int, int]:
    representative_labels = list(representative["maxstate"]["labels"])
    representative_groups = _label_groups(representative_labels)
    rows: list[dict[str, Any]] = []
    candidate_count = 0
    for rep_label in sorted(representative_groups):
        rep_members = representative_groups[rep_label]
        rep_size = len(rep_members)
        chain_matches: list[dict[str, Any]] = []
        jaccards: list[float] = []
        for chain in chains:
            groups = _label_groups(chain["maxstate"]["labels"])
            best_label, jaccard, intersection, match_size, tied, tie_count = _best_match(
                set(rep_members), groups
            )
            jaccards.append(jaccard)
            chain_matches.append(
                {
                    "chain": chain["chain_id"],
                    "chain_cluster_label": best_label,
                    "chain_cluster_size": match_size,
                    "intersection": intersection,
                    "union": rep_size + match_size - intersection,
                    "jaccard": jaccard,
                    "support_fraction": intersection / rep_size if rep_size else 0.0,
                    "best_match_tied": tied,
                    "best_match_tie_count": tie_count,
                }
            )
        min_jaccard = min(jaccards)
        mean_jaccard = sum(jaccards) / len(jaccards)
        candidate = rep_size >= STABLE_MIN_SIZE and min_jaccard >= STABLE_JACCARD
        failure_reasons: list[str] = []
        if rep_size < STABLE_MIN_SIZE:
            failure_reasons.append(f"representative_size_below_{STABLE_MIN_SIZE}")
        if min_jaccard < STABLE_JACCARD:
            failure_reasons.append(
                f"minimum_best_match_jaccard_below_{STABLE_JACCARD:.2f}"
            )
        if candidate:
            candidate_count += 1
        for match in chain_matches:
            rows.append(
                {
                    "sg": representative["subgenome"],
                    "representative_chain": representative["chain_id"],
                    "representative_cluster_label": rep_label,
                    "representative_cluster_size": rep_size,
                    "chain": match["chain"],
                    "chain_cluster_label": match["chain_cluster_label"],
                    "chain_cluster_size": match["chain_cluster_size"],
                    "intersection": match["intersection"],
                    "union": match["union"],
                    "jaccard": match["jaccard"],
                    "representative_support_fraction": match["support_fraction"],
                    "best_match_tied": match["best_match_tied"],
                    "best_match_tie_count": match["best_match_tie_count"],
                    "representative_min_jaccard": min_jaccard,
                    "representative_mean_jaccard": mean_jaccard,
                    "representative_size_ge_20": rep_size >= STABLE_MIN_SIZE,
                    "all_chains_jaccard_ge_0.90": min_jaccard >= STABLE_JACCARD,
                    "stable_candidate": candidate,
                    "failure_reasons": failure_reasons,
                }
            )
    return rows, candidate_count, len(representative_groups)


def _pair_rows(
    chains: Sequence[Mapping[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, list[float]]]:
    rows: list[dict[str, Any]] = []
    by_chain: dict[str, list[float]] = {chain["chain_id"]: [] for chain in chains}
    for left_index, left in enumerate(chains):
        for right in chains[left_index + 1 :]:
            if left["maxstate"]["labels"] == right["maxstate"]["labels"]:
                ari = 1.0
            else:
                ari = adjusted_rand(
                    left["maxstate"]["labels"], right["maxstate"]["labels"]
                )
            by_chain[left["chain_id"]].append(ari)
            by_chain[right["chain_id"]].append(ari)
            diff = np.abs(
                left["meancoincidence"]["matrix"]
                - right["meancoincidence"]["matrix"]
            )
            upper = np.triu_indices(len(left["meancoincidence"]["matrix"]), 1)
            values = diff[upper]
            rows.append(
                {
                    "sg": left["subgenome"],
                    "chain1": left["chain_id"],
                    "chain2": right["chain_id"],
                    "seed1": left["seed"],
                    "seed2": right["seed"],
                    "start1": left["start_mode"],
                    "start2": right["start_mode"],
                    "relation": _pair_relation(
                        left["start_mode"], right["start_mode"]
                    ),
                    "ari": ari,
                    "meancoincidence_mean_abs_diff": float(np.mean(values)),
                    "meancoincidence_max_abs_diff": float(np.max(values)),
                }
            )
    return rows, by_chain


def _pick_representative(
    chains: Sequence[Mapping[str, Any]], mean_by_chain: Mapping[str, float]
) -> tuple[Mapping[str, Any], list[str]]:
    best = max(mean_by_chain.values())
    tied = [
        chain
        for chain in chains
        if abs(mean_by_chain[chain["chain_id"]] - best) <= REPRESENTATIVE_TIE_TOL
    ]
    selected = min(tied, key=lambda chain: (chain["seed"], chain["chain_id"]))
    return selected, [chain["chain_id"] for chain in tied]


def _chain_primitives(chain: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "chain_id": chain["chain_id"],
        "subgenome": chain["subgenome"],
        "start_mode": chain["start_mode"],
        "seed": chain["seed"],
        "chain_dir": str(chain["chain_dir"]),
        "status_sha256": chain["status_sha256"],
        "status_result_class": chain["status_result_class"],
        "timing_only": chain["timing_only"],
        "source_matrix_sha256": chain["matrix_sha256"],
        "source_ids_sha256": chain["ids_sha256"],
        "source_provenance": chain["source_provenance"],
        "runtime_fs_sha256": chain["runtime_fs_sha256"],
        "initial_k": chain["initial_k"],
        "maxstate_k": chain["maxstate"]["cluster_count"],
        "flags": chain["flags"],
        "warnings": chain["warnings"],
    }


def _base_summary(scope: str) -> dict[str, Any]:
    return {
        "schema": SCHEMA,
        "status": "complete",
        "scope": scope,
        "formal_result": False,
        "formal_convergence_supported": False,
        "formal_eligible": False,
        "k_selection_performed": False,
        "consensus_partition_produced": False,
        "k10_used": False,
        "geography_used": False,
        "probability_stage_used": False,
        "all_source_ids_retained": True,
        "posterior_source": POSTERIOR_SOURCE,
        "posterior_scope": POSTERIOR_SCOPE,
        "posterior_interpretation": POSTERIOR_INTERPRETATION,
        "representative_limitation": REPRESENTATIVE_LIMITATION,
        "stable_candidate_limitation": STABLE_LIMITATION,
        "design_limitation": SET_LIMITATION,
    }


def _discovery_status(
    chain_paths: Sequence[Mapping[str, Any]],
    design: RunDesign | None,
) -> dict[str, Any]:
    identities = [
        {
            "chain_id": chain["chain_id"],
            "subgenome": chain["subgenome"],
            "start_mode": chain["start_mode"],
            "seed": chain["seed"],
        }
        for chain in chain_paths
    ]
    return {
        "six_chain_set_complete": design is not None,
        "expected_chains": len(design.identities()) if design is not None else None,
        "chain_count": len(chain_paths),
        "unique_chain_identities": len(
            {(chain["subgenome"], chain["start_mode"], chain["seed"]) for chain in chain_paths}
        ),
        "identities": identities,
        "duplicate_chain_identities": [],
        "all_three_stages_successful": True,
        "all_output_and_source_sha_verified": True,
    }


def _mandatory_diagnostics(chains: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    return {
        "single_group_initial_chains": [
            chain["chain_id"] for chain in chains if chain["flags"]["single_group_initial"]
        ],
        "extreme_initial_chains": [
            chain["chain_id"] for chain in chains if chain["flags"]["extreme_initial"]
        ],
        "no_observed_partition_change_chains": [
            chain["chain_id"] for chain in chains if chain["flags"]["no_observed_partition_change"]
        ],
        "constant_k_chains": [
            chain["chain_id"] for chain in chains if chain["flags"]["constant_k_in_saved_states"]
        ],
        "all_saved_states_single_group_chains": [
            chain["chain_id"] for chain in chains if chain["flags"]["all_saved_states_single_group"]
        ],
        "status_degenerate_chains": [
            chain["chain_id"] for chain in chains if chain["flags"]["status_degenerate"]
        ],
    }


def _validate_output_directory(path: Path) -> None:
    if not path.is_absolute():
        _refuse(f"output directory must be absolute: {path}")
    parent = fs._assert_real_dir(path.parent, "output parent")
    if path.exists() or path.is_symlink():
        _refuse(f"refusing to overwrite existing output directory: {path}")
    if not parent.is_dir():
        _refuse(f"output parent is not a directory: {parent}")


def _build_output_payloads(
    summary: dict[str, Any],
    chain_rows: list[dict[str, Any]],
    pair_rows: list[dict[str, Any]],
    trajectory_rows: list[dict[str, Any]],
    label_rows: list[dict[str, Any]],
    support_rows: list[dict[str, Any]],
) -> dict[str, str]:
    chain_columns = (
        "sg", "chain_id", "seed", "start_mode", "status", "timing_only", "iterations",
        "first_number", "last_number", "initial_k", "first_k", "last_k", "mode_k",
        "mode_fraction", "k_min", "k_max", "k_distinct", "k_changes", "early_n", "late_n",
        "early_k_mode", "late_k_mode", "unique_partitions", "duplicate_saved_states",
        "all_saved_states_equal_initial_partition", "xml_posterior_first",
        "xml_posterior_last", "xml_posterior_early_mean", "xml_posterior_early_median",
        "xml_posterior_late_mean", "xml_posterior_late_median",
        "xml_posterior_late_minus_early_mean", "maxstate_k", "maxstate_labels_sha256",
        "mean_ari", "representative", "degenerate", "flags", "warnings", "status_sha256",
    )
    pair_columns = (
        "sg", "chain1", "chain2", "seed1", "seed2", "start1", "start2", "relation",
        "ari", "meancoincidence_mean_abs_diff", "meancoincidence_max_abs_diff",
    )
    trajectory_columns = (
        "sg", "chain_id", "seed", "start_mode", "iteration_index", "iteration_number",
        "k", "xml_stored_posterior",
    )
    label_columns = (
        "sg", "chain_id", "seed", "start_mode", "individual_index", "individual",
        "maxstate_label",
    )
    support_columns = (
        "sg", "representative_chain", "representative_cluster_label",
        "representative_cluster_size", "chain", "chain_cluster_label",
        "chain_cluster_size", "intersection", "union", "jaccard",
        "representative_support_fraction", "best_match_tied", "best_match_tie_count",
        "representative_min_jaccard", "representative_mean_jaccard",
        "representative_size_ge_20", "all_chains_jaccard_ge_0.90",
        "stable_candidate", "failure_reasons",
    )
    return {
        "chain_metrics.tsv": _tsv(chain_columns, chain_rows),
        "pair_metrics.tsv": _tsv(pair_columns, pair_rows),
        "k_trajectory.tsv": _tsv(trajectory_columns, trajectory_rows),
        "maxstate_labels.tsv": _tsv(label_columns, label_rows),
        "representative_cluster_support.tsv": _tsv(support_columns, support_rows),
    }


def _write_outputs(
    out_dir: Path,
    payloads: Mapping[str, str],
    summary: dict[str, Any],
) -> dict[str, Any]:
    _validate_output_directory(out_dir)
    try:
        os.mkdir(out_dir, 0o700)
    except FileExistsError:
        _refuse(f"refusing to overwrite existing output directory: {out_dir}")
    output_records: list[dict[str, Any]] = []
    for name in (
        "chain_metrics.tsv",
        "pair_metrics.tsv",
        "k_trajectory.tsv",
        "maxstate_labels.tsv",
        "representative_cluster_support.tsv",
    ):
        path = out_dir / name
        digest = _write_exclusive(path, payloads[name])
        output_records.append(
            {"name": name, "path": str(path), "sha256": digest, "bytes": path.stat().st_size}
        )
    final_summary = dict(summary)
    final_summary["output_dir"] = str(out_dir)
    final_summary["outputs"] = output_records
    summary_text = json.dumps(
        final_summary, indent=2, sort_keys=True, ensure_ascii=True
    ) + "\n"
    summary_path = out_dir / "summary.json"
    _write_exclusive(summary_path, summary_text)
    return final_summary


def summarize_run(
    run_root: Path,
    ids_path: Path,
    out_dir: Path,
    *,
    design: RunDesign = DEFAULT_DESIGN,
) -> dict[str, Any]:
    """Validate and summarize a complete six-chain-per-subgenome design."""
    design.validate()
    _validate_output_directory(out_dir)
    ids_path = fs._assert_real_file(ids_path, "cohort IDs")
    ids, ids_sha = _load_ids(ids_path, design.expected_individuals)
    hash_cache: dict[str, str] = {}
    expected, chain_dirs = _discover_chains(fs._assert_real_dir(run_root, "run root"), design)

    chain_rows: list[dict[str, Any]] = []
    pair_rows: list[dict[str, Any]] = []
    trajectory_rows: list[dict[str, Any]] = []
    label_rows: list[dict[str, Any]] = []
    support_rows: list[dict[str, Any]] = []
    all_chains: list[dict[str, Any]] = []
    per_subgenome: dict[str, Any] = {}
    source_summary: dict[str, Any] = {}
    for sg in design.subgenomes:
        sg_chains: list[dict[str, Any]] = []
        for mode, seed in [(m, s) for m in ("balanced", "one") for s in design.seeds_by_mode[m]]:
            identity = (sg, mode, seed)
            chain_dir = chain_dirs[identity]
            chain = _load_chain(
                chain_dir,
                ids,
                ids_sha,
                ids_path,
                hash_cache,
                expected_individuals=design.expected_individuals,
                expected_subgenome=sg,
                expected_start_mode=mode,
                expected_seed=seed,
                expected_burnin=design.expected_burnin,
                expected_samples=design.expected_samples,
                expected_thin=design.expected_thin,
            )
            sg_chains.append(chain)
            all_chains.append(chain)
        if len(sg_chains) != 6:
            _refuse(f"subgenome {sg} does not have exactly six chains")
        source_values = {
            chain["matrix_sha256"] for chain in sg_chains
        }
        if len(source_values) != 1:
            _refuse(f"subgenome {sg} chains use different source matrices")
        if len({chain["matrix_path"] for chain in sg_chains}) != 1:
            _refuse(f"subgenome {sg} chains use different source matrix paths")
        if len({chain["run_dir"] for chain in sg_chains}) != 1:
            _refuse(f"subgenome {sg} chains use different combine run directories")
        if len({chain["runtime_fs_sha256"] for chain in sg_chains}) != 1:
            _refuse(f"subgenome {sg} chains use different FS binaries")
        if len({chain["c_factor"] for chain in sg_chains}) != 1:
            _refuse(f"subgenome {sg} chains use different c factors")
        if len({chain["ids_sha256"] for chain in sg_chains}) != 1:
            _refuse(f"subgenome {sg} chains use different source ID hashes")
        provenance_signatures = {
            tuple(
                (name, entry["path"], entry["sha256"])
                for name, entry in sorted(chain["source_provenance"].items())
            )
            for chain in sg_chains
        }
        if len(provenance_signatures) != 1:
            _refuse(f"subgenome {sg} chains use different combine provenance")
        source_summary[sg] = {
            "matrix_path": str(sg_chains[0]["matrix_path"]),
            "matrix_sha256": sg_chains[0]["matrix_sha256"],
            "ids_path": str(ids_path),
            "ids_sha256": ids_sha,
            "c_factor": sg_chains[0]["c_factor"],
            "run_dir": sg_chains[0]["run_dir"],
            "runtime_fs_sha256": sg_chains[0]["runtime_fs_sha256"],
            "provenance": sg_chains[0]["source_provenance"],
        }
        pair_rows_sg, pair_ari_by_chain = _pair_rows(sg_chains)
        pair_rows.extend(pair_rows_sg)
        mean_by_chain = {
            chain_id: (
                float(sum(values) / len(values)) if values else None
            )
            for chain_id, values in pair_ari_by_chain.items()
        }
        representative, tie_ids = _pick_representative(sg_chains, mean_by_chain)
        for chain in sg_chains:
            metrics = _chain_metrics(chain)
            metrics["mean_ari"] = mean_by_chain[chain["chain_id"]]
            metrics["representative"] = chain["chain_id"] == representative["chain_id"]
            chain_rows.append(metrics)
            for index, (number, k_value, posterior) in enumerate(
                zip(chain["mcmc"]["numbers"], chain["mcmc"]["k"], chain["mcmc"]["posterior"])
            ):
                trajectory_rows.append(
                    {
                        "sg": sg,
                        "chain_id": chain["chain_id"],
                        "seed": chain["seed"],
                        "start_mode": chain["start_mode"],
                        "iteration_index": index,
                        "iteration_number": number,
                        "k": k_value,
                        "xml_stored_posterior": posterior,
                    }
                )
            for index, (ident, label) in enumerate(
                zip(ids, chain["maxstate"]["labels"])
            ):
                label_rows.append(
                    {
                        "sg": sg,
                        "chain_id": chain["chain_id"],
                        "seed": chain["seed"],
                        "start_mode": chain["start_mode"],
                        "individual_index": index,
                        "individual": ident,
                        "maxstate_label": label,
                    }
                )
        support_rows_sg, candidate_count, cluster_count = _cluster_support_rows(
            sg_chains, representative
        )
        support_rows.extend(support_rows_sg)
        ari_by_relation = {
            relation: _summary_stats(
                [row["ari"] for row in pair_rows_sg if row["relation"] == relation]
            )
            for relation in ("within_balanced", "within_one", "cross_start_mode")
        }
        coassign_by_relation = {
            relation: {
                "count": len(
                    [row for row in pair_rows_sg if row["relation"] == relation]
                ),
                "mean_pair_mean_abs_diff": _mean(
                    [
                        row["meancoincidence_mean_abs_diff"]
                        for row in pair_rows_sg
                        if row["relation"] == relation
                    ]
                ),
                "maximum_pair_max_abs_diff": max(
                    [
                        row["meancoincidence_max_abs_diff"]
                        for row in pair_rows_sg
                        if row["relation"] == relation
                    ],
                    default=None,
                ),
            }
            for relation in ("within_balanced", "within_one", "cross_start_mode")
        }
        per_subgenome[sg] = {
            "chain_count": len(sg_chains),
            "complete": True,
            "source": source_summary[sg],
            "representative": {
                "chain_id": representative["chain_id"],
                "seed": representative["seed"],
                "start_mode": representative["start_mode"],
                "mean_ari": mean_by_chain[representative["chain_id"]],
                "tie_chain_ids": tie_ids,
                "selection_rule": "highest mean pairwise maxstate ARI; ties lower seed",
                "formal": False,
            },
            "ari_by_relation": ari_by_relation,
            "coassign_difference_by_relation": coassign_by_relation,
            "stable_candidate_cluster_count": candidate_count,
            "representative_cluster_count": cluster_count,
            "jaccard_threshold": STABLE_JACCARD,
            "min_candidate_size": STABLE_MIN_SIZE,
            "warnings": sorted(
                {
                    warning
                    for chain in sg_chains
                    for warning in chain["warnings"]
                }
            ),
        }

    mandatory = _mandatory_diagnostics(all_chains)
    summary = _base_summary("complete_design_set")
    summary.update(
        {
            "design": design.as_dict(),
            "inputs": {
                "ids_path": str(ids_path),
                "ids_sha256": ids_sha,
                "run_root": str(fs._assert_real_dir(run_root, "run root")),
            },
            "validation": _discovery_status(all_chains, design),
            "source_by_subgenome": source_summary,
            "mandatory_diagnostics": mandatory,
            "required_limitations": {
                "single_group": "Chains whose saved states or initial state are one group are reported and retained.",
                "extreme_initial": "Initial K=1 or K=1964 chains are reported and retained.",
                "limited_mixing": "A single unique saved partition or all saved states equal to the initial partition is reported as limited mixing evidence; this is not a formal convergence test.",
                "representative": REPRESENTATIVE_LIMITATION,
                "set_design": SET_LIMITATION,
                "stable_candidates": STABLE_LIMITATION,
            },
            "per_subgenome": per_subgenome,
        }
    )
    summary["maxstate_labels_retained"] = len(label_rows) == len(ids) * len(all_chains)
    summary["chains"] = [_chain_primitives(chain) for chain in all_chains]

    payloads = _build_output_payloads(
        summary, chain_rows, pair_rows, trajectory_rows, label_rows, support_rows
    )
    return _write_outputs(out_dir, payloads, summary)


def inspect_chain(chain_dir: Path, ids_path: Path) -> dict[str, Any]:
    """Validate one completed timing chain read-only and print its diagnostics."""
    ids_path = fs._assert_real_file(ids_path, "cohort IDs")
    ids, ids_sha = _load_ids(ids_path, N_INDIVIDUALS)
    hash_cache: dict[str, str] = {}
    chain = _load_chain(
        chain_dir,
        ids,
        ids_sha,
        ids_path,
        hash_cache,
        expected_individuals=N_INDIVIDUALS,
    )
    metrics = _chain_metrics(chain)
    summary = _base_summary("single_chain_read_only_trial")
    summary.update(
        {
            "inputs": {
                "ids_path": str(ids_path),
                "ids_sha256": ids_sha,
                "chain_dir": str(chain["chain_dir"]),
            },
            "validation": {
                "six_chain_set_complete": False,
                "six_chain_set_validation_performed": False,
                "chain_count": 1,
                "unique_chain_identities": 1,
                "all_three_stages_successful": True,
                "all_output_and_source_sha_verified": True,
                "note": "Single-chain read-only trial; this is not the six-chain set validation.",
            },
            "mandatory_diagnostics": _mandatory_diagnostics([chain]),
            "required_limitations": {
                "single_group": "Chains whose saved states or initial state are one group are reported and retained.",
                "extreme_initial": "Initial K=1 or K=1964 chains are reported and retained.",
                "limited_mixing": "A single unique saved partition or all saved states equal to the initial partition is reported as limited mixing evidence; this is not a formal convergence test.",
                "representative": REPRESENTATIVE_LIMITATION,
                "set_design": SET_LIMITATION,
                "stable_candidates": STABLE_LIMITATION,
            },
            "chain": {
                **_chain_primitives(chain),
                "metrics": metrics,
                "k_trajectory": [
                    {
                        "iteration_index": index,
                        "iteration_number": number,
                        "k": k_value,
                        "xml_stored_posterior": posterior,
                    }
                    for index, (number, k_value, posterior) in enumerate(
                        zip(chain["mcmc"]["numbers"], chain["mcmc"]["k"], chain["mcmc"]["posterior"])
                    )
                ],
                "maxstate_cluster_sizes": sorted(
                    Counter(chain["maxstate"]["labels"]).values()
                ),
                "maxstate_labels": chain["maxstate"]["labels"],
            },
        }
    )
    summary["maxstate_labels_retained"] = len(chain["maxstate"]["labels"]) == len(ids)
    return summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Read-only metrics over completed 1964 fineSTRUCTURE chains; no FS "
            "execution and no extra posterior extraction."
        )
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    run = subparsers.add_parser(
        "run", help="validate all six chains per subgenome and write an exclusive summary"
    )
    run.add_argument("--run-root", required=True, type=Path)
    run.add_argument("--ids", required=True, type=Path)
    run.add_argument("--out-dir", required=True, type=Path)
    chain = subparsers.add_parser(
        "chain", help="read-only validation and trajectory summary for one completed chain"
    )
    chain.add_argument("--chain-dir", required=True, type=Path)
    chain.add_argument("--ids", required=True, type=Path)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "run":
            result = summarize_run(args.run_root, args.ids, args.out_dir)
        elif args.command == "chain":
            result = inspect_chain(args.chain_dir, args.ids)
        else:
            _refuse("unsupported command")
    except (MetricsRefusal, fs.FSRefusal, OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
