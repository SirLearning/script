#!/usr/bin/env python3
"""Fail-closed dispatcher for the 1964-LR ChromoPainter production plan.

The dispatcher never executes a command copied from plan.json.  It accepts a
plan only after checking its file hash and its complete job envelope, then
builds each invocation from fixed absolute paths and validated scalar plan
fields.  Only the reviewed single-shard runner is launched, one range at a
time, with its own planned ``taskset`` CPU.  The controller itself is not
pinned, so the runner and the runner's ChromoPainter child may use the cores
allowed to the controller; the runner applies the per-shard CPU affinity.

Execution order is D, A, B.  The first four D shards are a pilot; after all
four have complete, validated, hashed outputs, the remainder starts
automatically.  An SG barrier follows each subgenome.  A failure stops new
launches, lets already active shards finish, and never retries a shard.

No cleanup and no temporary files are used.  A per-plan dispatch directory is
claimed exclusively and retained even after failure so a second controller
can never rerun the same plan.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import signal
import stat
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

RUN_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
CP_SHARD_BASE = RUN_ROOT / "cp_shard_v1"
PLANS_BASE = CP_SHARD_BASE / "plans"
RUNS_BASE = CP_SHARD_BASE / "runs"
DISPATCH_BASE = CP_SHARD_BASE / "dispatch_v1"
PYTHON = Path("/data/home/tusr1/miniconda3/envs/stats/bin/python")
RUNNER = Path(
    "/data/home/tusr1/git/script/scripts/wheat_panel/lr1964_cp_shard.py"
)

PLAN_SCHEMA = "wheat_cp_lr1964_production_plan_v1"
SHARD_SCHEMA = "wheat_cp_lr1964_shard_v1"
EXPECTED_UID = 1009
EXPECTED_GID = 1009
EXPECTED_CHROMS = tuple(
    f"chr{index}{subgenome}"
    for subgenome in ("A", "B", "D")
    for index in range(1, 8)
)
SUBGENOME_ORDER = ("D", "A", "B")
EXPECTED_RANGE_SIZE = 48
EXPECTED_RANGE_COUNT = 41
EXPECTED_JOB_COUNT = 861
EXPECTED_CPU_COUNT = 32
ALLOWED_K = (2.0, 5.0)
EXPECTED_SEED = 20261219
OFFICIAL_CP_BINARY_SHA256 = (
    "91bc60c09eb0f02cd9625b2d342c93f4f7258a61e490ffc0986ed51a2e5c6b80"
)
PILOT_COUNT = 4
MAX_ACTIVE = 32
MIN_FREE_BYTES = 100 * 1024**3
RUNNER_HELPER_NAME = "_lr1964_cp_batch_runner"
CP_OUTPUT_SUFFIXES = (
    "chunkcounts.out",
    "chunklengths.out",
    "EMprobs.out",
    "mutationprobs.out",
    "prop.out",
    "regionchunkcounts.out",
    "regionsquaredchunkcounts.out",
    "samples.out.gz",
)
CP_OUTPUT_FILES = tuple(f"cp.{suffix}" for suffix in CP_OUTPUT_SUFFIXES)
SHA_SUM_FILES = {
    "provenance.json",
    "cp.stdout",
    "status.json",
    *CP_OUTPUT_FILES,
}
RUN_HELP_FLAGS = (
    "--chrom",
    "--start",
    "--end",
    "--fold",
    "--cpu",
    "--output-dir",
    "-n",
    "-M",
    "-k",
    "--seed",
    "--timeout-seconds",
    "--min-free-gib",
    "--max-address-space-gib",
)
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_POLL_SECONDS = 0.25


class BatchError(ValueError):
    """Raised when a batch preflight or dispatch violates the contract."""


class PhaseFailure(BatchError):
    """A failed phase, carrying the shards it accepted before it stopped."""

    def __init__(self, message: str, accepted: Sequence[Mapping[str, Any]]) -> None:
        super().__init__(message)
        self.accepted = tuple(accepted)


def _fail(message: str) -> None:
    raise BatchError(message)


@dataclass(frozen=True)
class Job:
    tag: str
    chromosome: str
    start: int
    end: int
    cpu: int
    output_dir: Path
    parameters_sha256: str
    command_sha256: str
    input_provenance_sha256: str


@dataclass(frozen=True)
class BatchSpec:
    plan_path: Path
    plan_sha256: str
    runner_sha256: str
    parameters: dict[str, Any]
    parameters_sha256: str
    resources: dict[str, Any]
    binary_sha256: str
    cpus: tuple[int, ...]
    jobs: tuple[Job, ...]
    dispatch_dir: Path

    @property
    def job_count(self) -> int:
        return len(self.jobs)


@dataclass(frozen=True)
class Phase:
    name: str
    jobs: tuple[Job, ...]
    limit: int


def _require(condition: bool, message: str) -> None:
    if not condition:
        _fail(message)


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _is_hex64(value: Any) -> bool:
    return isinstance(value, str) and bool(_SHA256_RE.fullmatch(value))


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        _fail(f"cannot hash {path}: {exc}")
    return digest.hexdigest()


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _read_bytes(path: Path, label: str) -> bytes:
    try:
        return path.read_bytes()
    except OSError as exc:
        _fail(f"cannot read {label} {path}: {exc}")


def _read_text(path: Path, label: str) -> str:
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        _fail(f"cannot read {label} {path}: {exc}")


def _load_json_text(text: str, label: str) -> Any:
    try:
        return json.loads(text)
    except json.JSONDecodeError as exc:
        _fail(f"cannot parse {label} as JSON: {exc}")


def _lexists(path: Path, label: str) -> bool:
    try:
        os.lstat(path)
    except FileNotFoundError:
        return False
    except OSError as exc:
        _fail(f"cannot inspect {label} {path}: {exc}")
    return True


def _under(path: Path, base: Path) -> bool:
    try:
        path.relative_to(base)
    except ValueError:
        return False
    return True


def _require_min_free_bytes(resources: Mapping[str, Any]) -> int:
    value = resources.get("min_free_bytes")
    _require(
        _is_int(value) and value >= MIN_FREE_BYTES,
        f"plan resources.min_free_bytes must reserve at least 100 GiB, got {value!r}",
    )
    return int(value)


def _validate_parameters(parameters: Any, label: str) -> None:
    _require(isinstance(parameters, Mapping), f"{label} must be an object")
    ne = parameters.get("ne")
    mutation = parameters.get("mutation")
    chunks = parameters.get("expected_chunks_per_region")
    seed = parameters.get("seed")
    fold = parameters.get("fold")
    _require(_is_number(ne) and float(ne) > 0, f"{label}.ne must be positive")
    _require(
        _is_number(mutation) and 0 < float(mutation) < 1,
        f"{label}.mutation must be in (0, 1)",
    )
    _require(
        _is_number(chunks) and float(chunks) in ALLOWED_K,
        f"{label}.expected_chunks_per_region must be k=2 or k=5, got {chunks!r}",
    )
    _require(
        _is_int(seed) and seed == EXPECTED_SEED,
        f"{label}.seed must be {EXPECTED_SEED}, got {seed!r}",
    )
    _require(fold is True, f"{label}.fold must be true")
    cp_binary_sha = parameters.get("cp_binary_sha256")
    if cp_binary_sha is not None:
        _require(_is_hex64(cp_binary_sha), f"{label}.cp_binary_sha256 is not SHA-256")


def _validate_resources(resources: Any) -> None:
    _require(isinstance(resources, Mapping), "plan resources must be an object")
    timeout = resources.get("timeout_seconds")
    _require(_is_number(timeout) and float(timeout) > 0, "invalid timeout_seconds")
    _require_min_free_bytes(resources)
    max_as = resources.get("max_address_space_bytes")
    _require(
        max_as is None or (_is_int(max_as) and max_as > 0),
        "max_address_space_bytes must be null or a positive integer",
    )


def _expected_ranges() -> tuple[tuple[int, int], ...]:
    return tuple(
        (start, min(start + EXPECTED_RANGE_SIZE - 1, 1964))
        for start in range(1, 1965, EXPECTED_RANGE_SIZE)
    )


def validate_plan_document(
    plan: Mapping[str, Any],
    *,
    plan_path: Path,
    plan_sha256: str,
    runner_sha256: str,
    allowed_cpus: set[int],
) -> BatchSpec:
    plan_path = Path(plan_path)
    _require(plan_path.is_absolute(), "plan path must be absolute")
    _require(plan_path.name == "plan.json", "plan path must end in plan.json")
    _require(_under(plan_path, PLANS_BASE), "plan path must be under cp_shard_v1/plans")
    _require(_is_hex64(plan_sha256), "plan SHA-256 must be 64 lowercase hex chars")
    _require(_is_hex64(runner_sha256), "runner SHA-256 must be 64 lowercase hex chars")
    _require(isinstance(allowed_cpus, set), "allowed CPUs must be a set")
    _require(
        all(_is_int(cpu) and cpu >= 0 for cpu in allowed_cpus),
        "allowed CPUs must be nonnegative integers",
    )
    _require(isinstance(plan, Mapping), "plan must be an object")
    _require(plan.get("schema") == PLAN_SCHEMA, "unexpected plan schema")
    _require(plan.get("dry_run") is False, "production dispatch requires a real plan")
    _require(
        plan.get("provenance_verified") is True,
        "production dispatch requires verified plan provenance",
    )
    _require(plan.get("target") == "all", "plan target must be all")
    _require(
        plan.get("full_all_chromosome_target") is True,
        "plan must explicitly cover all chromosomes",
    )
    chromosomes = plan.get("chromosomes")
    _require(
        isinstance(chromosomes, (list, tuple))
        and len(chromosomes) == len(EXPECTED_CHROMS)
        and set(chromosomes) == set(EXPECTED_CHROMS),
        "plan must contain exactly the 21 canonical chromosomes",
    )
    _require(plan.get("job_count") == EXPECTED_JOB_COUNT, "plan job_count must be 861")
    _require(
        plan.get("range_size") == EXPECTED_RANGE_SIZE,
        "plan range_size must be 48",
    )
    _require(
        plan.get("range_count_per_chromosome") == EXPECTED_RANGE_COUNT,
        "plan must have 41 ranges per chromosome",
    )
    _require(plan.get("cohort_recipients") == 1964, "plan cohort must be 1964")
    _require(plan.get("fold_requested") is True, "plan must request fold")
    _require(
        plan.get("cpu_assignment") == "round_robin_by_job_order",
        "plan CPU assignment must be round_robin_by_job_order",
    )
    parameters = plan.get("parameters")
    _validate_parameters(parameters, "plan.parameters")
    _require(
        _is_hex64(plan.get("parameters_sha256")),
        "plan.parameters_sha256 is not SHA-256",
    )
    binary = plan.get("cp_binary")
    _require(isinstance(binary, Mapping), "plan.cp_binary must be an object")
    _require(_is_hex64(binary.get("sha256")), "plan CP binary SHA is not SHA-256")
    _require(
        parameters.get("cp_binary_sha256") == binary.get("sha256"),
        "plan parameters and plan CP binary disagree",
    )
    _validate_resources(plan.get("resources"))

    cpus = plan.get("cpus")
    _require(isinstance(cpus, list), "plan.cpus must be a list")
    _require(len(cpus) == EXPECTED_CPU_COUNT, "plan must have exactly 32 CPUs")
    _require(
        all(_is_int(cpu) and cpu >= 0 for cpu in cpus),
        "plan CPUs must be nonnegative integers",
    )
    _require(len(set(cpus)) == len(cpus), "plan CPUs must be unique")
    _require(all(cpu in allowed_cpus for cpu in cpus), "plan CPU is outside process affinity")

    input_provenances = plan.get("input_provenances")
    _require(
        isinstance(input_provenances, Mapping)
        and set(input_provenances) == set(EXPECTED_CHROMS),
        "plan must carry input provenance for all 21 chromosomes",
    )

    raw_jobs = plan.get("jobs")
    _require(isinstance(raw_jobs, list), "plan.jobs must be a list")
    _require(len(raw_jobs) == EXPECTED_JOB_COUNT, "plan jobs length must be 861")
    expected_ranges = _expected_ranges()
    by_chrom: dict[str, list[tuple[int, int]]] = {
        chrom: [] for chrom in EXPECTED_CHROMS
    }
    seen_tags: set[str] = set()
    seen_outputs: set[Path] = set()
    jobs: list[Job] = []
    for index, raw in enumerate(raw_jobs):
        _require(isinstance(raw, Mapping), f"job {index} must be an object")
        chrom = raw.get("chromosome")
        _require(chrom in EXPECTED_CHROMS, f"job {index} chromosome is invalid")
        rng = raw.get("recipient_range")
        _require(
            isinstance(rng, (list, tuple))
            and len(rng) == 2
            and all(_is_int(value) for value in rng),
            f"job {index} recipient_range is invalid",
        )
        start, end = int(rng[0]), int(rng[1])
        _require(1 <= start <= end <= 1964, f"job {index} range is invalid")
        _require(
            raw.get("recipient_count") == end - start + 1,
            f"job {index} recipient_count disagrees with range",
        )
        tag = f"{chrom}:{start:04d}-{end:04d}"
        _require(raw.get("tag") == tag, f"job {index} tag is invalid")
        _require(tag not in seen_tags, f"duplicate job tag: {tag}")
        seen_tags.add(tag)
        cpu = raw.get("cpu")
        _require(_is_int(cpu), f"job {tag} cpu is invalid")
        _require(cpu == cpus[index % len(cpus)], f"job {tag} breaks CPU round-robin")
        output = raw.get("output_dir")
        _require(isinstance(output, str), f"job {tag} output_dir is not a string")
        output_path = Path(output)
        _require(output_path.is_absolute(), f"job {tag} output_dir is not absolute")
        _require(".." not in output_path.parts, f"job {tag} output_dir contains ..")
        _require(_under(output_path, RUNS_BASE), f"job {tag} output is outside runs")
        _require(output_path != RUNS_BASE, f"job {tag} output must be below runs")
        _require(output_path not in seen_outputs, f"duplicate output path: {output_path}")
        seen_outputs.add(output_path)
        job_parameters = raw.get("parameters")
        _validate_parameters(job_parameters, f"job {tag}.parameters")
        for key in ("ne", "mutation", "expected_chunks_per_region", "seed", "fold"):
            _require(
                job_parameters.get(key) == parameters.get(key),
                f"job {tag} mixes parameter {key}",
            )
        _require(
            raw.get("parameters_sha256") == plan.get("parameters_sha256"),
            f"job {tag} mixes parameters_sha256",
        )
        _require(raw.get("fold_requested") is True, f"job {tag} must request fold")
        cp_argv = raw.get("cp_argv")
        _require(
            isinstance(cp_argv, (list, tuple))
            and all(isinstance(token, str) for token in cp_argv),
            f"job {tag} cp_argv is invalid",
        )
        _require("-fold" in cp_argv and "-foldU" not in cp_argv, f"job {tag} fold argv is invalid")
        _require(_is_hex64(raw.get("command_sha256")), f"job {tag} command SHA is invalid")
        _require(
            _is_hex64(raw.get("input_provenance_sha256")),
            f"job {tag} input provenance SHA is invalid",
        )
        _require(raw.get("status") == "pending", f"job {tag} is not pending")
        jobs.append(
            Job(
                tag=tag,
                chromosome=chrom,
                start=start,
                end=end,
                cpu=int(cpu),
                output_dir=output_path,
                parameters_sha256=raw["parameters_sha256"],
                command_sha256=raw["command_sha256"],
                input_provenance_sha256=raw["input_provenance_sha256"],
            )
        )
        by_chrom[chrom].append((start, end))

    for chrom in EXPECTED_CHROMS:
        _require(
            sorted(by_chrom[chrom]) == list(expected_ranges),
            f"{chrom} does not cover 1..1964 exactly with 48-scaled ranges",
        )
    _require(
        sum(1 for job in jobs if job.chromosome[-1] == "D") == 287
        and sum(1 for job in jobs if job.chromosome[-1] == "A") == 287
        and sum(1 for job in jobs if job.chromosome[-1] == "B") == 287,
        "each subgenome must have 287 jobs",
    )
    return BatchSpec(
        plan_path=plan_path,
        plan_sha256=plan_sha256,
        runner_sha256=runner_sha256,
        parameters=dict(parameters),
        parameters_sha256=plan["parameters_sha256"],
        resources=dict(plan["resources"]),
        binary_sha256=binary["sha256"],
        cpus=tuple(cpus),
        jobs=tuple(jobs),
        dispatch_dir=DISPATCH_BASE / plan_sha256,
    )


def build_phases(jobs: Sequence[Job]) -> tuple[Phase, ...]:
    by_sg: dict[str, list[Job]] = {sg: [] for sg in SUBGENOME_ORDER}
    for job in jobs:
        _require(job.chromosome[-1] in by_sg, f"invalid job chromosome: {job.chromosome}")
        by_sg[job.chromosome[-1]].append(job)
    _require(len(by_sg["D"]) >= PILOT_COUNT, "D group is too small for the pilot")
    return (
        Phase("D-pilot", tuple(by_sg["D"][:PILOT_COUNT]), PILOT_COUNT),
        Phase("D", tuple(by_sg["D"][PILOT_COUNT:]), MAX_ACTIVE),
        Phase("A", tuple(by_sg["A"]), MAX_ACTIVE),
        Phase("B", tuple(by_sg["B"]), MAX_ACTIVE),
    )


def _cp_number(value: Any) -> str:
    number = float(value)
    if number == int(number):
        return str(int(number))
    return repr(number)


def _gib_value(byte_count: int) -> str:
    return _cp_number(byte_count / 1024**3)


def build_runner_command(job: Job, spec: BatchSpec) -> list[str]:
    resources = spec.resources
    max_as = resources.get("max_address_space_bytes")
    return [
        str(PYTHON),
        "-B",
        str(RUNNER),
        "run",
        "--chrom",
        job.chromosome,
        "--start",
        str(job.start),
        "--end",
        str(job.end),
        "--fold",
        "--cpu",
        str(job.cpu),
        "-n",
        _cp_number(spec.parameters["ne"]),
        "-M",
        _cp_number(spec.parameters["mutation"]),
        "-k",
        _cp_number(spec.parameters["expected_chunks_per_region"]),
        "--seed",
        str(spec.parameters["seed"]),
        "--output-dir",
        str(job.output_dir),
        "--timeout-seconds",
        _cp_number(resources["timeout_seconds"]),
        "--min-free-gib",
        _gib_value(resources["min_free_bytes"]),
        "--max-address-space-gib",
        "0" if max_as is None else _gib_value(max_as),
    ]


def validate_status_document(status: Mapping[str, Any], job: Job, spec: BatchSpec) -> None:
    _require(isinstance(status, Mapping), f"{job.tag} status is not an object")
    _require(status.get("schema") == SHARD_SCHEMA, f"{job.tag} status schema is invalid")
    _require(status.get("dry_run") is False, f"{job.tag} status is a dry run")
    _require(status.get("status") == "complete", f"{job.tag} is not complete")
    for key in (
        "validated",
        "runtime_verified",
        "self_exclusion_runtime_verified",
        "empar_runtime_verified",
        "input_unchanged_after_run",
        "fold_requested",
        "fold_used",
        "fold_runtime_verified",
        "all_vs_all",
    ):
        _require(status.get(key) is True, f"{job.tag} status field {key} is not true")
    for key in ("haploid_flag", "donor_file", "unlinked_flag"):
        _require(status.get(key) is False, f"{job.tag} status field {key} is not false")
    for key in ("timed_out", "disk_reserve_hit", "launch_skipped"):
        _require(status.get(key) is False, f"{job.tag} status field {key} is not false")
    _require(status.get("exit_code") == 0, f"{job.tag} exit_code is not zero")
    _require(status.get("launch_error") is None, f"{job.tag} launch_error is present")
    _require(status.get("chromosome") == job.chromosome, f"{job.tag} chromosome mismatch")
    _require(
        status.get("recipient_range") == [job.start, job.end],
        f"{job.tag} recipient range mismatch",
    )
    _require(
        status.get("recipient_count") == job.end - job.start + 1,
        f"{job.tag} recipient count mismatch",
    )
    _require(status.get("output_dir") == str(job.output_dir), f"{job.tag} output dir mismatch")
    _require(status.get("cpu") == job.cpu, f"{job.tag} CPU mismatch")
    _require(
        status.get("parameters_sha256") == job.parameters_sha256,
        f"{job.tag} parameters SHA mismatch",
    )
    _require(
        status.get("runner_sha256") == spec.runner_sha256,
        f"{job.tag} runner SHA mismatch",
    )
    _require(
        status.get("input_provenance_sha256") == job.input_provenance_sha256,
        f"{job.tag} input provenance SHA mismatch",
    )
    _require(
        status.get("command_sha256") == job.command_sha256,
        f"{job.tag} command SHA mismatch",
    )
    fold_line = status.get("fold_log_line")
    _require(
        isinstance(fold_line, str) and "Using exact block-fold" in fold_line,
        f"{job.tag} lacks fold log evidence",
    )
    _require(
        isinstance(status.get("log_sha256"), str) and _is_hex64(status["log_sha256"]),
        f"{job.tag} log SHA is invalid",
    )
    _require(
        isinstance(status.get("provenance_manifest_sha256"), str)
        and _is_hex64(status["provenance_manifest_sha256"]),
        f"{job.tag} provenance manifest SHA is invalid",
    )
    binary = status.get("cp_binary")
    _require(
        isinstance(binary, Mapping) and binary.get("sha256") == spec.binary_sha256,
        f"{job.tag} CP binary SHA mismatch",
    )
    _require(status.get("resources") == spec.resources, f"{job.tag} resource settings mismatch")
    status_parameters = status.get("parameters")
    _require(isinstance(status_parameters, Mapping), f"{job.tag} parameters are missing")
    for key in ("ne", "mutation", "expected_chunks_per_region", "seed", "fold"):
        _require(
            status_parameters.get(key) == spec.parameters.get(key),
            f"{job.tag} parameters differ from plan for {key}",
        )
    output_hashes = status.get("output_sha256")
    _require(isinstance(output_hashes, Mapping), f"{job.tag} output hashes are missing")
    _require(
        set(output_hashes) == set(CP_OUTPUT_FILES),
        f"{job.tag} output hash key set is incomplete",
    )
    _require(
        all(isinstance(value, str) and _is_hex64(value) for value in output_hashes.values()),
        f"{job.tag} output hashes are invalid",
    )
    _require(
        status.get("cp_output_file_count") == len(CP_OUTPUT_FILES),
        f"{job.tag} output file count mismatch",
    )


def parse_sha256sums(text: str) -> dict[str, str]:
    entries: dict[str, str] = {}
    for line in text.splitlines():
        if not line:
            continue
        digest, separator, name = line.partition("  ")
        _require(bool(separator), "malformed SHA256SUMS line")
        _require(bool(_SHA256_RE.fullmatch(digest)), "malformed SHA256SUMS digest")
        _require("/" not in name and name not in ("", ".", ".."), "unsafe SHA256SUMS filename")
        _require(name not in entries, f"duplicate SHA256SUMS entry: {name}")
        entries[name] = digest
    return entries


def _require_regular_owned_file(
    path: Path,
    label: str,
    *,
    private: bool = False,
) -> None:
    try:
        stat_result = os.lstat(path)
        resolved = path.resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        _fail(f"cannot inspect {label} {path}: {exc}")
    _require(stat.S_ISREG(stat_result.st_mode), f"{label} is not a regular file: {path}")
    _require(not stat.S_ISLNK(stat_result.st_mode), f"{label} is a symlink: {path}")
    _require(
        (stat_result.st_uid, stat_result.st_gid) == (EXPECTED_UID, EXPECTED_GID),
        f"{label} has unexpected ownership: {path}",
    )
    _require(resolved == path, f"{label} resolves through a symlink: {path}")
    if private:
        _require(
            not (stat_result.st_mode & 0o022),
            f"{label} is group/world writable: {path}",
        )


def _require_private_directory(path: Path, label: str) -> None:
    try:
        stat_result = os.lstat(path)
        resolved = path.resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        _fail(f"cannot inspect {label} {path}: {exc}")
    _require(
        stat.S_ISDIR(stat_result.st_mode) and not stat.S_ISLNK(stat_result.st_mode),
        f"{label} is not a real directory: {path}",
    )
    _require(
        (stat_result.st_uid, stat_result.st_gid) == (EXPECTED_UID, EXPECTED_GID),
        f"{label} has unexpected ownership: {path}",
    )
    _require(not (stat_result.st_mode & 0o022), f"{label} is group/world writable: {path}")
    _require(resolved == path, f"{label} resolves through a symlink: {path}")


def verify_shard_artifacts(job: Job, spec: BatchSpec, status: Mapping[str, Any]) -> str:
    output_dir = job.output_dir
    sums_path = output_dir / "SHA256SUMS"
    _require_regular_owned_file(sums_path, f"{job.tag} SHA256SUMS")
    sums = parse_sha256sums(_read_text(sums_path, f"{job.tag} SHA256SUMS"))
    _require(set(sums) == SHA_SUM_FILES, f"{job.tag} SHA256SUMS file set differs from runner contract")
    actual: dict[str, str] = {}
    for name in sorted(SHA_SUM_FILES):
        path = output_dir / name
        _require_regular_owned_file(path, f"{job.tag} {name}")
        try:
            digest = _sha256_file(path)
        except OSError as exc:
            _fail(f"cannot hash {job.tag} {name}: {exc}")
        _require(digest == sums[name], f"{job.tag} {name} hash mismatch")
        actual[name] = digest
    output_hashes = status.get("output_sha256")
    _require(isinstance(output_hashes, Mapping), f"{job.tag} output hashes are missing")
    for name in CP_OUTPUT_FILES:
        _require(
            output_hashes.get(name) == actual[name],
            f"{job.tag} {name} differs from status output_sha256",
        )
    _require(status.get("log_sha256") == actual["cp.stdout"], f"{job.tag} log hash mismatch")
    _require(
        status.get("provenance_manifest_sha256") == actual["provenance.json"],
        f"{job.tag} provenance hash mismatch",
    )
    return actual["status.json"]


def _verify_shared_root() -> None:
    _require(RUN_ROOT.is_absolute(), "shared root must be absolute")
    _require_private_directory(RUN_ROOT, "shared root")


def _verify_plan_file(plan_path: Path) -> None:
    _require(plan_path.is_absolute(), "plan path must be absolute")
    _require(plan_path.name == "plan.json", "plan path must end in plan.json")
    _require(_under(plan_path, PLANS_BASE), "plan path must be under cp_shard_v1/plans")
    _require_regular_owned_file(plan_path, "production plan", private=True)
    _require_private_directory(plan_path.parent, "production plan directory")


def _verify_plan_checksum(plan_path: Path, plan_sha256: str) -> None:
    sums_path = plan_path.parent / "SHA256SUMS"
    _require_regular_owned_file(sums_path, "production plan SHA256SUMS", private=True)
    sums = parse_sha256sums(_read_text(sums_path, "production plan SHA256SUMS"))
    _require(
        set(sums) == {"plan.json"},
        "production plan SHA256SUMS must contain exactly plan.json",
    )
    _require(
        sums["plan.json"] == plan_sha256,
        "production plan SHA256SUMS disagrees with the explicit plan SHA-256",
    )


def _scanned_plan_files() -> tuple[Path, ...]:
    _require_private_directory(PLANS_BASE, "production plan base")
    plans: list[Path] = []
    try:
        with os.scandir(PLANS_BASE) as entries:
            for entry in entries:
                entry_path = Path(entry.path)
                try:
                    entry_stat = os.lstat(entry_path)
                except OSError as exc:
                    _fail(f"cannot inspect plan candidate {entry_path}: {exc}")
                if not stat.S_ISDIR(entry_stat.st_mode) or stat.S_ISLNK(entry_stat.st_mode):
                    continue
                candidate = entry_path / "plan.json"
                if _lexists(candidate, "production plan"):
                    plans.append(candidate)
    except OSError as exc:
        _fail(f"cannot enumerate production plans in {PLANS_BASE}: {exc}")
    return tuple(sorted(plans))


def _verify_single_plan(plan_path: Path) -> None:
    plans = _scanned_plan_files()
    _require(
        len(plans) == 1,
        (
            "production accepts exactly one GPT-approved plan; "
            f"found {len(plans)} plan files under {PLANS_BASE}"
        ),
    )
    _require(plans[0] == plan_path, "explicit plan is not the sole GPT-approved plan")


def _load_runner_helper() -> Any:
    inserted_path = False
    previous_bytecode_setting = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        runner_dir = str(RUNNER.parent)
        if runner_dir not in sys.path:
            sys.path.insert(0, runner_dir)
            inserted_path = True
        module_spec = importlib.util.spec_from_file_location(RUNNER_HELPER_NAME, RUNNER)
        if module_spec is None or module_spec.loader is None:
            _fail(f"cannot load fixed runner helper: {RUNNER}")
        module = importlib.util.module_from_spec(module_spec)
        sys.modules[RUNNER_HELPER_NAME] = module
        try:
            module_spec.loader.exec_module(module)
        except Exception:
            sys.modules.pop(RUNNER_HELPER_NAME, None)
            raise
        module_file = getattr(module, "__file__", None)
        if module_file is None:
            _fail(f"fixed runner helper did not expose a source path: {RUNNER}")
        resolved_runner = RUNNER.resolve(strict=True)
        if Path(module_file).resolve(strict=True) != resolved_runner:
            _fail(f"loaded runner helper does not resolve to {RUNNER}")
        return module
    except BatchError:
        raise
    except Exception as exc:
        raise BatchError(f"cannot load fixed runner helper {RUNNER}: {exc}") from exc
    finally:
        if inserted_path and runner_dir in sys.path:
            sys.path.remove(runner_dir)
        sys.dont_write_bytecode = previous_bytecode_setting


def _verify_plan_against_runner(spec: BatchSpec, *, helper: Any = None) -> None:
    try:
        runner_helper = _load_runner_helper() if helper is None else helper
        binary = runner_helper.load_cp_binary()
        _require(isinstance(binary, Mapping), "runner returned an invalid CP binary record")
        _require(
            binary.get("sha256") == OFFICIAL_CP_BINARY_SHA256,
            "official ChromoPainter binary SHA-256 is not 91bc60c0",
        )
        _require(
            binary.get("sha256") == spec.binary_sha256,
            "plan CP binary SHA-256 differs from the official binary",
        )
        _require(
            binary.get("fold_supported") is True,
            "official ChromoPainter binary lacks verified fold support markers",
        )
        parameters = spec.parameters
        runner_parameters = runner_helper.Parameters(
            ne=parameters["ne"],
            mutation=parameters["mutation"],
            region_chunks=parameters["expected_chunks_per_region"],
            seed=parameters["seed"],
            fold=parameters["fold"],
        )
        _require(
            runner_parameters.sha256() == spec.parameters_sha256,
            "plan parameters_sha256 is not the canonical runner parameter hash",
        )
        _require(
            runner_parameters.as_dict() == spec.parameters,
            "plan parameters differ from the runner's complete parameter envelope",
        )
        _require(
            spec.plan_path.parent
            == runner_helper.default_plan_dir(
                "all", EXPECTED_RANGE_SIZE, runner_parameters
            ),
            "production plan path is not the canonical runner plan directory",
        )
        for job in spec.jobs:
            expected_output = runner_helper.default_shard_output_dir(
                job.chromosome,
                job.start,
                job.end,
                runner_parameters,
            )
            _require(
                job.output_dir == expected_output,
                f"{job.tag} output_dir is not the canonical runner shard path",
            )
            input_dir = runner_helper.CP_INPUT_BASE / job.chromosome
            cp_argv = runner_helper.build_cp_argv(
                job.chromosome,
                input_dir,
                expected_output / "cp",
                job.start,
                job.end,
                runner_parameters,
                fold=True,
            )
            command = runner_helper.full_command(cp_argv, cpu=job.cpu)
            expected_command_sha = runner_helper._json_sha256(command)
            _require(
                job.command_sha256 == expected_command_sha,
                f"{job.tag} command SHA-256 is not the canonical runner command hash",
            )
    except BatchError:
        raise
    except Exception as exc:
        raise BatchError(f"runner verification failed: {exc}") from exc


def _verify_runner_file(runner_sha256: str) -> None:
    _require(RUNNER.is_absolute(), "runner path must be absolute")
    _require_regular_owned_file(RUNNER, "runner", private=True)
    _require(_sha256_file(RUNNER) == runner_sha256, "runner SHA-256 mismatch")
    _require(PYTHON.is_file(), f"fixed Python interpreter is missing: {PYTHON}")
    _require(os.access(PYTHON, os.X_OK), f"fixed Python interpreter is not executable: {PYTHON}")


def _check_output_path_absent(path: Path) -> None:
    _require(_under(path, RUNS_BASE), f"output path is outside runs: {path}")
    _require(
        not _lexists(path, "planned output path"),
        f"refusing to read or reuse existing output: {path}",
    )
    current = path
    while current != RUN_ROOT:
        if _lexists(current, "output path component"):
            _require(
                not os.path.islink(current),
                f"output path has a symlink component: {current}",
            )
        current = current.parent


def _check_dispatch_available(spec: BatchSpec) -> None:
    _require(spec.dispatch_dir == DISPATCH_BASE / spec.plan_sha256, "dispatch path mismatch")
    if _lexists(DISPATCH_BASE, "dispatch base"):
        _require_private_directory(DISPATCH_BASE, "dispatch base")
    _require(
        not _lexists(spec.dispatch_dir, "dispatch directory"),
        f"dispatch already claimed; refusing to reuse: {spec.dispatch_dir}",
    )


def _check_disk_reserve() -> None:
    try:
        free = shutil.disk_usage(RUN_ROOT).free
    except OSError as exc:
        _fail(f"cannot inspect free space for {RUN_ROOT}: {exc}")
    _require(free >= MIN_FREE_BYTES, f"free space below 100 GiB reserve: {free}")


def check_runner_interface() -> None:
    environment = os.environ.copy()
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        completed = subprocess.run(
            [str(PYTHON), "-B", str(RUNNER), "run", "--help"],
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=environment,
            check=False,
            timeout=60,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        _fail(f"cannot inspect fixed runner run interface: {exc}")
    _require(completed.returncode == 0, "fixed runner run --help failed")
    help_text = f"{completed.stdout}\n{completed.stderr}"
    missing = [flag for flag in RUN_HELP_FLAGS if flag not in help_text]
    _require(not missing, f"fixed runner run interface lacks {missing}")


def preflight(plan_path: str, plan_sha256: str, runner_sha256: str) -> BatchSpec:
    _verify_shared_root()
    plan = Path(plan_path)
    _verify_plan_file(plan)
    _verify_single_plan(plan)
    plan_bytes = _read_bytes(plan, "production plan")
    _require(_sha256_bytes(plan_bytes) == plan_sha256, "production plan SHA-256 mismatch")
    _verify_plan_checksum(plan, plan_sha256)
    _verify_runner_file(runner_sha256)
    try:
        allowed_cpus = set(os.sched_getaffinity(0))
    except (AttributeError, OSError) as exc:
        _fail(f"cannot read process CPU affinity: {exc}")
    try:
        plan_document = json.loads(plan_bytes.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"cannot parse production plan JSON: {exc}")
    spec = validate_plan_document(
        plan_document,
        plan_path=plan,
        plan_sha256=plan_sha256,
        runner_sha256=runner_sha256,
        allowed_cpus=allowed_cpus,
    )
    _verify_plan_against_runner(spec)
    _check_plan_resource_headroom(spec)
    _check_disk_reserve()
    for job in spec.jobs:
        _check_output_path_absent(job.output_dir)
    _check_dispatch_available(spec)
    check_runner_interface()
    _verify_runner_file(runner_sha256)
    return spec


def _check_plan_resource_headroom(spec: BatchSpec) -> None:
    _require_min_free_bytes(spec.resources)
    _require(
        _is_number(spec.resources.get("timeout_seconds"))
        and float(spec.resources["timeout_seconds"]) > 0,
        "plan timeout is invalid",
    )
    _require(
        spec.resources.get("max_address_space_bytes") is None
        or (
            _is_int(spec.resources.get("max_address_space_bytes"))
            and spec.resources["max_address_space_bytes"] > 0
        ),
        "plan maximum address space is invalid",
    )


def build_summary(spec: BatchSpec, *, action: str, dry_run: bool) -> dict[str, Any]:
    phases = build_phases(spec.jobs)
    return {
        "action": action,
        "dry_run": dry_run,
        "ok": True,
        "plan": str(spec.plan_path),
        "plan_sha256": spec.plan_sha256,
        "parameters_sha256": spec.parameters_sha256,
        "runner": str(RUNNER),
        "runner_sha256": spec.runner_sha256,
        "range_size": EXPECTED_RANGE_SIZE,
        "parameters": {
            "ne": spec.parameters["ne"],
            "mutation": spec.parameters["mutation"],
            "expected_chunks_per_region": spec.parameters["expected_chunks_per_region"],
            "seed": spec.parameters["seed"],
            "fold": spec.parameters["fold"],
        },
        "cpus": list(spec.cpus),
        "job_count": spec.job_count,
        "phases": [
            {"name": phase.name, "limit": phase.limit, "jobs": len(phase.jobs)}
            for phase in phases
        ],
        "pilot": [
            {
                "tag": job.tag,
                "cpu": job.cpu,
                "output_dir": str(job.output_dir),
            }
            for job in phases[0].jobs
        ],
        "dispatch_dir": str(spec.dispatch_dir),
        "min_free_bytes": MIN_FREE_BYTES,
    }


def claim_dispatch_dir(spec: BatchSpec) -> Path:
    _require(spec.dispatch_dir.parent == DISPATCH_BASE, "dispatch path is not under dispatch_v1")
    try:
        DISPATCH_BASE.mkdir(mode=0o700, parents=True, exist_ok=True)
        spec.dispatch_dir.mkdir(mode=0o700, exist_ok=False)
    except FileExistsError as exc:
        raise BatchError(
            f"dispatch already claimed; refusing more than one controller: {spec.dispatch_dir}"
        ) from exc
    except OSError as exc:
        raise BatchError(f"cannot claim dispatch directory: {exc}") from exc
    try:
        stat_result = os.lstat(spec.dispatch_dir)
    except OSError as exc:
        raise BatchError(f"cannot inspect claimed dispatch directory: {exc}") from exc
    _require(
        stat.S_ISDIR(stat_result.st_mode)
        and not stat.S_ISLNK(stat_result.st_mode)
        and (stat_result.st_uid, stat_result.st_gid) == (EXPECTED_UID, EXPECTED_GID),
        "claimed dispatch directory has unexpected identity",
    )
    return spec.dispatch_dir


def _emit(handle, event: Mapping[str, Any]) -> None:
    handle.write(json.dumps(event, sort_keys=True, ensure_ascii=False) + "\n")
    handle.flush()


def _install_signals(stop: dict[str, Any]) -> dict[int, Any]:
    previous: dict[int, Any] = {}

    def handler(signum, _frame):
        stop["requested"] = True
        stop["signal"] = signum

    for signum in (signal.SIGINT, signal.SIGTERM):
        previous[signum] = signal.getsignal(signum)
        signal.signal(signum, handler)
    previous[signal.SIGHUP] = signal.getsignal(signal.SIGHUP)
    signal.signal(signal.SIGHUP, signal.SIG_IGN)
    return previous


def _restore_signals(previous: Mapping[int, Any]) -> None:
    for signum, handler in previous.items():
        signal.signal(signum, handler)


def _runner_environment() -> dict[str, str]:
    environment = os.environ.copy()
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    return environment


def _safe_log_name(tag: str) -> str:
    return tag.replace(":", "__").replace("/", "_")


def _launch(spec: BatchSpec, job: Job) -> tuple[subprocess.Popen, Any]:
    log_path = spec.dispatch_dir / "logs" / f"{_safe_log_name(job.tag)}.log"
    try:
        log_handle = log_path.open("xb")
    except FileExistsError as exc:
        raise BatchError(f"runner log already exists: {log_path}") from exc
    except OSError as exc:
        raise BatchError(f"cannot create runner log: {log_path}: {exc}") from exc
    command = build_runner_command(job, spec)
    try:
        process = subprocess.Popen(
            command,
            cwd=str(RUN_ROOT),
            env=_runner_environment(),
            stdin=subprocess.DEVNULL,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            close_fds=True,
            start_new_session=True,
        )
    except OSError as exc:
        log_handle.close()
        raise BatchError(f"cannot launch runner for {job.tag}: {exc}") from exc
    return process, log_handle


def _load_status(job: Job) -> Mapping[str, Any]:
    path = job.output_dir / "status.json"
    try:
        _require_regular_owned_file(path, f"{job.tag} status.json")
        value = _load_json_text(
            _read_text(path, f"{job.tag} status.json"),
            f"{job.tag} status",
        )
    except BatchError:
        raise
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise BatchError(f"cannot read {job.tag} status: {exc}") from exc
    _require(isinstance(value, Mapping), f"{job.tag} status is not an object")
    return value


def _accept_job(job: Job, spec: BatchSpec) -> str:
    try:
        status = _load_status(job)
        validate_status_document(status, job, spec)
        return verify_shard_artifacts(job, spec, status)
    except BatchError:
        raise
    except (OSError, UnicodeError, json.JSONDecodeError, KeyError, TypeError, ValueError) as exc:
        raise BatchError(f"{job.tag} acceptance failed: {exc}") from exc


def _run_phase(
    spec: BatchSpec,
    phase: Phase,
    events: Any,
    stop: Mapping[str, Any],
) -> list[dict[str, Any]]:
    pending = list(phase.jobs)
    active: dict[int, dict[str, Any]] = {}
    active_cpus: set[int] = set()
    failure: str | None = None
    accepted: list[dict[str, Any]] = []
    while pending or active:
        if failure is None and stop.get("requested") is True:
            failure = f"signal {stop.get('signal')}; new dispatch stopped"
        while (
            failure is None
            and stop.get("requested") is not True
            and len(active) < phase.limit
        ):
            index = next(
                (i for i, job in enumerate(pending) if job.cpu not in active_cpus),
                None,
            )
            if index is None:
                break
            job = pending[index]
            try:
                _check_disk_reserve()
                _require(_sha256_file(RUNNER) == spec.runner_sha256, "runner SHA changed since preflight")
                _require(
                    not _lexists(job.output_dir, "job output"),
                    f"job output appeared before launch: {job.output_dir}",
                )
            except (BatchError, OSError) as exc:
                failure = f"{job.tag} pre-launch failed: {exc}"
                break
            try:
                process, log_handle = _launch(spec, job)
            except (BatchError, OSError) as exc:
                failure = str(exc)
                break
            pending.pop(index)
            active[process.pid] = {
                "process": process,
                "job": job,
                "log_handle": log_handle,
            }
            active_cpus.add(job.cpu)
            _emit(
                events,
                {
                    "event": "launch",
                    "job": job.tag,
                    "cpu": job.cpu,
                    "pid": process.pid,
                    "output_dir": str(job.output_dir),
                },
            )
        progressed = False
        for pid, record in list(active.items()):
            process = record["process"]
            returncode = process.poll()
            if returncode is None:
                continue
            progressed = True
            job = record["job"]
            log_handle = record["log_handle"]
            try:
                log_handle.close()
            except OSError as exc:
                if failure is None:
                    failure = f"{job.tag} log close failed: {exc}"
            del active[pid]
            active_cpus.discard(job.cpu)
            _emit(
                events,
                {
                    "event": "exit",
                    "job": job.tag,
                    "cpu": job.cpu,
                    "pid": pid,
                    "exit_code": returncode,
                    "log": str(spec.dispatch_dir / "logs" / f"{_safe_log_name(job.tag)}.log"),
                },
            )
            if returncode != 0:
                if failure is None:
                    failure = f"{job.tag} runner exited {returncode}; no new dispatch"
                continue
            try:
                status_sha = _accept_job(job, spec)
            except (BatchError, OSError) as exc:
                if failure is None:
                    failure = f"{job.tag} acceptance failed: {exc}; no new dispatch"
                continue
            accepted.append({"job": job.tag, "status_sha256": status_sha})
            _emit(
                events,
                {
                    "event": "accepted",
                    "job": job.tag,
                    "cpu": job.cpu,
                    "status_sha256": status_sha,
                },
            )
        if failure is not None and not active:
            break
        if not progressed:
            time.sleep(_POLL_SECONDS)
    if failure is not None:
        _emit(
            events,
            {
                "event": "phase_failed",
                "phase": phase.name,
                "error": failure,
                "accepted": len(accepted),
            },
        )
        raise PhaseFailure(failure, accepted)
    _require(
        not pending and not active and len(accepted) == len(phase.jobs),
        f"phase {phase.name} did not finish all jobs",
    )
    _emit(events, {"event": "phase_complete", "phase": phase.name, "jobs": len(accepted)})
    return accepted


def run_batch(spec: BatchSpec) -> dict[str, Any]:
    claim_dispatch_dir(spec)
    logs_dir = spec.dispatch_dir / "logs"
    try:
        logs_dir.mkdir(mode=0o700)
        events_path = spec.dispatch_dir / "events.jsonl"
        events = events_path.open("x", encoding="utf-8")
    except (FileExistsError, OSError) as exc:
        raise BatchError(f"cannot initialise dispatch logs: {exc}") from exc
    stop: dict[str, Any] = {"requested": False, "signal": None}
    previous = _install_signals(stop)
    accepted_total = 0
    try:
        _emit(
            events,
            {
                "event": "batch_start",
                "plan": str(spec.plan_path),
                "plan_sha256": spec.plan_sha256,
                "parameters_sha256": spec.parameters_sha256,
                "runner": str(RUNNER),
                "runner_sha256": spec.runner_sha256,
                "jobs": spec.job_count,
            },
        )
        for phase in build_phases(spec.jobs):
            _emit(
                events,
                {
                    "event": "phase_start",
                    "phase": phase.name,
                    "limit": phase.limit,
                    "jobs": len(phase.jobs),
                },
            )
            try:
                accepted_total += len(_run_phase(spec, phase, events, stop))
            except PhaseFailure as exc:
                accepted_total += len(exc.accepted)
                raise
        _emit(
            events,
            {
                "event": "batch_complete",
                "accepted": accepted_total,
                "jobs": spec.job_count,
            },
        )
        result = {
            "status": "complete",
            "accepted": accepted_total,
            "result": "all planned shards accepted",
            "events": str(events_path),
        }
    except BatchError as exc:
        _emit(events, {"event": "batch_failed", "error": str(exc), "accepted": accepted_total})
        raise
    finally:
        events.close()
        _restore_signals(previous)
    return result


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Fail-closed D->A->B dispatcher for an existing 1964-LR CP plan; "
            "this program never executes plan.json command fields."
        ),
        allow_abbrev=False,
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (
        ("precheck", "validate the plan, runner contract, resources, and output absence; write nothing"),
        ("run", "claim the dispatch directory and run the plan"),
    ):
        sub = subparsers.add_parser(name, help=help_text)
        sub.add_argument("--plan", required=True, help="existing absolute plan.json under cp_shard_v1/plans")
        sub.add_argument("--plan-sha256", required=True, help="explicit trusted plan.json SHA-256")
        sub.add_argument("--runner-sha256", required=True, help="explicit trusted fixed runner SHA-256")
        if name == "run":
            sub.add_argument("--dry-run", action="store_true", help="validate and report without claiming or launching")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        spec = preflight(args.plan, args.plan_sha256, args.runner_sha256)
        if args.command == "precheck":
            print(json.dumps(build_summary(spec, action="precheck", dry_run=False), sort_keys=True))
            return 0
        if args.dry_run:
            print(json.dumps(build_summary(spec, action="run", dry_run=True), sort_keys=True))
            return 0
        result = run_batch(spec)
        payload = build_summary(spec, action="run", dry_run=False)
        payload.update(result)
        print(json.dumps(payload, sort_keys=True))
        return 0
    except BatchError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
