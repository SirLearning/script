#!/usr/bin/env python3
"""Single-shard and production-plan runner for the 1964-LR ChromoPainter input.

The runner is deliberately strict:

* it uses the frozen diploid, all-versus-all input under
  ``57run_wheat_lr1964/cp_input_v2/<chrom>``;
* every run has one donor population per individual, no ``-j``, no ``-f`` and
  no ``-u``; both haplotypes of the recipient are excluded by CP internally;
* every invocation has explicit ``-n``, ``-M``, ``-k`` and ``-S`` values;
* every output is written to a new, restricted directory under
  ``57run_wheat_lr1964/cp_shard_v1``; the new exclusive probe base is
  ``cp_shard_v1/probe_v2``, leaving the earlier ``probe`` evidence untouched;
* one shard is one range of individuals, never one job per individual;
* no cross-shard or all-chromosome aggregation is implemented here.

The ``probe`` subcommand is always bounded to 1800 s and 8 GiB RLIMIT_AS.  Its
optional ``-fold`` mode requires static binary preflight and, for every fold
probe, CP's actual ``Using exact block-fold`` log line; dry-run payloads are
never runtime evidence.  Dense and fold probe outputs are compared per
recipient and per haplotype log likelihood, in printed order.

The script never starts a process in ``--dry-run`` mode.  A real run records
the exact command, input/binary provenance and resource measurements and
stops on the first non-zero exit or output anomaly.  There is no retry and no
automatic cleanup of partial output.

ChromoPainter source facts used by the validators
-------------------------------------------------
* ``cp/ChromoPainterDonors.c:267-334, :86-99, :421-430`` label each
  standard ``-a`` all-vs-all donor population with ``Ids->id``; the standard
  path does not call ``reallocateDataHaps``.  The donor-file/geno2
  reallocation path at ``:3-48`` compares ``Ids->popid`` with the donor label
  unless ``geno2_find``.  The input therefore puts the individual ID in both
  columns of ``lr.ids``, removing the ``ALL`` population-label mismatch in
  that reallocation path and making each donor label explicit.
* ``cp/ChromoPainterData.c:90-129`` emits both haplotypes of every other
  individual and excludes the current individual; the sampler subtracts
  ``hapsperind`` for the recipient's own donor population
  (``ChromoPainterSampler.c:709-723``).
* ``cp/ChromoPainterMutEM.c:425-441`` makes ``-a`` a 1-based inclusive
  individual range and ``-a 0 0`` the full cohort.
* ``ChromoPainterSampler.c:738`` prints one ``EMPAR for`` header per
  recipient.  The loop at ``:771`` and row format at ``:870`` print one row per
  EM run; ``-i 0`` is incremented to one run at ``:697``.  A diploid recipient
  has two haplotypes consumed by the inner sampling loop, but EMPAR still has
  **one aggregated row per recipient** at iteration 0, not two EMPAR rows.
  That one diploid row has **five** fields: iteration, the log likelihood for
  each of the two haplotypes in phase order, the N_e value and the mutation
  probability.  The validator retains both log likelihoods and their sum.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import resource
import shutil
import signal
import stat
import subprocess
import sys
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Iterable, Sequence

import inventory
import lr1964_cp_input as cp_input

# The verified official build used for the 1964 task.  A different binary is
# refused instead of silently changing the algorithm or option semantics.
CP_BINARY_SHA256 = (
    "91bc60c09eb0f02cd9625b2d342c93f4f7258a61e490ffc0986ed51a2e5c6b80"
)

SCHEMA = "wheat_cp_lr1964_shard_v1"
PROBE_SCHEMA = "wheat_cp_lr1964_probe_v1"
PLAN_SCHEMA = "wheat_cp_lr1964_production_plan_v1"
PROVENANCE_SCHEMA = "wheat_cp_lr1964_shard_provenance_v1"
PARAMETERS_SCHEMA = "wheat_cp_lr1964_cp_parameters_v1"

RUN_ROOT = cp_input.RUN_ROOT
OUTPUT_BASE = RUN_ROOT / "cp_shard_v1"
RUNS_BASE = OUTPUT_BASE / "runs"
PROBES_BASE = OUTPUT_BASE / "probe_v2"
PLANS_BASE = OUTPUT_BASE / "plans"
CP_INPUT_BASE = cp_input.OUTPUT_BASE

PHASE_ROWS = cp_input.EXPECTED_SAMPLES * cp_input.HAPS_PER_INDIVIDUAL
EXPECTED_INDIVIDUALS = cp_input.EXPECTED_SAMPLES
EXPECTED_DONORS = EXPECTED_INDIVIDUALS
EXPECTED_DONORS_PER_RECIPIENT = EXPECTED_INDIVIDUALS - 1
EXPECTED_DONOR_HAPS = EXPECTED_DONORS_PER_RECIPIENT * cp_input.HAPS_PER_INDIVIDUAL
EXPECTED_EMPAR_ROWS_PER_RECIPIENT = 1

CP_INPUT_FILE_NAMES = tuple(cp_input.OUTPUT_FILENAMES)
CP_TEXT_SUFFIXES = (
    "chunkcounts.out",
    "chunklengths.out",
    "EMprobs.out",
    "mutationprobs.out",
    "prop.out",
    "regionchunkcounts.out",
    "regionsquaredchunkcounts.out",
)
CP_ALL_SUFFIXES = CP_TEXT_SUFFIXES + ("samples.out.gz",)

DEFAULT_TIMEOUT_SECONDS = 86400
DEFAULT_MIN_FREE_GIB = 100.0
DEFAULT_MAX_ADDRESS_SPACE_GIB = 0.0
PROBE_TIMEOUT_SECONDS = 1800
PROBE_MAX_ADDRESS_SPACE_GIB = 8
PROBE_MAX_ADDRESS_SPACE_BYTES = PROBE_MAX_ADDRESS_SPACE_GIB * 1024**3
POLL_SECONDS = 0.5

# Dense and folded CP must print the same likelihood for each recipient
# haplotype.  CP prints ten decimal places; this tolerance absorbs only
# floating-point summation order, not a biologically different likelihood.
FOLD_NLL_REL_TOL = 1e-9
FOLD_NLL_ABS_TOL = 1e-6
FOLD_NLL_SUM_ABS_TOL = 2 * FOLD_NLL_ABS_TOL

CANDIDATE_SHARD_SIZES = (
    16,
    24,
    32,
    48,
    64,
    96,
    128,
    192,
    256,
    491,
    982,
    1964,
)

TIME_PATH = "/usr/bin/time"
TASKSET_PATH = "/usr/bin/taskset"
ENV_PATH = "/usr/bin/env"


class ShardError(ValueError):
    """Raised when a shard violates the frozen contract."""


def _fail(message: str) -> None:
    raise ShardError(message)


def _json_bytes(value: Any, *, pretty: bool = False) -> bytes:
    if pretty:
        text = json.dumps(
            value,
            indent=2,
            sort_keys=True,
            ensure_ascii=True,
            allow_nan=False,
        ) + "\n"
    else:
        text = json.dumps(
            value,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=True,
            allow_nan=False,
        )
    return text.encode("utf-8")


def _json_sha256(value: Any) -> str:
    return hashlib.sha256(_json_bytes(value)).hexdigest()


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _utc_now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _is_under(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
    except ValueError:
        return False
    return True


def _absolute_path(value: str | Path, label: str) -> Path:
    raw = os.fspath(value)
    if not os.path.isabs(raw):
        _fail(f"{label} must be absolute: {raw}")
    return Path(os.path.abspath(raw))


def _require_lr_directory(path: Path, label: str) -> None:
    try:
        cp_input._require_owned_real_directory(path, label)
    except cp_input.InputBuildError as exc:
        raise ShardError(str(exc)) from exc


def _require_lr_file(path: Path, label: str) -> None:
    try:
        cp_input._require_owned_real_file(path, label)
    except cp_input.InputBuildError as exc:
        raise ShardError(str(exc)) from exc


def _require_executable(path: str, label: str) -> None:
    candidate = Path(path)
    if not candidate.is_absolute():
        _fail(f"{label} path is not absolute: {path}")
    if not candidate.is_file() or not os.access(candidate, os.X_OK):
        _fail(f"Missing executable {label}: {path}")


def validate_parameters(
    ne: float,
    mutation: float,
    k: float,
    seed: int,
    fold: bool,
) -> None:
    try:
        if not math.isfinite(float(ne)) or float(ne) <= 0:
            _fail("-n recombination scaling constant must be finite and > 0")
        if not math.isfinite(float(mutation)) or not (0 < float(mutation) < 1):
            _fail("-M global mutation probability must be finite and in (0, 1)")
        if not math.isfinite(float(k)) or float(k) < 1:
            _fail("-k expected chunks per region must be finite and >= 1")
    except (TypeError, ValueError):
        _fail("CP numeric parameters must be finite numbers")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        _fail("seed must be a nonnegative integer")
    if not isinstance(fold, bool):
        _fail("fold must be a boolean")


@dataclass(frozen=True)
class Parameters:
    ne: float
    mutation: float
    region_chunks: float
    seed: int
    fold: bool = False

    def __post_init__(self) -> None:
        validate_parameters(
            self.ne,
            self.mutation,
            self.region_chunks,
            self.seed,
            self.fold,
        )
        object.__setattr__(self, "ne", float(self.ne))
        object.__setattr__(self, "mutation", float(self.mutation))
        object.__setattr__(self, "region_chunks", float(self.region_chunks))

    def _base_dict(self) -> dict[str, Any]:
        return {
            "schema": PARAMETERS_SCHEMA,
            "ne": self.ne,
            "mutation": self.mutation,
            "expected_chunks_per_region": self.region_chunks,
            "seed": self.seed,
            "cp_binary_sha256": CP_BINARY_SHA256,
            "fixed": {
                "em_runs": 0,
                "samples": 0,
                "recipient_range_style": "-a 1-based inclusive",
                "all_vs_all": True,
                "donor_file": False,
                "haploid": False,
                "unlinked": False,
                "haps_per_individual": cp_input.HAPS_PER_INDIVIDUAL,
                "self_exclusion": "ChromoPainter excludes both recipient haps",
                "donors_per_recipient": EXPECTED_DONORS_PER_RECIPIENT,
                "donor_haplotypes_per_recipient": EXPECTED_DONOR_HAPS,
                "empar_rows_per_recipient_at_i0": 1,
            },
        }

    def base_sha256(self) -> str:
        return _json_sha256(self._base_dict())

    def as_dict(self) -> dict[str, Any]:
        value = self._base_dict()
        value["fold"] = self.fold
        return value

    def sha256(self) -> str:
        return _json_sha256(self.as_dict())

    def cp_option_values(self) -> dict[str, str]:
        return {
            "-n": _cp_number(self.ne),
            "-M": _cp_number(self.mutation),
            "-k": _cp_number(self.region_chunks),
            "-S": str(self.seed),
            "-i": "0",
            "-s": "0",
        }


def _cp_number(value: float) -> str:
    value = float(value)
    if value == int(value):
        return str(int(value))
    return repr(value)


@dataclass(frozen=True)
class ResourceOptions:
    timeout_seconds: float = float(DEFAULT_TIMEOUT_SECONDS)
    min_free_bytes: int = int(DEFAULT_MIN_FREE_GIB * 1024**3)
    max_address_space_bytes: int | None = None

    def __post_init__(self) -> None:
        if not math.isfinite(float(self.timeout_seconds)) or self.timeout_seconds <= 0:
            _fail("timeout must be finite and > 0")
        if not isinstance(self.min_free_bytes, int) or self.min_free_bytes < 0:
            _fail("minimum free space must be a nonnegative integer")
        if self.max_address_space_bytes is not None:
            if (
                not isinstance(self.max_address_space_bytes, int)
                or self.max_address_space_bytes <= 0
            ):
                _fail("maximum address space must be a positive integer or None")

    def as_dict(self) -> dict[str, Any]:
        return {
            "timeout_seconds": float(self.timeout_seconds),
            "min_free_bytes": self.min_free_bytes,
            "max_address_space_bytes": self.max_address_space_bytes,
        }


def validate_probe_resources(resources: ResourceOptions) -> None:
    """Probe executions are forced to a bounded 1800 s / 8 GiB run."""
    if not math.isclose(
        float(resources.timeout_seconds),
        float(PROBE_TIMEOUT_SECONDS),
        rel_tol=0.0,
        abs_tol=1e-9,
    ):
        _fail(
            "Probe timeout is forced to "
            f"{PROBE_TIMEOUT_SECONDS} seconds, got {resources.timeout_seconds}"
        )
    if resources.max_address_space_bytes != PROBE_MAX_ADDRESS_SPACE_BYTES:
        _fail(
            "Probe RLIMIT_AS is forced to "
            f"{PROBE_MAX_ADDRESS_SPACE_BYTES} bytes (8 GiB), "
            f"got {resources.max_address_space_bytes}"
        )


@dataclass(frozen=True)
class ShardSpec:
    tag: str
    chrom: str
    start: int
    end: int
    parameters: Parameters
    output_dir: Path


@dataclass(frozen=True)
class InputProvenance:
    chrom: str
    input_dir: Path
    ids: tuple[str, ...]
    selected_markers: int
    file_sha256: dict[str, str]
    summary_sha256: str
    sha256sums_sha256: str
    provenance: dict[str, Any]
    provenance_sha256: str

    def as_dict(self) -> dict[str, Any]:
        return self.provenance


FOLD_RUNTIME_MARKERS = (
    b"Using exact block-fold (-fold, Ustar=",
    b"ERROR: -fold requires at least 2 loci",
    b"-foldU",
)


def binary_supports_fold(data: bytes) -> bool:
    """Static preflight for the known CP fold patch, never runtime evidence."""
    return b"-fold" in data and all(marker in data for marker in FOLD_RUNTIME_MARKERS)


def load_cp_binary() -> dict[str, Any]:
    path = cp_input.CP_BIN
    if not path.is_absolute():
        _fail(f"CP binary path is not absolute: {path}")
    _require_lr_file(path, "ChromoPainter binary")
    try:
        mode = path.stat().st_mode
    except OSError as exc:
        _fail(f"Cannot stat ChromoPainter binary: {exc}")
    if not stat.S_ISREG(mode) or not (mode & stat.S_IXUSR):
        _fail(f"ChromoPainter binary is not executable: {path}")
    digest = inventory.sha256(path)
    if digest != CP_BINARY_SHA256:
        _fail(
            "ChromoPainter binary hash mismatch: "
            f"{digest} != {CP_BINARY_SHA256}"
        )
    try:
        fold_supported = binary_supports_fold(path.read_bytes())
    except OSError as exc:
        _fail(f"Cannot read ChromoPainter binary for -fold check: {exc}")
    return {
        "path": str(path),
        "sha256": digest,
        "size": path.stat().st_size,
        "mode": stat.S_IMODE(mode),
        "fold_supported": fold_supported,
        "fold_runtime_verified": False,
        "fold_support_check": (
            "static preflight only: the pinned binary contains -fold/-foldU and "
            "the CP fold runtime markers; a real -fold run must additionally "
            "show the 'Using exact block-fold' log line"
        ),
    }


def load_tooling() -> dict[str, str]:
    for path, label in (
        (TIME_PATH, "GNU time"),
        (TASKSET_PATH, "taskset"),
        (ENV_PATH, "env"),
    ):
        _require_executable(path, label)
    return {
        "time": TIME_PATH,
        "taskset": TASKSET_PATH,
        "env": ENV_PATH,
    }


def _absolute_runtime_prefix() -> list[str]:
    prefix = cp_input.cp_runtime_prefix()
    if prefix and prefix[0] == "taskset":
        prefix[0] = TASKSET_PATH
    if "env" in prefix:
        prefix[prefix.index("env")] = ENV_PATH
    return prefix


def _cpu_set(values: Iterable[int], label: str) -> set[int]:
    if isinstance(values, (str, bytes)):
        _fail(f"{label} must be a collection of nonnegative integers")
    try:
        iterator = iter(values)
    except TypeError as exc:
        _fail(f"{label} must be a collection of nonnegative integers")
    cpus: set[int] = set()
    for value in iterator:
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            _fail(f"{label} contains invalid CPU: {value!r}")
        cpus.add(value)
    if not cpus:
        _fail(f"{label} is empty")
    return cpus


def _process_affinity() -> set[int]:
    try:
        raw = os.sched_getaffinity(0)
    except (AttributeError, OSError) as exc:
        _fail(f"Cannot read process CPU affinity: {exc}")
    return _cpu_set(raw, "process CPU affinity")


def validate_cpu(
    cpu: int,
    *,
    affinity: Iterable[int] | None = None,
) -> int:
    """Validate one nonnegative CPU against the process affinity."""
    if isinstance(cpu, bool) or not isinstance(cpu, int) or cpu < 0:
        _fail(f"CPU must be a nonnegative integer: {cpu!r}")
    allowed = (
        _process_affinity()
        if affinity is None
        else _cpu_set(affinity, "CPU affinity")
    )
    if cpu not in allowed:
        _fail(
            f"CPU {cpu} is outside the allowed process affinity "
            f"{sorted(allowed)}"
        )
    return cpu


def validate_cpu_list(cpus: Sequence[int] | None) -> tuple[int, ...]:
    if cpus is None:
        return (0,)
    if isinstance(cpus, (str, bytes)):
        _fail("CPU list must be a sequence of nonnegative integers")
    try:
        values = list(cpus)
    except TypeError as exc:
        _fail("CPU list must be a sequence of nonnegative integers")
    if not values:
        _fail("CPU list must not be empty")
    allowed = _process_affinity()
    selected = tuple(
        validate_cpu(value, affinity=allowed)
        for value in values
    )
    if len(set(selected)) != len(selected):
        _fail(f"CPU list contains duplicate CPUs: {list(selected)}")
    return selected


def _runtime_prefix_for_cpu(cpu: int) -> list[str]:
    """Copy the frozen runtime prefix and replace only its taskset core."""
    prefix = _absolute_runtime_prefix()
    positions = [
        index for index, token in enumerate(prefix)
        if token == TASKSET_PATH
    ]
    if len(positions) != 1:
        _fail("Runtime prefix must contain exactly one absolute taskset")
    index = positions[0]
    if index + 2 >= len(prefix) or prefix[index + 1] != "-c":
        _fail("Runtime prefix taskset must use an explicit -c core")
    previous = prefix[index + 2]
    if not isinstance(previous, str) or not previous.isdigit():
        _fail(f"Runtime prefix taskset core is invalid: {previous!r}")
    prefix[index + 2] = str(cpu)
    return prefix


def command_cpu(command: Sequence[str]) -> int:
    """Return the taskset core from an actual absolute command."""
    if isinstance(command, (str, bytes)):
        _fail("Command must be a sequence of arguments")
    try:
        tokens = list(command)
    except TypeError as exc:
        _fail("Command must be a sequence of arguments")
    positions = [
        index for index, token in enumerate(tokens)
        if token == TASKSET_PATH
    ]
    if len(positions) != 1:
        _fail("Command must contain exactly one absolute taskset")
    index = positions[0]
    if index + 2 >= len(tokens) or tokens[index + 1] != "-c":
        _fail("Command taskset must use an explicit -c core")
    value = tokens[index + 2]
    if not isinstance(value, str) or not value.isdigit():
        _fail(f"Command taskset core is invalid: {value!r}")
    return int(value)


def full_command(
    cp_argv: Sequence[str],
    *,
    cpu: int = 0,
) -> list[str]:
    """The exact argv passed to Popen, with an affinity-checked taskset core."""
    selected = validate_cpu(cpu)
    command = [
        TIME_PATH,
        "-v",
        *_runtime_prefix_for_cpu(selected),
        *list(cp_argv),
    ]
    if command_cpu(command) != selected:
        _fail("Generated command taskset core differs from selected CPU")
    return command


def validate_runtime_command(
    command: Sequence[str],
    cp_argv: Sequence[str],
    *,
    cpu: int = 0,
) -> int:
    """Independently verify that a recorded command uses the declared CPU."""
    if isinstance(command, (str, bytes)):
        _fail("Command must be a sequence of arguments")
    try:
        actual = list(command)
    except TypeError as exc:
        _fail("Command must be a sequence of arguments")
    selected = validate_cpu(cpu)
    expected = full_command(cp_argv, cpu=selected)
    if actual != expected:
        _fail("Recorded command differs from the declared CPU command")
    if command_cpu(actual) != selected:
        _fail("Recorded taskset core differs from the declared CPU")
    return selected


def build_cp_argv(
    chrom: str,
    input_dir: Path,
    output_prefix: Path,
    start: int,
    end: int,
    parameters: Parameters,
    *,
    fold: bool,
) -> list[str]:
    if chrom not in cp_input.CHROMS:
        _fail(f"Unsupported chromosome: {chrom!r}")
    if not isinstance(fold, bool):
        _fail("fold must be a boolean")
    if fold != parameters.fold:
        _fail("fold argument and parameters.fold disagree")
    if fold and not load_cp_binary()["fold_supported"]:
        _fail("This ChromoPainter binary does not advertise -fold/-foldU")
    try:
        argv = cp_input.cp_command_argv(
            chrom,
            input_dir,
            output_prefix,
            recipient_start=start,
            recipient_end=end,
            n_samples=EXPECTED_INDIVIDUALS,
            ne=parameters.ne,
            mutation=parameters.mutation,
            k=parameters.region_chunks,
            seed=parameters.seed,
            fold=fold,
        )
    except cp_input.InputBuildError as exc:
        raise ShardError(str(exc)) from exc
    expected_values = parameters.cp_option_values()
    for flag, value in expected_values.items():
        if flag not in argv:
            _fail(f"CP command is missing {flag}")
        if argv[argv.index(flag) + 1] != value:
            _fail(f"CP command {flag} value differs from parameters")
    if "-j" in argv or "-f" in argv or "-u" in argv:
        _fail("CP command contains a forbidden -j, -f or -u flag")
    if fold and "-fold" not in argv:
        _fail("fold was requested but -fold is missing from the CP command")
    if not fold and "-fold" in argv:
        _fail("-fold must be off by default")
    return argv


def validate_cp_summary(summary: Any, chrom: str) -> dict[str, Any]:
    if not isinstance(summary, dict):
        _fail("CP input summary is not a JSON object")
    if summary.get("schema") != cp_input.SCHEMA:
        _fail("CP input summary schema is not the expected frozen schema")
    if summary.get("chromosome") != chrom:
        _fail(f"CP input summary chromosome {summary.get('chromosome')!r} != {chrom!r}")
    if summary.get("status") != "prepared_not_run":
        _fail("CP input summary status is not prepared_not_run")
    counts = summary.get("counts")
    layout = summary.get("layout")
    cohort = summary.get("cohort")
    cp_mode = summary.get("cp_mode")
    if not all(isinstance(x, dict) for x in (counts, layout, cohort, cp_mode)):
        _fail("CP input summary is missing counts/layout/cohort/cp_mode")
    if counts.get("individuals") != EXPECTED_INDIVIDUALS:
        _fail("CP input does not contain 1964 individuals")
    if counts.get("haplotypes_in_phase") != PHASE_ROWS:
        _fail("CP input phase haplotypes are not 3928")
    selected = counts.get("selected_markers")
    if not isinstance(selected, int) or selected <= 0:
        _fail("CP input has no selected markers")
    if layout.get("individuals") != EXPECTED_INDIVIDUALS:
        _fail("CP input layout is not 1964 individuals")
    if layout.get("haplotypes") != PHASE_ROWS:
        _fail("CP input layout is not 3928 haplotypes")
    if layout.get("phase_header_first_line") != PHASE_ROWS:
        _fail("CP input phase header first line is not 3928")
    if layout.get("phase_header_second_line") != selected:
        _fail("CP input phase header selected-site count is inconsistent")
    if layout.get("phase_rows") != PHASE_ROWS:
        _fail("CP input layout phase_rows is not 3928")
    if cohort.get("n_ids") != EXPECTED_INDIVIDUALS:
        _fail("CP input cohort n_ids is not 1964")
    if not cohort.get("phase_sample_order_matches_cohort"):
        _fail("CP input phase/cohort order is not recorded as matching")
    if cohort.get("ids_population_field") != cp_input.ID_POP_DESCRIPTION:
        _fail("CP input ids population field is not the per-individual ID")
    if cohort.get("ids_include_field") != "1":
        _fail("CP input ids include field is not 1")
    if cp_mode.get("mode") != "all-versus-all":
        _fail("CP input is not all-versus-all")
    if cp_mode.get("diploid") is not True:
        _fail("CP input is not diploid")
    if cp_mode.get("haploid_flag") is not False:
        _fail("CP input has a haploid flag")
    if cp_mode.get("all_vs_all_flag") != "-a":
        _fail("CP input all-vs-all flag is not -a")
    if cp_mode.get("haps_per_individual") != cp_input.HAPS_PER_INDIVIDUAL:
        _fail("CP input haplotypes per individual is not 2")
    if cp_mode.get("donor_individuals_per_recipient") != EXPECTED_DONORS_PER_RECIPIENT:
        _fail("CP input donor individuals per recipient is not 1963")
    if cp_mode.get("donor_haplotypes_per_recipient") != EXPECTED_DONOR_HAPS:
        _fail("CP input donor haplotypes per recipient is not 3926")
    if cp_mode.get("self_exclusion_runtime_verified") is not False:
        _fail("CP input summary claims self-exclusion runtime verification")
    output_files = summary.get("output_files")
    if output_files != list(CP_INPUT_FILE_NAMES):
        _fail("CP input summary output_files does not match the frozen list")
    output_sha = summary.get("output_sha256")
    if not isinstance(output_sha, dict):
        _fail("CP input summary has no output_sha256")
    for name in cp_input.DATA_FILENAMES:
        if not isinstance(output_sha.get(name), str):
            _fail(f"CP input summary is missing output hash for {name}")
    return {
        "selected_markers": selected,
        "counts": counts,
        "layout": layout,
        "cp_mode": cp_mode,
        "cohort": cohort,
    }


def validate_phase_header(
    header_lines: Sequence[bytes],
    file_size: int,
    selected_markers: int,
) -> dict[str, Any]:
    if len(header_lines) != 3:
        _fail("Phase file does not have the expected three header lines")
    try:
        first = header_lines[0].decode("ascii").strip()
        second = header_lines[1].decode("ascii").strip()
        third = header_lines[2].decode("ascii").strip()
    except UnicodeDecodeError as exc:
        _fail(f"Phase header is not ASCII: {exc}")
    if first != str(PHASE_ROWS):
        _fail(f"Phase header first line is {first!r}, expected 3928")
    if second != str(selected_markers):
        _fail(f"Phase header selected-site count is {second!r}, expected {selected_markers}")
    if not third.startswith("P "):
        _fail("Phase header third line does not start with 'P '")
    positions_text = third[2:].split()
    if len(positions_text) != selected_markers:
        _fail("Phase header P line count differs from selected markers")
    positions: list[int] = []
    for token in positions_text:
        if not token.isdigit():
            _fail(f"Phase header position is not a positive integer: {token!r}")
        positions.append(int(token))
    if any(bp <= 0 for bp in positions):
        _fail("Phase header contains a nonpositive position")
    if any(bp >= next_bp for bp, next_bp in zip(positions, positions[1:])):
        _fail("Phase header positions are not strictly increasing")
    if any(not line.endswith(b"\n") for line in header_lines):
        _fail("Phase header lines are not newline terminated")
    header_size = sum(len(line) for line in header_lines)
    expected_size = header_size + PHASE_ROWS * (selected_markers + 1)
    if file_size != expected_size:
        _fail(
            "Phase file byte size does not prove 3928 rows of "
            f"{selected_markers} alleles plus newlines: {file_size} != {expected_size}"
        )
    return {
        "phase_rows": PHASE_ROWS,
        "haplotypes": PHASE_ROWS,
        "selected_markers": selected_markers,
        "phase_header_first_line": PHASE_ROWS,
        "phase_header_second_line": selected_markers,
        "phase_file_size": file_size,
        "phase_header_bytes": header_size,
        "phase_row_bytes": selected_markers + 1,
        "phase_first_position": positions[0],
        "phase_last_position": positions[-1],
    }


_ID_WS_RE = re.compile(r"\s")


def validate_ids_text(text: str) -> tuple[str, ...]:
    lines = text.splitlines()
    if len(lines) != EXPECTED_INDIVIDUALS:
        _fail(f"lr.ids has {len(lines)} rows, expected {EXPECTED_INDIVIDUALS}")
    ids: list[str] = []
    for index, line in enumerate(lines, 1):
        fields = line.split("\t")
        if len(fields) != 3:
            _fail(f"lr.ids line {index} does not have three tab fields")
        iid, population, include = fields
        if not iid:
            _fail(f"lr.ids line {index} has an empty individual ID")
        if _ID_WS_RE.search(iid):
            _fail(f"lr.ids line {index} individual ID contains whitespace")
        if iid != population:
            _fail(
                f"lr.ids line {index} population field {population!r} is not "
                "the individual ID"
            )
        if include != "1":
            _fail(f"lr.ids line {index} include field is not 1")
        ids.append(iid)
    if len(set(ids)) != len(ids):
        _fail("lr.ids contains duplicate individual IDs")
    if "ALL" in ids:
        _fail("lr.ids contains an ALL population label")
    return tuple(ids)


def parse_sha256sums(text: str) -> dict[str, str]:
    entries: dict[str, str] = {}
    for index, line in enumerate(text.splitlines(), 1):
        if not line:
            _fail(f"SHA256SUMS line {index} is empty")
        parts = line.split("  ", 1)
        if len(parts) != 2:
            _fail(f"SHA256SUMS line {index} is malformed")
        digest, name = parts
        if len(digest) != 64 or any(ch not in "0123456789abcdef" for ch in digest):
            _fail(f"SHA256SUMS line {index} has an invalid digest")
        if name in entries:
            _fail(f"SHA256SUMS contains duplicate entry {name!r}")
        entries[name] = digest
    return entries


def validate_input_manifest_hashes(
    manifest: dict[str, str],
    actual_sha: dict[str, str],
) -> None:
    expected_manifest_names = set(CP_INPUT_FILE_NAMES) - {
        cp_input.SHA_FILENAME,
    }
    if set(manifest) != expected_manifest_names:
        _fail(
            "CP input SHA256SUMS names differ from the frozen set: "
            f"{sorted(manifest)} != {sorted(expected_manifest_names)}"
        )
    for name, digest in manifest.items():
        if actual_sha.get(name) != digest:
            _fail(
                f"CP input manifest mismatch for {name}: "
                f"{actual_sha.get(name)} != {digest}"
            )


def load_cp_input(chrom: str) -> InputProvenance:
    if chrom not in cp_input.CHROMS:
        _fail(f"Unsupported chromosome: {chrom!r}")
    _require_lr_directory(RUN_ROOT, "run root")
    input_dir = CP_INPUT_BASE / chrom
    _require_lr_directory(input_dir, "CP input directory")
    for name in CP_INPUT_FILE_NAMES:
        _require_lr_file(input_dir / name, f"CP input file {name}")
    actual_sha = {
        name: inventory.sha256(input_dir / name)
        for name in CP_INPUT_FILE_NAMES
    }
    manifest = parse_sha256sums((input_dir / cp_input.SHA_FILENAME).read_text(encoding="utf-8"))
    validate_input_manifest_hashes(manifest, actual_sha)
    try:
        summary = json.loads(
            (input_dir / cp_input.SUMMARY_FILENAME).read_text(encoding="utf-8")
        )
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        _fail(f"Cannot read CP input summary: {exc}")
    contract = validate_cp_summary(summary, chrom)
    if summary.get("output_dir") != str(input_dir):
        _fail("CP input summary output_dir does not match its actual path")
    if summary.get("output_files") != list(CP_INPUT_FILE_NAMES):
        _fail("CP input output_files list does not match")
    output_sha = summary.get("output_sha256")
    for name in cp_input.DATA_FILENAMES:
        if output_sha.get(name) != actual_sha[name]:
            _fail(f"CP input summary output hash mismatch for {name}")
    builder = summary.get("builder")
    if not isinstance(builder, dict):
        _fail("CP input summary is missing builder provenance")
    builder_path_raw = builder.get("path")
    if not isinstance(builder_path_raw, str) or not os.path.isabs(builder_path_raw):
        _fail("CP input builder path is not absolute")
    builder_path = Path(builder_path_raw)
    current_builder = Path(cp_input.__file__).resolve()
    if builder_path != current_builder:
        _fail(
            "CP input builder path differs from this frozen input builder: "
            f"{builder_path} != {current_builder}"
        )
    current_builder_sha = inventory.sha256(current_builder)
    if builder.get("sha256") != current_builder_sha:
        _fail(
            "CP input builder script hash differs from the current input "
            f"builder: {builder.get('sha256')} != {current_builder_sha}"
        )
    ids_text = (input_dir / "lr.ids").read_text(encoding="utf-8")
    ids = validate_ids_text(ids_text)
    records = summary.get("input_files")
    if not isinstance(records, list):
        _fail("CP input summary is missing input_files records")
    cohort_records = [
        record for record in records
        if isinstance(record, dict) and record.get("role") == "cohort_ids"
    ]
    if len(cohort_records) != 1:
        _fail("CP input summary does not have exactly one cohort_ids record")
    cohort = cohort_records[0]
    cohort_path_raw = cohort.get("path")
    if not isinstance(cohort_path_raw, str) or not os.path.isabs(cohort_path_raw):
        _fail("CP input cohort path is not absolute")
    cohort_path = Path(cohort_path_raw)
    _require_lr_file(cohort_path, "cohort IDs source")
    cohort_raw = cohort_path.read_bytes()
    cohort_sha = _sha256_bytes(cohort_raw)
    if cohort_sha != cohort.get("sha256"):
        _fail("Current cohort IDs source hash differs from the recorded hash")
    if cohort.get("bytes") != len(cohort_raw):
        _fail("Current cohort IDs source size differs from the recorded size")
    try:
        cohort_ids = cp_input.parse_cohort_ids(
            cohort_raw.decode("utf-8"),
            expected_count=EXPECTED_INDIVIDUALS,
        )
    except (cp_input.InputBuildError, UnicodeDecodeError) as exc:
        raise ShardError(str(exc)) from exc
    if tuple(cohort_ids) != ids:
        _fail("lr.ids order/content differs from the current cohort IDs source")
    phase_path = input_dir / "lr.phase"
    with phase_path.open("rb") as handle:
        header_lines = [handle.readline() for _ in range(3)]
    phase_info = validate_phase_header(
        header_lines,
        phase_path.stat().st_size,
        contract["selected_markers"],
    )
    if contract["selected_markers"] != phase_info["phase_header_second_line"]:
        _fail("Selected marker count changed during validation")
    provenance = {
        "chromosome": chrom,
        "input_dir": str(input_dir),
        "input_schema": cp_input.SCHEMA,
        "input_status": summary.get("status"),
        "file_sha256": dict(actual_sha),
        "sha256sums_sha256": actual_sha[cp_input.SHA_FILENAME],
        "summary_sha256": actual_sha[cp_input.SUMMARY_FILENAME],
        "selected_markers": contract["selected_markers"],
        "individuals": EXPECTED_INDIVIDUALS,
        "haplotypes": PHASE_ROWS,
        "phase": phase_info,
        "ids_population_field": cp_input.ID_POP_DESCRIPTION,
        "ids_second_column_equals_first": True,
        "donor_populations": EXPECTED_DONORS,
        "donor_individuals_per_recipient": EXPECTED_DONORS_PER_RECIPIENT,
        "donor_haplotypes_per_recipient": EXPECTED_DONOR_HAPS,
        "self_exclusion_runtime_verified": False,
        "self_exclusion_runtime_to_be_verified_by_shard": True,
        "empar_rows_per_recipient_at_i0": EXPECTED_EMPAR_ROWS_PER_RECIPIENT,
        "cp_mode": contract["cp_mode"],
        "builder": {
            "path": str(current_builder),
            "sha256": current_builder_sha,
            "verified_against_current_file": True,
        },
        "cohort_ids_source": {
            "path": str(cohort_path),
            "sha256": cohort_sha,
            "bytes": len(cohort_raw),
            "rehashed_verified": True,
            "order_equals_lr_ids": True,
        },
        "source_inputs_declared": records,
        "source_inputs_rehashed": {
            "cohort_ids": True,
            "lr_vcf": False,
            "lr_map": False,
        },
        "source_inputs_note": (
            "The immediate CP input files and the cohort IDs source are "
            "rehashed. The large upstream VCF/map records are carried as "
            "builder-declared lineage and are not rehashed by every shard."
        ),
    }
    provenance = json.loads(json.dumps(provenance, allow_nan=False))
    provenance_sha = _json_sha256(provenance)
    return InputProvenance(
        chrom=chrom,
        input_dir=input_dir,
        ids=ids,
        selected_markers=contract["selected_markers"],
        file_sha256=dict(actual_sha),
        summary_sha256=actual_sha[cp_input.SUMMARY_FILENAME],
        sha256sums_sha256=actual_sha[cp_input.SHA_FILENAME],
        provenance=provenance,
        provenance_sha256=provenance_sha,
    )


def verify_inputs_unchanged(prov: InputProvenance) -> None:
    _require_lr_directory(prov.input_dir, "CP input directory")
    for name, expected in prov.file_sha256.items():
        path = prov.input_dir / name
        _require_lr_file(path, f"CP input file {name}")
        actual = inventory.sha256(path)
        if actual != expected:
            _fail(f"CP input changed during the run: {name}")


def _require_under_base(path: Path, label: str) -> None:
    if not _is_under(path, OUTPUT_BASE) or path == OUTPUT_BASE:
        _fail(f"{label} must be a new directory below {OUTPUT_BASE}: {path}")


def _require_under_tree(path: str | Path, tree: Path, label: str) -> Path:
    target = _absolute_path(path, label)
    if not _is_under(target, tree) or target == tree:
        _fail(f"{label} must be a new directory below {tree}: {target}")
    return target


def validate_output_target(path: str | Path, label: str = "output directory") -> Path:
    target = _absolute_path(path, label)
    _require_lr_directory(RUN_ROOT, "run root")
    _require_under_base(target, label)
    if os.path.lexists(target):
        _fail(f"{label} already exists: {target}")
    resolved = target.resolve(strict=False)
    if resolved != target:
        _fail(f"{label} has a symlinked path component: {target} -> {resolved}")
    if os.path.lexists(OUTPUT_BASE):
        _require_lr_directory(OUTPUT_BASE, "cp_shard_v1 output base")
    nearest = target.parent
    while not os.path.lexists(nearest):
        nearest = nearest.parent
    _require_lr_directory(nearest, f"{label} parent")
    return target


def create_output_directory(path: str | Path, label: str = "output directory") -> Path:
    target = validate_output_target(path, label)
    missing: list[Path] = []
    current = target
    while not os.path.lexists(current):
        missing.append(current)
        current = current.parent
    _require_lr_directory(current, f"{label} parent")
    for directory in reversed(missing):
        if os.path.lexists(directory):
            _fail(f"{label} component appeared concurrently: {directory}")
        try:
            directory.mkdir(mode=0o700)
        except OSError as exc:
            _fail(f"Cannot create {label} component {directory}: {exc}")
        _require_lr_directory(directory, f"{label} component")
    _require_lr_directory(target, label)
    if target.resolve(strict=True) != target:
        _fail(f"{label} has a symlinked path component: {target}")
    return target


def _write_exclusive_bytes(path: Path, data: bytes) -> None:
    try:
        with path.open("xb") as handle:
            handle.write(data)
    except FileExistsError as exc:
        raise ShardError(f"Refusing to overwrite existing file: {path}") from exc
    except OSError as exc:
        raise ShardError(f"Cannot write {path}: {exc}") from exc


def _write_json_exclusive(path: Path, value: Any) -> str:
    data = _json_bytes(value, pretty=True)
    _write_exclusive_bytes(path, data)
    return _sha256_bytes(data)


def default_shard_output_dir(
    chrom: str,
    start: int,
    end: int,
    parameters: Parameters,
) -> Path:
    suffix = "-fold" if parameters.fold else ""
    return (
        RUNS_BASE
        / chrom
        / f"{start:04d}-{end:04d}__{parameters.sha256()[:12]}{suffix}"
    )


def default_probe_root(chrom: str, parameters: Parameters, fold: bool) -> Path:
    suffix = "-foldprobe" if fold else ""
    return PROBES_BASE / chrom / f"{parameters.base_sha256()[:12]}{suffix}"


def default_plan_dir(target: str, range_size: int, parameters: Parameters) -> Path:
    suffix = "-fold" if parameters.fold else ""
    return (
        PLANS_BASE
        / f"{target}__{range_size}__{parameters.sha256()[:12]}{suffix}"
    )


def make_spec(
    tag: str,
    chrom: str,
    start: int,
    end: int,
    parameters: Parameters,
    output_dir: Path,
) -> ShardSpec:
    if chrom not in cp_input.CHROMS:
        _fail(f"Unsupported chromosome: {chrom!r}")
    if start == 0 and end == 0:
        recipient_count = EXPECTED_INDIVIDUALS
    elif 1 <= start <= end <= EXPECTED_INDIVIDUALS:
        recipient_count = end - start + 1
    else:
        _fail(f"Invalid recipient range -a {start} {end}")
    if not isinstance(output_dir, Path):
        output_dir = Path(output_dir)
    return ShardSpec(
        tag=tag,
        chrom=chrom,
        start=start,
        end=end,
        parameters=parameters,
        output_dir=output_dir,
    )


def split_ranges(total: int, size: int) -> list[tuple[int, int]]:
    if not isinstance(total, int) or total <= 0:
        _fail("cohort total must be positive")
    if not isinstance(size, int) or isinstance(size, bool) or size < 2:
        _fail("production range size must be an integer >= 2 (no one-job-per-sample plan)")
    if size > total:
        _fail("production range size may not exceed the cohort total")
    return [
        (start, min(start + size - 1, total))
        for start in range(1, total + 1, size)
    ]


def _recipient_ids(prov: InputProvenance, start: int, end: int) -> tuple[str, ...]:
    if start == 0 and end == 0:
        return prov.ids
    if 1 <= start <= end <= len(prov.ids):
        return prov.ids[start - 1 : end]
    _fail(f"Invalid recipient range {start}-{end}")

def _recipient_numbers(start: int, end: int) -> tuple[int, int]:
    if start == 0 and end == 0:
        return 1, EXPECTED_INDIVIDUALS
    return start, end


def validate_cp_log(
    text: str,
    *,
    cp_argv: Sequence[str],
    parameters: Parameters,
    recipient_ids: Sequence[str],
    start: int,
    end: int,
) -> dict[str, Any]:
    lines = text.splitlines()
    if not lines:
        _fail("CP log is empty")
    if "Running in cp mode" not in lines:
        _fail("CP log is missing 'Running in cp mode'")
    if "Assigning parameters from command line" not in lines:
        _fail("CP log is missing parameter assignment")
    if "ChromoPainter completed successfully." not in lines:
        _fail("CP log does not report successful completion")
    if "Assuming all inds are haploid" in text:
        _fail("CP log reports the haploid -j path")
    if "Assuming sites are unlinked" in text:
        _fail("CP log reports the unlinked -u path")
    if "Will use donors and recipients specified" in text:
        _fail("CP log reports the forbidden donor-file -f path")
    if "Will condition each individual on every other individual..." not in text:
        _fail("CP log does not report all-vs-all conditioning")
    start_index = lines.index("Running in cp mode")
    try:
        end_index = lines.index("Assigning parameters from command line", start_index)
    except ValueError as exc:
        raise ShardError("Cannot locate parameter assignment after CP mode line") from exc
    log_tokens = lines[start_index + 1 : end_index]
    expected_tokens = [str(token) for token in cp_argv[1:]]
    if log_tokens != expected_tokens:
        _fail(
            "CP reported a different command from the recorded cp_argv: "
            f"{log_tokens!r} != {expected_tokens!r}"
        )
    for forbidden in ("-j", "-f", "-u", "-foldU"):
        if forbidden in log_tokens:
            _fail(f"CP log command contains forbidden flag {forbidden}")
    fold_lines = [
        line
        for line in lines
        if line.startswith("Using exact block-fold (-fold, Ustar=")
    ]
    if parameters.fold and len(fold_lines) != 1:
        _fail(
            "CP log does not contain exactly one exact block-fold use line "
            "for a requested -fold run"
        )
    if not parameters.fold and fold_lines:
        _fail("CP log reports the exact block-fold but -fold was not requested")
    numeric_patterns = {
        "n": (r"^\s*N_e value =\s*([-+0-9.eE]+)\s*$", parameters.ne, "N_e value"),
        "M": (
            r"^\s*Global mutation value =\s*([-+0-9.eE]+)\s*$",
            parameters.mutation,
            "Global mutation value",
        ),
        "k": (
            r"^\s*Region size =\s*([-+0-9.eE]+)\s*$",
            parameters.region_chunks,
            "Region size",
        ),
    }
    for key, (pattern, expected, label) in numeric_patterns.items():
        found = [m for line in lines if (m := re.match(pattern, line))]
        if len(found) != 1:
            _fail(f"CP log does not contain exactly one {label}")
        try:
            actual = float(found[0].group(1))
        except ValueError as exc:
            raise ShardError(f"CP log {label} is not numeric") from exc
        if not math.isclose(actual, float(expected), rel_tol=1e-9, abs_tol=1e-9):
            _fail(f"CP log {label} {actual} != parameter {expected}")
    if not any(
        re.match(r"^\s*Number of EM-runs = 0\s*$", line) for line in lines
    ):
        _fail("CP log does not report i=0")
    if not any(
        re.match(r"^\s*Number of samples = 0\s*$", line) for line in lines
    ):
        _fail("CP log does not report s=0")
    if not any(
        re.match(r"^\s*num donor pops = 1964\s*$", line) for line in lines
    ):
        _fail("CP log does not report 1964 donor populations")
    effective_start, effective_end = _recipient_numbers(start, end)
    using_line = f" Using individuals [{effective_start} - {effective_end}] as recipients"
    if using_line not in text:
        _fail(f"CP log does not report {using_line!r}")
    if len(recipient_ids) != effective_end - effective_start + 1:
        _fail("Recipient list length differs from the reported range")
    processing = []
    for line in lines:
        match = re.match(r"^Processing Recipient number (\d+), named (.+)$", line)
        if match:
            processing.append((int(match.group(1)), match.group(2)))
    if len(processing) != len(recipient_ids):
        _fail(
            f"CP log has {len(processing)} Processing Recipient lines; "
            f"expected {len(recipient_ids)}"
        )
    for offset, (number, name) in enumerate(processing):
        expected_number = effective_start + offset
        expected_name = recipient_ids[offset]
        if number != expected_number or name != expected_name:
            _fail(
                "CP Processing Recipient order differs: "
                f"{number}:{name} != {expected_number}:{expected_name}"
            )
    return {
        "num_donor_pops": EXPECTED_DONORS,
        "recipient_numbers": [effective_start, effective_end],
        "processing_recipient_rows": len(processing),
        "em_runs_printed": 0,
        "em_runs_executed_at_i0": 1,
        "samples_printed": 0,
        "haploid_line_present": False,
        "donor_file_line_present": False,
        "fold_line_present": bool(fold_lines),
        "fold_runtime_verified": bool(parameters.fold and len(fold_lines) == 1),
        "fold_log_line": fold_lines[0] if fold_lines else None,
    }


def validate_empar(
    text: str,
    recipient_ids: Sequence[str],
    *,
    parameters: Parameters,
) -> dict[str, Any]:
    lines = text.splitlines()
    if not lines:
        _fail("EMPAR output is empty")
    records: list[dict[str, Any]] = []
    index = 0
    for recipient in recipient_ids:
        if index >= len(lines):
            _fail(f"EMPAR output ended before recipient {recipient!r}")
        expected_header = f"EMPAR for {recipient}"
        if lines[index] != expected_header:
            _fail(
                f"EMPAR header differs at line {index + 1}: "
                f"{lines[index]!r} != {expected_header!r}"
            )
        index += 1
        for iteration in range(EXPECTED_EMPAR_ROWS_PER_RECIPIENT):
            if index >= len(lines):
                _fail(f"EMPAR output has no iteration {iteration} for {recipient!r}")
            fields = lines[index].split()
            if len(fields) != 5:
                _fail(
                    f"EMPAR diploid row for {recipient!r} has {len(fields)} "
                    "fields; expected exactly five: iteration, logL_hap1, "
                    "logL_hap2, N_e, mutation"
                )
            if fields[0] != str(iteration):
                _fail(
                    f"EMPAR first field is {fields[0]!r}, expected {iteration} "
                    f"for {recipient!r}"
                )
            try:
                log_likelihood_hap1 = float(fields[1])
                log_likelihood_hap2 = float(fields[2])
                ne_value = float(fields[3])
                mutation = float(fields[4])
            except ValueError as exc:
                raise ShardError(
                    "EMPAR numeric field is malformed for "
                    f"{recipient!r}: expected logL_hap1, logL_hap2, N_e, mutation"
                ) from exc
            if not all(
                math.isfinite(x)
                for x in (
                    log_likelihood_hap1,
                    log_likelihood_hap2,
                    ne_value,
                    mutation,
                )
            ):
                _fail(f"EMPAR contains a non-finite value for {recipient!r}")
            if ne_value <= 0:
                _fail(f"EMPAR N_e is not positive for {recipient!r}")
            if not (0 < mutation < 1):
                _fail(f"EMPAR mutation is not in (0, 1) for {recipient!r}")
            if not math.isclose(
                ne_value, parameters.ne, rel_tol=1e-9, abs_tol=1e-9
            ):
                _fail(
                    f"EMPAR N_e {ne_value} differs from requested "
                    f"-n {parameters.ne} for {recipient!r}"
                )
            if not math.isclose(
                mutation, parameters.mutation, rel_tol=1e-9, abs_tol=1e-9
            ):
                _fail(
                    f"EMPAR mutation {mutation} differs from requested "
                    f"-M {parameters.mutation} for {recipient!r}"
                )
            records.append(
                {
                    "recipient": recipient,
                    "iteration": iteration,
                    "haplotype_log_likelihoods": [
                        log_likelihood_hap1,
                        log_likelihood_hap2,
                    ],
                    "log_likelihood_sum": log_likelihood_hap1 + log_likelihood_hap2,
                    "ne": ne_value,
                    "mutation": mutation,
                }
            )
            index += 1
    if index != len(lines):
        _fail(f"EMPAR has {len(lines) - index} extra line(s)")
    return {
        "empar_headers": len(recipient_ids),
        "empar_field_count": 5,
        "empar_field_order": [
            "iteration",
            "logL_hap1",
            "logL_hap2",
            "N_e",
            "mutation",
        ],
        "empar_iteration_rows_per_recipient": EXPECTED_EMPAR_ROWS_PER_RECIPIENT,
        "empar_rows_per_recipient": EXPECTED_EMPAR_ROWS_PER_RECIPIENT,
        "diploid_haplotypes_per_recipient": cp_input.HAPS_PER_INDIVIDUAL,
        "log_likelihood_records": records,
        "log_likelihood_note": (
            "The two haplotype log likelihoods and their sum are retained in "
            "printed phase-pair order for dense/fold comparison."
        ),
        "empar_note": (
            "At -i 0 one EM run is executed after the parser increments the "
            "requested run count; ChromoPainter prints one EMPAR header and "
            "one iteration-0 row per diploid recipient.  The row has five "
            "fields: iteration, the log likelihood of each haplotype, N_e "
            "and mutation.  It is not a four-column haploid row."
        ),
    }


def validate_count_matrix(
    text: str,
    donor_ids: Sequence[str],
    recipient_ids: Sequence[str],
    *,
    label: str,
    extra_column: str | None = None,
) -> dict[str, Any]:
    lines = text.splitlines()
    if not lines:
        _fail(f"{label} is empty")
    if extra_column is None:
        expected_header = ["Recipient", *donor_ids]
        row_prefix = 1
    else:
        expected_header = ["Recipient", extra_column, *donor_ids]
        row_prefix = 2
    header = lines[0].split()
    if header != expected_header:
        _fail(f"{label} header donor order/columns differ from lr.ids")
    expected_row_count = len(recipient_ids)
    if len(lines) - 1 != expected_row_count:
        _fail(f"{label} has {len(lines) - 1} rows; expected {expected_row_count}")
    donor_index = {donor: index for index, donor in enumerate(donor_ids)}
    if len(donor_index) != len(donor_ids):
        _fail("Donor IDs are not unique")
    checked_rows = 0
    self_zero_rows = 0
    extra_values: list[float] = []
    for row_number, line in enumerate(lines[1:], 1):
        fields = line.split()
        if len(fields) != len(expected_header):
            _fail(f"{label} row {row_number} has {len(fields)} fields; expected {len(expected_header)}")
        recipient = fields[0]
        if recipient != recipient_ids[row_number - 1]:
            _fail(f"{label} recipient row {row_number} is out of order")
        self_index = donor_index.get(recipient)
        if self_index is None:
            _fail(f"{label} recipient {recipient!r} is not in the donor header")
        value_offset = row_prefix
        if extra_column is not None:
            try:
                extra = float(fields[1])
            except ValueError as exc:
                raise ShardError(f"{label} row {row_number} has a malformed {extra_column}") from exc
            if not math.isfinite(extra) or extra < 0:
                _fail(f"{label} row {row_number} has a negative/non-finite {extra_column}")
            extra_values.append(extra)
        values = []
        for raw in fields[value_offset:]:
            try:
                value = float(raw)
            except ValueError as exc:
                raise ShardError(f"{label} row {row_number} has a malformed numeric value") from exc
            if not math.isfinite(value) or value < 0:
                _fail(f"{label} row {row_number} has a negative/non-finite value")
            values.append(value)
        if len(values) != len(donor_ids):
            _fail(f"{label} row {row_number} donor column count is wrong")
        if not math.isclose(values[self_index], 0.0, rel_tol=0.0, abs_tol=1e-12):
            _fail(
                f"{label} row {row_number} does not exclude the recipient's "
                f"own donor column ({recipient})"
            )
        self_zero_rows += 1
        if label == "chunkcounts" and sum(values) <= 0:
            _fail(f"{label} row {row_number} has no positive chunk count")
        checked_rows += 1
    return {
        "matrix": label,
        "rows": checked_rows,
        "donor_columns": len(donor_ids),
        "self_zero_rows": self_zero_rows,
        "extra_column": extra_column,
        "extra_values": extra_values,
        "nonnegative": True,
    }


def validate_cp_outputs(
    texts: dict[str, str],
    *,
    donor_ids: Sequence[str],
    recipient_ids: Sequence[str],
    parameters: Parameters,
    samples_gzip_header: str | None = None,
) -> dict[str, Any]:
    expected_keys = set(CP_TEXT_SUFFIXES)
    if set(texts) != expected_keys:
        _fail(f"CP output text set differs: {sorted(texts)} != {sorted(expected_keys)}")
    checks: dict[str, Any] = {}
    checks["chunkcounts"] = validate_count_matrix(
        texts["chunkcounts.out"], donor_ids, recipient_ids, label="chunkcounts"
    )
    checks["chunklengths"] = validate_count_matrix(
        texts["chunklengths.out"], donor_ids, recipient_ids, label="chunklengths"
    )
    for name in ("prop.out", "mutationprobs.out"):
        checks[name.removesuffix(".out")] = validate_count_matrix(
            texts[name], donor_ids, recipient_ids, label=name.removesuffix(".out")
        )
    for name in ("regionchunkcounts.out", "regionsquaredchunkcounts.out"):
        checks[name.removesuffix(".out")] = validate_count_matrix(
            texts[name],
            donor_ids,
            recipient_ids,
            label=name.removesuffix(".out"),
            extra_column="num.regions",
        )
    checks["EMprobs"] = validate_empar(
        texts["EMprobs.out"], recipient_ids, parameters=parameters
    )
    if samples_gzip_header is not None:
        if "EM_iter = 0" not in samples_gzip_header:
            _fail("samples.out.gz header does not report EM_iter = 0")
        if "nsamples = 0" not in samples_gzip_header:
            _fail("samples.out.gz header does not report nsamples = 0")
        checks["samples_gzip_em_iter"] = 0
        checks["samples_gzip_nsamples"] = 0
    return {
        "matrices": checks,
        "expected_donor_columns": EXPECTED_DONORS,
        "expected_recipient_rows": len(recipient_ids),
        "self_excluded_all_rows": True,
        "nonnegative_all_counts": True,
        "donor_order_equals_lr_ids": True,
        "empar": checks["EMprobs"],
        "recipient_order_validated": True,
    }


def _parse_time_v(text: str) -> dict[str, Any]:
    elapsed: float | None = None
    max_rss_kb: int | None = None
    exit_status: int | None = None
    signal_name: str | None = None
    for line in text.splitlines():
        match = re.match(r"^\s*Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)\s*$", line)
        if match:
            raw = match.group(1)
            if ":" in raw:
                parts = raw.split(":")
                if len(parts) == 2:
                    minutes, seconds = parts
                    elapsed = int(minutes) * 60 + float(seconds)
                elif len(parts) == 3:
                    hours, minutes, seconds = parts
                    elapsed = int(hours) * 3600 + int(minutes) * 60 + float(seconds)
                else:
                    _fail(f"Unrecognized GNU time elapsed format: {raw!r}")
            else:
                elapsed = float(raw)
        match = re.match(r"^\s*Maximum resident set size \(kbytes\):\s*(\d+)\s*$", line)
        if match:
            max_rss_kb = int(match.group(1))
        match = re.match(r"^\s*Exit status:\s*(\d+)\s*$", line)
        if match:
            exit_status = int(match.group(1))
        match = re.match(r"^\s*Command terminated by signal:\s*(\S+)\s*$", line)
        if match:
            signal_name = match.group(1)
    return {
        "wall_seconds_from_time": elapsed,
        "max_rss_bytes": None if max_rss_kb is None else max_rss_kb * 1024,
        "time_exit_status": exit_status,
        "terminated_signal": signal_name,
    }


def _dir_bytes(path: Path) -> int:
    total = 0
    for root, dirs, files in os.walk(path, followlinks=False):
        for name in files:
            file_path = Path(root) / name
            try:
                total += file_path.lstat().st_size
            except OSError as exc:
                _fail(f"Cannot stat output file {file_path}: {exc}")
    return total


def _cp_artifact_bytes(output_dir: Path) -> int:
    total = 0
    for name in ("cp.stdout", *(f"cp.{suffix}" for suffix in CP_ALL_SUFFIXES)):
        path = output_dir / name
        if path.exists() and not path.is_symlink():
            total += path.lstat().st_size
    return total


def _terminate_process_group(process: subprocess.Popen[bytes]) -> None:
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    except OSError:
        try:
            process.terminate()
        except OSError:
            pass
    try:
        process.wait(timeout=10)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        except OSError:
            pass
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired as exc:
            raise ShardError("Timed-out CP process could not be terminated") from exc


def _monitor_process(
    process: subprocess.Popen[bytes],
    *,
    output_dir: Path,
    timeout_seconds: float,
    min_free_bytes: int,
) -> dict[str, Any]:
    started = time.monotonic()
    timed_out = False
    disk_reserve_hit = False
    try:
        while True:
            returncode = process.poll()
            if returncode is not None:
                return {
                    "exit_code": returncode,
                    "timed_out": timed_out,
                    "disk_reserve_hit": disk_reserve_hit,
                    "wallclock_seconds": time.monotonic() - started,
                }
            elapsed = time.monotonic() - started
            if elapsed > timeout_seconds:
                timed_out = True
                _terminate_process_group(process)
                returncode = process.poll()
                return {
                    "exit_code": returncode,
                    "timed_out": timed_out,
                    "disk_reserve_hit": disk_reserve_hit,
                    "wallclock_seconds": time.monotonic() - started,
                }
            try:
                free_bytes = shutil.disk_usage(output_dir).free
            except OSError as exc:
                _fail(f"Cannot measure free space in {output_dir}: {exc}")
            if free_bytes < min_free_bytes:
                disk_reserve_hit = True
                _terminate_process_group(process)
                returncode = process.poll()
                return {
                    "exit_code": returncode,
                    "timed_out": timed_out,
                    "disk_reserve_hit": disk_reserve_hit,
                    "wallclock_seconds": time.monotonic() - started,
                }
            time.sleep(max(0.0, min(POLL_SECONDS, timeout_seconds - elapsed)))
    except BaseException:
        if process.poll() is None:
            _terminate_process_group(process)
        raise


def _run_process(
    command: Sequence[str],
    *,
    output_dir: Path,
    log_path: Path,
    resources: ResourceOptions,
) -> dict[str, Any]:
    before = shutil.disk_usage(output_dir).free
    if before < resources.min_free_bytes:
        return {
            "exit_code": None,
            "timed_out": False,
            "disk_reserve_hit": True,
            "wallclock_seconds": 0.0,
            "disk_free_before_bytes": before,
            "disk_free_after_bytes": before,
            "launch_skipped": True,
            "launch_error": (
                "free space below reserve before launch: "
                f"{before} < {resources.min_free_bytes}"
            ),
        }
    env = os.environ.copy()
    env.update(
        {
            "PYTHONDONTWRITEBYTECODE": "1",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
        }
    )
    preexec = None
    if resources.max_address_space_bytes is not None:
        limit_value = resources.max_address_space_bytes

        def preexec() -> None:  # type: ignore[no-untyped-def]
            resource.setrlimit(resource.RLIMIT_AS, (limit_value, limit_value))

    try:
        with log_path.open("xb") as log_handle:
            process = subprocess.Popen(
                list(command),
                stdout=log_handle,
                stderr=subprocess.STDOUT,
                close_fds=True,
                start_new_session=True,
                env=env,
                preexec_fn=preexec,
            )
    except FileExistsError as exc:
        return {
            "exit_code": None,
            "timed_out": False,
            "disk_reserve_hit": False,
            "wallclock_seconds": 0.0,
            "disk_free_before_bytes": before,
            "disk_free_after_bytes": before,
            "launch_skipped": False,
            "launch_error": f"refusing to overwrite CP log {log_path}",
        }
    except OSError as exc:
        return {
            "exit_code": None,
            "timed_out": False,
            "disk_reserve_hit": False,
            "wallclock_seconds": 0.0,
            "disk_free_before_bytes": before,
            "disk_free_after_bytes": before,
            "launch_skipped": False,
            "launch_error": f"cannot launch CP: {exc}",
        }
    try:
        waited = _monitor_process(
            process,
            output_dir=output_dir,
            timeout_seconds=float(resources.timeout_seconds),
            min_free_bytes=resources.min_free_bytes,
        )
    except BaseException:
        if process.poll() is None:
            _terminate_process_group(process)
        raise
    after = shutil.disk_usage(output_dir).free
    waited["disk_free_before_bytes"] = before
    waited["disk_free_after_bytes"] = after
    waited["launch_skipped"] = False
    if after < resources.min_free_bytes:
        waited["disk_reserve_hit"] = True
        if waited["exit_code"] == 0:
            waited["launch_error"] = (
                "free space below reserve after CP exit: "
                f"{after} < {resources.min_free_bytes}"
            )
    return waited


def _recipient_ids_for_spec(prov: InputProvenance, spec: ShardSpec) -> tuple[str, ...]:
    return _recipient_ids(prov, spec.start, spec.end)


def _new_status_base(spec: ShardSpec, prov: InputProvenance, binary: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": SCHEMA,
        "stage": "single_shard",
        "dry_run": False,
        "validated": False,
        "runtime_verified": False,
        "self_exclusion_runtime_verified": False,
        "empar_runtime_verified": False,
        "chromosome": spec.chrom,
        "recipient_range": [spec.start, spec.end],
        "recipient_count": len(_recipient_ids(prov, spec.start, spec.end)),
        "input_dir": str(prov.input_dir),
        "output_dir": str(spec.output_dir),
        "output_prefix": str(spec.output_dir / "cp"),
        "parameters": spec.parameters.as_dict(),
        "parameters_sha256": spec.parameters.sha256(),
        "cp_binary": binary,
        "input_provenance": prov.as_dict(),
        "input_provenance_sha256": prov.provenance_sha256,
        "runner_sha256": inventory.sha256(Path(__file__).resolve()),
        "expected": {
            "individuals": EXPECTED_INDIVIDUALS,
            "haplotypes": PHASE_ROWS,
            "donor_populations": EXPECTED_DONORS,
            "donor_individuals_per_recipient": EXPECTED_DONORS_PER_RECIPIENT,
            "donor_haplotypes_per_recipient": EXPECTED_DONOR_HAPS,
            "empar_headers_per_recipient": 1,
            "empar_iteration_rows_per_recipient": 1,
            "diploid_haplotypes_per_recipient": cp_input.HAPS_PER_INDIVIDUAL,
        },
        "all_vs_all": True,
        "haploid_flag": False,
        "donor_file": False,
        "unlinked_flag": False,
        "fold_requested": spec.parameters.fold,
        "fold_used": False,
        "fold_runtime_verified": False,
        "fold_log_line": None,
    }


def execute_shard(
    spec: ShardSpec,
    prov: InputProvenance,
    binary: dict[str, Any],
    resources: ResourceOptions,
    *,
    runner_sha256: str,
    cpu: int = 0,
) -> dict[str, Any]:
    """Run one preflighted CP shard.  Raises after writing a failure status."""
    cpu = validate_cpu(cpu)
    if runner_sha256 != inventory.sha256(Path(__file__).resolve()):
        _fail("Runner provenance hash changed before launch")
    if spec.chrom != prov.chrom:
        _fail("Shard chromosome differs from CP input provenance")
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("CP binary provenance changed before launch")
    if spec.parameters.fold and not binary.get("fold_supported"):
        _fail("fold requested but this binary does not support it")
    input_dir = prov.input_dir
    output_prefix = spec.output_dir / "cp"
    cp_argv = build_cp_argv(
        spec.chrom,
        input_dir,
        output_prefix,
        spec.start,
        spec.end,
        spec.parameters,
        fold=spec.parameters.fold,
    )
    command = full_command(cp_argv, cpu=cpu)
    cpu = validate_runtime_command(command, cp_argv, cpu=cpu)
    output_dir = create_output_directory(spec.output_dir, "shard output directory")
    if bool(spec.parameters.fold) != any("-fold" == token for token in cp_argv):
        _fail("fold parameter and -fold command flag disagree")
    provenance_value = {
        "schema": PROVENANCE_SCHEMA,
        "created_utc": _utc_now(),
        "runner": {
            "path": str(Path(__file__).resolve()),
            "sha256": runner_sha256,
        },
        "parameters": spec.parameters.as_dict(),
        "parameters_sha256": spec.parameters.sha256(),
        "input_provenance": prov.as_dict(),
        "input_provenance_sha256": prov.provenance_sha256,
        "cp_binary": binary,
        "cp_argv": list(cp_argv),
        "command": list(command),
        "cpu": cpu,
        "resources": resources.as_dict(),
        "output_prefix": str(output_prefix),
    }
    provenance_path = output_dir / "provenance.json"
    provenance_sha: str | None = None
    status: dict[str, Any] = _new_status_base(spec, prov, binary)
    status["cpu"] = cpu
    metrics: dict[str, Any] = {}
    checks: dict[str, Any] = {}
    error: str | None = None
    log_text: str | None = None
    processing: dict[str, Any] = {}
    try:
        provenance_sha = _write_json_exclusive(provenance_path, provenance_value)
        status["provenance_manifest"] = str(provenance_path)
        status["provenance_manifest_sha256"] = provenance_sha
        status["command"] = list(command)
        status["cp_argv"] = list(cp_argv)
        status["command_sha256"] = _json_sha256(list(command))
        status["resources"] = resources.as_dict()
        metrics = _run_process(
            command,
            output_dir=output_dir,
            log_path=output_dir / "cp.stdout",
            resources=resources,
        )
        status.update(
            {
                "exit_code": metrics.get("exit_code"),
                "timed_out": metrics.get("timed_out"),
                "disk_reserve_hit": metrics.get("disk_reserve_hit"),
                "wallclock_seconds": metrics.get("wallclock_seconds"),
                "disk_free_before_bytes": metrics.get("disk_free_before_bytes"),
                "disk_free_after_bytes": metrics.get("disk_free_after_bytes"),
                "launch_skipped": metrics.get("launch_skipped"),
                "launch_error": metrics.get("launch_error"),
            }
        )
        log_path = output_dir / "cp.stdout"
        if log_path.exists():
            log_text = log_path.read_text(encoding="utf-8")
            status["log_file"] = str(log_path)
            status["log_sha256"] = inventory.sha256(log_path)
            time_stats = _parse_time_v(log_text)
            status["time_stats"] = time_stats
            if time_stats["max_rss_bytes"] is not None:
                status["max_rss_bytes"] = time_stats["max_rss_bytes"]
        if metrics.get("launch_error"):
            error = str(metrics["launch_error"])
        elif metrics.get("launch_skipped"):
            error = "CP launch was skipped by the space reserve check"
        elif metrics.get("timed_out"):
            error = f"CP exceeded timeout of {resources.timeout_seconds} seconds"
        elif metrics.get("disk_reserve_hit"):
            error = "CP run violated the free-space reserve"
        elif metrics.get("exit_code") != 0:
            error = f"CP exited with status {metrics.get('exit_code')}"
        else:
            if log_text is None:
                _fail("CP stdout log is missing after a successful exit")
            recipient_ids = _recipient_ids_for_spec(prov, spec)
            processing = validate_cp_log(
                log_text,
                cp_argv=cp_argv,
                parameters=spec.parameters,
                recipient_ids=recipient_ids,
                start=spec.start,
                end=spec.end,
            )
            if processing["fold_runtime_verified"] != spec.parameters.fold:
                _fail("CP log fold evidence disagrees with the requested fold mode")
            status["fold_used"] = bool(spec.parameters.fold)
            status["fold_runtime_verified"] = bool(spec.parameters.fold)
            status["fold_log_line"] = processing.get("fold_log_line")
            if status["time_stats"]["max_rss_bytes"] is None:
                _fail("GNU time did not record maximum RSS")
            if status["time_stats"]["wall_seconds_from_time"] is None:
                _fail("GNU time did not record elapsed wall time")
            for suffix in CP_ALL_SUFFIXES:
                _require_lr_file(output_dir / f"cp.{suffix}", f"CP output {suffix}")
            texts = {
                suffix: (output_dir / f"cp.{suffix}").read_text(encoding="utf-8")
                for suffix in CP_TEXT_SUFFIXES
            }
            samples_path = output_dir / "cp.samples.out.gz"
            with gzip.open(samples_path, "rt", encoding="utf-8") as samples_handle:
                samples_header = samples_handle.readline()
            checks = validate_cp_outputs(
                texts,
                donor_ids=prov.ids,
                recipient_ids=recipient_ids,
                parameters=spec.parameters,
                samples_gzip_header=samples_header,
            )
            checks["log"] = processing
            checks["phase"] = prov.provenance.get("phase", {})
            checks["ids"] = {
                "rows": len(prov.ids),
                "ids_per_donor_population": 1,
                "population_column_equals_id": True,
                "ALL_label_present": False,
            }
            status["checks"] = checks
            verify_inputs_unchanged(prov)
            status["input_unchanged_after_run"] = True
            status["runtime_verified"] = True
            status["self_exclusion_runtime_verified"] = True
            status["empar_runtime_verified"] = True
            status["validated"] = True
            status["status"] = "complete"
    except Exception as exc:  # noqa: BLE001 - record and stop
        error = error or str(exc)
        status["validated"] = False
        status["status"] = "failed"
    if error is not None:
        status["validated"] = False
        status["status"] = "failed"
        if not status.get("error"):
            status["error"] = error
    if not status.get("status"):
        status["status"] = "failed"
    if not status.get("validated"):
        status.setdefault("validated", False)
        status.setdefault("status", "failed")
    output_hashes: dict[str, str] = {}
    for suffix in CP_ALL_SUFFIXES:
        path = output_dir / f"cp.{suffix}"
        if path.exists() and not path.is_symlink():
            try:
                output_hashes[f"cp.{suffix}"] = inventory.sha256(path)
            except OSError as exc:
                if error is None:
                    error = f"Cannot hash CP output {path}: {exc}"
    status["output_sha256"] = output_hashes
    status["cp_output_bytes"] = _cp_artifact_bytes(output_dir)
    status["output_dir_bytes_before_status"] = _dir_bytes(output_dir)
    status["error"] = error
    status["done_utc"] = _utc_now()
    if output_hashes:
        status["cp_output_file_count"] = len(output_hashes)
    status_path = output_dir / "status.json"
    try:
        _write_json_exclusive(status_path, status)
    except ShardError as exc:
        raise ShardError(f"{error or 'shard'} (also failed to write status: {exc})") from exc
    sha_lines = []
    for name in ("provenance.json", "cp.stdout", "status.json", *(
        f"cp.{suffix}" for suffix in CP_ALL_SUFFIXES
    )):
        path = output_dir / name
        if path.exists():
            sha_lines.append(f"{inventory.sha256(path)}  {name}\n")
    try:
        _write_exclusive_bytes(output_dir / "SHA256SUMS", "".join(sha_lines).encode("utf-8"))
    except ShardError as exc:
        raise ShardError(f"{error or 'shard'} (also failed to write SHA256SUMS: {exc})") from exc
    if error is not None:
        raise ShardError(error)
    status["status_file"] = str(status_path)
    return status


def dry_run_payload(
    spec: ShardSpec,
    *,
    binary: dict[str, Any],
    resources: ResourceOptions,
    cpu: int = 0,
) -> dict[str, Any]:
    cpu = validate_cpu(cpu)
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("Dry-run binary hash is not the pinned official binary")
    output_prefix = spec.output_dir / "cp"
    validate_output_target(spec.output_dir, "dry-run shard output directory")
    cp_argv = build_cp_argv(
        spec.chrom,
        CP_INPUT_BASE / spec.chrom,
        output_prefix,
        spec.start,
        spec.end,
        spec.parameters,
        fold=spec.parameters.fold,
    )
    command = full_command(cp_argv, cpu=cpu)
    cpu = validate_runtime_command(command, cp_argv, cpu=cpu)
    return {
        "schema": SCHEMA,
        "stage": "single_shard",
        "status": "dry_run",
        "dry_run": True,
        "provenance_verified": False,
        "input_validation": "skipped in dry-run; real run hashes and validates every input",
        "chromosome": spec.chrom,
        "recipient_range": [spec.start, spec.end],
        "recipient_count": (
            EXPECTED_INDIVIDUALS if spec.start == spec.end == 0
            else spec.end - spec.start + 1
        ),
        "input_dir": str(CP_INPUT_BASE / spec.chrom),
        "input_ready": os.path.lexists(CP_INPUT_BASE / spec.chrom),
        "output_dir": str(spec.output_dir),
        "output_prefix": str(output_prefix),
        "parameters": spec.parameters.as_dict(),
        "parameters_sha256": spec.parameters.sha256(),
        "cp_binary": binary,
        "cp_argv": list(cp_argv),
        "command": list(command),
        "command_sha256": _json_sha256(command),
        "cpu": cpu,
        "resources": resources.as_dict(),
        "all_vs_all": True,
        "haploid_flag": False,
        "donor_file": False,
        "unlinked_flag": False,
        "fold_requested": spec.parameters.fold,
        "fold_used": False,
        "fold_runtime_verified": False,
        "warnings": [
            "This is a dry-run. No directory was created and no process was started.",
            "Provenance is not verified in dry-run mode.",
            "Fold support here is static binary preflight, not runtime evidence.",
        ],
    }


def production_estimate(runs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    if "dense_1" not in runs or "dense_3" not in runs:
        return {
            "available": False,
            "reason": "both dense_1 and dense_3 successful measurements are required",
        }
    one = runs["dense_1"]
    three = runs["dense_3"]
    for tag, entry in (("dense_1", one), ("dense_3", three)):
        if not isinstance(entry, dict):
            return {
                "available": False,
                "reason": f"{tag} measurement is not a status record",
            }
        if entry.get("status") != "complete" or entry.get("validated") is not True:
            return {
                "available": False,
                "reason": f"{tag} is not a complete, validated successful probe",
            }
        if entry.get("fold_used") is not False:
            return {
                "available": False,
                "reason": f"{tag} is not a dense (non-fold) probe",
            }
    try:
        t1 = float(one["wallclock_seconds"])
        t3 = float(three["wallclock_seconds"])
        b1 = int(one["cp_output_bytes"])
        b3 = int(three["cp_output_bytes"])
        rss1 = int(one["max_rss_bytes"])
        rss3 = int(three["max_rss_bytes"])
    except (KeyError, TypeError, ValueError) as exc:
        return {
            "available": False,
            "reason": f"successful probe status is missing a measurement: {exc}",
        }
    if not all(math.isfinite(value) for value in (t1, t3)):
        return {
            "available": False,
            "reason": "probe wall-clock measurements are not finite",
        }
    if any(value < 0 for value in (t1, t3, b1, b3, rss1, rss3)):
        return {
            "available": False,
            "reason": "probe measurements must be nonnegative",
        }
    slope = (t3 - t1) / 2.0
    if slope < 0:
        slope = 0.0
        intercept = max(t1, t3)
    else:
        intercept = max(0.0, t1 - slope)
    byte_slope_raw = (b3 - b1) / 2.0
    if byte_slope_raw < 0:
        byte_slope = 0.0
        byte_intercept = max(b1, b3)
    else:
        byte_slope = byte_slope_raw
        byte_intercept = max(0.0, b1 - byte_slope)
    candidates = []
    for size in CANDIDATE_SHARD_SIZES:
        shards = math.ceil(EXPECTED_INDIVIDUALS / size)
        candidates.append(
            {
                "recipients_per_shard": size,
                "n_shards": shards,
                "last_shard_recipients": EXPECTED_INDIVIDUALS - (shards - 1) * size,
                "estimated_shard_wall_seconds": intercept + slope * size,
                "estimated_full_cohort_wall_seconds": shards * intercept
                + slope * EXPECTED_INDIVIDUALS,
                "estimated_full_output_bytes": shards * byte_intercept
                + byte_slope * EXPECTED_INDIVIDUALS,
            }
        )
    return {
        "available": True,
        "source_runs": {
            "dense_1_wall_seconds": t1,
            "dense_3_wall_seconds": t3,
            "dense_1_output_bytes": b1,
            "dense_3_output_bytes": b3,
            "dense_1_max_rss_bytes": rss1,
            "dense_3_max_rss_bytes": rss3,
        },
        "model": {
            "wall_seconds_per_shard": "alpha + beta * recipients",
            "alpha_seconds": intercept,
            "beta_seconds_per_recipient": slope,
            "beta_clamped_at_zero": slope == 0.0,
            "output_bytes_per_shard": "gamma + delta * recipients",
            "gamma_bytes": byte_intercept,
            "delta_bytes_per_recipient": byte_slope,
            "delta_clamped_at_zero": byte_slope == 0.0,
        },
        "candidates": candidates,
        "full_cohort_recipients": EXPECTED_INDIVIDUALS,
        "provisional": True,
        "limitations": [
            "The two-point model is provisional and uses only one- and three-recipient dense runs.",
            "Production wall time will vary with shared filesystem and CPU load.",
            "Maximum RSS is measured, not extrapolated; use a safety margin when setting limits.",
            "Output bytes include the CP stdout log, gzip samples file, 1964-column headers and all CP text outputs.",
            "No production plan was launched from this estimate by this script.",
        ],
    }


def _fold_log_likelihood_comparison(
    runs: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Compare dense/fold EMPAR likelihoods in recipient and haplotype order."""
    pairs: dict[str, Any] = {}
    result: dict[str, Any] = {
        "available": True,
        "matches": True,
        "tolerances": {
            "haplotype_rel_tol": FOLD_NLL_REL_TOL,
            "haplotype_abs_tol": FOLD_NLL_ABS_TOL,
            "sum_abs_tol": FOLD_NLL_SUM_ABS_TOL,
        },
        "pairs": pairs,
    }
    for label, dense_tag, fold_tag in (
        ("1", "dense_1", "fold_1"),
        ("3", "dense_3", "fold_3"),
    ):
        dense_records = runs[dense_tag].get("log_likelihood_records")
        fold_records = runs[fold_tag].get("log_likelihood_records")
        if not isinstance(dense_records, list) or not isinstance(fold_records, list):
            result["available"] = False
            result["matches"] = False
            result["reason"] = (
                f"EMPAR log-likelihood records are missing from both or either "
                f"of {dense_tag}/{fold_tag}"
            )
            return result
        if len(dense_records) != len(fold_records):
            result["available"] = False
            result["matches"] = False
            result["reason"] = (
                f"EMPAR log-likelihood recipient rows differ in count for "
                f"{dense_tag}/{fold_tag}"
            )
            return result
        dense_recipients = [
            record.get("recipient") if isinstance(record, dict) else None
            for record in dense_records
        ]
        fold_recipients = [
            record.get("recipient") if isinstance(record, dict) else None
            for record in fold_records
        ]
        if dense_recipients != fold_recipients:
            result["available"] = False
            result["matches"] = False
            result["reason"] = (
                f"EMPAR recipient order differs for {dense_tag}/{fold_tag}: "
                f"{dense_recipients!r} != {fold_recipients!r}"
            )
            return result
        rows: list[dict[str, Any]] = []
        pair_matches = True
        max_abs_haplotype_difference = 0.0
        max_abs_sum_difference = 0.0
        for dense_record, fold_record in zip(dense_records, fold_records):
            if not isinstance(dense_record, dict) or not isinstance(fold_record, dict):
                result["available"] = False
                result["matches"] = False
                result["reason"] = (
                    f"EMPAR log-likelihood record is not an object for "
                    f"{dense_tag}/{fold_tag}"
                )
                return result
            recipient = dense_record.get("recipient")
            if (
                not isinstance(recipient, str)
                or recipient != fold_record.get("recipient")
            ):
                result["available"] = False
                result["matches"] = False
                result["reason"] = (
                    "EMPAR log-likelihood recipient identity differs between "
                    f"{dense_tag}/{fold_tag}"
                )
                return result
            dense_values = dense_record.get("haplotype_log_likelihoods")
            fold_values = fold_record.get("haplotype_log_likelihoods")
            if (
                not isinstance(dense_values, list)
                or not isinstance(fold_values, list)
                or len(dense_values) != 2
                or len(fold_values) != 2
            ):
                result["available"] = False
                result["matches"] = False
                result["reason"] = (
                    "EMPAR log-likelihood arrays must have exactly two "
                    "haplotype entries"
                )
                return result
            try:
                dense_values = [float(value) for value in dense_values]
                fold_values = [float(value) for value in fold_values]
                dense_sum = float(dense_record["log_likelihood_sum"])
                fold_sum = float(fold_record["log_likelihood_sum"])
            except (KeyError, TypeError, ValueError) as exc:
                result["available"] = False
                result["matches"] = False
                result["reason"] = (
                    f"EMPAR log-likelihood record is malformed: {exc}"
                )
                return result
            if not all(
                math.isfinite(value)
                for value in (*dense_values, *fold_values, dense_sum, fold_sum)
            ):
                result["available"] = False
                result["matches"] = False
                result["reason"] = "EMPAR log-likelihood record is non-finite"
                return result
            if (
                dense_record.get("iteration") != 0
                or fold_record.get("iteration") != 0
            ):
                result["available"] = False
                result["matches"] = False
                result["reason"] = (
                    "EMPAR log-likelihood comparison requires iteration 0"
                )
                return result
            if not math.isclose(
                dense_sum, dense_values[0] + dense_values[1], rel_tol=1e-9, abs_tol=1e-9
            ) or not math.isclose(
                fold_sum, fold_values[0] + fold_values[1], rel_tol=1e-9, abs_tol=1e-9
            ):
                result["available"] = False
                result["matches"] = False
                result["reason"] = (
                    "EMPAR retained log-likelihood sum differs from its two "
                    "value sum"
                )
                return result
            haplotype_differences = [
                fold_value - dense_value
                for dense_value, fold_value in zip(dense_values, fold_values)
            ]
            sum_difference = fold_sum - dense_sum
            haplotype_matches = [
                math.isclose(
                    dense_value,
                    fold_value,
                    rel_tol=FOLD_NLL_REL_TOL,
                    abs_tol=FOLD_NLL_ABS_TOL,
                )
                for dense_value, fold_value in zip(dense_values, fold_values)
            ]
            sum_matches = math.isclose(
                dense_sum,
                fold_sum,
                rel_tol=FOLD_NLL_REL_TOL,
                abs_tol=FOLD_NLL_SUM_ABS_TOL,
            )
            row_matches = all(haplotype_matches) and sum_matches
            pair_matches = pair_matches and row_matches
            max_abs_haplotype_difference = max(
                max_abs_haplotype_difference,
                *(abs(value) for value in haplotype_differences),
            )
            max_abs_sum_difference = max(
                max_abs_sum_difference, abs(sum_difference)
            )
            rows.append(
                {
                    "recipient": recipient,
                    "dense_haplotype_log_likelihoods": dense_values,
                    "fold_haplotype_log_likelihoods": fold_values,
                    "dense_log_likelihood_sum": dense_sum,
                    "fold_log_likelihood_sum": fold_sum,
                    "haplotype_differences_fold_minus_dense": haplotype_differences,
                    "sum_difference_fold_minus_dense": sum_difference,
                    "haplotype_matches": haplotype_matches,
                    "sum_matches": sum_matches,
                    "matches": row_matches,
                }
            )
        pairs[label] = {
            "source_runs": {"dense": dense_tag, "fold": fold_tag},
            "recipients": dense_recipients,
            "rows": rows,
            "matches": pair_matches,
            "max_abs_haplotype_difference": max_abs_haplotype_difference,
            "max_abs_sum_difference": max_abs_sum_difference,
        }
        result["matches"] = result["matches"] and pair_matches
    return result


def fold_probe_comparison(runs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    required = (
        ("dense_1", False),
        ("fold_1", True),
        ("dense_3", False),
        ("fold_3", True),
    )
    for tag, expected_fold in required:
        entry = runs.get(tag)
        if not isinstance(entry, dict):
            return {
                "available": False,
                "reason": f"optional fold comparison requires a {tag} status record",
            }
        if entry.get("status") != "complete" or entry.get("validated") is not True:
            return {
                "available": False,
                "reason": f"optional fold comparison requires a complete, validated {tag}",
            }
        if entry.get("fold_used") is not expected_fold:
            return {
                "available": False,
                "reason": f"optional fold comparison has an unexpected fold flag for {tag}",
            }
        if entry.get("fold_runtime_verified") is not expected_fold:
            return {
                "available": False,
                "reason": f"optional fold comparison lacks runtime fold evidence for {tag}",
            }
    measured: dict[str, tuple[float, int, int]] = {}
    for tag, _ in required:
        entry = runs[tag]
        try:
            wall = float(entry["wallclock_seconds"])
            output_bytes = int(entry["cp_output_bytes"])
            max_rss = int(entry["max_rss_bytes"])
        except (KeyError, TypeError, ValueError) as exc:
            return {
                "available": False,
                "reason": f"optional fold comparison is missing a measurement: {exc}",
            }
        if not math.isfinite(wall) or min(wall, output_bytes, max_rss) < 0:
            return {
                "available": False,
                "reason": f"optional fold comparison has an invalid measurement for {tag}",
            }
        measured[tag] = (wall, output_bytes, max_rss)

    def ratio(numerator: float, denominator: float) -> float | None:
        return None if denominator == 0 else numerator / denominator

    log_likelihood_comparison = _fold_log_likelihood_comparison(runs)
    result = {
        "available": True,
        "source_runs": {
            tag: {
                "wallclock_seconds": values[0],
                "cp_output_bytes": values[1],
                "max_rss_bytes": values[2],
            }
            for tag, values in measured.items()
        },
        "fold_minus_dense_at_1": {
            "wallclock_seconds": measured["fold_1"][0] - measured["dense_1"][0],
            "cp_output_bytes": measured["fold_1"][1] - measured["dense_1"][1],
            "max_rss_bytes": measured["fold_1"][2] - measured["dense_1"][2],
        },
        "fold_minus_dense_at_3": {
            "wallclock_seconds": measured["fold_3"][0] - measured["dense_3"][0],
            "cp_output_bytes": measured["fold_3"][1] - measured["dense_3"][1],
            "max_rss_bytes": measured["fold_3"][2] - measured["dense_3"][2],
        },
        "fold_over_dense_wall_ratio_at_1": ratio(
            measured["fold_1"][0], measured["dense_1"][0]
        ),
        "fold_over_dense_wall_ratio_at_3": ratio(
            measured["fold_3"][0], measured["dense_3"][0]
        ),
        "log_likelihood_comparison": log_likelihood_comparison,
        "note": (
            "Optional comparison only; production planning and the production "
            "estimator use dense runs only.  Availability requires matching "
            "dense/fold log likelihoods per recipient haplotype in order."
        ),
    }
    if not log_likelihood_comparison["available"]:
        result["available"] = False
        result["reason"] = log_likelihood_comparison.get(
            "reason", "EMPAR log-likelihood comparison is unavailable"
        )
    elif not log_likelihood_comparison["matches"]:
        result["available"] = False
        result["reason"] = (
            "dense/fold EMPAR log likelihoods differ beyond tolerance or in order"
        )
    return result


def _chrom_target(args_chrom: str) -> list[str]:
    if args_chrom == "all":
        return list(cp_input.CHROMS)
    if args_chrom not in cp_input.CHROMS:
        _fail(f"Unsupported chromosome target: {args_chrom!r}")
    return [args_chrom]


def _plan_job_record(
    spec: ShardSpec,
    prov: InputProvenance | None,
    *,
    cpu: int = 0,
) -> dict[str, Any]:
    cpu = validate_cpu(cpu)
    if not isinstance(spec.output_dir, Path):
        spec = replace(spec, output_dir=Path(spec.output_dir))
    input_dir = CP_INPUT_BASE / spec.chrom
    output_prefix = spec.output_dir / "cp"
    cp_argv = build_cp_argv(
        spec.chrom,
        input_dir,
        output_prefix,
        spec.start,
        spec.end,
        spec.parameters,
        fold=spec.parameters.fold,
    )
    command = full_command(cp_argv, cpu=cpu)
    cpu = validate_runtime_command(command, cp_argv, cpu=cpu)
    record = {
        "tag": spec.tag,
        "chromosome": spec.chrom,
        "recipient_range": [spec.start, spec.end],
        "recipient_count": (
            EXPECTED_INDIVIDUALS if spec.start == spec.end == 0
            else spec.end - spec.start + 1
        ),
        "output_dir": str(spec.output_dir),
        "output_prefix": str(output_prefix),
        "status_file": str(spec.output_dir / "status.json"),
        "provenance_file": str(spec.output_dir / "provenance.json"),
        "status": "pending",
        "parameters": spec.parameters.as_dict(),
        "parameters_sha256": spec.parameters.sha256(),
        "input_dir": str(input_dir),
        "input_provenance_sha256": (
            None if prov is None else prov.provenance_sha256
        ),
        "input_summary_sha256": (
            None if prov is None else prov.summary_sha256
        ),
        "cp_argv": cp_argv,
        "command": command,
        "command_sha256": _json_sha256(command),
        "cpu": cpu,
        "fold_requested": spec.parameters.fold,
        "fold_used": False,
        "fold_runtime_verified": False,
        "all_vs_all": True,
        "haploid_flag": False,
        "donor_file": False,
        "expected_donor_columns": EXPECTED_DONORS,
        "expected_donor_individuals_per_recipient": EXPECTED_DONORS_PER_RECIPIENT,
    }
    return record


def build_production_plan(
    *,
    target: str,
    chromosomes: Sequence[str],
    range_size: int,
    parameters: Parameters,
    binary: dict[str, Any],
    resources: ResourceOptions,
    provenances: dict[str, InputProvenance] | None,
    dry_run: bool,
    cpus: Sequence[int] | None = None,
) -> dict[str, Any]:
    cpus = validate_cpu_list(cpus)
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("Production plan binary hash is not the pinned official binary")
    if parameters.fold and not binary.get("fold_supported"):
        _fail("Production plan fold requested but this binary does not advertise -fold/-foldU")
    if target not in ("all", *cp_input.CHROMS):
        _fail(f"Unsupported production target: {target!r}")
    if not chromosomes or len(set(chromosomes)) != len(chromosomes):
        _fail("Production plan chromosomes must be nonempty and unique")
    for chrom in chromosomes:
        if chrom not in cp_input.CHROMS:
            _fail(f"Unsupported chromosome in production plan: {chrom!r}")
    if target == "all":
        if tuple(chromosomes) != tuple(cp_input.CHROMS):
            _fail("All-chromosome plan must contain exactly the 21 canonical chromosomes")
    elif tuple(chromosomes) != (target,):
        _fail("Single-chromosome plan must contain exactly its target chromosome")
    ranges = split_ranges(EXPECTED_INDIVIDUALS, range_size)
    jobs: list[dict[str, Any]] = []
    for chrom in chromosomes:
        for start, end in ranges:
            tag = f"{chrom}:{start:04d}-{end:04d}"
            output_dir = default_shard_output_dir(chrom, start, end, parameters)
            spec = make_spec(tag, chrom, start, end, parameters, output_dir)
            prov = None if provenances is None else provenances.get(chrom)
            cpu = cpus[len(jobs) % len(cpus)]
            jobs.append(_plan_job_record(spec, prov, cpu=cpu))
    per_chrom: dict[str, list[tuple[int, int]]] = {}
    for job in jobs:
        start, end = job["recipient_range"]
        per_chrom.setdefault(job["chromosome"], []).append((start, end))
    for chrom, ranges_for_chrom in per_chrom.items():
        expected = list(range(1, EXPECTED_INDIVIDUALS + 1))
        observed = [number for start, end in ranges_for_chrom for number in range(start, end + 1)]
        if observed != expected:
            _fail(f"Plan ranges do not cover 1..1964 exactly once for {chrom}")
        for first, second in zip(ranges_for_chrom, ranges_for_chrom[1:]):
            if first[1] >= second[0]:
                _fail(f"Plan ranges overlap for {chrom}")
    coverage_counts = {
        chrom: sum(
            job["recipient_range"][1] - job["recipient_range"][0] + 1
            for job in jobs
            if job["chromosome"] == chrom
        )
        for chrom in chromosomes
    }
    plan = {
        "schema": PLAN_SCHEMA,
        "stage": "production_plan_only",
        "target": target,
        "dry_run": dry_run,
        "provenance_verified": not dry_run,
        "created_utc": _utc_now(),
        "input_validation": (
            "skipped in dry-run; real plan verifies every CP input"
            if dry_run else "all CP inputs verified by hash"
        ),
        "parameters": parameters.as_dict(),
        "parameters_sha256": parameters.sha256(),
        "parameters_base_sha256": parameters.base_sha256(),
        "fold_requested": parameters.fold,
        "fold_used": False,
        "fold_runtime_verified": False,
        "cp_binary": binary,
        "resources": resources.as_dict(),
        "cpus": list(cpus),
        "cpu_assignment": "round_robin_by_job_order",
        "range_size": range_size,
        "cohort_recipients": EXPECTED_INDIVIDUALS,
        "chromosomes": list(chromosomes),
        "expected_chromosomes": list(cp_input.CHROMS),
        "full_all_chromosome_target": target == "all",
        "jobs": jobs,
        "job_count": len(jobs),
        "range_count_per_chromosome": len(ranges),
        "coverage": {
            "expected_per_chromosome": EXPECTED_INDIVIDUALS,
            "covered_per_chromosome": coverage_counts,
            "non_overlapping": True,
            "all_ranges_start_at_one_or_previous_end_plus_one": True,
        },
        "independent_hashes": {
            "parameters": parameters.sha256(),
            "input_provenance_per_chromosome": {
                chrom: (
                    None if provenances is None or chrom not in provenances
                    else provenances[chrom].provenance_sha256
                )
                for chrom in chromosomes
            },
            "per_job_command_sha256": {
                job["tag"]: job["command_sha256"] for job in jobs
            },
            "per_job_status_file": {
                job["tag"]: job["status_file"] for job in jobs
            },
        },
        "input_provenances": (
            {
                chrom: provenances[chrom].as_dict()
                for chrom in chromosomes
                if provenances is not None and chrom in provenances
            }
            if provenances is not None
            else {}
        ),
        "combine": {
            "implemented": False,
            "phase": "later",
            "parameters_sha256": parameters.sha256(),
            "chromosomes_in_plan": list(chromosomes),
            "all_21_chromosomes_in_plan": len(chromosomes) == len(cp_input.CHROMS),
            "requirements": [
                "Every planned shard must have a validated status.json.",
                "All shards and chromosomes must have the same parameters_sha256.",
                "All 21 chromosomes must have complete, non-overlapping 1..1964 coverage.",
                "Cross-shard/chromosome aggregation is deliberately not implemented in this phase.",
            ],
            "note": (
                "This is a production plan for later single-shard execution and "
                "later combine. No combine algorithm is run or implemented here."
            ),
        },
    }
    if provenances is not None:
        for chrom in chromosomes:
            if chrom not in provenances:
                _fail(f"Missing input provenance for chromosome {chrom}")
    return plan


def _plan_preflight_outputs(plan: dict[str, Any]) -> None:
    seen: set[Path] = set()
    for job in plan["jobs"]:
        target = validate_output_target(job["output_dir"], "planned shard output directory")
        if target in seen:
            _fail(f"Duplicate planned output directory: {target}")
        seen.add(target)


def _probe_specs(
    chrom: str,
    parameters: Parameters,
    root: Path,
    *,
    fold: bool,
) -> list[ShardSpec]:
    specs = [
        make_spec("dense_1", chrom, 1, 1, replace(parameters, fold=False), root / "dense_1-1"),
        make_spec("dense_3", chrom, 1, 3, replace(parameters, fold=False), root / "dense_1-3"),
    ]
    if fold:
        specs.extend(
            [
                make_spec("fold_1", chrom, 1, 1, replace(parameters, fold=True), root / "fold_1-1"),
                make_spec("fold_3", chrom, 1, 3, replace(parameters, fold=True), root / "fold_1-3"),
            ]
        )
    return specs


def probe_dry_payload(
    chrom: str,
    parameters: Parameters,
    root: Path,
    *,
    fold: bool,
    binary: dict[str, Any],
    resources: ResourceOptions,
) -> dict[str, Any]:
    validate_probe_resources(resources)
    validate_output_target(root, "probe output root")
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("Probe binary hash is not the pinned official binary")
    if fold and not binary.get("fold_supported"):
        _fail("This ChromoPainter binary does not advertise -fold/-foldU")
    specs = _probe_specs(chrom, parameters, root, fold=fold)
    jobs = []
    for spec in specs:
        validate_output_target(spec.output_dir, "probe job output directory")
        job = dry_run_payload(spec, binary=binary, resources=resources)
        job["tag"] = spec.tag
        jobs.append(job)
    return {
        "schema": PROBE_SCHEMA,
        "stage": "cost_probe",
        "dry_run": True,
        "provenance_verified": False,
        "input_validation": "skipped in dry-run; real probe verifies the CP input",
        "chromosome": chrom,
        "parameters": parameters.as_dict(),
        "parameters_base_sha256": parameters.base_sha256(),
        "fold_requested": fold,
        "fold_binary_supported": bool(binary.get("fold_supported")),
        "fold_runtime_verified": False,
        "fold_support_evidence": "static binary preflight only; no CP run in dry-run",
        "resources": resources.as_dict(),
        "output_dir": str(root),
        "jobs": jobs,
        "fold_comparison": {
            "available": False,
            "reason": "dry-run; no probe measurements were produced",
        },
    }


def _probe_job_summary(status: dict[str, Any]) -> dict[str, Any]:
    checks = status.get("checks")
    empar_checks = checks.get("empar") if isinstance(checks, dict) else None
    log_likelihood_records = (
        empar_checks.get("log_likelihood_records")
        if isinstance(empar_checks, dict)
        else None
    )
    return {
        "chromosome": status.get("chromosome"),
        "recipient_range": status.get("recipient_range"),
        "status": status.get("status"),
        "validated": status.get("validated"),
        "exit_code": status.get("exit_code"),
        "timed_out": status.get("timed_out"),
        "disk_reserve_hit": status.get("disk_reserve_hit"),
        "wallclock_seconds": status.get("wallclock_seconds"),
        "max_rss_bytes": status.get("max_rss_bytes"),
        "cp_output_bytes": status.get("cp_output_bytes"),
        "fold_used": status.get("fold_used"),
        "fold_runtime_verified": status.get("fold_runtime_verified"),
        "log_likelihood_records": log_likelihood_records,
        "output_dir": status.get("output_dir"),
        "status_file": status.get("status_file"),
        "error": status.get("error"),
    }


def execute_probe(
    chrom: str,
    parameters: Parameters,
    root: Path,
    *,
    fold: bool,
    binary: dict[str, Any],
    resources: ResourceOptions,
    runner_sha256: str,
    prov: InputProvenance,
) -> dict[str, Any]:
    validate_probe_resources(resources)
    if binary.get("sha256") != CP_BINARY_SHA256:
        _fail("Probe binary hash is not the pinned official binary")
    if fold and not binary.get("fold_supported"):
        _fail("This ChromoPainter binary does not advertise -fold/-foldU")
    if prov.chrom != chrom:
        _fail("Probe chromosome differs from CP input provenance")
    specs = _probe_specs(chrom, parameters, root, fold=fold)
    root = create_output_directory(root, "probe output root")
    runs: dict[str, dict[str, Any]] = {}
    failure: str | None = None
    for spec in specs:
        try:
            status = execute_shard(spec, prov, binary, resources, runner_sha256=runner_sha256)
            runs[spec.tag] = _probe_job_summary(status)
        except ShardError as exc:
            failure = str(exc)
            runs[spec.tag] = {
                "status": "failed",
                "error": failure,
                "tag": spec.tag,
                "output_dir": str(spec.output_dir),
                "status_file": str(spec.output_dir / "status.json"),
            }
            break
    fold_verified = bool(
        fold
        and all(
            isinstance(runs.get(tag), dict)
            and runs[tag].get("status") == "complete"
            and runs[tag].get("validated") is True
            and runs[tag].get("fold_runtime_verified") is True
            for tag in ("fold_1", "fold_3")
        )
    )
    payload = {
        "schema": PROBE_SCHEMA,
        "stage": "cost_probe",
        "dry_run": False,
        "provenance_verified": True,
        "chromosome": chrom,
        "parameters": parameters.as_dict(),
        "parameters_base_sha256": parameters.base_sha256(),
        "fold_requested": fold,
        "fold_binary_supported": bool(binary.get("fold_supported")),
        "fold_runtime_verified": fold_verified,
        "fold_support_evidence": (
            "each fold run logged 'Using exact block-fold (-fold, Ustar=...)'"
            if fold_verified
            else "no complete fold runtime evidence"
        ),
        "resources": resources.as_dict(),
        "input_provenance": prov.as_dict(),
        "input_provenance_sha256": prov.provenance_sha256,
        "output_dir": str(root),
        "runs": runs,
        "estimates": production_estimate(runs),
        "fold_comparison": fold_probe_comparison(runs),
        "status": "failed" if failure is not None else "complete",
        "validated": failure is None,
        "error": failure,
        "done_utc": _utc_now(),
    }
    _write_json_exclusive(root / "status.json", payload)
    if failure is not None:
        raise ShardError(failure)
    return payload


def _write_plan(plan: dict[str, Any], plan_dir: Path) -> tuple[Path, str]:
    plan_dir = create_output_directory(plan_dir, "production plan directory")
    plan_path = plan_dir / "plan.json"
    plan_sha = _write_json_exclusive(plan_path, plan)
    _write_exclusive_bytes(
        plan_dir / "SHA256SUMS",
        f"{plan_sha}  plan.json\n".encode("utf-8"),
    )
    return plan_path, plan_sha


def _params_from_args(args: argparse.Namespace, *, fold: bool = False) -> Parameters:
    return Parameters(
        ne=args.ne,
        mutation=args.mutation,
        region_chunks=args.k,
        seed=args.seed,
        fold=fold,
    )


def _resources_from_args(args: argparse.Namespace) -> ResourceOptions:
    if args.command == "probe":
        return ResourceOptions(
            timeout_seconds=PROBE_TIMEOUT_SECONDS,
            min_free_bytes=int(args.min_free_gib * 1024**3),
            max_address_space_bytes=PROBE_MAX_ADDRESS_SPACE_BYTES,
        )
    max_as = None if args.max_address_space_gib == 0 else int(args.max_address_space_gib * 1024**3)
    return ResourceOptions(
        timeout_seconds=args.timeout_seconds,
        min_free_bytes=int(args.min_free_gib * 1024**3),
        max_address_space_bytes=max_as,
    )


def _add_shared_parameters(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-n", "--ne", type=float, required=True, help="explicit CP -n value")
    parser.add_argument("-M", "--mutation", type=float, required=True, help="explicit CP -M value")
    parser.add_argument("-k", "--k", type=float, required=True, help="explicit CP -k expected chunks per region")
    parser.add_argument("--seed", type=int, required=True, help="explicit CP -S seed")


def _add_shared_resources(
    parser: argparse.ArgumentParser,
    *,
    probe: bool = False,
) -> None:
    if not probe:
        parser.add_argument(
            "--timeout-seconds",
            type=int,
            default=DEFAULT_TIMEOUT_SECONDS,
            help="wall-clock timeout per CP invocation; kill and fail on expiry",
        )
    parser.add_argument(
        "--min-free-gib",
        type=float,
        default=DEFAULT_MIN_FREE_GIB,
        help="minimum free bytes on the output filesystem; kill and fail below reserve",
    )
    if not probe:
        parser.add_argument(
            "--max-address-space-gib",
            type=float,
            default=DEFAULT_MAX_ADDRESS_SPACE_GIB,
            help="optional RLIMIT_AS cap in GiB; 0 means no RLIMIT_AS cap",
        )
        return
    parser.epilog = (
        f"Probe timeout is fixed at {PROBE_TIMEOUT_SECONDS} s and RLIMIT_AS "
        f"is fixed at {PROBE_MAX_ADDRESS_SPACE_GIB} GiB."
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Plan or run a 1964-LR diploid all-vs-all CP shard beneath "
            f"{OUTPUT_BASE}; no aggregation and no default -fold."
        ),
        allow_abbrev=False,
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    run = subparsers.add_parser(
        "run",
        help="run exactly one individual range against the full 1963-individual donor panel",
    )
    run.add_argument("--chrom", required=True, choices=cp_input.CHROMS)
    run.add_argument("--start", type=int, required=True, help="1-based inclusive recipient start")
    run.add_argument("--end", type=int, required=True, help="1-based inclusive recipient end")
    _add_shared_parameters(run)
    _add_shared_resources(run)
    run.add_argument(
        "--fold",
        action="store_true",
        help="use explicit block-fold for production; default is dense",
    )
    run.add_argument(
        "--cpu",
        type=int,
        default=0,
        help="nonnegative CPU within the process affinity; replaces only taskset -c (default 0)",
    )
    run.add_argument("--output-dir", help="optional new output directory under cp_shard_v1")
    run.add_argument("--dry-run", action="store_true", help="print command and checks without creating files or running CP")

    probe = subparsers.add_parser(
        "probe",
        help="run the measured 1-recipient and 3-recipient dense probe, optionally also fold",
    )
    probe.add_argument("--chrom", required=True, choices=cp_input.CHROMS)
    _add_shared_parameters(probe)
    _add_shared_resources(probe, probe=True)
    probe.add_argument(
        "--fold",
        action="store_true",
        help="also probe the optional -fold comparison only if the pinned binary advertises it",
    )
    probe.add_argument("--output-dir", help="optional new probe root under cp_shard_v1")
    probe.add_argument("--dry-run", action="store_true", help="print probe commands without creating files or running CP")

    plan = subparsers.add_parser(
        "plan",
        help="build a non-overlapping 1..1964 production plan; combine is a later phase",
    )
    plan.add_argument(
        "--chrom",
        required=True,
        choices=(*cp_input.CHROMS, "all"),
        help="one chromosome or 'all' (21 chromosomes, same parameters)",
    )
    plan.add_argument(
        "--range-size",
        type=int,
        required=True,
        help="individuals per shard, >= 2; choose from measured probes",
    )
    _add_shared_parameters(plan)
    _add_shared_resources(plan)
    plan.add_argument(
        "--fold",
        action="store_true",
        help="use explicit block-fold for production; default is dense",
    )
    plan.add_argument(
        "--cpu",
        type=int,
        action="append",
        default=None,
        help=(
            "CPU within the process affinity; repeat to predeclare a "
            "round-robin per-shard assignment (default 0)"
        ),
    )
    plan.add_argument("--output-dir", help="optional new plan directory under cp_shard_v1")
    plan.add_argument("--dry-run", action="store_true", help="print plan without creating files")
    return parser


def _parse_target(args: argparse.Namespace) -> str:
    target = args.chrom
    return "all" if target == "all" else target


def _execute_cli(args: argparse.Namespace) -> int:
    production_fold = (
        bool(args.fold) if args.command in ("run", "plan") else False
    )
    parameters = _params_from_args(args, fold=production_fold)
    resources = _resources_from_args(args)
    if args.command == "run":
        validate_cpu(args.cpu)
    elif args.command == "plan":
        validate_cpu_list(args.cpu)
    binary = load_cp_binary()
    if production_fold and not binary.get("fold_supported"):
        _fail("This ChromoPainter binary does not advertise -fold/-foldU")
    load_tooling()
    if args.command == "run":
        start = args.start
        end = args.end
        if args.output_dir:
            output = _require_under_tree(
                args.output_dir,
                RUNS_BASE,
                "run output directory",
            )
        else:
            output = default_shard_output_dir(args.chrom, start, end, parameters)
        spec = make_spec("single", args.chrom, start, end, parameters, output)
        if args.dry_run:
            payload = dry_run_payload(
                spec,
                binary=binary,
                resources=resources,
                cpu=args.cpu,
            )
            print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
            return 0
        prov = load_cp_input(args.chrom)
        runner_sha = inventory.sha256(Path(__file__).resolve())
        status = execute_shard(
            spec,
            prov,
            binary,
            resources,
            runner_sha256=runner_sha,
            cpu=args.cpu,
        )
        print(
            json.dumps(
                {
                    "status": status.get("status"),
                    "chromosome": spec.chrom,
                    "recipient_range": [spec.start, spec.end],
                    "output_dir": str(spec.output_dir),
                    "status_file": str(spec.output_dir / "status.json"),
                    "wallclock_seconds": status.get("wallclock_seconds"),
                    "max_rss_bytes": status.get("max_rss_bytes"),
                    "cp_output_bytes": status.get("cp_output_bytes"),
                },
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 0

    if args.command == "probe":
        fold = bool(args.fold)
        if fold and not binary.get("fold_supported"):
            _fail("This ChromoPainter binary does not advertise -fold/-foldU")
        if args.output_dir:
            root = _require_under_tree(
                args.output_dir,
                PROBES_BASE,
                "probe output root",
            )
        else:
            root = default_probe_root(args.chrom, parameters, fold)
        if args.dry_run:
            payload = probe_dry_payload(
                args.chrom,
                parameters,
                root,
                fold=fold,
                binary=binary,
                resources=resources,
            )
            print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
            return 0
        prov = load_cp_input(args.chrom)
        runner_sha = inventory.sha256(Path(__file__).resolve())
        payload = execute_probe(
            args.chrom,
            parameters,
            root,
            fold=fold,
            binary=binary,
            resources=resources,
            runner_sha256=runner_sha,
            prov=prov,
        )
        print(
            json.dumps(
                {
                    "status": payload.get("status"),
                    "chromosome": args.chrom,
                    "output_dir": str(root),
                    "status_file": str(root / "status.json"),
                    "resources": payload.get("resources"),
                    "fold_requested": payload.get("fold_requested"),
                    "fold_runtime_verified": payload.get("fold_runtime_verified"),
                    "estimates": payload.get("estimates"),
                },
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 0

    if args.command == "plan":
        target = _parse_target(args)
        chromosomes = _chrom_target(args.chrom)
        if args.output_dir:
            plan_dir = _require_under_tree(
                args.output_dir,
                PLANS_BASE,
                "production plan directory",
            )
        else:
            plan_dir = default_plan_dir(target, args.range_size, parameters)
        provenance_map = None
        if not args.dry_run:
            validate_output_target(plan_dir, "production plan directory")
            provenance_map = {
                chrom: load_cp_input(chrom) for chrom in chromosomes
            }
        plan = build_production_plan(
            target=target,
            chromosomes=chromosomes,
            range_size=args.range_size,
            parameters=parameters,
            binary=binary,
            resources=resources,
            provenances=provenance_map,
            dry_run=bool(args.dry_run),
            cpus=args.cpu,
        )
        plan["plan_dir"] = str(plan_dir)
        plan["plan_file"] = str(plan_dir / "plan.json")
        if args.dry_run:
            validate_output_target(plan_dir, "dry-run production plan directory")
            _plan_preflight_outputs(plan)
            print(json.dumps(plan, indent=2, sort_keys=True, allow_nan=False))
            return 0
        _plan_preflight_outputs(plan)
        plan_path, plan_sha = _write_plan(plan, plan_dir)
        print(
            json.dumps(
                {
                    "status": "planned",
                    "target": target,
                    "job_count": plan["job_count"],
                    "range_size": args.range_size,
                    "plan_file": str(plan_path),
                    "plan_sha256": plan_sha,
                    "output_dir": str(plan_dir),
                    "combine_implemented": False,
                },
                sort_keys=True,
                allow_nan=False,
            )
        )
        return 0

    _fail(f"Unknown command: {args.command!r}")
    return 1


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        return _execute_cli(args)
    except ShardError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
