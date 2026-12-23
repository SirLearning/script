#!/usr/bin/env python3
"""Official CP fixed-likelihood fine-grid implementation.

R73/R74 use the official ChromoPainter fixed-likelihood implementation for the
fine-stage decision grid.  The vector R74 module remains comparison-only.  This
module builds exactly one official ``-i 0`` batch call for each five-window
fine cell: 2 groups x 5 windows x 25 cells = 250 calls, each with 11 common
recipients and explicit ``-f config 0 0``.  The -n/-M command values use 17g
roundtrip formatting.  Official values alone rank the 25-cell surfaces; all
2750 recipient/window/cell points are verified against the same-value
normalized vector forward without affecting that ranking.  The formal plan
reads and verifies the SHA-bound 12-row coarse_results.tsv, records full
SHA-256 hashes of the frozen dependency closure, and asserts the frozen
offsets, margin, minimum-recipient and leave-one-out thresholds.  The default
action is a read-only dry plan.  Real official jobs run only with --execute and
write to a fresh output root.  Formal selection remains false.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import predictive_grid_math as grid_math
import predictive_grid_refine as refine
import predictive_grid_run as coarse
from cp_likelihood_toy import RUN, space
from inventory import sha256
from multiregion_lr24_cp import CP, limit

Refusal = coarse.Refusal

EXPECTED_COARSE_SUMMARY_SHA256 = {
    ("lr24", "A"): "ddadd308c9dc90eb19358273a57c672f0b40958ee4aa4e145965b75df8774fcc",
    ("lr24", "B"): "c3da19010518e0a5a55d6af4c2a4f02aff3d616fcab33e88d7e922cf2155ccb5",
    ("lr24", "D"): "e2abc5071155d580ab5cf449d106371de04e483a22b9b3957ad166c7e300f5ce",
    ("cl8", "A"): "4828fd90a0b529e032319bb7ca78aa14fdfd4e765b7babefe48c9e669c5bf963",
    ("cl8", "B"): "31b904b2ba94e56d0481b1022d358ef14baed972d738dda9ae9b0635cfdf1afc",
    ("cl8", "D"): "534c652e645b9599791eba2194322651acf232c84e514457612687a88d4e5406",
    ("joint16", "A"): "3594541913889789bace52a2e76a8f46575cc735f6097f939ef0318f899984dc",
    ("joint16", "B"): "f565bc6160ed0d4f2da5472e286f1794e56ece6fce7fc56f2f4f2b143d91c845",
    ("joint16", "D"): "408c0bf88a35f233f6d3cb03c384d3efabb8a2ee02c7230fc3afddcf71fdeb25",
    ("lr23_transfer", "A"): "29bfd080697dd449dacb6953fc1c7f50b8b8ef1822bf789ea04a48ff3b3ab823",
    ("lr23_transfer", "B"): "f7ceac628926c18535364e883ec926f604bbb116511c512f735bfc249ae1d7fa",
    ("lr23_transfer", "D"): "6aebaa51c288382b1c00db656f0f90ec50232dd2111557c685e4c52fd9700a9d",
}
EXPECTED_COMBINED_COARSE_SHA256 = (
    "0dadbe7702dd4eed2cd5f50c38e143b7430d9a9fd2f9817d44dca053d1c20e8a"
)
EXPECTED_PLANNED_GROUPS = (("lr24", "D"), ("lr23_transfer", "D"))
EXPECTED_REJECTED_GROUPS = {
    ("lr24", "A"): "coarse_not_identifiable",
    ("lr24", "B"): "coarse_not_identifiable",
    ("lr24", "D"): None,
    ("cl8", "A"): "fewer_than_five_recipients",
    ("cl8", "B"): "fewer_than_five_recipients",
    ("cl8", "D"): "fewer_than_five_recipients",
    ("joint16", "A"): "fewer_than_five_recipients",
    ("joint16", "B"): "fewer_than_five_recipients",
    ("joint16", "D"): "fewer_than_five_recipients",
    ("lr23_transfer", "A"): "coarse_not_identifiable",
    ("lr23_transfer", "B"): "coarse_not_identifiable",
    ("lr23_transfer", "D"): None,
}
EXPECTED_PEAK = (1000.0, 0.001)
EXPECTED_COMMON_RECIPIENTS = 11
EXPECTED_DONOR_COUNTS = {"lr24": 24, "lr23_transfer": 23}
EXPECTED_CP_SHA256 = (
    "91bc60c09eb0f02cd9625b2d342c93f4f7258a61e490ffc0986ed51a2e5c6b80"
)
EXPECTED_COARSE_RESULTS_SHA256 = (
    "87cf406dba5772a5b08c66212278f38b6d8c275edda5236b69d5cce132b9c13b"
)
EXPECTED_FINE_GRID = (
    "For each interior coarse local maximum, exact log10 offsets "
    "-0.5,-0.25,0,0.25,0.5 on both axes; no adaptive extension."
)
EXPECTED_FINE_OFFSETS = (-0.5, -0.25, 0.0, 0.25, 0.5)
EXPECTED_FINE_STEP_LOG10 = 0.25
EXPECTED_FINE_HALF_WIDTH_LOG10 = 0.5
EXPECTED_MARGIN = 0.001
EXPECTED_MIN_COMMON_RECIPIENTS = 5
EXPECTED_LEAVE_CHROMOSOME_REQUIRED = 4
EXPECTED_LEAVE_RECIPIENT_FRACTION = 0.8
EXPECTED_DEPENDENCY_SHA256 = {
    "predictive_grid_refine.py": (
        "f47cb06104350e0b1ce19ce5026c22b011a3e91459cc0660dd20b5bf316a8c4a"
    ),
    "predictive_grid_math.py": (
        "06b1e252153eea78ddf9c9bd606ad3f0d6adcdde12b7fe48f88fc94dc0559e02"
    ),
    "predictive_grid_run.py": (
        "1b085adbbfb561b7e24c49000806c7ed985357943d777071336c2704484e9be4"
    ),
    "cp_likelihood_toy.py": (
        "7cbbe9cebf25b77819ab330b4996d82146eb465835035fc5fc73c6a8d8bc0dbb"
    ),
    "multiregion_lr24_cp.py": (
        "a2ca30bab9e68f60682afb44f4535bc3536453d555eee778568e4edef20cc10b"
    ),
    "multiregion_basis.py": (
        "ae1b7593dc5764b25daf4edf2c46491f638dd2c455cb6c24a20d14992b0bf443"
    ),
    "inventory.py": (
        "db0bc81f07cf2221d5f75eb544d879b64a250fc8907bd325873f8f296a4a92a9"
    ),
}
OFFICIAL_I = 0
SEED = 20261219
TIME_BIN = "/usr/bin/time"
LOG_DECIMAL_PLACES = 10
PARAM_TOL = 1e-10
ABS_TOL = 1e-6
CALL_TOL = 1e-8
POOLED_TOL = 1e-8
JOB_TIMEOUT_SECONDS = 1800.0
TERMINATION_GRACE_SECONDS = 5.0
DEFAULT_OUTPUT_ROOT = coarse.GRID_ROOT.parent / "predictive_grid_official_v1"
MIN_COMMON_RECIPIENTS = refine.MIN_COMMON_RECIPIENTS
LEAVE_CHROMOSOME_REQUIRED = refine.LEAVE_CHROMOSOME_REQUIRED
LEAVE_RECIPIENT_FRACTION = refine.LEAVE_RECIPIENT_FRACTION
THREAD_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "NUMBA_NUM_THREADS": "1",
}
LIMITS = (
    "Official CP fixed-likelihood (-i 0) fine grid for the two coarse-passing "
    "D groups only. Exactly 25 frozen cells per group, five training windows, "
    "11 common recipients per window, one batch call per window/cell, and an "
    "explicit -f config 0 0 selection with -n/-M formatted as 17g roundtrip "
    "strings. The official implementation alone ranks the fine surfaces; the "
    "vector R74 implementation remains verification-only. All 2750 recipient/"
    "window/cell points are cross-checked against the same-value normalized "
    "vector forward with 1e-6 absolute and 1e-8 per-called tolerances, while "
    "the official ranking uses logL/observed homozygous count equal-weighted by "
    "11 recipients and five windows. Full surface, local 5x5 boundary, gap and "
    "leave-one-out evidence are retained on gate failure; coarse hardcoded "
    "boundaries and mixed ranking are forbidden. No adaptive cells or threshold "
    "relaxation are allowed. Formal planning reads the 12 frozen coarse summary "
    "hashes from the SHA-bound coarse_results.tsv, records full SHA-256 hashes "
    "of the frozen dependency closure, and asserts the frozen offsets, margin, "
    "minimum-recipient and leave-one-out thresholds. Execution is allowed only "
    "from the absolute RUN cwd into an exclusive new directory under RUN/cp; "
    "all 250 jobs are preflighted before the first call, each call has a 1800 s "
    "timeout with process-group-only cleanup, and failures stop while preserving "
    "the output site. Formal selection is still false and reserved validation "
    "remains required."
)

_DECIMAL_LOG_RE = re.compile(r"^-?\d+\.\d{10}$")
_DECIMAL_PARAM_RE = re.compile(r"^\d+\.\d{10}$")


def _is_sha(value: Any) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(char in "0123456789abcdef" for char in value)
    )


def _require_regular_file(path: Path, label: str) -> Path:
    path = Path(path)
    if path.is_symlink():
        raise Refusal(f"{label} is a symlink: {path}")
    if not path.is_file():
        raise Refusal(f"Missing {label}: {path}")
    return path


def _read_text(path: Path, label: str) -> str:
    path = _require_regular_file(path, label)
    try:
        return path.read_text()
    except (OSError, UnicodeDecodeError) as exc:
        raise Refusal(f"Cannot read {label}: {path}") from exc


def _text_sha256(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _assert_frozen_constants() -> None:
    checks = (
        (
            "fine offsets",
            tuple(refine.FINE_OFFSETS),
            EXPECTED_FINE_OFFSETS,
        ),
        (
            "fine step",
            float(refine.FINE_STEP_LOG10),
            float(EXPECTED_FINE_STEP_LOG10),
        ),
        (
            "fine half width",
            float(refine.FINE_HALF_WIDTH_LOG10),
            float(EXPECTED_FINE_HALF_WIDTH_LOG10),
        ),
        (
            "fine declaration",
            refine.EXPECTED_FINE_GRID,
            EXPECTED_FINE_GRID,
        ),
        ("margin", float(grid_math.MARGIN), float(EXPECTED_MARGIN)),
        (
            "minimum common recipients",
            int(refine.MIN_COMMON_RECIPIENTS),
            int(EXPECTED_MIN_COMMON_RECIPIENTS),
        ),
        (
            "leave-chromosome requirement",
            int(refine.LEAVE_CHROMOSOME_REQUIRED),
            int(EXPECTED_LEAVE_CHROMOSOME_REQUIRED),
        ),
        (
            "leave-recipient fraction",
            float(refine.LEAVE_RECIPIENT_FRACTION),
            float(EXPECTED_LEAVE_RECIPIENT_FRACTION),
        ),
    )
    for label, actual, expected in checks:
        if actual != expected:
            raise Refusal(f"Frozen {label} differs: {actual!r} != {expected!r}")
    required = int(
        math.ceil(EXPECTED_LEAVE_RECIPIENT_FRACTION * EXPECTED_COMMON_RECIPIENTS)
    )
    if required != 9:
        raise Refusal("Frozen leave-recipient requirement is not 9 of 11")


def _frozen_binding() -> dict[str, Any]:
    return {
        "fine_offsets_log10": list(EXPECTED_FINE_OFFSETS),
        "fine_step_log10": EXPECTED_FINE_STEP_LOG10,
        "fine_half_width_log10": EXPECTED_FINE_HALF_WIDTH_LOG10,
        "fine_declaration": EXPECTED_FINE_GRID,
        "margin": EXPECTED_MARGIN,
        "min_common_recipients": EXPECTED_MIN_COMMON_RECIPIENTS,
        "leave_chromosome_required": EXPECTED_LEAVE_CHROMOSOME_REQUIRED,
        "leave_recipient_fraction": EXPECTED_LEAVE_RECIPIENT_FRACTION,
        "leave_recipient_required_for_11": int(
            math.ceil(
                EXPECTED_LEAVE_RECIPIENT_FRACTION * EXPECTED_COMMON_RECIPIENTS
            )
        ),
        "adaptive_extension": False,
        "formal_selection": False,
    }


def _dependency_hashes() -> dict[str, dict[str, str]]:
    base = Path(__file__).resolve().parent
    record: dict[str, dict[str, str]] = {}
    for name, expected in EXPECTED_DEPENDENCY_SHA256.items():
        path = _require_regular_file(base / name, f"dependency {name}")
        actual = sha256(path)
        if not _is_sha(expected) or actual != expected:
            raise Refusal(f"Frozen dependency SHA-256 changed: {name}")
        record[name] = {"path": str(path), "sha256": actual}
    self_path = Path(__file__).resolve()
    self_sha = sha256(self_path)
    if not _is_sha(self_sha):
        raise Refusal("Official implementation SHA-256 is malformed")
    record[self_path.name] = {"path": str(self_path), "sha256": self_sha}
    return record


def _check_path_within(root: Path, candidate: Path, label: str) -> Path:
    candidate = Path(candidate)
    if not candidate.is_absolute():
        raise Refusal(f"{label} must be absolute: {candidate}")
    try:
        relative = candidate.relative_to(root)
    except ValueError as exc:
        raise Refusal(f"{label} escapes {root}: {candidate}") from exc
    if not relative.parts or any(part in ("", ".", "..") for part in relative.parts):
        raise Refusal(f"{label} is not a proper descendant of {root}: {candidate}")
    current = root
    for part in relative.parts:
        current = current / part
        if current.is_symlink():
            raise Refusal(f"{label} contains a symlink: {current}")
    try:
        real_relative = candidate.resolve(strict=False).relative_to(root.resolve())
    except ValueError as exc:
        raise Refusal(f"{label} resolves outside {root}: {candidate}") from exc
    if not real_relative.parts:
        raise Refusal(f"{label} resolves to the base directory: {candidate}")
    return candidate


def _validate_execution_paths(
    output_root: Path,
    cwd: Path,
    run_root: Path = RUN,
) -> tuple[Path, Path]:
    run_root = Path(run_root)
    cwd = Path(cwd)
    if (
        not run_root.is_absolute()
        or run_root.is_symlink()
        or not run_root.is_dir()
        or run_root.resolve() != run_root
    ):
        raise Refusal("Official execution requires the absolute non-symlink RUN directory")
    if (
        not cwd.is_absolute()
        or cwd != run_root
        or cwd.is_symlink()
        or not cwd.is_dir()
        or cwd.resolve() != run_root
    ):
        raise Refusal("Official CP execution requires the absolute frozen RUN cwd")
    base = run_root / "cp"
    if base.is_symlink() or not base.is_dir() or base.resolve() != base:
        raise Refusal("Official execution requires a real RUN/cp directory")
    output_root = Path(output_root)
    if not output_root.is_absolute():
        raise Refusal("Official output root must be absolute")
    if output_root.is_symlink():
        raise FileExistsError(f"Fresh official output root required: {output_root}")
    _check_path_within(base, output_root, "Official output root")
    if output_root.exists():
        raise FileExistsError(f"Fresh official output root required: {output_root}")
    return output_root, cwd


def _param_text(value: float) -> str:
    number = float(value)
    if not math.isfinite(number) or number <= 0.0:
        raise Refusal(f"Invalid official parameter: {value!r}")
    text = format(number, ".17g")
    if float(text) != number:
        raise Refusal(f"Official parameter is not 17g roundtrip exact: {value!r}")
    return text


def _config_text(donors: Any, recipients: Any) -> str:
    lines = [f"{iid}\tD\n" for iid in donors]
    lines += [f"{iid}\tR\n" for iid in recipients]
    return "".join(lines)


def _validate_config(
    donors: Any, recipients: Any, config_text: str, training_ids: Any
) -> None:
    donors = tuple(donors)
    recipients = tuple(recipients)
    if not donors or not recipients:
        raise Refusal("Official config must contain donors and recipients")
    if len(set(donors)) != len(donors) or len(set(recipients)) != len(recipients):
        raise Refusal("Official config contains duplicate individuals")
    if set(donors) & set(recipients):
        raise Refusal("Official config has a donor/recipient self-copy")
    if not set(donors + recipients) <= set(training_ids):
        raise Refusal("Official config contains a nontraining or protected ID")
    if config_text != _config_text(donors, recipients):
        raise Refusal("Official config text differs from its donor/recipient lists")


def _official_argv(
    *,
    cp_path: Path,
    config_path: Path,
    ne: float,
    mu: float,
    phase_path: Path,
    ids_path: Path,
    rec_path: Path,
    prefix: Path,
) -> list[str]:
    return [
        str(cp_path),
        "cp",
        "-j",
        "-f",
        str(config_path),
        "0",
        "0",
        "-i",
        str(OFFICIAL_I),
        "-n",
        _param_text(ne),
        "-M",
        _param_text(mu),
        "-s",
        "0",
        "-S",
        str(SEED),
        "-g",
        str(phase_path),
        "-t",
        str(ids_path),
        "-r",
        str(rec_path),
        "-o",
        str(prefix),
    ]


def _validate_argv_contract(argv: Any) -> None:
    if not isinstance(argv, list) or len(argv) != 25:
        raise Refusal("Official command length differs from the frozen 25-argument contract")
    if not all(isinstance(item, str) and item for item in argv):
        raise Refusal("Official command contains an empty or non-string argument")
    if argv[1:3] != ["cp", "-j"]:
        raise Refusal("Official command mode differs from cp -j")
    if argv[3] != "-f" or argv[5:7] != ["0", "0"]:
        raise Refusal("Official command lacks explicit -f config 0 0")
    if argv[7:9] != ["-i", str(OFFICIAL_I)]:
        raise Refusal("Official command lacks frozen -i 0")
    if argv[9] != "-n" or argv[11] != "-M":
        raise Refusal("Official command parameter flag order differs")
    for index in (10, 12):
        try:
            number = float(argv[index])
        except ValueError as exc:
            raise Refusal("Official command parameter is not numeric") from exc
        if (
            not math.isfinite(number)
            or number <= 0.0
            or format(number, ".17g") != argv[index]
        ):
            raise Refusal("Official command parameter is not 17g roundtrip exact")
    if argv[13:17] != ["-s", "0", "-S", str(SEED)]:
        raise Refusal("Official command seed contract differs")
    if argv[17] != "-g" or argv[19] != "-t" or argv[21] != "-r" or argv[23] != "-o":
        raise Refusal("Official command path flag order differs")
    if any(flag in argv for flag in ("-a", "-in", "-iM", "-e")):
        raise Refusal("Official command contains an adaptive or non-fixed flag")


def _combined_coarse_sha256(plans: Any) -> str:
    ordered = sorted(plans, key=lambda plan: (plan["subgenome"], plan["cohort"]))
    body = "\n".join(
        f"{plan['subgenome']}/{plan['cohort']}\t{plan['coarse_summary_sha256']}"
        for plan in ordered
    )
    return hashlib.sha256((body + "\n").encode()).hexdigest()


def _verify_combined_coarse_hashes(plans: Any) -> str:
    if len(plans) != len(EXPECTED_COARSE_SUMMARY_SHA256):
        raise Refusal("Official planning must bind all 12 frozen coarse summaries")
    seen = {}
    for plan in plans:
        key = (plan.get("cohort"), plan.get("subgenome"))
        expected = EXPECTED_COARSE_SUMMARY_SHA256.get(key)
        if expected is None or not _is_sha(expected):
            raise Refusal(f"Unknown frozen coarse group: {key}")
        if key in seen:
            raise Refusal(f"Duplicate frozen coarse group: {key}")
        if plan.get("coarse_summary_sha256") != expected:
            raise Refusal(f"Coarse summary SHA-256 changed for {key}")
        seen[key] = plan
    if set(seen) != set(EXPECTED_COARSE_SUMMARY_SHA256):
        raise Refusal("Frozen coarse summary set differs from the R73 baseline")
    combined = _combined_coarse_sha256(plans)
    if combined != EXPECTED_COMBINED_COARSE_SHA256:
        raise Refusal("Combined coarse summary SHA-256 differs from the R73 baseline")
    return combined


def _verify_coarse_results(
    coarse_root: Path = coarse.GRID_ROOT,
    *,
    expected_results_sha256: str | None = EXPECTED_COARSE_RESULTS_SHA256,
) -> dict[tuple[str, str], str]:
    path = _require_regular_file(
        Path(coarse_root) / "coarse_results.tsv", "coarse results"
    )
    actual_file_sha = sha256(path)
    if expected_results_sha256 is not None:
        if (
            not _is_sha(expected_results_sha256)
            or actual_file_sha != expected_results_sha256
        ):
            raise Refusal("Coarse results SHA-256 differs from the frozen file")
    try:
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
    except (OSError, csv.Error) as exc:
        raise Refusal("Cannot parse coarse results") from exc
    found: dict[tuple[str, str], str] = {}
    for row in rows:
        key = (row.get("cohort"), row.get("subgenome"))
        summary = row.get("summary_sha256")
        summary_path = row.get("summary_path")
        if (
            not isinstance(key[0], str)
            or not isinstance(key[1], str)
            or key in found
            or not _is_sha(summary)
            or not isinstance(summary_path, str)
            or not summary_path
        ):
            raise Refusal("Coarse results row is malformed or duplicated")
        found[key] = summary
    if set(found) != set(EXPECTED_COARSE_SUMMARY_SHA256):
        raise Refusal("Coarse results do not contain the 12 frozen groups")
    for key, expected in EXPECTED_COARSE_SUMMARY_SHA256.items():
        if found[key] != expected:
            raise Refusal(f"Coarse summary SHA-256 changed for {key}")
    combined = _combined_coarse_sha256(
        [
            {
                "cohort": cohort,
                "subgenome": subgenome,
                "coarse_summary_sha256": summary,
            }
            for (cohort, subgenome), summary in found.items()
        ]
    )
    if combined != EXPECTED_COMBINED_COARSE_SHA256:
        raise Refusal("Coarse results combined SHA-256 differs from the R73 baseline")
    return found


def _verify_scope(plans: Any) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    planned = []
    rejected = []
    for plan in plans:
        status = plan.get("status")
        if status == "planned":
            planned.append(plan)
        elif status == "rejected":
            rejected.append(plan)
        else:
            raise Refusal(f"Unexpected vector fine-plan status: {status!r}")
    planned_keys = {(plan["cohort"], plan["subgenome"]) for plan in planned}
    if planned_keys != set(EXPECTED_PLANNED_GROUPS):
        raise Refusal("Official fine-grid planned groups differ from the R74 baseline")
    rejected_keys = {(plan["cohort"], plan["subgenome"]) for plan in rejected}
    expected_rejected = {
        key: reason
        for key, reason in EXPECTED_REJECTED_GROUPS.items()
        if reason is not None
    }
    if rejected_keys != set(expected_rejected):
        raise Refusal("Official fine-grid rejected groups differ from the R74 baseline")
    for plan in rejected:
        key = (plan["cohort"], plan["subgenome"])
        if plan.get("reason") != expected_rejected[key]:
            raise Refusal(f"Coarse rejection reason changed for {key}")
    return planned, rejected


def _verify_planned_plan(plan: dict[str, Any], contract: coarse.Contract) -> None:
    _assert_frozen_constants()
    cohort = plan["cohort"]
    subgenome = plan["subgenome"]
    if (cohort, subgenome) not in EXPECTED_PLANNED_GROUPS:
        raise Refusal(f"Unexpected planned official group: {cohort}/{subgenome}")
    if plan.get("status") != "planned":
        raise Refusal("Official group is not a planned R74 fine group")
    gate = plan.get("coarse_gate")
    if not isinstance(gate, dict) or gate.get("passed") is not True:
        raise Refusal("Official group lost its coarse gate")
    if gate.get("eligible") is not True or gate.get("accepted") is not True:
        raise Refusal("Official group is not coarse eligible/accepted")
    if gate.get("reason") != "pass":
        raise Refusal("Official group coarse gate reason is not pass")
    winner = gate.get("winner")
    if not isinstance(winner, dict) or winner.get("accepted") is not True:
        raise Refusal("Official group lacks an accepted coarse winner")
    if winner.get("reason") != "unique_interior":
        raise Refusal("Coarse winner is not a unique interior point")
    if winner.get("cell") != [EXPECTED_PEAK[0], EXPECTED_PEAK[1]]:
        raise Refusal("Coarse winner differs from the frozen center")
    if gate.get("common_recipient_count") != EXPECTED_COMMON_RECIPIENTS:
        raise Refusal("Coarse gate common recipient count differs")
    if gate.get("common_recipient_count") < EXPECTED_MIN_COMMON_RECIPIENTS:
        raise Refusal("Coarse gate is below the frozen minimum recipient count")
    if gate.get("leave_chromosome_required") != EXPECTED_LEAVE_CHROMOSOME_REQUIRED:
        raise Refusal("Coarse leave-chromosome requirement differs from the freeze")
    if gate.get(
        "leave_recipient_required"
    ) != int(
        math.ceil(
            EXPECTED_LEAVE_RECIPIENT_FRACTION * EXPECTED_COMMON_RECIPIENTS
        )
    ):
        raise Refusal("Coarse leave-recipient requirement differs from the freeze")
    if gate.get("leave_chromosome_same") != 5:
        raise Refusal("Coarse leave-chromosome stability differs")
    if gate.get("leave_recipient_same") != EXPECTED_COMMON_RECIPIENTS:
        raise Refusal("Coarse leave-recipient stability differs")
    if plan.get("formal_selection") is not False:
        raise Refusal("Official fine plan must keep formal selection false")
    if plan.get("official_validation_required") is not True:
        raise Refusal("Official fine plan must require official validation")
    if plan.get("official_comparison_required") is not True:
        raise Refusal("Official fine plan must require official comparison")

    windows = tuple(contract.subgenomes.get(subgenome, ()))
    if plan.get("windows") != list(windows) or len(windows) != 5:
        raise Refusal("Official group does not cover the five frozen windows")
    spec = contract.cohorts.get(cohort)
    if spec is None:
        raise Refusal(f"Missing frozen cohort: {cohort}")
    donors = list(spec.donors)
    if len(donors) != EXPECTED_DONOR_COUNTS[cohort]:
        raise Refusal("Frozen donor count differs from the R74 baseline")
    common = plan.get("common_recipients")
    if (
        not isinstance(common, list)
        or len(common) != EXPECTED_COMMON_RECIPIENTS
        or len(set(common)) != len(common)
        or not set(common) <= set(spec.tune)
    ):
        raise Refusal("Official group must have exactly 11 frozen common recipients")
    if set(donors) & set(common):
        raise Refusal("Official donors and common recipients overlap")
    if not set(donors + common) <= set(contract.training_ids):
        raise Refusal("Official group contains a nontraining or protected ID")
    if plan.get("classes") is not None:
        raise Refusal("Official D lr24/lr23_transfer groups must not have joint classes")

    fine_grid = plan.get("fine_grid")
    if not isinstance(fine_grid, dict):
        raise Refusal("Official group lacks the frozen fine-grid declaration")
    if fine_grid.get("declaration") != EXPECTED_FINE_GRID:
        raise Refusal("Official fine-grid declaration differs from the freeze")
    if fine_grid.get("adaptive_extension") is not False:
        raise Refusal("Official fine grid must not adaptively extend")
    if fine_grid.get("cells_per_peak") != 25:
        raise Refusal("Official fine grid must have exactly 25 cells per peak")
    if fine_grid.get("peak_count") != 1:
        raise Refusal("Official fine grid must have exactly one peak")
    if fine_grid.get("offsets_log10") != list(EXPECTED_FINE_OFFSETS):
        raise Refusal("Official fine-grid log10 offsets differ from the freeze")
    if fine_grid.get("step_log10") != EXPECTED_FINE_STEP_LOG10:
        raise Refusal("Official fine-grid step differs from the freeze")
    if fine_grid.get("half_width_log10") != EXPECTED_FINE_HALF_WIDTH_LOG10:
        raise Refusal("Official fine-grid half width differs from the freeze")

    peaks = plan.get("peaks")
    if not isinstance(peaks, list) or len(peaks) != 1:
        raise Refusal("Official group must have exactly one planned peak")
    peak = peaks[0]
    coarse_peak = peak.get("coarse_peak")
    if not isinstance(coarse_peak, dict):
        raise Refusal("Official peak lacks its coarse anchor")
    if (
        float(coarse_peak.get("Ne")) != EXPECTED_PEAK[0]
        or float(coarse_peak.get("mu")) != EXPECTED_PEAK[1]
    ):
        raise Refusal("Official fine-grid center differs from (1000, 0.001)")
    if peak.get("is_coarse_winner") is not True:
        raise Refusal("Official peak is not the coarse winner")
    cells = peak.get("fine_cells")
    expected_cells = [
        [float(ne), float(mu)]
        for ne, mu in refine.fine_cells_for_peak(EXPECTED_PEAK)
    ]
    if cells != expected_cells:
        raise Refusal("Official fine cells differ from the frozen 5x5 grid")
    if plan.get("fine_union_cells") != expected_cells:
        raise Refusal("Official fine union differs from the single-peak grid")


def _verify_mask(
    mask: coarse.WindowMask,
    *,
    cohort: str,
    chromosome: str,
    plan: dict[str, Any],
    contract: coarse.Contract,
    common: list[str],
) -> dict[str, Any]:
    if mask.cohort != cohort or mask.chromosome != chromosome:
        raise Refusal("Loaded official mask identity differs")
    if mask.directory.is_symlink():
        raise Refusal(f"Official mask directory is a symlink: {mask.directory}")
    if mask.summary_sha256 != plan["mask_summary_sha256"].get(chromosome):
        raise Refusal(f"Official mask summary hash differs: {chromosome}")
    if dict(mask.input_sha256) != plan["input_sha256"].get(chromosome):
        raise Refusal(f"Official mask input hash differs: {chromosome}")
    if dict(mask.manifest_sha256) != dict(contract.manifest_sha256):
        raise Refusal(f"Official mask manifest hash differs: {chromosome}")
    if list(mask.donors) != list(contract.cohorts[cohort].donors):
        raise Refusal(f"Official mask donor order differs: {chromosome}")
    if len(mask.calls) != len(mask.recipients):
        raise Refusal(f"Official mask call vector differs: {chromosome}")
    if not set(common) <= set(mask.recipients):
        raise Refusal(f"Official common recipient missing: {chromosome}")
    if set(mask.donors) & set(common):
        raise Refusal(f"Official donor/recipient overlap: {chromosome}")
    if not set(mask.donors + tuple(common)) <= set(contract.training_ids):
        raise Refusal(f"Official mask contains a nontraining ID: {chromosome}")

    phase_path = mask.directory / f"{cohort}.phase"
    ids_path = mask.directory / f"{cohort}.ids"
    rec_path = mask.directory / f"{cohort}.rec"
    artifacts = {}
    for path, label in (
        (phase_path, "phase"),
        (ids_path, "ids"),
        (rec_path, "rec"),
    ):
        _require_regular_file(path, f"official {label} {chromosome}")
        actual = sha256(path)
        expected = mask.artifact_sha256.get(str(path))
        if not _is_sha(expected) or actual != expected:
            raise Refusal(f"Official {label} artifact hash differs: {chromosome}")
        artifacts[label] = {"path": str(path), "sha256": actual}
    return {
        "chromosome": chromosome,
        "directory": str(mask.directory),
        "summary_sha256": mask.summary_sha256,
        "manifest_sha256": dict(mask.manifest_sha256),
        "input_sha256": dict(mask.input_sha256),
        "artifact_sha256": dict(mask.artifact_sha256),
        "markers": mask.markers,
        "donors": list(mask.donors),
        "recipients": list(mask.recipients),
        "ineligible": list(mask.ineligible),
        "calls": [int(value) for value in mask.calls],
        "phase_path": artifacts["phase"]["path"],
        "phase_sha256": artifacts["phase"]["sha256"],
        "ids_path": artifacts["ids"]["path"],
        "ids_sha256": artifacts["ids"]["sha256"],
        "rec_path": artifacts["rec"]["path"],
        "rec_sha256": artifacts["rec"]["sha256"],
    }


def _build_jobs(
    plan: dict[str, Any],
    masks: list[coarse.WindowMask],
    *,
    output_root: Path,
    config_path: Path,
    config_sha256: str,
    cp_path: Path,
) -> list[dict[str, Any]]:
    cohort = plan["cohort"]
    subgenome = plan["subgenome"]
    common = list(plan["common_recipients"])
    cells = [
        (float(item[0]), float(item[1]))
        for item in plan["peaks"][0]["fine_cells"]
    ]
    jobs = []
    prefixes = set()
    for mask in masks:
        chromosome = mask.chromosome
        if len(cells) != 25:
            raise Refusal("Official fine grid is not 25 cells")
        for index, (ne, mu) in enumerate(cells):
            job_dir = (
                Path(output_root)
                / cohort
                / subgenome
                / "jobs"
                / chromosome
                / f"cell_{index:02d}"
            )
            prefix = job_dir / "run"
            if str(prefix) in prefixes:
                raise Refusal("Official job prefix is not unique")
            prefixes.add(str(prefix))
            argv = _official_argv(
                cp_path=cp_path,
                config_path=config_path,
                ne=ne,
                mu=mu,
                phase_path=Path(mask.directory) / f"{cohort}.phase",
                ids_path=Path(mask.directory) / f"{cohort}.ids",
                rec_path=Path(mask.directory) / f"{cohort}.rec",
                prefix=prefix,
            )
            _validate_argv_contract(argv)
            jobs.append(
                {
                    "cohort": cohort,
                    "subgenome": subgenome,
                    "chromosome": chromosome,
                    "cell_index": index,
                    "Ne": float(ne),
                    "mu": float(mu),
                    "ne_text": _param_text(ne),
                    "mu_text": _param_text(mu),
                    "donor_count": len(mask.donors),
                    "recipient_count": len(common),
                    "recipients": list(common),
                    "config_path": str(config_path),
                    "config_sha256": config_sha256,
                    "phase_path": str(Path(mask.directory) / f"{cohort}.phase"),
                    "phase_sha256": mask.artifact_sha256.get(
                        str(Path(mask.directory) / f"{cohort}.phase")
                    ),
                    "ids_path": str(Path(mask.directory) / f"{cohort}.ids"),
                    "ids_sha256": mask.artifact_sha256.get(
                        str(Path(mask.directory) / f"{cohort}.ids")
                    ),
                    "rec_path": str(Path(mask.directory) / f"{cohort}.rec"),
                    "rec_sha256": mask.artifact_sha256.get(
                        str(Path(mask.directory) / f"{cohort}.rec")
                    ),
                    "mask_summary_sha256": mask.summary_sha256,
                    "mask_input_sha256": dict(mask.input_sha256),
                    "prefix": str(prefix),
                    "job_dir": str(job_dir),
                    "stdout_path": str(Path(str(prefix) + ".stdout")),
                    "status_path": str(Path(str(prefix) + ".status.json")),
                    "emprob_path": str(Path(str(prefix) + ".EMprobs.out")),
                    "chunkcounts_path": str(Path(str(prefix) + ".chunkcounts.out")),
                    "argv": argv,
                    "official_i": OFFICIAL_I,
                    "seed": SEED,
                    "batch": True,
                }
            )
    return jobs


def _build_group(
    plan: dict[str, Any],
    contract: coarse.Contract,
    masks: list[coarse.WindowMask],
    *,
    output_root: Path,
    cp_path: Path,
) -> dict[str, Any]:
    cohort = plan["cohort"]
    subgenome = plan["subgenome"]
    common = list(plan["common_recipients"])
    first_mask = masks[0]
    config_text = _config_text(first_mask.donors, common)
    _validate_config(
        first_mask.donors, common, config_text, contract.training_ids
    )
    config_path = Path(output_root) / cohort / subgenome / f"{cohort}.donors"
    config_sha256 = _text_sha256(config_text)
    for mask in masks:
        if _config_text(mask.donors, common) != config_text:
            raise Refusal("Official config differs across windows")
    jobs = _build_jobs(
        plan,
        masks,
        output_root=output_root,
        config_path=config_path,
        config_sha256=config_sha256,
        cp_path=cp_path,
    )
    mask_records = []
    for mask in masks:
        mask_records.append(
            _verify_mask(
                mask,
                cohort=cohort,
                chromosome=mask.chromosome,
                plan=plan,
                contract=contract,
                common=common,
            )
        )
    return {
        "cohort": cohort,
        "subgenome": subgenome,
        "status": "planned",
        "formal_selection": False,
        "official_i": OFFICIAL_I,
        "seed": SEED,
        "coarse_summary_sha256": plan["coarse_summary_sha256"],
        "coarse_gate": plan["coarse_gate"],
        "coarse_surface": plan["coarse_surface"],
        "mask_summary_sha256": dict(plan["mask_summary_sha256"]),
        "input_sha256": {
            chromosome: dict(values)
            for chromosome, values in plan["input_sha256"].items()
        },
        "windows": list(plan["windows"]),
        "common_recipients": list(common),
        "donor_count": len(first_mask.donors),
        "recipient_count": len(common),
        "classes": plan.get("classes"),
        "fine_grid": plan["fine_grid"],
        "peaks": plan["peaks"],
        "fine_cells": [
            [float(item[0]), float(item[1])]
            for item in plan["peaks"][0]["fine_cells"]
        ],
        "fine_union_cells": plan["fine_union_cells"],
        "config": {
            "path": str(config_path),
            "text": config_text,
            "sha256": config_sha256,
            "donor_count": len(first_mask.donors),
            "recipient_count": len(common),
        },
        "masks": mask_records,
        "jobs": jobs,
        "job_count": len(jobs),
        "task_axes": {
            "windows": len(plan["windows"]),
            "cells": 25,
            "recipients_per_call": len(common),
            "verification_points": len(plan["windows"]) * 25 * len(common),
            "official_i": OFFICIAL_I,
            "seed": SEED,
            "parameter_format": "17g roundtrip",
        },
    }


def build_official_plan(
    plans: Any,
    contract: coarse.Contract,
    *,
    roots: coarse.MaskRoots | None = None,
    coarse_root: Path = coarse.GRID_ROOT,
    output_root: Path = DEFAULT_OUTPUT_ROOT,
    check_fresh: bool = False,
    cp_path: Path = CP,
    mask_loader: Any = None,
    expected_cp_sha256: str | None = EXPECTED_CP_SHA256,
) -> dict[str, Any]:
    _assert_frozen_constants()
    if len(plans) != 12:
        raise Refusal("Official planning requires all 12 vector fine plans")
    dependencies = _dependency_hashes()
    combined = _verify_combined_coarse_hashes(plans)
    planned, rejected = _verify_scope(plans)
    output_root = Path(output_root)
    output_root_exists = output_root.exists() or output_root.is_symlink()
    if check_fresh and output_root_exists:
        raise FileExistsError(f"Fresh official output root required: {output_root}")
    cp_path = _require_regular_file(Path(cp_path), "official CP binary")
    cp_sha256 = sha256(cp_path)
    if expected_cp_sha256 is not None:
        if not _is_sha(expected_cp_sha256) or cp_sha256 != expected_cp_sha256:
            raise Refusal("Official CP binary SHA-256 differs from the frozen binary")
    roots = coarse.MaskRoots() if roots is None else roots
    if mask_loader is None:
        mask_loader = coarse.load_window_mask

    groups = []
    for plan in planned:
        _verify_planned_plan(plan, contract)
        cohort = plan["cohort"]
        subgenome = plan["subgenome"]
        windows = tuple(plan["windows"])
        masks = [mask_loader(cohort, chrom, contract, roots) for chrom in windows]
        if {mask.chromosome for mask in masks} != set(windows):
            raise Refusal("Loaded official masks do not cover the five windows")
        group = _build_group(
            plan,
            contract,
            masks,
            output_root=output_root,
            cp_path=cp_path,
        )
        groups.append(group)

    job_count = sum(len(group["jobs"]) for group in groups)
    if job_count != 250:
        raise Refusal(f"Official fine-grid job count is not 250: {job_count}")
    for group in groups:
        if len(group["jobs"]) != 125:
            raise Refusal("Official group does not have 125 batch calls")
        if any(job["recipient_count"] != EXPECTED_COMMON_RECIPIENTS for job in group["jobs"]):
            raise Refusal("Official batch call recipient count differs")
        if any(job["batch"] is not True for job in group["jobs"]):
            raise Refusal("Official call is not marked as a batch call")

    expected_summary_sha256 = {
        f"{cohort}/{subgenome}": EXPECTED_COARSE_SUMMARY_SHA256[(cohort, subgenome)]
        for cohort in coarse.COHORTS
        for subgenome in coarse.SUBGENOMES
    }
    summary_sha256 = {
        f"{plan['cohort']}/{plan['subgenome']}": plan["coarse_summary_sha256"]
        for plan in sorted(
            plans, key=lambda item: (item["subgenome"], item["cohort"])
        )
    }
    return {
        "stage": "official_fine_plan",
        "mode": "official_cp_fixed_fine_grid",
        "primary": "official_cp",
        "vector_role": "comparison_only",
        "formal_selection": False,
        "official_grid": True,
        "official_validation_required": True,
        "official_comparison_required": True,
        "reserved_validation_required": True,
        "official_i": OFFICIAL_I,
        "seed": SEED,
        "cp_path": str(cp_path),
        "cp_sha256": cp_sha256,
        "time_bin": TIME_BIN,
        "job_timeout_seconds": JOB_TIMEOUT_SECONDS,
        "official_cwd": str(RUN),
        "thread_env": dict(THREAD_ENV),
        "output_root": str(output_root),
        "output_root_exists": output_root_exists,
        "manifest_sha256": dict(contract.manifest_sha256),
        "dependencies": dependencies,
        "groups_checked": len(plans),
        "planned_groups": [
            f"{group['cohort']}/{group['subgenome']}" for group in groups
        ],
        "rejected_groups": [
            {
                "group": f"{plan['cohort']}/{plan['subgenome']}",
                "reason": plan["reason"],
                "coarse_summary_sha256": plan["coarse_summary_sha256"],
                "common_recipient_count": len(
                    plan.get("common_recipients", [])
                ),
            }
            for plan in rejected
        ],
        "counts": {"planned": len(groups), "rejected": len(rejected)},
        "job_count": job_count,
        "jobs_by_group": {
            f"{group['cohort']}/{group['subgenome']}": len(group["jobs"])
            for group in groups
        },
        "task_axes": {
            "groups": len(groups),
            "windows": 5,
            "cells": 25,
            "recipients_per_call": EXPECTED_COMMON_RECIPIENTS,
            "official_i": OFFICIAL_I,
            "seed": SEED,
            "calls": job_count,
            "recipient_cell_values": job_count * EXPECTED_COMMON_RECIPIENTS,
            "verification_points": job_count * EXPECTED_COMMON_RECIPIENTS,
            "parameter_format": "17g roundtrip",
        },
        "verification": {
            "official_ranking": True,
            "vector_role": "verification_only",
            "vector_ranking": False,
            "same_value_normalized_forward": True,
            "point_count": job_count * EXPECTED_COMMON_RECIPIENTS,
            "abs_tol": ABS_TOL,
            "per_call_tol": CALL_TOL,
            "pooled_tol": POOLED_TOL,
            "unit": "logL/observed homozygous count, equal over 11 recipients and 5 windows",
        },
        "fine_grid": groups[0]["fine_grid"] if groups else None,
        "coarse_baseline": {
            "combined_sha256": combined,
            "expected_combined_sha256": EXPECTED_COMBINED_COARSE_SHA256,
            "summary_sha256": summary_sha256,
            "expected_summary_sha256": expected_summary_sha256,
        },
        "binding": {
            "coarse_results": {
                "path": str(Path(coarse_root) / "coarse_results.tsv"),
                "sha256": EXPECTED_COARSE_RESULTS_SHA256,
                "summary_sha256": expected_summary_sha256,
            },
            "coarse_combined_sha256": combined,
            "planner": dependencies["predictive_grid_refine.py"],
            "math": dependencies["predictive_grid_math.py"],
            "dependencies": dependencies,
            "frozen": _frozen_binding(),
            "official_cp": {"path": str(cp_path), "sha256": cp_sha256},
            "script": dependencies[Path(__file__).resolve().name],
        },
        "thresholds": {
            "margin": grid_math.MARGIN,
            "min_common_recipients": MIN_COMMON_RECIPIENTS,
            "leave_chromosome_required": LEAVE_CHROMOSOME_REQUIRED,
            "leave_recipient_fraction": LEAVE_RECIPIENT_FRACTION,
            "official_abs_tol": ABS_TOL,
            "official_per_call_tol": CALL_TOL,
            "vector_pooled_tol": POOLED_TOL,
            "parameter_print_tolerance": PARAM_TOL,
            "log_decimal_places": LOG_DECIMAL_PLACES,
        },
        "groups": groups,
        "limits": LIMITS,
    }


def load_frozen_vector_plans(
    *,
    contract: coarse.Contract | None = None,
    roots: coarse.MaskRoots | None = None,
    coarse_root: Path = coarse.GRID_ROOT,
    expected_results_sha256: str | None = EXPECTED_COARSE_RESULTS_SHA256,
) -> tuple[coarse.Contract, coarse.MaskRoots, list[dict[str, Any]]]:
    _assert_frozen_constants()
    contract = coarse.load_contract() if contract is None else contract
    roots = coarse.MaskRoots() if roots is None else roots
    expected_summaries = _verify_coarse_results(
        coarse_root, expected_results_sha256=expected_results_sha256
    )
    plans = []
    for cohort in coarse.COHORTS:
        for subgenome in coarse.SUBGENOMES:
            expected = expected_summaries[(cohort, subgenome)]
            if not _is_sha(expected):
                raise Refusal(f"Missing frozen coarse summary SHA-256: {cohort}/{subgenome}")
            plan = refine.plan_refinement(
                cohort,
                subgenome,
                contract=contract,
                roots=roots,
                coarse_root=coarse_root,
                expected_coarse_summary_sha256=expected,
            )
            if plan.get("coarse_summary_sha256") != expected:
                raise Refusal(
                    f"Fine plan did not bind expected coarse summary: {cohort}/{subgenome}"
                )
            plans.append(plan)
    _verify_combined_coarse_hashes(plans)
    return contract, roots, plans


def plan_official_all(
    *,
    contract: coarse.Contract | None = None,
    roots: coarse.MaskRoots | None = None,
    coarse_root: Path = coarse.GRID_ROOT,
    output_root: Path = DEFAULT_OUTPUT_ROOT,
    check_fresh: bool = False,
    cp_path: Path = CP,
    expected_cp_sha256: str | None = EXPECTED_CP_SHA256,
    plans: Any = None,
    mask_loader: Any = None,
) -> dict[str, Any]:
    contract = coarse.load_contract() if contract is None else contract
    roots = coarse.MaskRoots() if roots is None else roots
    if plans is None:
        contract, roots, plans = load_frozen_vector_plans(
            contract=contract, roots=roots, coarse_root=coarse_root
        )
    return build_official_plan(
        plans,
        contract,
        roots=roots,
        coarse_root=coarse_root,
        output_root=output_root,
        check_fresh=check_fresh,
        cp_path=cp_path,
        mask_loader=mask_loader,
        expected_cp_sha256=expected_cp_sha256,
    )


def _parse_stdout(
    text: str,
    argv: list[str],
    donor_count: int,
    recipient_count: int,
    ne: float,
    mu: float,
) -> dict[str, Any]:
    lines = text.splitlines()
    if not lines or lines[0] != "Running in cp mode":
        raise Refusal("Official stdout lacks the CP mode header")
    expected_head = [str(item) for item in argv[1:]]
    if lines[1 : 1 + len(expected_head)] != expected_head:
        raise Refusal("Official stdout command echo differs from the planned argv")
    donor_match = re.search(r"(?m)^\s*num donor pops = (\d+)\s*$", text)
    if not donor_match or int(donor_match.group(1)) != donor_count:
        raise Refusal("Official stdout donor count differs")
    recipient_match = re.search(
        r"(?m)^\s*Using individuals \[1 - (\d+)\] as recipients\s*$", text
    )
    if not recipient_match or int(recipient_match.group(1)) != recipient_count:
        raise Refusal("Official stdout recipient range differs")
    if not re.search(r"(?m)^\s*Number of EM-runs = 0\s*$", text):
        raise Refusal("Official stdout reports a nonzero EM run count")
    if "ChromoPainter completed successfully." not in text:
        raise Refusal("Official stdout lacks successful completion")
    ne_match = re.search(r"(?m)^\s*N_e value = (\S+)\s*$", text)
    mu_match = re.search(r"(?m)^\s*Global mutation value = (\S+)\s*$", text)
    if not ne_match or not mu_match:
        raise Refusal("Official stdout lacks fixed-parameter lines")
    log_ne = float(ne_match.group(1))
    log_mu = float(mu_match.group(1))
    if not math.isfinite(log_ne) or abs(log_ne - ne) > 5e-7:
        raise Refusal("Official stdout N_e value differs from the planned cell")
    if not math.isfinite(log_mu) or abs(log_mu - mu) > 5e-7:
        raise Refusal("Official stdout mutation value differs from the planned cell")
    time_command = f'Command being timed: "{" ".join(str(item) for item in argv)}"'
    if time_command not in text:
        raise Refusal("Official stdout time command differs from the planned argv")
    exit_match = re.search(r"(?m)^\s*Exit status: (\d+)\s*$", text)
    if not exit_match or int(exit_match.group(1)) != 0:
        raise Refusal("Official stdout exit status is not zero")
    return {
        "head_match": True,
        "time_command_match": True,
        "donor_count": int(donor_match.group(1)),
        "recipient_count": int(recipient_match.group(1)),
        "em_runs": 0,
        "log_ne_text": ne_match.group(1),
        "log_mu_text": mu_match.group(1),
        "log_ne_value": log_ne,
        "log_mu_value": log_mu,
        "exit_status": int(exit_match.group(1)),
    }


def _parse_emprob(
    text: str,
    recipients: Any,
    ne: float,
    mu: float,
) -> tuple[dict[str, float], dict[str, dict[str, str]]]:
    lines = text.splitlines()
    recipients = list(recipients)
    if len(lines) != 2 * len(recipients):
        raise Refusal("Official EMPAR row count differs from the recipient count")
    values = {}
    raw = {}
    for index in range(0, len(lines), 2):
        header = lines[index]
        if not header.startswith("EMPAR for "):
            raise Refusal("Malformed official EMPAR header")
        iid = header[len("EMPAR for ") :]
        if not iid or iid in values:
            raise Refusal("Duplicate or empty official EMPAR recipient")
        fields = lines[index + 1].split()
        if len(fields) != 4:
            raise Refusal("Official EMPAR row does not have four fields")
        if fields[0] != "0":
            raise Refusal("Official EMPAR row is not iteration zero")
        if not _DECIMAL_LOG_RE.match(fields[1]):
            raise Refusal("Official EMPAR log likelihood is not a 10-decimal number")
        if not _DECIMAL_PARAM_RE.match(fields[2]) or not _DECIMAL_PARAM_RE.match(
            fields[3]
        ):
            raise Refusal("Official EMPAR parameters are not 10-decimal numbers")
        log_likelihood = float(fields[1])
        output_ne = float(fields[2])
        output_mu = float(fields[3])
        if not math.isfinite(log_likelihood):
            raise Refusal("Official EMPAR log likelihood is nonfinite")
        if not math.isfinite(output_ne) or abs(output_ne - ne) > PARAM_TOL:
            raise Refusal("Official EMPAR N_e print differs from the planned cell")
        if not math.isfinite(output_mu) or abs(output_mu - mu) > PARAM_TOL:
            raise Refusal("Official EMPAR mutation print differs from the planned cell")
        values[iid] = log_likelihood
        raw[iid] = {
            "log_likelihood": fields[1],
            "Ne": fields[2],
            "mu": fields[3],
        }
    if set(values) != set(recipients):
        raise Refusal("Official EMPAR recipient set differs from the batch config")
    return values, raw


def _parse_chunkcounts(
    text: str,
    donors: Any,
    recipients: Any,
) -> list[str]:
    lines = text.splitlines()
    donors = list(donors)
    recipients = list(recipients)
    if len(lines) != len(recipients) + 1:
        raise Refusal("Official chunkcounts row count differs")
    header = lines[0].split()
    if not header or header[0] != "Recipient":
        raise Refusal("Official chunkcounts header is malformed")
    if len(header) != len(donors) + 1:
        raise Refusal("Official chunkcounts donor count differs")
    if set(header[1:]) != set(donors) or len(set(header[1:])) != len(donors):
        raise Refusal("Official chunkcounts donor set differs")
    seen = set()
    for line in lines[1:]:
        row = line.split()
        if len(row) != len(donors) + 1:
            raise Refusal("Official chunkcounts row width differs")
        iid = row[0]
        if iid in seen or iid not in recipients:
            raise Refusal("Official chunkcounts recipient set differs")
        try:
            values = [float(value) for value in row[1:]]
        except ValueError as exc:
            raise Refusal("Official chunkcounts value is not numeric") from exc
        if any(not math.isfinite(value) or value < 0.0 for value in values):
            raise Refusal("Official chunkcounts value is invalid")
        seen.add(iid)
    if seen != set(recipients):
        raise Refusal("Official chunkcounts recipient set differs")
    return header


def _validate_job_outputs(
    job: dict[str, Any], mask: coarse.WindowMask
) -> dict[str, Any]:
    if job["chromosome"] != mask.chromosome or job["cohort"] != mask.cohort:
        raise Refusal("Official job output is paired with the wrong mask")
    if job["donor_count"] != len(mask.donors):
        raise Refusal("Official job donor count differs from its mask")
    if job["recipient_count"] != len(job["recipients"]):
        raise Refusal("Official job recipient count differs from its config")
    stdout_path = _require_regular_file(Path(job["stdout_path"]), "official stdout")
    emprob_path = _require_regular_file(Path(job["emprob_path"]), "official EMprobs")
    chunkcounts_path = _require_regular_file(
        Path(job["chunkcounts_path"]), "official chunkcounts"
    )
    stdout_text = _read_text(stdout_path, "official stdout")
    emprob_text = _read_text(emprob_path, "official EMprobs")
    chunkcounts_text = _read_text(chunkcounts_path, "official chunkcounts")
    log = _parse_stdout(
        stdout_text,
        job["argv"],
        job["donor_count"],
        job["recipient_count"],
        job["Ne"],
        job["mu"],
    )
    values, raw = _parse_emprob(
        emprob_text, job["recipients"], job["Ne"], job["mu"]
    )
    header = _parse_chunkcounts(
        chunkcounts_text, mask.donors, job["recipients"]
    )
    calls = {}
    for iid in job["recipients"]:
        index = mask.recipients.index(iid)
        observed = int(mask.calls[index])
        if observed <= 0:
            raise Refusal("Official recipient has no observed calls")
        calls[iid] = observed
    normalized = {iid: values[iid] / calls[iid] for iid in job["recipients"]}
    if any(not math.isfinite(value) for value in normalized.values()):
        raise Refusal("Official normalized likelihood is nonfinite")
    first_token = raw[job["recipients"][0]]
    return {
        "validated": True,
        "likelihoods": values,
        "normalized": normalized,
        "calls": calls,
        "log_tokens": {
            iid: raw[iid]["log_likelihood"] for iid in job["recipients"]
        },
        "parameter_tokens": {
            "Ne": first_token["Ne"],
            "mu": first_token["mu"],
            "decimal_places": LOG_DECIMAL_PLACES,
            "all_rows_same_parameter": all(
                raw[iid]["Ne"] == first_token["Ne"]
                and raw[iid]["mu"] == first_token["mu"]
                for iid in job["recipients"]
            ),
        },
        "stdout_sha256": sha256(stdout_path),
        "emprob_sha256": sha256(emprob_path),
        "chunkcounts_sha256": sha256(chunkcounts_path),
        "chunkcounts_header": header,
        "config_sha256": job["config_sha256"],
        "log": log,
    }


def _row_recipients(row: dict[str, Any]) -> list[str]:
    job = row.get("job")
    if not isinstance(job, dict):
        raise Refusal("Official status row lacks its job record")
    recipients = job.get("recipients")
    if (
        not isinstance(recipients, list)
        or len(recipients) != EXPECTED_COMMON_RECIPIENTS
        or len(set(recipients)) != len(recipients)
        or not all(isinstance(item, str) for item in recipients)
    ):
        raise Refusal("Official status job recipients differ")
    return recipients


def _stop_process_group(
    proc: Any,
    *,
    grace: float = TERMINATION_GRACE_SECONDS,
) -> None:
    if proc.poll() is None:
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    try:
        proc.wait(timeout=grace)
    except subprocess.TimeoutExpired:
        if proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        try:
            proc.wait(timeout=grace)
        except subprocess.TimeoutExpired:
            pass


def _run_job(
    job: dict[str, Any],
    mask: coarse.WindowMask,
    *,
    cwd: Path = RUN,
    space_gate: Any = space,
    preexec: Any = limit,
    timeout_seconds: float = JOB_TIMEOUT_SECONDS,
) -> dict[str, Any]:
    timeout = float(timeout_seconds)
    if not math.isfinite(timeout) or timeout <= 0.0:
        raise Refusal(f"Invalid official job timeout: {timeout_seconds!r}")
    job_dir = Path(job["job_dir"])
    if job_dir.exists() or job_dir.is_symlink():
        raise FileExistsError(f"Fresh official job directory required: {job_dir}")
    job_dir.mkdir(parents=True)
    log_path = Path(job["stdout_path"])
    if log_path.exists() or log_path.is_symlink():
        raise FileExistsError(f"Fresh official stdout required: {log_path}")
    env = os.environ.copy()
    env.update(THREAD_ENV)
    start = time.monotonic()
    deadline = start + timeout
    stop_reason = None
    timed_out = False
    with log_path.open("x") as handle:
        proc = subprocess.Popen(
            [TIME_BIN, "-v", *job["argv"]],
            stdout=handle,
            stderr=subprocess.STDOUT,
            cwd=str(cwd),
            env=env,
            preexec_fn=preexec,
            start_new_session=True,
        )
        try:
            child_cwd = os.readlink(f"/proc/{proc.pid}/cwd")
            if child_cwd != str(cwd):
                raise Refusal("Official CP child cwd mismatch")
            while True:
                try:
                    proc.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    pass
                if proc.returncode is not None:
                    break
                if time.monotonic() >= deadline:
                    stop_reason = f"job timeout after {timeout:g}s"
                    timed_out = True
                    _stop_process_group(proc)
                    break
                try:
                    space_gate(0)
                except OSError as exc:
                    stop_reason = str(exc)
                    _stop_process_group(proc)
                    break
        except BaseException:
            _stop_process_group(proc)
            raise
    row = {
        "job": job,
        "cohort": job["cohort"],
        "subgenome": job["subgenome"],
        "chromosome": job["chromosome"],
        "cell_index": job["cell_index"],
        "Ne": job["Ne"],
        "mu": job["mu"],
        "argv": job["argv"],
        "exit": proc.returncode,
        "space_stop": stop_reason,
        "stop_reason": stop_reason,
        "timed_out": timed_out,
        "timeout_seconds": timeout,
        "child_cwd": child_cwd,
        "elapsed_seconds": time.monotonic() - start,
        "stdout_sha256": sha256(log_path),
        "validated": False,
    }
    try:
        if proc.returncode != 0 or stop_reason:
            raise Refusal(
                stop_reason or f"Official CP exited with status {proc.returncode}"
            )
        row.update(_validate_job_outputs(job, mask))
        row["validated"] = True
    except Exception as exc:
        row["error"] = str(exc)
    status_path = Path(job["status_path"])
    if status_path.exists() or status_path.is_symlink():
        raise FileExistsError(f"Fresh official job status required: {status_path}")
    with status_path.open("x") as handle:
        json.dump(row, handle, indent=2, allow_nan=False)
        handle.write("\n")
    if not row["validated"]:
        raise Refusal(row.get("error", "Official job failed"))
    return row


def _surface_json(
    surface: dict[tuple[float, float], float],
    cells: tuple[tuple[float, float], ...],
) -> list[dict[str, float]]:
    return [
        {"Ne": float(ne), "mu": float(mu), "value": float(surface[(ne, mu)])}
        for ne, mu in cells
    ]


def _winner_json(winner: dict[str, Any]) -> dict[str, Any]:
    out = dict(winner)
    cell = out.get("cell")
    if isinstance(cell, (tuple, list)) and len(cell) == 2:
        out["cell"] = [float(cell[0]), float(cell[1])]
    return out


def _aggregate_official(
    scores: dict[tuple[str, str, tuple[float, float]], float],
    windows: tuple[str, ...],
    recipients: tuple[str, ...],
    cells: tuple[tuple[float, float], ...],
    classes: dict[str, str] | None,
) -> dict[tuple[float, float], float]:
    result = {}
    for cell in cells:
        window_values = []
        for window in windows:
            if classes:
                groups = sorted({classes[recipient] for recipient in recipients})
                if set(groups) != {"CL", "LR"}:
                    raise ValueError("Missing joint class")
                class_means = []
                for group in groups:
                    members = [
                        recipient
                        for recipient in recipients
                        if classes[recipient] == group
                    ]
                    class_means.append(
                        sum(
                            scores[(window, recipient, cell)]
                            for recipient in members
                        )
                        / len(members)
                    )
                window_values.append(sum(class_means) / 2.0)
            else:
                window_values.append(
                    sum(
                        scores[(window, recipient, cell)]
                        for recipient in recipients
                    )
                    / len(recipients)
                )
        result[cell] = sum(window_values) / len(window_values)
    return result


def _winner_official(
    surface: dict[tuple[float, float], float],
    cells: tuple[tuple[float, float], ...],
) -> dict[str, Any]:
    cells = tuple(cells)
    if len(cells) != len(set(cells)):
        raise ValueError("Duplicate fine-grid cells")
    if set(surface) != set(cells) or any(
        not math.isfinite(float(value)) for value in surface.values()
    ):
        return {"accepted": False, "reason": "missing_or_nonfinite"}
    ne_axis = sorted({cell[0] for cell in cells})
    mu_axis = sorted({cell[1] for cell in cells})
    if len(ne_axis) < 3 or len(mu_axis) < 3:
        raise ValueError("Fine grid does not have a usable interior")
    ranked = sorted(surface.items(), key=lambda item: (-item[1], item[0]))
    cell, value = ranked[0]
    gap = value - ranked[1][1]
    if cell[0] in (ne_axis[0], ne_axis[-1]) or cell[1] in (
        mu_axis[0],
        mu_axis[-1],
    ):
        return {"accepted": False, "reason": "edge", "cell": cell, "gap": gap}
    if gap <= grid_math.MARGIN:
        return {
            "accepted": False,
            "reason": "near_tie",
            "cell": cell,
            "gap": gap,
        }
    return {
        "accepted": True,
        "reason": "unique_interior",
        "cell": cell,
        "gap": gap,
    }


def _pool_official(
    scores: dict[tuple[str, str, tuple[float, float]], float],
    windows: tuple[str, ...],
    recipients: tuple[str, ...],
    cells: tuple[tuple[float, float], ...],
    classes: dict[str, str] | None = None,
) -> dict[str, Any]:
    windows = tuple(windows)
    recipients = tuple(recipients)
    cells = tuple(cells)
    if len(windows) != 5 or len(set(windows)) != 5:
        raise ValueError("Wrong tuning design")
    if len(recipients) != len(set(recipients)):
        raise ValueError("Duplicate recipients")
    if not cells or len(cells) != len(set(cells)):
        raise ValueError("Fine-grid cells are not unique")
    expected = {
        (window, recipient, cell)
        for window in windows
        for recipient in recipients
        for cell in cells
    }
    if set(scores) != expected or any(
        not math.isfinite(float(value)) for value in scores.values()
    ):
        raise ValueError("Missing, extra or invalid score")
    if classes:
        if set(classes) != set(recipients) or set(classes.values()) != {"CL", "LR"}:
            raise ValueError("Missing joint class")
    whole = _aggregate_official(scores, windows, recipients, cells, classes)
    winner = _winner_official(whole, cells)
    out: dict[str, Any] = {
        "surface": whole,
        "winner": winner,
        "eligible": len(recipients) >= MIN_COMMON_RECIPIENTS,
    }
    if not out["eligible"]:
        out["accepted"] = False
        out["reason"] = "fewer_than_five_recipients"
        return out
    target = winner.get("cell") if winner["accepted"] else None
    if target is None:
        out["accepted"] = False
        out["reason"] = "fine_not_identifiable"
        return out
    chromosome_results = []
    for window in windows:
        remaining = tuple(item for item in windows if item != window)
        surface = _aggregate_official(
            scores, remaining, recipients, cells, classes
        )
        chromosome_results.append(_winner_official(surface, cells))
    recipient_results = []
    for recipient in recipients:
        remaining = tuple(item for item in recipients if item != recipient)
        try:
            surface = _aggregate_official(
                scores, windows, remaining, cells, classes
            )
        except ValueError as exc:
            if "Missing joint class" not in str(exc):
                raise
            recipient_results.append(
                {"accepted": False, "reason": "missing_joint_class"}
            )
            continue
        recipient_results.append(_winner_official(surface, cells))
    nwin = sum(
        result["accepted"] and result["cell"] == target
        for result in chromosome_results
    )
    nrec = sum(
        result["accepted"] and result["cell"] == target
        for result in recipient_results
    )
    accepted = (
        nwin >= LEAVE_CHROMOSOME_REQUIRED
        and nrec / len(recipients) >= LEAVE_RECIPIENT_FRACTION
    )
    out.update(
        {
            "leave_chromosome_same": nwin,
            "leave_recipient_same": nrec,
            "leave_chromosome_required": LEAVE_CHROMOSOME_REQUIRED,
            "leave_recipient_fraction": nrec / len(recipients),
            "leave_recipient_required": math.ceil(
                LEAVE_RECIPIENT_FRACTION * len(recipients)
            ),
            "accepted": accepted,
            "reason": "pass" if accepted else "leaveout_instability",
        }
    )
    return out


def _crosscheck_pooling(
    official: dict[str, Any],
    scores: dict[tuple[str, str, tuple[float, float]], float],
    windows: tuple[str, ...],
    recipients: tuple[str, ...],
    cells: tuple[tuple[float, float], ...],
    classes: dict[str, str] | None,
) -> dict[str, Any]:
    expected = refine._pool_fine(
        scores, windows, recipients, cells, classes=classes
    )
    if set(official["surface"]) != set(expected["surface"]):
        raise Refusal("Official pooling cross-check surface keys differ")
    max_difference = max(
        abs(official["surface"][cell] - expected["surface"][cell])
        for cell in official["surface"]
    )
    if max_difference > 1e-12:
        raise Refusal("Official pooling cross-check surface differs")
    left = official["winner"]
    right = expected["winner"]
    if (
        bool(left.get("accepted")) != bool(right.get("accepted"))
        or left.get("reason") != right.get("reason")
        or tuple(left.get("cell", ())) != tuple(right.get("cell", ()))
    ):
        raise Refusal("Official pooling cross-check winner differs")
    if not math.isclose(
        float(left.get("gap", 0.0)),
        float(right.get("gap", 0.0)),
        rel_tol=0.0,
        abs_tol=1e-12,
    ):
        raise Refusal("Official pooling cross-check gap differs")
    for key in ("eligible", "accepted", "reason"):
        if official.get(key) != expected.get(key):
            raise Refusal(f"Official pooling cross-check {key} differs")
    for key in (
        "leave_chromosome_same",
        "leave_recipient_same",
        "leave_chromosome_required",
        "leave_recipient_required",
    ):
        if official.get(key) != expected.get(key):
            raise Refusal(f"Official pooling cross-check {key} differs")
    left_fraction = official.get("leave_recipient_fraction")
    right_fraction = expected.get("leave_recipient_fraction")
    if left_fraction is None or right_fraction is None:
        if left_fraction is not right_fraction:
            raise Refusal("Official pooling cross-check recipient fraction differs")
    elif not math.isclose(
        float(left_fraction), float(right_fraction), rel_tol=0.0, abs_tol=1e-12
    ):
        raise Refusal("Official pooling cross-check recipient fraction differs")
    return {
        "source": "predictive_grid_refine._pool_fine",
        "surface_cells": len(cells),
        "surface_max_abs_difference": max_difference,
        "winner_match": True,
        "leaveout_match": True,
    }


def _compare_likelihood(
    official: float, vector: float, calls: int, label: str
) -> dict[str, Any]:
    if not isinstance(calls, int) or calls <= 0:
        raise Refusal(f"Invalid official/vector call count in {label}")
    if not math.isfinite(float(official)) or not math.isfinite(float(vector)):
        raise Refusal(f"Nonfinite official/vector likelihood in {label}")
    difference = abs(float(official) - float(vector))
    per_call = difference / calls
    if difference > ABS_TOL or per_call > CALL_TOL:
        raise Refusal(
            f"Official/vector mismatch in {label}: abs={difference:.3g}, "
            f"per_call={per_call:.3g}"
        )
    return {
        "official": float(official),
        "vector": float(vector),
        "calls": calls,
        "absolute_difference": difference,
        "per_call_difference": per_call,
    }


def _all_point_check(
    *,
    group: dict[str, Any],
    masks: dict[str, coarse.WindowMask],
    official_rows: dict[tuple[str, int], dict[str, Any]],
    cells: tuple[tuple[float, float], ...],
    official_surface: dict[tuple[float, float], float],
    score_arrays: Any = coarse.score_arrays,
) -> dict[str, Any]:
    """Verify every recipient/window/cell point against the vector forward.

    The vector forward is called with the same frozen fine cells and only
    verifies the official values.  It never chooses the winner or changes the
    official ranking.
    """
    windows = tuple(group["windows"])
    common = tuple(group["common_recipients"])
    classes = group.get("classes")
    cells = tuple((float(cell[0]), float(cell[1])) for cell in cells)
    if len(cells) != 25:
        raise Refusal("All-point verification requires the frozen 25-cell grid")
    checks = []
    vector_scores: dict[tuple[str, str, tuple[float, float]], float] = {}
    for window in windows:
        mask = masks[window]
        log_likelihood, normalized, calls = score_arrays(
            mask.donor_sequences,
            mask.recipient_sequences,
            mask.positions,
            mask.rates,
            cells=cells,
        )
        expected_shape = (len(mask.recipients), len(cells))
        if (
            tuple(log_likelihood.shape) != expected_shape
            or tuple(normalized.shape) != expected_shape
            or tuple(calls.shape) != (len(mask.recipients),)
        ):
            raise Refusal("All-point vector forward returned an unexpected shape")
        if tuple(int(value) for value in calls) != mask.calls:
            raise Refusal("All-point vector calls differ from the mask calls")
        for iid in common:
            index = mask.recipients.index(iid)
            for cell_index, cell in enumerate(cells):
                row = official_rows.get((window, cell_index))
                if row is None:
                    raise Refusal("All-point official row is missing")
                official_calls = int(row["calls"][iid])
                vector_calls = int(calls[index])
                if official_calls != vector_calls or official_calls != int(
                    mask.calls[index]
                ):
                    raise Refusal("All-point official/vector calls differ")
                vector_log_likelihood = float(log_likelihood[index, cell_index])
                vector_normalized = float(normalized[index, cell_index])
                official_log_likelihood = float(row["likelihoods"][iid])
                comparison = _compare_likelihood(
                    official_log_likelihood,
                    vector_log_likelihood,
                    official_calls,
                    f"{window}/{iid}/cell[{cell_index}]",
                )
                checks.append(
                    {
                        "window": window,
                        "cell_index": cell_index,
                        "cell": [float(cell[0]), float(cell[1])],
                        "recipient": iid,
                        "calls": official_calls,
                        "official_log_likelihood": official_log_likelihood,
                        "vector_log_likelihood": vector_log_likelihood,
                        "official_normalized": official_log_likelihood
                        / official_calls,
                        "vector_normalized": vector_normalized,
                        "absolute_difference": comparison[
                            "absolute_difference"
                        ],
                        "per_call_difference": comparison[
                            "per_call_difference"
                        ],
                    }
                )
                vector_scores[(window, iid, cell)] = vector_normalized
    expected_points = len(windows) * len(common) * len(cells)
    if len(checks) != expected_points:
        raise Refusal("All-point verification did not cover every point")
    vector_pooled = _aggregate_official(
        vector_scores, windows, common, cells, classes
    )
    if set(vector_pooled) != set(cells) or set(official_surface) != set(cells):
        raise Refusal("All-point verification surface keys differ")
    pooled_differences = {
        cell: abs(float(vector_pooled[cell]) - float(official_surface[cell]))
        for cell in cells
    }
    max_pooled_difference = max(pooled_differences.values())
    if max_pooled_difference > POOLED_TOL:
        raise Refusal(
            "All-point equal-weight vector surface differs: "
            f"{max_pooled_difference:.3g}"
        )
    return {
        "source": "predictive_grid_run.score_arrays",
        "verification_only": True,
        "same_value_normalized_forward": True,
        "window_count": len(windows),
        "recipient_count": len(common),
        "cell_count": len(cells),
        "point_count": len(checks),
        "max_abs_difference": max(
            check["absolute_difference"] for check in checks
        ),
        "max_per_call_difference": max(
            check["per_call_difference"] for check in checks
        ),
        "vector_pooled_max_abs_difference": max_pooled_difference,
        "vector_pooled": _surface_json(vector_pooled, cells),
        "checks": checks,
        "passed": True,
    }


def _selected_point_check(
    *,
    group: dict[str, Any],
    cell: tuple[float, float],
    masks: dict[str, coarse.WindowMask],
    official_selected: dict[tuple[str, str], dict[str, Any]],
    official_surface: dict[tuple[float, float], float],
    score_arrays: Any = coarse.score_arrays,
) -> dict[str, Any]:
    windows = tuple(group["windows"])
    common = tuple(group["common_recipients"])
    classes = group.get("classes")
    cell = (float(cell[0]), float(cell[1]))
    checks = []
    vector_window_means = []
    for window in windows:
        mask = masks[window]
        log_likelihood, normalized, calls = score_arrays(
            mask.donor_sequences,
            mask.recipient_sequences,
            mask.positions,
            mask.rates,
            cells=(cell,),
        )
        if tuple(int(value) for value in calls) != mask.calls:
            raise Refusal("Selected-point vector calls differ from the mask calls")
        vector_by_recipient = {}
        for iid in common:
            index = mask.recipients.index(iid)
            official = official_selected[(window, iid)]
            vector_log_likelihood = float(log_likelihood[index, 0])
            vector_normalized = float(normalized[index, 0])
            if official["calls"] != int(calls[index]):
                raise Refusal("Selected-point official calls differ from vector calls")
            checks.append(
                {
                    "window": window,
                    "recipient": iid,
                    **{
                        key: value
                        for key, value in _compare_likelihood(
                            official["log_likelihood"],
                            vector_log_likelihood,
                            official["calls"],
                            f"{window}/{iid}",
                        ).items()
                    },
                }
            )
            vector_by_recipient[iid] = vector_normalized
        if classes:
            groups = sorted({classes[iid] for iid in common})
            if set(groups) != {"CL", "LR"}:
                raise Refusal("Selected-point joint class set differs")
            class_means = []
            for class_name in groups:
                members = [
                    iid for iid in common if classes[iid] == class_name
                ]
                class_means.append(
                    sum(vector_by_recipient[iid] for iid in members)
                    / len(members)
                )
            vector_window_means.append(sum(class_means) / 2.0)
        else:
            vector_window_means.append(
                sum(vector_by_recipient[iid] for iid in common) / len(common)
            )
    vector_pooled = sum(vector_window_means) / len(vector_window_means)
    official_pooled = float(official_surface[cell])
    pooled_difference = abs(official_pooled - vector_pooled)
    if pooled_difference > POOLED_TOL:
        raise Refusal(
            "Selected-point equal-weight pooled value differs: "
            f"{pooled_difference:.3g}"
        )
    return {
        "cell": [float(cell[0]), float(cell[1])],
        "recipient_checks": len(checks),
        "window_count": len(windows),
        "recipient_count": len(common),
        "official_pooled": official_pooled,
        "vector_pooled": vector_pooled,
        "pooled_difference": pooled_difference,
        "max_abs_difference": max(
            check["absolute_difference"] for check in checks
        ),
        "max_per_call_difference": max(
            check["per_call_difference"] for check in checks
        ),
        "checks": checks,
        "passed": True,
        "source": "predictive_grid_run.score_arrays",
    }


def _build_peak_result(
    *,
    group: dict[str, Any],
    peak: dict[str, Any],
    official: dict[str, Any],
    pooling_crosscheck: dict[str, Any],
    selected_point: dict[str, Any] | None,
) -> dict[str, Any]:
    cells = tuple(
        (float(item[0]), float(item[1])) for item in peak["fine_cells"]
    )
    surface = official["surface"]
    ne_axis = sorted({cell[0] for cell in cells})
    mu_axis = sorted({cell[1] for cell in cells})
    edge_cells = [
        [float(ne), float(mu)]
        for ne, mu in cells
        if ne in (ne_axis[0], ne_axis[-1])
        or mu in (mu_axis[0], mu_axis[-1])
    ]
    ranked = sorted(surface.items(), key=lambda item: (-item[1], item[0]))
    top = ranked[0]
    second = ranked[1]
    gap = top[1] - second[1]
    winner = official["winner"]
    top_cell = winner.get("cell")
    top_cell_is_edge = (
        top_cell is not None
        and (
            top_cell[0] in (ne_axis[0], ne_axis[-1])
            or top_cell[1] in (mu_axis[0], mu_axis[-1])
        )
    )
    return {
        "coarse_peak": peak["coarse_peak"],
        "is_coarse_winner": peak["is_coarse_winner"],
        "fine_cells": peak["fine_cells"],
        "stage": "official_fine",
        "formal_selection": False,
        "surface": _surface_json(surface, cells),
        "winner": _winner_json(winner),
        "eligible": official["eligible"],
        "accepted": official["accepted"],
        "reason": official["reason"],
        "leave_chromosome_same": official.get("leave_chromosome_same"),
        "leave_recipient_same": official.get("leave_recipient_same"),
        "leave_chromosome_required": official.get(
            "leave_chromosome_required", LEAVE_CHROMOSOME_REQUIRED
        ),
        "leave_recipient_fraction": official.get("leave_recipient_fraction"),
        "leave_recipient_required": official.get("leave_recipient_required"),
        "recipient_count": len(group["common_recipients"]),
        "window_count": len(group["windows"]),
        "boundary_cells": edge_cells,
        "boundary_count": len(edge_cells),
        "top_cell_is_edge": top_cell_is_edge,
        "top_two": [
            {"Ne": float(top[0][0]), "mu": float(top[0][1]), "value": float(top[1])},
            {
                "Ne": float(second[0][0]),
                "mu": float(second[0][1]),
                "value": float(second[1]),
            },
        ],
        "gap": gap,
        "gap_required": grid_math.MARGIN,
        "gap_pass": gap > grid_math.MARGIN,
        "ranking": [
            {"Ne": float(cell[0]), "mu": float(cell[1]), "value": float(value)}
            for cell, value in ranked
        ],
        "pooling_crosscheck": pooling_crosscheck,
        "selected_point_check": selected_point,
    }


def summarize_official_plan(
    plan: dict[str, Any],
    rows: list[dict[str, Any]],
    masks_by_group: dict[str, dict[str, coarse.WindowMask]],
    *,
    plan_sha256: str,
    script_sha256: str,
    cp_sha256: str,
    output_root: Path,
    score_arrays: Any = coarse.score_arrays,
) -> dict[str, Any]:
    groups = []
    for group in plan["groups"]:
        cohort = group["cohort"]
        subgenome = group["subgenome"]
        windows = tuple(group["windows"])
        common = tuple(group["common_recipients"])
        cells = tuple(
            (float(item[0]), float(item[1])) for item in group["fine_cells"]
        )
        group_rows = {
            (row["chromosome"], row["cell_index"]): row
            for row in rows
            if row["cohort"] == cohort and row["subgenome"] == subgenome
        }
        if len(group_rows) != 125:
            raise Refusal("Official group results are incomplete")
        scores = {}
        for window in windows:
            for cell_index, cell in enumerate(cells):
                row = group_rows.get((window, cell_index))
                if row is None:
                    raise Refusal("Official fine surface has a missing cell")
                if (
                    float(row["Ne"]) != cell[0]
                    or float(row["mu"]) != cell[1]
                    or set(_row_recipients(row)) != set(common)
                ):
                    raise Refusal("Official fine surface cell identity differs")
                for iid in common:
                    scores[(window, iid, cell)] = float(row["normalized"][iid])
        official = _pool_official(
            scores,
            windows,
            common,
            cells,
            classes=group.get("classes"),
        )
        pooling_crosscheck = _crosscheck_pooling(
            official,
            scores,
            windows,
            common,
            cells,
            group.get("classes"),
        )
        all_point = _all_point_check(
            group=group,
            masks=masks_by_group[f"{cohort}/{subgenome}"],
            official_rows=group_rows,
            cells=cells,
            official_surface=official["surface"],
            score_arrays=score_arrays,
        )
        winner = official["winner"]
        selected_point = None
        selected_cell = winner.get("cell")
        if selected_cell is not None:
            selected_cell = (float(selected_cell[0]), float(selected_cell[1]))
            cell_index = cells.index(selected_cell)
            selected_rows = {
                (window, iid): group_rows[(window, cell_index)]
                for window in windows
                for iid in common
            }
            official_selected = {
                (window, iid): {
                    "log_likelihood": float(
                        selected_rows[(window, iid)]["likelihoods"][iid]
                    ),
                    "calls": int(selected_rows[(window, iid)]["calls"][iid]),
                }
                for window in windows
                for iid in common
            }
            selected_point = _selected_point_check(
                group=group,
                cell=selected_cell,
                masks=masks_by_group[f"{cohort}/{subgenome}"],
                official_selected=official_selected,
                official_surface=official["surface"],
                score_arrays=score_arrays,
            )
        peak = group["peaks"][0]
        peak_result = _build_peak_result(
            group=group,
            peak=peak,
            official=official,
            pooling_crosscheck=pooling_crosscheck,
            selected_point=selected_point,
        )
        group_result = {
            "cohort": cohort,
            "subgenome": subgenome,
            "status": "official_fine",
            "formal_selection": False,
            "coarse_summary_sha256": group["coarse_summary_sha256"],
            "coarse_gate": group["coarse_gate"],
            "coarse_surface": group["coarse_surface"],
            "mask_summary_sha256": group["mask_summary_sha256"],
            "input_sha256": group["input_sha256"],
            "windows": list(windows),
            "common_recipients": list(common),
            "donor_count": group["donor_count"],
            "recipient_count": group["recipient_count"],
            "classes": group.get("classes"),
            "fine_grid": group["fine_grid"],
            "fine_cells": group["fine_cells"],
            "config": group["config"],
            "masks": group["masks"],
            "job_count": group["job_count"],
            "all_point_check": all_point,
            "point_count": all_point["point_count"],
            "max_official_vector_abs": all_point["max_abs_difference"],
            "max_official_vector_per_call": all_point["max_per_call_difference"],
            "vector_pooled_max_abs": all_point[
                "vector_pooled_max_abs_difference"
            ],
            "official_peaks": [peak_result],
            "fine_gate_pass_count": sum(
                1 for item in [peak_result] if item["accepted"]
            ),
            "any_fine_gate_pass": peak_result["accepted"],
        }
        groups.append(group_result)
    selected_checks = [
        peak["selected_point_check"]
        for group in groups
        for peak in group["official_peaks"]
        if peak["selected_point_check"] is not None
    ]
    all_point_checks = [group["all_point_check"] for group in groups]
    return {
        "stage": "official_fine_summary",
        "mode": "official_cp_fixed_fine_grid",
        "primary": "official_cp",
        "vector_role": "comparison_only",
        "formal_selection": False,
        "official_grid": True,
        "official_validation_required": True,
        "official_comparison_required": True,
        "reserved_validation_required": True,
        "official_i": OFFICIAL_I,
        "seed": SEED,
        "official_cwd": plan["official_cwd"],
        "time_bin": plan["time_bin"],
        "job_timeout_seconds": plan["job_timeout_seconds"],
        "thread_env": plan["thread_env"],
        "cp_sha256": cp_sha256,
        "script_sha256": script_sha256,
        "plan_sha256": plan_sha256,
        "output_root": str(output_root),
        "job_count": len(rows),
        "completed_job_count": len(rows),
        "all_jobs_validated": all(row["validated"] for row in rows),
        "all_crosschecks_passed": True,
        "any_fine_gate_pass": any(
            group["any_fine_gate_pass"] for group in groups
        ),
        "fine_gate_pass_count": sum(
            group["fine_gate_pass_count"] for group in groups
        ),
        "verification_point_count": sum(
            check["point_count"] for check in all_point_checks
        ),
        "max_official_vector_abs": (
            max(check["max_abs_difference"] for check in all_point_checks)
            if all_point_checks
            else None
        ),
        "max_official_vector_per_call": (
            max(check["max_per_call_difference"] for check in all_point_checks)
            if all_point_checks
            else None
        ),
        "max_vector_pooled_abs": (
            max(
                check["vector_pooled_max_abs_difference"]
                for check in all_point_checks
            )
            if all_point_checks
            else None
        ),
        "max_selected_point_abs": (
            max(check["max_abs_difference"] for check in selected_checks)
            if selected_checks
            else None
        ),
        "max_selected_point_per_call": (
            max(check["max_per_call_difference"] for check in selected_checks)
            if selected_checks
            else None
        ),
        "planned_groups": plan["planned_groups"],
        "rejected_groups": plan["rejected_groups"],
        "counts": plan["counts"],
        "coarse_baseline": plan["coarse_baseline"],
        "thresholds": plan["thresholds"],
        "task_axes": plan["task_axes"],
        "verification": plan["verification"],
        "fine_grid": plan["fine_grid"],
        "groups": groups,
        "limits": plan["limits"],
    }


def run_plan(
    plan: dict[str, Any],
    *,
    contract: coarse.Contract | None = None,
    roots: coarse.MaskRoots | None = None,
    expected_cp_sha256: str | None = EXPECTED_CP_SHA256,
    score_arrays: Any = coarse.score_arrays,
    cwd: Path = RUN,
    run_root: Path = RUN,
    space_gate: Any = space,
    preexec: Any = limit,
) -> dict[str, Any]:
    if plan.get("stage") != "official_fine_plan":
        raise Refusal("Unexpected official plan stage")
    if plan.get("formal_selection") is not False:
        raise Refusal("Official execution must keep formal selection false")
    if plan.get("official_grid") is not True:
        raise Refusal("Official execution plan is not marked as official")
    _assert_frozen_constants()
    dependencies = _dependency_hashes()
    binding = plan.get("binding")
    expected_summary_sha256 = {
        f"{cohort}/{subgenome}": EXPECTED_COARSE_SUMMARY_SHA256[(cohort, subgenome)]
        for cohort in coarse.COHORTS
        for subgenome in coarse.SUBGENOMES
    }
    if not isinstance(binding, dict):
        raise Refusal("Official execution plan lacks the dependency binding")
    coarse_results = binding.get("coarse_results")
    if not isinstance(coarse_results, dict):
        raise Refusal("Official execution plan lacks the coarse-results binding")
    if (
        plan.get("dependencies") != dependencies
        or binding.get("dependencies") != dependencies
        or binding.get("frozen") != _frozen_binding()
        or coarse_results.get("sha256") != EXPECTED_COARSE_RESULTS_SHA256
        or coarse_results.get("summary_sha256") != expected_summary_sha256
        or binding.get("coarse_combined_sha256")
        != EXPECTED_COMBINED_COARSE_SHA256
        or binding.get("planner") != dependencies["predictive_grid_refine.py"]
        or binding.get("math") != dependencies["predictive_grid_math.py"]
        or binding.get("script") != dependencies[Path(__file__).resolve().name]
    ):
        raise Refusal("Official execution dependency binding differs")
    contract = coarse.load_contract() if contract is None else contract
    roots = coarse.MaskRoots() if roots is None else roots
    if dict(contract.manifest_sha256) != plan.get("manifest_sha256"):
        raise Refusal("Official plan contract manifest differs")
    output_root, cwd = _validate_execution_paths(
        Path(plan["output_root"]), Path(cwd), run_root
    )
    cp_path = Path(plan["cp_path"])
    cp_sha256 = sha256(_require_regular_file(cp_path, "official CP binary"))
    if plan.get("cp_sha256") != cp_sha256:
        raise Refusal("Official plan CP binary hash differs")
    if expected_cp_sha256 is not None:
        if not _is_sha(expected_cp_sha256) or cp_sha256 != expected_cp_sha256:
            raise Refusal("Official CP binary SHA-256 differs from the frozen binary")
    if plan.get("job_count") != 250:
        raise Refusal("Official plan does not contain 250 calls")
    if len(plan.get("groups", [])) != 2:
        raise Refusal("Official plan does not contain exactly two groups")
    if plan.get("primary") != "official_cp":
        raise Refusal("Official execution plan is not primary-official")
    verification = plan.get("verification", {})
    if (
        verification.get("point_count") != 2750
        or verification.get("official_ranking") is not True
        or verification.get("vector_ranking") is not False
    ):
        raise Refusal("Official plan verification contract differs")
    if plan.get("job_timeout_seconds") != JOB_TIMEOUT_SECONDS:
        raise Refusal("Official plan job timeout differs from the frozen timeout")
    masks_by_group: dict[str, dict[str, coarse.WindowMask]] = {}
    prefix_seen: set[str] = set()
    global_job_keys: set[tuple[str, str, str, int]] = set()
    group_keys: list[tuple[str, str]] = []
    for group in plan["groups"]:
        cohort = group["cohort"]
        subgenome = group["subgenome"]
        if (
            (cohort, subgenome) not in EXPECTED_PLANNED_GROUPS
            or group.get("status") != "planned"
        ):
            raise Refusal("Official execution group is not one of the two planned D groups")
        group_keys.append((cohort, subgenome))
        common = group.get("common_recipients")
        if (
            not isinstance(common, list)
            or len(common) != EXPECTED_COMMON_RECIPIENTS
            or len(set(common)) != len(common)
        ):
            raise Refusal("Official group must execute with exactly 11 unique common recipients")
        spec = contract.cohorts.get(cohort)
        if spec is None:
            raise Refusal(f"Missing frozen cohort: {cohort}")
        if not set(common) <= set(spec.tune):
            raise Refusal("Official group common recipients are not the frozen tune set")
        donors = list(spec.donors)
        if group.get("donor_count") != len(donors):
            raise Refusal("Official group donor count differs")
        windows = group.get("windows")
        cells = group.get("fine_cells")
        if (
            not isinstance(windows, list)
            or len(windows) != 5
            or len(set(windows)) != 5
        ):
            raise Refusal("Official group must execute five unique windows")
        if list(windows) != list(contract.subgenomes.get(subgenome, ())):
            raise Refusal("Official group windows differ from the frozen subgenome")
        if (
            not isinstance(cells, list)
            or len(cells) != 25
            or len({(float(cell[0]), float(cell[1])) for cell in cells}) != 25
        ):
            raise Refusal("Official group must execute the frozen 25-cell grid")
        ne_axis = sorted({float(cell[0]) for cell in cells})
        mu_axis = sorted({float(cell[1]) for cell in cells})
        if (
            len(ne_axis) != 5
            or len(mu_axis) != 5
            or {
                (float(cell[0]), float(cell[1])) for cell in cells
            }
            != {(ne, mu) for ne in ne_axis for mu in mu_axis}
            or (float(cells[12][0]), float(cells[12][1])) != EXPECTED_PEAK
        ):
            raise Refusal("Official group lost its local 5x5 grid or frozen center")
        if group.get("classes") is not None:
            raise Refusal("Official D groups must not have joint classes")
        if group.get("coarse_gate", {}).get("winner", {}).get("cell") != [
            EXPECTED_PEAK[0],
            EXPECTED_PEAK[1],
        ]:
            raise Refusal("Official group fine grid is not anchored at 1000/0.001")
        config_text = group.get("config", {}).get("text")
        if not isinstance(config_text, str):
            raise Refusal("Official group config text is missing")
        _validate_config(donors, common, config_text, contract.training_ids)
        jobs = group.get("jobs")
        if not isinstance(jobs, list) or len(jobs) != 125:
            raise Refusal("Official group does not contain 125 batch calls")
        if group.get("job_count") != 125:
            raise Refusal("Official group job count differs")
        seen_job_keys = set()
        for job in jobs:
            chromosome = job.get("chromosome")
            cell_index = job.get("cell_index")
            if (
                not isinstance(chromosome, str)
                or not isinstance(cell_index, int)
                or cell_index not in range(25)
                or (chromosome, cell_index) in seen_job_keys
            ):
                raise Refusal("Official batch call cell identity is not the 5x5 grid")
            key = (chromosome, cell_index)
            seen_job_keys.add(key)
            if (
                job.get("chromosome") not in windows
                or job.get("donor_count") != len(donors)
                or job.get("recipient_count") != EXPECTED_COMMON_RECIPIENTS
                or not isinstance(job.get("recipients"), list)
                or len(job["recipients"]) != EXPECTED_COMMON_RECIPIENTS
                or len(set(job["recipients"])) != len(job["recipients"])
                or set(job["recipients"]) != set(common)
            ):
                raise Refusal("Official batch call is not a 11-recipient fixed call")
            if (
                job.get("batch") is not True
                or job.get("official_i") != OFFICIAL_I
                or job.get("seed") != SEED
            ):
                raise Refusal("Official batch call lost its frozen flags")
        if len(seen_job_keys) != 125:
            raise Refusal("Official group does not cover 5 windows x 25 cells")
        config = group.get("config")
        if not isinstance(config, dict):
            raise Refusal("Official group config record is missing")
        config_path = Path(config["path"])
        expected_config_path = (
            output_root / cohort / subgenome / f"{cohort}.donors"
        )
        if config_path != expected_config_path:
            raise Refusal("Official config path is not the frozen layout")
        _check_path_within(output_root, config_path, "Official config path")
        if config.get("sha256") != _text_sha256(config_text):
            raise Refusal("Official config text hash differs from the freeze")
        masks = [
            coarse.load_window_mask(cohort, chrom, contract, roots)
            for chrom in windows
        ]
        if {mask.chromosome for mask in masks} != set(windows):
            raise Refusal("Official masks do not cover the five windows")
        masks_by_window = {mask.chromosome: mask for mask in masks}
        masks_by_group[f"{cohort}/{subgenome}"] = masks_by_window
        for mask in masks:
            record = _verify_mask(
                mask,
                cohort=cohort,
                chromosome=mask.chromosome,
                plan=group,
                contract=contract,
                common=common,
            )
            stored = next(
                item for item in group["masks"] if item["chromosome"] == mask.chromosome
            )
            if any(
                record[key] != stored[key]
                for key in (
                    "summary_sha256",
                    "input_sha256",
                    "artifact_sha256",
                    "phase_sha256",
                    "ids_sha256",
                    "rec_sha256",
                )
            ):
                raise Refusal("Official mask record changed since planning")
        for job in jobs:
            chromosome = job["chromosome"]
            cell_index = job["cell_index"]
            if job.get("cohort") != cohort or job.get("subgenome") != subgenome:
                raise Refusal("Official job group identity differs")
            mask = masks_by_window[chromosome]
            expected_job_dir = (
                output_root
                / cohort
                / subgenome
                / "jobs"
                / chromosome
                / f"cell_{cell_index:02d}"
            )
            expected_prefix = expected_job_dir / "run"
            if Path(job["prefix"]) != expected_prefix:
                raise Refusal("Official job prefix is not the frozen layout")
            if Path(job["job_dir"]) != expected_job_dir:
                raise Refusal("Official job directory is not the frozen layout")
            expected_paths = {
                "stdout_path": str(expected_prefix) + ".stdout",
                "status_path": str(expected_prefix) + ".status.json",
                "emprob_path": str(expected_prefix) + ".EMprobs.out",
                "chunkcounts_path": str(expected_prefix) + ".chunkcounts.out",
            }
            for field, expected_path in expected_paths.items():
                if job.get(field) != expected_path:
                    raise Refusal(f"Official job output path is not frozen: {field}")
            _check_path_within(
                output_root, Path(job["prefix"]), "Official job prefix"
            )
            prefix_key = str(expected_prefix)
            if prefix_key in prefix_seen:
                raise Refusal("Official job prefix is duplicated")
            prefix_seen.add(prefix_key)
            global_key = (cohort, subgenome, chromosome, cell_index)
            if global_key in global_job_keys:
                raise Refusal("Official window/cell job identity is duplicated")
            global_job_keys.add(global_key)
            expected_phase = Path(mask.directory) / f"{cohort}.phase"
            expected_ids = Path(mask.directory) / f"{cohort}.ids"
            expected_rec = Path(mask.directory) / f"{cohort}.rec"
            if (
                Path(job["phase_path"]) != expected_phase
                or Path(job["ids_path"]) != expected_ids
                or Path(job["rec_path"]) != expected_rec
            ):
                raise Refusal("Official job input paths differ from the loaded masks")
            for field, path in (
                ("phase_sha256", expected_phase),
                ("ids_sha256", expected_ids),
                ("rec_sha256", expected_rec),
            ):
                if job.get(field) != mask.artifact_sha256.get(str(path)):
                    raise Refusal(f"Official job input hash differs: {field}")
            if (
                job.get("config_path") != str(config_path)
                or job.get("config_sha256") != config["sha256"]
            ):
                raise Refusal("Official job config record differs from the group")
            expected_argv = _official_argv(
                cp_path=cp_path,
                config_path=config_path,
                ne=job["Ne"],
                mu=job["mu"],
                phase_path=expected_phase,
                ids_path=expected_ids,
                rec_path=expected_rec,
                prefix=expected_prefix,
            )
            if job.get("argv") != expected_argv:
                raise Refusal("Official job argv changed since planning")
            if not isinstance(job.get("argv"), list):
                raise Refusal("Official job argv is not a list")
            _validate_argv_contract(job["argv"])
            if (
                float(job.get("Ne")) != float(cells[cell_index][0])
                or float(job.get("mu")) != float(cells[cell_index][1])
            ):
                raise Refusal("Official job parameters differ from the frozen cell")
        if len(global_job_keys) != 125 * (len(masks_by_group)):
            raise Refusal("Official job identities are not globally unique")
    if len(masks_by_group) != 2:
        raise Refusal("Official execution does not have exactly two groups")
    if len(group_keys) != 2 or set(group_keys) != set(EXPECTED_PLANNED_GROUPS):
        raise Refusal("Official execution groups are not the frozen planned pair")
    if len(prefix_seen) != 250 or len(global_job_keys) != 250:
        raise Refusal("Official execution does not have 250 unique job prefixes/cells")
    try:
        json.dumps(plan, allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise Refusal("Official plan is not JSON-safe") from exc

    space_gate(0)
    output_root.mkdir(parents=True)
    plan_path = output_root / "plan.json"
    with plan_path.open("x") as handle:
        json.dump(plan, handle, indent=2, allow_nan=False)
        handle.write("\n")
    plan_sha256 = sha256(plan_path)
    rows = []
    for group in plan["groups"]:
        cohort = group["cohort"]
        subgenome = group["subgenome"]
        masks_by_window = masks_by_group[f"{cohort}/{subgenome}"]
        config_path = Path(group["config"]["path"])
        config_text = group["config"]["text"]
        if config_path.exists() or config_path.is_symlink():
            raise FileExistsError(f"Fresh official config required: {config_path}")
        config_path.parent.mkdir(parents=True)
        with config_path.open("x") as handle:
            handle.write(config_text)
        if sha256(config_path) != group["config"]["sha256"]:
            raise Refusal("Official config hash differs after writing")
        for job in group["jobs"]:
            mask = masks_by_window[job["chromosome"]]
            row = _run_job(
                job,
                mask,
                cwd=cwd,
                space_gate=space_gate,
                preexec=preexec,
                timeout_seconds=plan["job_timeout_seconds"],
            )
            rows.append(row)
            print(
                json.dumps(
                    {
                        "cohort": cohort,
                        "subgenome": subgenome,
                        "chromosome": job["chromosome"],
                        "cell_index": job["cell_index"],
                        "Ne": job["Ne"],
                        "mu": job["mu"],
                        "exit": row["exit"],
                        "validated": row["validated"],
                    }
                ),
                flush=True,
            )

    summary = summarize_official_plan(
        plan,
        rows,
        masks_by_group,
        plan_sha256=plan_sha256,
        script_sha256=sha256(Path(__file__).resolve()),
        cp_sha256=cp_sha256,
        output_root=output_root,
        score_arrays=score_arrays,
    )
    summary_path = output_root / "summary.json"
    with summary_path.open("x") as handle:
        json.dump(summary, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return summary


def _compact_plan(plan: dict[str, Any]) -> dict[str, Any]:
    groups = []
    for group in plan["groups"]:
        center = next(
            job
            for job in group["jobs"]
            if float(job["Ne"]) == EXPECTED_PEAK[0]
            and float(job["mu"]) == EXPECTED_PEAK[1]
        )
        groups.append(
            {
                "group": f"{group['cohort']}/{group['subgenome']}",
                "cohort": group["cohort"],
                "subgenome": group["subgenome"],
                "donor_count": group["donor_count"],
                "recipient_count": group["recipient_count"],
                "windows": group["windows"],
                "common_recipient_count": len(group["common_recipients"]),
                "fine_cells": group["fine_cells"],
                "fine_grid": group["fine_grid"],
                "coarse_gate": group["coarse_gate"],
                "config": {
                    "path": group["config"]["path"],
                    "sha256": group["config"]["sha256"],
                    "donor_count": group["config"]["donor_count"],
                    "recipient_count": group["config"]["recipient_count"],
                },
                "job_count": group["job_count"],
                "center_job": {
                    "chromosome": center["chromosome"],
                    "cell_index": center["cell_index"],
                    "Ne": center["Ne"],
                    "mu": center["mu"],
                    "recipients": center["recipients"],
                    "argv": center["argv"],
                },
            }
        )
    return {
        "stage": plan["stage"],
        "mode": plan["mode"],
        "primary": plan["primary"],
        "vector_role": plan["vector_role"],
        "formal_selection": plan["formal_selection"],
        "official_grid": plan["official_grid"],
        "official_validation_required": plan["official_validation_required"],
        "official_comparison_required": plan["official_comparison_required"],
        "reserved_validation_required": plan["reserved_validation_required"],
        "planned_groups": plan["planned_groups"],
        "rejected_groups": plan["rejected_groups"],
        "counts": plan["counts"],
        "job_count": plan["job_count"],
        "jobs_by_group": plan["jobs_by_group"],
        "task_axes": plan["task_axes"],
        "official_i": plan["official_i"],
        "seed": plan["seed"],
        "time_bin": plan["time_bin"],
        "job_timeout_seconds": plan["job_timeout_seconds"],
        "official_cwd": plan["official_cwd"],
        "thread_env": plan["thread_env"],
        "output_root": plan["output_root"],
        "output_root_exists": plan["output_root_exists"],
        "cp_path": plan["cp_path"],
        "cp_sha256": plan["cp_sha256"],
        "coarse_baseline": plan["coarse_baseline"],
        "dependencies": plan["dependencies"],
        "binding": plan["binding"],
        "thresholds": plan["thresholds"],
        "verification": plan["verification"],
        "groups": groups,
        "limits": plan["limits"],
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Execution safety: --execute requires the current working directory "
            "to be the absolute RUN path, and the output root must be a fresh "
            "absolute directory strictly under RUN/cp with no symlink components. "
            "All 250 jobs are preflighted before the first call; each job has a "
            "1800 s timeout and failures stop while preserving the output site."
        ),
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help=(
            "run the 250 official CP calls from the absolute RUN cwd, writing "
            "only to an exclusive new directory under RUN/cp; stop on failure "
            "and preserve the site"
        ),
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help=(
            "explicitly request the default read-only plan; execution path and "
            "cwd safety checks apply only to --execute"
        ),
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
        help=(
            "fresh absolute output directory strictly under RUN/cp; symlinks "
            "and escapes are refused; used only with --execute"
        ),
    )
    parser.add_argument(
        "--summary",
        action="store_true",
        help="print the compact dry-run view instead of all 250 jobs",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.execute and args.dry_run:
        print("refused: --execute and --dry-run are mutually exclusive", file=sys.stderr)
        return 2
    try:
        plan = plan_official_all(
            output_root=args.output_root,
            check_fresh=bool(args.execute),
        )
        if args.execute:
            summary = run_plan(plan)
            print(
                json.dumps(
                    {
                        "stage": summary["stage"],
                        "job_count": summary["job_count"],
                        "all_jobs_validated": summary["all_jobs_validated"],
                        "all_crosschecks_passed": summary["all_crosschecks_passed"],
                        "any_fine_gate_pass": summary["any_fine_gate_pass"],
                        "summary_path": str(
                            Path(summary["output_root"]) / "summary.json"
                        ),
                    },
                    sort_keys=True,
                )
            )
            return 0
        payload = _compact_plan(plan) if args.summary else plan
        payload = dict(payload)
        payload.update(
            {
                "dry_run": True,
                "executed": False,
                "official_cp_called": False,
                "jobs_executed": 0,
            }
        )
        print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
        return 0
    except (Refusal, FileExistsError, FileNotFoundError, json.JSONDecodeError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
