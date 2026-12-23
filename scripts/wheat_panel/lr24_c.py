#!/usr/bin/env python3
"""R100 LR24 MAC2 c-factor calibration harness.

This module implements only the c-factor diagnostic for the fixed 15 chr1-5
A/B/D windows in the R92 ``oob_inputs_v1`` panel.  It reuses the existing
LR24 input contract, the official ``fs`` binary and its ``/usr/bin/time``
wrapper, and the old 51run k/block diagnostic rules.  For each of the 15
windows it plans three ChromoPainter runs (k=5, 10, 20), then one
independent ChromoCombine run for each subgenome and k (nine combines).

Ne/mu are passed per subgenome, because the LR24 OOB likelihood surface is
scored independently for A, B and D.  When the frozen fine-grid score report
accepts a subgenome, its unique interior winner is used in formal mode.  When
it does not accept a subgenome, the pre-fixed coarse point Ne=100, mu=0.01 is
used only as a conditional exploratory fallback.  In that case the
exploratory primary k is fixed at 5; it is never selected from the data and
the result is never recorded as formal.

The harness never scores likelihoods, invokes k/c calibration for a formal
claim on its own, reads protected samples or chr6/chr7, or deletes anything.
Real execution is refused unless ``run --execute`` is given; it writes only
the fresh ``56run_wheat_cp_stability/lr24_c_v1`` root.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import lr24_oob_grid as grid
import predictive_grid_official as official
import stability_inputs as si
import stability_pilot as sp

Refusal = official.Refusal

ROOT = grid.ROOT
RUN_DIR = grid.RUN_DIR
INPUT_ROOT = grid.INPUT_ROOT
C_ROOT = RUN_DIR / "lr24_c_v1"
C_ROOT_NAME = C_ROOT.name
SCRIPT = Path(__file__).resolve()
RUNNER_DIR = SCRIPT.parent
TEST_SCRIPT = RUNNER_DIR / "test_lr24_c.py"

CP_PATH = grid.CP_PATH
CP_SHA = grid.CP_SHA
TIME_PATH = grid.TIME_PATH
TIME_SHA = grid.TIME_SHA

SEED = official.SEED
KS = (5, 10, 20)
EXPECTED_WINDOWS = grid.EXPECTED_WINDOWS
EXPECTED_DONORS = grid.EXPECTED_DONORS
EXPECTED_DONOR_SET = frozenset(EXPECTED_DONORS)
SG_NAMES = grid.SG_NAMES
FALLBACK_NE = 100.0
FALLBACK_MU = 0.01
EXPLORATORY_PRIMARY_K = 5

CP_CELL_FORMAT = "wheat_cp_lr24_c_v1_cell"
COMBINE_FORMAT = "wheat_cp_lr24_c_v1_combine"
PLAN_FORMAT = "wheat_cp_lr24_c_v1_plan"
SUMMARY_FORMAT = "wheat_cp_lr24_c_v1_summary"
DRY_RUN_FORMAT = "wheat_cp_lr24_c_v1_dry_run"

FINE_REPORT_FORMAT = "wheat_cp_lr24_oob_fine_v1_score"
COMBINE_OUTPUT_SUFFIXES = (
    ".chunkcounts.out",
    ".chunklengths.out",
    ".mutationprobs.out",
    ".regionchunkcounts.out",
    ".regionsquaredchunkcounts.out",
)
COMBINE_INPUT_SUFFIXES = (
    ".chunkcounts.out",
    ".chunklengths.out",
    ".mutationprobs.out",
    ".regionchunkcounts.out",
    ".regionsquaredchunkcounts.out",
)
COUNT_TOLERANCE = 1e-6
COMBINE_SUM_TOLERANCE = 1e-5
C_TOLERANCE = 1e-5
OLD_BLOCK_FLOOR = 20
CROSS_K_CV_LIMIT = 0.25

# Final immutable baseline.  The R94b/R93F/R94S/R98/R98S and 51run k/c
# files are pinned byte-for-byte before any plan is accepted.
BASE_SPECS: tuple[tuple[Path, str, str], ...] = (
    (grid.SCRIPT, "5c546607f68c9b95d497f75ba3eef554b8193ad0c680c59cad457a9acf4c2cc4", "R94b harness"),
    (grid.TEST_SCRIPT, "da66d718b9e76265c075f2bdb09c95e993475c75090d30ae27c68ee2c204d11a", "R94b tests"),
    (RUNNER_DIR / "lr24_oob_verify.py", "0288fea9ff82fce54675b8b9c151f803474ecbb2299094d98fd5e8eec3604dc5", "R93F verifier"),
    (RUNNER_DIR / "test_lr24_oob_verify.py", "5b1d2fa217839c14c1970e5af867e47a8717c87694c5510eef23ebb46fd7216a", "R93F tests"),
    (RUNNER_DIR / "lr24_oob_score.py", "4dbc7a095eeca2a816a997c18687dc42a3d50524d469c9760f027c2e58887dcf", "R94S scorer"),
    (RUNNER_DIR / "test_lr24_oob_score.py", "81a3c71f937ce28f6b34e6a5f4c5d2725bfa07a69da77849c400d8a139980919", "R94S tests"),
    (RUN_DIR / "OOB_PLAN.md", "8ade8a956a71be064181f3063c01bcd5249c90d229a7bc1c62f2213d4e17f7df", "R94b OOB plan"),
    (RUN_DIR / "OOB_FINE_PLAN.md", "c007c0461664b790e15d0ece9598f7d641ae4904f2d9e1942beb2dde51224c3a", "R98 fine plan"),
    (RUNNER_DIR / "lr24_oob_fine.py", "b1a465f47ea6a8b01638e38af2dda95ac7cc1af0e5fe1ffe7e3a4dd8573eebdf", "R98 fine runner"),
    (RUNNER_DIR / "test_lr24_oob_fine.py", "517439cac09a7238762b671f8263b0d963224b8eb7b51a5348b3b1d963ec49fc", "R98 fine tests"),
    (RUNNER_DIR / "lr24_oob_fine_score.py", "5287f523dee7fad431772edae9daeb4440ac9f2c1d4d2c99cd385d94bd735c30", "R98S fine scorer"),
    (RUNNER_DIR / "test_lr24_oob_fine_score.py", "73e9dc6b04ad9e0bc54570736de79e4375a92930fc6bc165c9bce5b4fbf900cf", "R98S fine tests"),
    (RUNNER_DIR / "lr24_oob_inputs.py", "9f9559f0e00d45031dfba65173069425cff6527b4ea63a6d437b8b0c2cdf6c54", "R92 input builder"),
    (Path(sp.FREEZE), "974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948", "53run training freeze"),
    (RUNNER_DIR / "em_k_freeze.py", "4e2d557948addd13ebf513a68ff0993fd4f67d7ec22d1daaf052dea893c6e449", "51run k/c freeze"),
    (RUNNER_DIR / "em_k_batch.py", "d3b71282dfe6eca87bbc4505e8c69d93c29567d2745b882823f3ff7c33ceda77", "51run k/c batch"),
    (RUNNER_DIR / "em_k_collect.py", "434a3c030f6034693a362251a69f302c6fc24c582023515a4b75be1c7611b20f", "51run k/c collect"),
    (ROOT / "51run_finescale_ibd_multichrom/painting/em_k_v1/preregister.json", "2ebfc6273e21b72dbd03fcdbea97e1dc6120ce80b61a2d8da25a5a3b046be141", "51run k/c preregister"),
)

LIMITS = {
    "single_core": True,
    "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
    "timeout_seconds_per_process": grid.STAGE_CP_LIMIT_SECONDS,
    "thread_env": dict(official.THREAD_ENV),
}

DIAGNOSTIC_COLUMNS = (
    "sg",
    "k",
    "parameter_mode",
    "ne",
    "mu",
    "primary_k",
    "windows_expected",
    "windows_complete",
    "recipients",
    "recipients_ge20",
    "all_recipients_ge20",
    "blocks_min",
    "blocks_median",
    "blocks_max",
    "chunk_count_min",
    "chunk_count_median",
    "chunk_count_max",
    "blocks_le_floor_chunk_count_over_k",
    "c_log",
    "c_factor",
    "warning_count",
    "c_positive_finite",
    "c_valid",
    "cross_k_cv",
    "cross_k_cv_le_0.25",
    "old_gate_pass",
    "combine_prefix",
    "combine_chunkcounts_path",
    "combine_status_sha256",
)
BLOCK_COLUMNS = (
    "sg",
    "k",
    "recipient",
    "parameter_mode",
    "primary_k",
    "windows_present",
    "num_regions",
    "chunk_count_c",
    "chunk_count_max_abs_diff_across_k",
    "blocks_le_floor_c_over_k",
    "meets_20_blocks",
)


def _read_json(path: Path, label: str) -> dict[str, Any]:
    return grid._read_json_file(path, label)


def _digest(value: Any) -> str:
    return grid._digest(value)


def _sg_windows(sg: str) -> tuple[str, ...]:
    return tuple(window for window in EXPECTED_WINDOWS if window[-1] == sg)


def _fmt(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return format(value, ".12g")
    return str(value)


def _tsv_text(rows: Sequence[Mapping[str, Any]], columns: Sequence[str]) -> str:
    buffer = io.StringIO()
    writer = csv.DictWriter(
        buffer,
        fieldnames=list(columns),
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({column: _fmt(row.get(column)) for column in columns})
    return buffer.getvalue()


def _baseline() -> dict[str, Any]:
    context = grid._load_context(include_legacy=False)
    panel = context["panel"]
    entries: list[dict[str, Any]] = []
    for path, expected, role in BASE_SPECS:
        entries.append(sp._source_entry(path, expected, role))
    entries.append(
        sp._source_entry(panel["manifest_path"], panel["manifest_sha256"], "R92 input manifest")
    )
    entries.append(sp._source_entry(CP_PATH, CP_SHA, "cp_binary"))
    entries.append(sp._source_entry(TIME_PATH, TIME_SHA, "time_wrapper", allow_root=True))
    return {
        "context": context,
        "panel": panel,
        "files": entries,
        "fingerprint": context["fingerprint"],
        "files_sha256": _digest(entries),
    }


def _baseline_digest(baseline: Mapping[str, Any]) -> str:
    return _digest(
        {
            "context": baseline["fingerprint"],
            "files": baseline["files"],
        }
    )


def _fine_report_parameters(report: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    if report.get("format") != FINE_REPORT_FORMAT:
        raise Refusal("Fine-grid score report format differs")
    table = report.get("table")
    if not isinstance(table, Mapping):
        raise Refusal("Fine-grid score report has no table block")
    expected_table = {
        "data_rows": 9000,
        "sg_count": 3,
        "windows_per_sg": 5,
        "fine_cells_per_window": 25,
        "recipients_per_cell": 24,
    }
    for key, expected in expected_table.items():
        if table.get(key) != expected:
            raise Refusal(f"Fine-grid score report table {key} differs")
    if tuple(report.get("sg_order", ())) != ("A", "B", "D"):
        raise Refusal("Fine-grid score report SG order differs")
    accepted_by = report.get("accepted_by_sg")
    if not isinstance(accepted_by, Mapping):
        raise Refusal("Fine-grid score report has no accepted_by_sg block")
    results = report.get("sg_results")
    if not isinstance(results, Mapping):
        raise Refusal("Fine-grid score report has no sg_results block")
    resolved: dict[str, dict[str, Any]] = {}
    for sg in SG_NAMES:
        result = results.get(sg)
        if not isinstance(result, Mapping):
            raise Refusal(f"Fine-grid score report lacks {sg}")
        accepted = result.get("accepted")
        if not isinstance(accepted, bool):
            raise Refusal(f"Fine-grid score report acceptance is not boolean: {sg}")
        if accepted_by.get(sg) is not accepted:
            raise Refusal(f"Fine-grid score report accepted flags differ: {sg}")
        if accepted:
            winner = result.get("winner")
            if not isinstance(winner, Mapping):
                raise Refusal(f"Accepted fine winner is missing: {sg}")
            ne = float(winner.get("ne"))
            mu = float(winner.get("mu"))
            if not math.isfinite(ne) or ne <= 0.0 or not math.isfinite(mu) or mu <= 0.0:
                raise Refusal(f"Accepted fine winner is invalid: {sg}")
            if winner.get("accepted") is False:
                raise Refusal(f"Accepted fine winner is self-contradictory: {sg}")
            mode = "formal"
        else:
            ne = FALLBACK_NE
            mu = FALLBACK_MU
            mode = "conditional_exploratory"
        resolved[sg] = {
            "ne": ne,
            "mu": mu,
            "ne_text": official._param_text(ne),
            "mu_text": official._param_text(mu),
            "mode": mode,
            "primary_k": EXPLORATORY_PRIMARY_K if mode != "formal" else None,
        }
    return resolved


def _resolve_parameters(
    *,
    fine_report: Path | None,
    conditional_exploratory: bool,
) -> dict[str, Any]:
    if conditional_exploratory and fine_report is not None:
        raise Refusal("Choose either a fine report or conditional exploration")
    if not conditional_exploratory and fine_report is None:
        raise Refusal("Ne/mu require a fine-grid score report or conditional exploration")
    if conditional_exploratory:
        per_sg = {
            sg: {
                "ne": FALLBACK_NE,
                "mu": FALLBACK_MU,
                "ne_text": official._param_text(FALLBACK_NE),
                "mu_text": official._param_text(FALLBACK_MU),
                "mode": "conditional_exploratory",
                "primary_k": EXPLORATORY_PRIMARY_K,
            }
            for sg in SG_NAMES
        }
        return {
            "source": "pre_fixed_coarse_fallback",
            "fine_report": None,
            "formal_all": False,
            "conditional_exploratory": True,
            "exploratory_primary_k": EXPLORATORY_PRIMARY_K,
            "per_sg": per_sg,
        }
    entry = sp._source_entry(fine_report, None, "fine-grid score report")
    report = _read_json(Path(entry["path"]), "fine-grid score report")
    per_sg = _fine_report_parameters(report)
    return {
        "source": "fine_grid_score_report",
        "fine_report": entry,
        "formal_all": all(item["mode"] == "formal" for item in per_sg.values()),
        "conditional_exploratory": any(
            item["mode"] == "conditional_exploratory" for item in per_sg.values()
        ),
        "exploratory_primary_k": EXPLORATORY_PRIMARY_K,
        "per_sg": per_sg,
    }


def _expected_cp_argv(
    cp_path: Path,
    window: Mapping[str, Any],
    k: int,
    ne: float,
    mu: float,
    prefix: Path,
) -> list[str]:
    return [
        str(cp_path),
        "cp",
        "-j",
        "-a",
        "0",
        "0",
        "-i",
        "0",
        "-k",
        str(k),
        "-n",
        official._param_text(float(ne)),
        "-M",
        official._param_text(float(mu)),
        "-s",
        "0",
        "-S",
        str(SEED),
        "-g",
        str(window["phase_path"]),
        "-t",
        str(window["ids_path"]),
        "-r",
        str(window["rec_path"]),
        "-o",
        str(prefix),
    ]


def _expected_combine_argv(
    cp_path: Path,
    prefix: Path,
    inputs: Sequence[Path],
) -> list[str]:
    return [str(cp_path), "combine", "-o", str(prefix), *[str(item) for item in inputs]]


def _limits_contract() -> dict[str, Any]:
    return {
        "single_core": True,
        "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
        "timeout_seconds": grid.STAGE_CP_LIMIT_SECONDS,
        "thread_env": dict(official.THREAD_ENV),
    }


def _check_cp_argv(argv: Sequence[str], k: int, ne: float, mu: float) -> None:
    if len(argv) != 26:
        raise Refusal("R100 CP argv must have 26 tokens")
    if list(argv[1:10]) != [
        "cp",
        "-j",
        "-a",
        "0",
        "0",
        "-i",
        "0",
        "-k",
        str(k),
    ]:
        raise Refusal("R100 CP argv fixed mode/k shape differs")
    if argv[10] != "-n" or argv[12] != "-M" or argv[14] != "-s" or argv[16] != "-S":
        raise Refusal("R100 CP argv parameter shape differs")
    if argv[15] != "0" or argv[17] != str(SEED):
        raise Refusal("R100 CP argv seed/diagnostic flags differ")
    if official._param_text(ne) != argv[11] or official._param_text(mu) != argv[13]:
        raise Refusal("R100 CP argv Ne/mu text differs")
    if any(token in argv for token in ("-f", "-u", "-c")):
        raise Refusal("R100 CP argv contains a forbidden mode flag")
    for token in (argv[0], argv[19], argv[21], argv[23], argv[25]):
        if not Path(token).is_absolute():
            raise Refusal("R100 CP argv path is not absolute")


def _cp_cell_record(
    index: int,
    window: Mapping[str, Any],
    k: int,
    parameter: Mapping[str, Any],
    root: Path,
    runner_sha: str,
) -> dict[str, Any]:
    window_name = window["chromosome"]
    sg = window["subgenome"]
    cell_id = f"{window_name}_k{k}"
    work_dir = root / "cells" / cell_id
    prefix = work_dir / "run"
    ne = float(parameter["ne"])
    mu = float(parameter["mu"])
    argv = _expected_cp_argv(CP_PATH, window, k, ne, mu, prefix)
    _check_cp_argv(argv, k, ne, mu)
    time_argv = [str(TIME_PATH), "-v", *argv]
    return {
        "format": CP_CELL_FORMAT,
        "analysis_step": "R100",
        "kind": "cp_k",
        "index": index,
        "cell_id": cell_id,
        "window": window_name,
        "subgenome": sg,
        "k": k,
        "Ne": ne,
        "mu": mu,
        "ne_text": parameter["ne_text"],
        "mu_text": parameter["mu_text"],
        "parameter_mode": parameter["mode"],
        "primary_k": parameter["primary_k"],
        "stage_root": str(root),
        "work_dir": str(work_dir),
        "cell_dir": str(work_dir),
        "prefix": str(prefix),
        "argv": argv,
        "argv_sha256": grid._argv_digest(argv),
        "time_argv": time_argv,
        "time_argv_sha256": grid._argv_digest(time_argv),
        "command": shlex.join(time_argv),
        "stdout_path": str(work_dir / "stdout.log"),
        "status_path": str(work_dir / "status.json"),
        "run_cwd": str(RUN_DIR),
        "input_sha256": dict(window["input_sha256"]),
        "input_paths": {
            name: entry["path"] for name, entry in window["input_entries"].items()
        },
        "input_summary_sha256": window["summary_sha256"],
        "marker_count": int(window["sites"]),
        "seed": SEED,
        "cp_binary_path": str(CP_PATH),
        "cp_binary_sha256": CP_SHA,
        "time_binary_path": str(TIME_PATH),
        "time_binary_sha256": TIME_SHA,
        "runner_sha256": runner_sha,
        "expected_output_suffixes": list(grid.CP_OUTPUT_SUFFIXES),
        "expected_outputs": [
            {"suffix": suffix, "path": str(prefix) + suffix}
            for suffix in grid.CP_OUTPUT_SUFFIXES
        ],
        "limits": _limits_contract(),
    }


def _combine_record(
    index: int,
    sg: str,
    k: int,
    parameter: Mapping[str, Any],
    cell_records: Sequence[Mapping[str, Any]],
    root: Path,
    runner_sha: str,
) -> dict[str, Any]:
    if [cell["window"] for cell in cell_records] != list(_sg_windows(sg)):
        raise Refusal("R100 combine input windows differ")
    if any(cell["k"] != k or cell["subgenome"] != sg for cell in cell_records):
        raise Refusal("R100 combine input k/sg differs")
    combine_id = f"sg{sg}_k{k}"
    work_dir = root / "combine" / combine_id
    prefix = work_dir / "combine"
    inputs = [Path(cell["prefix"]) for cell in cell_records]
    argv = _expected_combine_argv(CP_PATH, prefix, inputs)
    if len(argv) != 9:
        raise Refusal("R100 combine argv must have 9 tokens")
    if argv[1] != "combine" or argv[2] != "-o":
        raise Refusal("R100 combine argv shape differs")
    for token in (argv[0], argv[3], *argv[4:]):
        if not Path(token).is_absolute():
            raise Refusal("R100 combine argv path is not absolute")
    time_argv = [str(TIME_PATH), "-v", *argv]
    return {
        "format": COMBINE_FORMAT,
        "analysis_step": "R100",
        "kind": "combine",
        "index": index,
        "combine_id": combine_id,
        "sg": sg,
        "k": k,
        "Ne": float(parameter["ne"]),
        "mu": float(parameter["mu"]),
        "ne_text": parameter["ne_text"],
        "mu_text": parameter["mu_text"],
        "parameter_mode": parameter["mode"],
        "primary_k": parameter["primary_k"],
        "stage_root": str(root),
        "work_dir": str(work_dir),
        "prefix": str(prefix),
        "input_cells": [cell["cell_id"] for cell in cell_records],
        "input_prefixes": [str(item) for item in inputs],
        "argv": argv,
        "argv_sha256": grid._argv_digest(argv),
        "time_argv": time_argv,
        "time_argv_sha256": grid._argv_digest(time_argv),
        "command": shlex.join(time_argv),
        "stdout_path": str(work_dir / "stdout.log"),
        "status_path": str(work_dir / "status.json"),
        "run_cwd": str(RUN_DIR),
        "seed": SEED,
        "cp_binary_path": str(CP_PATH),
        "cp_binary_sha256": CP_SHA,
        "time_binary_path": str(TIME_PATH),
        "time_binary_sha256": TIME_SHA,
        "runner_sha256": runner_sha,
        "expected_output_suffixes": list(COMBINE_OUTPUT_SUFFIXES),
        "expected_outputs": [
            {"suffix": suffix, "path": str(prefix) + suffix}
            for suffix in COMBINE_OUTPUT_SUFFIXES
        ],
        "limits": _limits_contract(),
    }


def _build_plan(
    parameters: Mapping[str, Any],
    baseline: Mapping[str, Any],
    script_entry: Mapping[str, Any],
    root: Path,
) -> dict[str, Any]:
    windows = baseline["panel"]["windows"]
    cells: list[dict[str, Any]] = []
    cells_by_key: dict[tuple[str, int], Mapping[str, Any]] = {}
    index = 0
    for window_name in EXPECTED_WINDOWS:
        window = windows[window_name]
        parameter = parameters["per_sg"][window["subgenome"]]
        for k in KS:
            index += 1
            record = _cp_cell_record(index, window, k, parameter, root, script_entry["sha256"])
            cells.append(record)
            cells_by_key[(window_name, k)] = record
    combines: list[dict[str, Any]] = []
    index = 0
    for sg in SG_NAMES:
        for k in KS:
            index += 1
            inputs = [cells_by_key[(window_name, k)] for window_name in _sg_windows(sg)]
            parameter = parameters["per_sg"][sg]
            combines.append(
                _combine_record(index, sg, k, parameter, inputs, root, script_entry["sha256"])
            )
    if len(cells) != 45 or len(combines) != 9:
        raise Refusal("R100 plan does not contain 45 CP and 9 combine records")
    if len({cell["cell_id"] for cell in cells}) != 45:
        raise Refusal("R100 CP cell IDs are not unique")
    if len({combine["combine_id"] for combine in combines}) != 9:
        raise Refusal("R100 combine IDs are not unique")
    fingerprint = {
        "analysis_step": "R100",
        "script_sha256": script_entry["sha256"],
        "baseline_context_fingerprint": baseline["fingerprint"],
        "baseline_files_sha256": baseline["files_sha256"],
        "input_manifest_sha256": baseline["panel"]["manifest_sha256"],
        "parameters_sha256": _digest(parameters),
    }
    return {
        "format": PLAN_FORMAT,
        "analysis_step": "R100",
        "mode": "planned; real execution requires explicit --execute",
        "stage_root": str(root),
        "script": dict(script_entry),
        "baseline": {
            "files": baseline["files"],
            "files_sha256": baseline["files_sha256"],
            "context_fingerprint": baseline["fingerprint"],
            "input_manifest_sha256": baseline["panel"]["manifest_sha256"],
        },
        "fingerprint": fingerprint,
        "parameters": dict(parameters),
        "grid": {
            "k": list(KS),
            "window_order": list(EXPECTED_WINDOWS),
            "donors": list(EXPECTED_DONORS),
            "recipient_count": 24,
            "donor_count": 24,
            "effective_donor_count": 23,
            "seed": SEED,
            "cp_mode": "-j -a 0 0 -i 0 -s 0 -S 20261219",
            "cp_calls": 45,
            "combine_calls": 9,
            "combine_inputs": 5,
        },
        "cells": cells,
        "combines": combines,
        "cells_sha256": _digest([cell["cell_id"] for cell in cells]),
        "combines_sha256": _digest([combine["combine_id"] for combine in combines]),
        "expected_outputs": {
            "plan": str(root / "plan.json"),
            "diagnostics": str(root / "diagnostics.tsv"),
            "blocks": str(root / "blocks.tsv"),
            "summary": str(root / "summary.json"),
        },
        "limits": _limits_contract(),
        "resources": {
            "max_stage_bytes": grid.MAX_STAGE_BYTES,
            "reserve_bytes": grid.STAGE_RESERVE_BYTES,
            "free_space_floor_bytes": grid.FREE_SPACE_FLOOR_BYTES,
        },
        "generated_utc": grid._utc(),
    }


def _validate_fresh_root(root: Path = C_ROOT) -> dict[str, Any]:
    grid._validate_fresh_stage_root(root, RUN_DIR, C_ROOT_NAME)
    return {"path": str(root), "fresh_and_not_symlink": True}


def _dry_run_payload(
    *,
    fine_report: Path | None,
    conditional_exploratory: bool,
) -> dict[str, Any]:
    parameters = _resolve_parameters(
        fine_report=fine_report,
        conditional_exploratory=conditional_exploratory,
    )
    baseline = _baseline()
    script_entry = sp._source_entry(SCRIPT, None, "R100 c runner")
    fresh = _validate_fresh_root(C_ROOT)
    plan = _build_plan(parameters, baseline, script_entry, C_ROOT)
    return {
        "format": DRY_RUN_FORMAT,
        "analysis_step": "R100",
        "status": "PASSED",
        "mode": "real no-execute dry run",
        "cp_invoked": False,
        "combine_invoked": False,
        "files_written": False,
        "baseline": {
            "files_verified": len(baseline["files"]),
            "files_sha256": baseline["files_sha256"],
            "context_fingerprint": baseline["fingerprint"],
            "input_manifest_sha256": baseline["panel"]["manifest_sha256"],
        },
        "parameters": plan["parameters"],
        "grid": plan["grid"],
        "cells_sha256": plan["cells_sha256"],
        "combines_sha256": plan["combines_sha256"],
        "combine_prefixes": {
            sg: {
                str(item["k"]): item["prefix"]
                for item in plan["combines"]
                if item["sg"] == sg
            }
            for sg in SG_NAMES
        },
        "expected_outputs": plan["expected_outputs"],
        "fresh_root": fresh,
        "plan_digest_without_timestamp": _digest(
            {key: value for key, value in plan.items() if key != "generated_utc"}
        ),
        "checks": {
            "final_old_sha_and_r92_inputs_verified": True,
            "per_sg_ne_mu_resolved": True,
            "formal_all": bool(parameters["formal_all"]),
            "conditional_exploratory": bool(parameters["conditional_exploratory"]),
            "exploratory_primary_k_fixed_5": parameters["exploratory_primary_k"] == 5,
            "exact_45_cp_calls": True,
            "exact_9_independent_combines": True,
            "five_windows_per_subgenome": True,
            "no_cp_or_combine": True,
            "no_files_written": True,
            "no_fs_non_cp": True,
            "no_protected_or_chr6_chr7": True,
            "no_deletion_or_commit": True,
        },
        "commands": {
            "execute_conditional": (
                "/data/home/tusr1/miniconda3/envs/stats/bin/python -B "
                "/data/home/tusr1/git/script/scripts/wheat_panel/lr24_c.py run "
                "--conditional-exploratory --execute"
            ),
            "execute_fine_report": (
                "/data/home/tusr1/miniconda3/envs/stats/bin/python -B "
                "/data/home/tusr1/git/script/scripts/wheat_panel/lr24_c.py run "
                "--fine-report <fine_score.json> --execute"
            ),
        },
        "limits": plan["limits"],
        "storage": {
            "data_free_bytes": shutil.disk_usage("/data").free,
            "data1_free_bytes": shutil.disk_usage("/data1").free,
            "max_stage_bytes": grid.MAX_STAGE_BYTES,
            "reserve_bytes": grid.STAGE_RESERVE_BYTES,
            "free_space_floor_bytes": grid.FREE_SPACE_FLOOR_BYTES,
        },
    }


def _split_cfactor(text: str) -> tuple[float | None, str]:
    lines = text.splitlines()
    if not lines:
        return None, text
    if not lines[0].startswith("#Cfactor"):
        return None, text
    parts = lines[0].split()
    if len(parts) != 2:
        raise Refusal("Combine Cfactor header is malformed")
    try:
        value = float(parts[1])
    except ValueError as exc:
        raise Refusal("Combine Cfactor header is not numeric") from exc
    return value, "\n".join(lines[1:])


def _chunk_matrix(
    text: str,
    donors: Sequence[str],
    recipients: Sequence[str],
) -> tuple[dict[str, list[float]], dict[str, Any]]:
    parsed = grid._parse_chunkcounts(text, donors, recipients)
    lines = text.splitlines()
    rows = [line.split() for line in lines[1:]]
    matrix: dict[str, list[float]] = {}
    for row in rows:
        matrix[row[0]] = [float(value) for value in row[1:]]
    if parsed["shape"] != [24, 24]:
        raise Refusal("R100 chunkcounts shape is not 24x24")
    return matrix, parsed


def _parse_regionchunkcounts(
    text: str,
    label: str,
) -> tuple[dict[str, int], dict[str, list[float]], dict[str, float]]:
    lines = text.splitlines()
    if not lines:
        raise Refusal(f"{label}: regionchunkcounts is empty")
    header = lines[0].split()
    if len(header) != 26 or header[:2] != ["Recipient", "num.regions"]:
        raise Refusal(f"{label}: regionchunkcounts header differs")
    if header[2:] != list(EXPECTED_DONORS):
        raise Refusal(f"{label}: regionchunkcounts donor order differs")
    if len(lines) != 25:
        raise Refusal(f"{label}: regionchunkcounts row count differs")
    blocks: dict[str, int] = {}
    values: dict[str, list[float]] = {}
    row_sums: dict[str, float] = {}
    for index, line in enumerate(lines[1:]):
        row = line.split()
        if len(row) != 26:
            raise Refusal(f"{label}: regionchunkcounts row width differs")
        recipient = row[0]
        if recipient != EXPECTED_DONORS[index]:
            raise Refusal(f"{label}: regionchunkcounts recipient order differs")
        if not re.fullmatch(r"[0-9]+", row[1]):
            raise Refusal(f"{label}: regionchunkcounts num.regions is not an integer")
        count = int(row[1])
        if count < 0:
            raise Refusal(f"{label}: regionchunkcounts num.regions is negative")
        try:
            numbers = [float(value) for value in row[2:]]
        except ValueError as exc:
            raise Refusal(f"{label}: regionchunkcounts value is not numeric") from exc
        if any(not math.isfinite(value) or value < 0.0 for value in numbers):
            raise Refusal(f"{label}: regionchunkcounts value is invalid")
        if numbers[index] != 0.0:
            raise Refusal(f"{label}: regionchunkcounts self value is not zero")
        blocks[recipient] = count
        values[recipient] = numbers
        row_sums[recipient] = sum(numbers)
        if not math.isfinite(row_sums[recipient]):
            raise Refusal(f"{label}: regionchunkcounts row sum is nonfinite")
    if set(blocks) != EXPECTED_DONOR_SET:
        raise Refusal(f"{label}: regionchunkcounts recipient set differs")
    return blocks, values, row_sums


def _parse_region_size(stdout_text: str, k: int) -> float:
    match = re.search(r"(?m)^\s*Region size = (\S+)\s*$", stdout_text)
    if not match:
        raise Refusal("Official CP stdout lacks the region-size line")
    value = float(match.group(1))
    if not math.isfinite(value) or abs(value - float(k)) > 5e-7:
        raise Refusal("Official CP stdout region size differs from the planned k")
    return value


def _parse_cp_stdout(
    text: str,
    record: Mapping[str, Any],
) -> dict[str, Any]:
    parsed = official._parse_stdout(
        text,
        list(record["argv"]),
        24,
        24,
        float(record["Ne"]),
        float(record["mu"]),
    )
    parsed["region_size"] = _parse_region_size(text, int(record["k"]))
    return parsed


def _validate_cp_outputs(record: Mapping[str, Any]) -> dict[str, Any]:
    prefix = Path(record["prefix"])
    for suffix in grid.CP_OUTPUT_SUFFIXES:
        sp._assert_real_file(Path(str(prefix) + suffix), f"R100 CP raw output {suffix}")
    window = {"chromosome": record["window"]}
    if window["chromosome"] not in EXPECTED_WINDOWS:
        raise Refusal("R100 CP record window differs")
    empar, empar_raw = grid._parse_ordered_empar(
        Path(str(prefix) + ".EMprobs.out").read_text(),
        EXPECTED_DONORS,
        float(record["Ne"]),
        float(record["mu"]),
    )
    matrix, chunk_parsed = _chunk_matrix(
        Path(str(prefix) + ".chunkcounts.out").read_text(),
        EXPECTED_DONORS,
        EXPECTED_DONORS,
    )
    row_sums = {recipient: sum(matrix[recipient]) for recipient in EXPECTED_DONORS}
    blocks, region_values, region_row_sums = _parse_regionchunkcounts(
        Path(str(prefix) + ".regionchunkcounts.out").read_text(),
        f"CP {record['cell_id']}",
    )
    stdout_text = Path(record["stdout_path"]).read_text()
    parsed_stdout = _parse_cp_stdout(stdout_text, record)
    resources = sp._parse_resources(stdout_text)
    if resources["exit_status"] != 0:
        raise Refusal("GNU time reports nonzero CP exit status")
    return {
        "empar": empar,
        "empar_raw": empar_raw,
        "chunkcounts_shape": list(chunk_parsed["shape"]),
        "chunkcount_row_sums": row_sums,
        "region_blocks": blocks,
        "region_row_sums": region_row_sums,
        "stdout": parsed_stdout,
        "resources": resources,
    }


def _parse_combine_stdout(
    text: str,
    record: Mapping[str, Any],
) -> dict[str, Any]:
    lines = text.splitlines()
    if not lines or lines[0] != "Running in combine mode":
        raise Refusal("Official combine stdout lacks the combine mode header")
    time_command = f'Command being timed: "{" ".join(record["argv"])}"'
    if time_command not in text:
        raise Refusal("Official combine stdout time command differs from the planned argv")
    summed = re.search(
        r"Successfully summed (\d+) file root\(s\) containing (\d+) individuals",
        text,
    )
    if not summed:
        raise Refusal("Official combine stdout lacks the summed-file line")
    if int(summed.group(1)) != 5 or int(summed.group(2)) != 24:
        raise Refusal("Official combine summed-file count or individual count differs")
    if "ChromoCombine completed successfully." not in text:
        raise Refusal("Official combine stdout lacks successful completion")
    warnings = [
        line
        for line in lines
        if "warning" in line.lower() or '"c" has not been correctly estimated' in line
    ]
    matches = re.findall(r"with c value\s+([0-9.eE+-]+)", text)
    c_log = None
    if len(matches) == 1:
        value = float(matches[0])
        if math.isfinite(value):
            c_log = value
    elif len(matches) > 1:
        raise Refusal("Official combine stdout has multiple c values")
    return {
        "c_log": c_log,
        "c_matches": len(matches),
        "warnings": warnings,
        "summed_files": int(summed.group(1)),
        "summed_individuals": int(summed.group(2)),
    }


def _validate_combine_outputs(record: Mapping[str, Any]) -> dict[str, Any]:
    prefix = Path(record["prefix"])
    for suffix in COMBINE_OUTPUT_SUFFIXES:
        sp._assert_real_file(Path(str(prefix) + suffix), f"R100 combine output {suffix}")
    chunk_text = Path(str(prefix) + ".chunkcounts.out").read_text()
    c_factor, stripped = _split_cfactor(chunk_text)
    matrix, chunk_parsed = _chunk_matrix(
        stripped,
        EXPECTED_DONORS,
        EXPECTED_DONORS,
    )
    row_sums = {recipient: sum(matrix[recipient]) for recipient in EXPECTED_DONORS}
    blocks, region_values, region_row_sums = _parse_regionchunkcounts(
        Path(str(prefix) + ".regionchunkcounts.out").read_text(),
        f"combine {record['combine_id']}",
    )
    stdout_text = Path(record["stdout_path"]).read_text()
    parsed_stdout = _parse_combine_stdout(stdout_text, record)
    resources = sp._parse_resources(stdout_text)
    if resources["exit_status"] != 0:
        raise Refusal("GNU time reports nonzero combine exit status")

    summed_matrix = {recipient: [0.0] * 24 for recipient in EXPECTED_DONORS}
    summed_blocks = {recipient: 0 for recipient in EXPECTED_DONORS}
    summed_regions = {recipient: [0.0] * 24 for recipient in EXPECTED_DONORS}
    for input_prefix in record["input_prefixes"]:
        input_matrix, _ = _chunk_matrix(
            Path(str(input_prefix) + ".chunkcounts.out").read_text(),
            EXPECTED_DONORS,
            EXPECTED_DONORS,
        )
        input_blocks, input_values, _ = _parse_regionchunkcounts(
            Path(str(input_prefix) + ".regionchunkcounts.out").read_text(),
            f"combine input {input_prefix}",
        )
        for recipient in EXPECTED_DONORS:
            for column, value in enumerate(input_matrix[recipient]):
                summed_matrix[recipient][column] += value
            for column, value in enumerate(input_values[recipient]):
                summed_regions[recipient][column] += value
            summed_blocks[recipient] += input_blocks[recipient]
    max_abs = max(
        abs(summed_matrix[recipient][column] - matrix[recipient][column])
        for recipient in EXPECTED_DONORS
        for column in range(24)
    )
    if max_abs > COMBINE_SUM_TOLERANCE:
        raise Refusal(
            f"R100 combine chunkcounts are not the sum of its windows: {record['combine_id']}"
        )
    max_region_abs = max(
        abs(summed_regions[recipient][column] - region_values[recipient][column])
        for recipient in EXPECTED_DONORS
        for column in range(24)
    )
    if max_region_abs > COMBINE_SUM_TOLERANCE:
        raise Refusal(
            f"R100 combine regionchunkcounts are not the sum of its windows: {record['combine_id']}"
        )
    if any(summed_blocks[recipient] != blocks[recipient] for recipient in EXPECTED_DONORS):
        raise Refusal(
            f"R100 combine num.regions is not the sum of its windows: {record['combine_id']}"
        )
    c_log = parsed_stdout["c_log"]
    warnings = parsed_stdout["warnings"]
    c_positive_finite = bool(
        c_log is not None
        and math.isfinite(c_log)
        and c_log > 0.0
        and c_factor is not None
        and math.isfinite(c_factor)
        and c_factor > 0.0
    )
    c_valid = bool(
        c_positive_finite
        and not warnings
        and parsed_stdout["c_matches"] == 1
        and abs(c_log - c_factor) <= C_TOLERANCE
    )
    return {
        "chunkcounts_shape": list(chunk_parsed["shape"]),
        "chunkcount_row_sums": row_sums,
        "region_blocks": blocks,
        "region_row_sums": region_row_sums,
        "c_log": c_log,
        "c_factor": c_factor,
        "c_matches": parsed_stdout["c_matches"],
        "warnings": warnings,
        "c_positive_finite": c_positive_finite,
        "c_valid": c_valid,
        "max_chunk_sum_abs_diff": max_abs,
        "max_region_sum_abs_diff": max_region_abs,
        "stdout": parsed_stdout,
        "resources": resources,
    }


def _verify_cp_inputs(record: Mapping[str, Any]) -> None:
    grid._verify_input_files(record)


def _verify_combine_inputs(record: Mapping[str, Any]) -> None:
    for input_prefix in record["input_prefixes"]:
        for suffix in COMBINE_INPUT_SUFFIXES:
            sp._assert_real_file(
                Path(str(input_prefix) + suffix),
                f"R100 combine input {suffix}",
            )


def _run_record(
    record: Mapping[str, Any],
    parse_fn: Callable[[Mapping[str, Any]], dict[str, Any]],
) -> dict[str, Any]:
    kind = record["kind"]
    cp_path = Path(record["cp_binary_path"])
    cp_sha = record["cp_binary_sha256"]
    time_path = Path(record["time_binary_path"])
    time_sha = record["time_binary_sha256"]
    sp._source_entry(cp_path, cp_sha, "cp_binary")
    sp._source_entry(time_path, time_sha, "time_wrapper", allow_root=True)
    sp._source_entry(SCRIPT, record["runner_sha256"], "R100 c runner")
    if kind == "cp_k":
        _verify_cp_inputs(record)
    elif kind == "combine":
        _verify_combine_inputs(record)
    else:
        raise Refusal(f"Unknown R100 record kind: {kind}")
    stage_root = Path(record["stage_root"])
    grid._check_space(stage_root, grid.STAGE_RESERVE_BYTES)
    work_dir = Path(record["work_dir"])
    status_path = Path(record["status_path"])
    stdout_path = Path(record["stdout_path"])
    if work_dir.exists() or work_dir.is_symlink():
        raise FileExistsError(f"Fresh R100 work directory required: {work_dir}")
    if status_path.exists() or status_path.is_symlink():
        raise FileExistsError(f"Fresh R100 status required: {status_path}")
    if stdout_path.exists() or stdout_path.is_symlink():
        raise FileExistsError(f"Fresh R100 stdout required: {stdout_path}")
    grid._create_fresh_cell_dir(work_dir)
    env = os.environ.copy()
    env.update(official.THREAD_ENV)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    selected_cpu = sorted(os.sched_getaffinity(0))[0]
    proc = None
    stdout_fd: int | None = None
    failure: BaseException | None = None
    timed_out = False
    stop_reason: str | None = None
    child_cwd: str | None = None
    started = time.monotonic()
    deadline = started + float(grid.STAGE_CP_LIMIT_SECONDS)
    cp_invoked = False
    parsed: dict[str, Any] | None = None
    try:
        stdout_fd = os.open(
            stdout_path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
            0o600,
        )
        with os.fdopen(stdout_fd, "wb") as handle:
            stdout_fd = None
            proc = subprocess.Popen(
                [str(time_path), "-v", *record["argv"]],
                stdout=handle,
                stderr=subprocess.STDOUT,
                cwd=record["run_cwd"],
                env=env,
                preexec_fn=sp._single_core_limit,
                start_new_session=True,
            )
            cp_invoked = True
            for _ in range(50):
                try:
                    child_cwd = os.readlink(f"/proc/{proc.pid}/cwd")
                    break
                except FileNotFoundError:
                    if proc.poll() is not None:
                        break
                    time.sleep(0.01)
            if child_cwd is not None and Path(child_cwd) != Path(record["run_cwd"]).resolve():
                raise Refusal("R100 child cwd differs from the planned cwd")
            while True:
                try:
                    proc.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    pass
                if proc.returncode is not None:
                    break
                if time.monotonic() >= deadline:
                    timed_out = True
                    stop_reason = (
                        f"job timeout after {float(grid.STAGE_CP_LIMIT_SECONDS):g}s"
                    )
                    official._stop_process_group(proc)
                    break
                try:
                    grid._check_space(stage_root, 0)
                except OSError as exc:
                    stop_reason = str(exc)
                    official._stop_process_group(proc)
                    break
        if proc.returncode != 0 or stop_reason:
            raise Refusal(stop_reason or f"Official process exited with status {proc.returncode}")
        parsed = parse_fn(record)
    except BaseException as exc:
        failure = exc
        if proc is not None and proc.poll() is None:
            official._stop_process_group(proc)
    finally:
        if stdout_fd is not None:
            os.close(stdout_fd)

    stdout_sha = None
    resources = None
    scan_error = None
    if stdout_path.exists() and stdout_path.is_file():
        try:
            stdout_entry = sp._source_entry(stdout_path, None, "record stdout")
            stdout_sha = stdout_entry["sha256"]
            try:
                resources = sp._parse_resources(stdout_path.read_text())
            except Exception as exc:
                scan_error = str(exc)
        except Exception as exc:
            scan_error = str(exc)
    prefix_name = Path(record["prefix"]).name
    expected_names = {prefix_name + suffix for suffix in record["expected_output_suffixes"]} | {"stdout.log"}
    output_files: list[dict[str, Any]] = []
    if work_dir.is_dir():
        try:
            current = grid._scan_cell_files(work_dir, exclude_status=True)
            if {Path(entry["path"]).name for entry in current} != expected_names:
                raise Refusal("R100 output file set differs from the plan")
            output_files = current
        except Exception as exc:
            scan_error = scan_error or str(exc)
            output_files = []
    row: dict[str, Any] = {
        "format": record["format"],
        "analysis_step": "R100",
        "kind": kind,
        "stage_root": record["stage_root"],
        "work_dir": record["work_dir"],
        "prefix": record["prefix"],
        "stdout_path": record["stdout_path"],
        "status_path": record["status_path"],
        "argv": record["argv"],
        "argv_sha256": record["argv_sha256"],
        "time_argv": record["time_argv"],
        "time_argv_sha256": record["time_argv_sha256"],
        "cp_binary_path": str(cp_path),
        "cp_binary_sha256": cp_sha,
        "time_binary_path": str(time_path),
        "time_binary_sha256": time_sha,
        "runner_sha256": record["runner_sha256"],
        "cp_invoked": cp_invoked,
        "exit": proc.returncode if proc is not None else None,
        "timed_out": timed_out,
        "stop_reason": stop_reason,
        "timeout_seconds": float(grid.STAGE_CP_LIMIT_SECONDS),
        "child_cwd": child_cwd,
        "single_core": True,
        "selected_cpu": selected_cpu,
        "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
        "thread_env": dict(official.THREAD_ENV),
        "elapsed_seconds": time.monotonic() - started,
        "stdout_sha256": stdout_sha,
        "output_files": output_files,
        "output_disk_bytes": sum(entry["bytes"] for entry in output_files),
        "disk_free_bytes_after": shutil.disk_usage(work_dir).free,
        "finished_utc": grid._utc(),
        "validated": failure is None and parsed is not None,
        "status": "VALIDATED" if failure is None and parsed is not None else "FAILED",
    }
    if kind == "cp_k":
        row.update(
            {
                "cell_id": record["cell_id"],
                "window": record["window"],
                "subgenome": record["subgenome"],
                "k": record["k"],
                "Ne": record["Ne"],
                "mu": record["mu"],
                "ne_text": record["ne_text"],
                "mu_text": record["mu_text"],
                "parameter_mode": record["parameter_mode"],
                "primary_k": record["primary_k"],
            }
        )
    else:
        row.update(
            {
                "combine_id": record["combine_id"],
                "sg": record["sg"],
                "k": record["k"],
                "Ne": record["Ne"],
                "mu": record["mu"],
                "ne_text": record["ne_text"],
                "mu_text": record["mu_text"],
                "parameter_mode": record["parameter_mode"],
                "primary_k": record["primary_k"],
                "input_cells": list(record["input_cells"]),
                "input_prefixes": list(record["input_prefixes"]),
            }
        )
    if resources is not None:
        row["resources"] = resources
    if scan_error is not None:
        row["scan_error"] = scan_error
    if parsed is not None:
        row["parsed"] = parsed
    if failure is not None:
        row["error"] = str(failure)
    grid._write_json_exclusive(status_path, row)
    if failure is not None:
        raise failure
    if parsed is None:
        raise Refusal(f"R100 record did not produce validated outputs: {record.get('cell_id', record.get('combine_id'))}")
    return row


def _verify_record(
    record: Mapping[str, Any],
    parse_fn: Callable[[Mapping[str, Any]], dict[str, Any]],
) -> dict[str, Any]:
    status_path = Path(record["status_path"])
    status = _read_json(status_path, f"R100 status {record.get('cell_id', record.get('combine_id'))}")
    if status.get("format") != record["format"]:
        raise Refusal("R100 status format differs")
    if status.get("analysis_step") != "R100":
        raise Refusal("R100 status analysis step differs")
    if status.get("kind") != record["kind"]:
        raise Refusal("R100 status kind differs")
    if status.get("argv") != record["argv"]:
        raise Refusal("R100 status argv differs")
    if status.get("argv_sha256") != grid._argv_digest(record["argv"]):
        raise Refusal("R100 status argv hash differs")
    if status.get("time_argv") != record["time_argv"]:
        raise Refusal("R100 status time argv differs")
    if status.get("time_argv_sha256") != grid._argv_digest(record["time_argv"]):
        raise Refusal("R100 status time argv hash differs")
    if (
        status.get("cp_invoked") is not True
        or status.get("exit") != 0
        or status.get("timed_out") is not False
        or status.get("stop_reason") is not None
        or status.get("validated") is not True
        or status.get("status") != "VALIDATED"
    ):
        raise Refusal("R100 status is not a valid completed process")
    if (
        status.get("runner_sha256") != record["runner_sha256"]
        or status.get("cp_binary_sha256") != record["cp_binary_sha256"]
        or status.get("cp_binary_path") != record["cp_binary_path"]
        or status.get("time_binary_sha256") != record["time_binary_sha256"]
        or status.get("time_binary_path") != record["time_binary_path"]
        or status.get("timeout_seconds") != float(grid.STAGE_CP_LIMIT_SECONDS)
        or status.get("address_space_bytes") != grid.STAGE_CP_ADDRESS_SPACE_BYTES
        or status.get("single_core") is not True
        or status.get("thread_env") != dict(official.THREAD_ENV)
    ):
        raise Refusal("R100 status binary/resource contract differs")
    for key in (
        "stage_root",
        "work_dir",
        "prefix",
        "stdout_path",
        "status_path",
        "k",
        "Ne",
        "mu",
        "ne_text",
        "mu_text",
        "parameter_mode",
        "primary_k",
    ):
        if status.get(key) != record[key]:
            raise Refusal(f"R100 status {key} differs")
    if record["kind"] == "cp_k":
        for key in ("cell_id", "window", "subgenome"):
            if status.get(key) != record[key]:
                raise Refusal(f"R100 status {key} differs")
    else:
        for key in ("combine_id", "sg", "input_cells", "input_prefixes"):
            if status.get(key) != record[key]:
                raise Refusal(f"R100 status {key} differs")
    work_dir = Path(record["work_dir"])
    current = grid._scan_cell_files(work_dir, exclude_status=True)
    prefix_name = Path(record["prefix"]).name
    expected_names = {prefix_name + suffix for suffix in record["expected_output_suffixes"]} | {"stdout.log"}
    if {Path(entry["path"]).name for entry in current} != expected_names:
        raise Refusal("R100 output file set changed")
    stored = {Path(entry["path"]).name: entry for entry in status.get("output_files", [])}
    if set(stored) != expected_names:
        raise Refusal("R100 stored output file set differs")
    for entry in current:
        name = Path(entry["path"]).name
        if (
            name not in stored
            or stored[name].get("sha256") != entry["sha256"]
            or stored[name].get("bytes") != entry["bytes"]
            or stored[name].get("path") != entry["path"]
        ):
            raise Refusal("R100 output file hash changed")
    if status.get("stdout_sha256") != stored.get("stdout.log", {}).get("sha256"):
        raise Refusal("R100 stdout hash differs from output list")
    if record["kind"] == "cp_k":
        _verify_cp_inputs(record)
    else:
        _verify_combine_inputs(record)
    parsed = parse_fn(record)
    if status.get("parsed") != parsed:
        raise Refusal("R100 parsed output differs from stored status")
    return parsed


def _max_count_difference(values: Sequence[float]) -> float:
    return max(values) - min(values) if values else 0.0


def _validate_count_consistency(
    parsed_cells: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    max_abs = 0.0
    for window_name in EXPECTED_WINDOWS:
        for recipient in EXPECTED_DONORS:
            values = [
                float(parsed_cells[f"{window_name}_k{k}"]["chunkcount_row_sums"][recipient])
                for k in KS
            ]
            difference = _max_count_difference(values)
            max_abs = max(max_abs, difference)
    if max_abs > COUNT_TOLERANCE:
        raise Refusal(
            f"R100 per-window chunk counts differ across k: maximum absolute difference {max_abs}"
        )
    return {"max_abs_difference": max_abs, "consistent": True}


def _cv(values: Sequence[float | None]) -> float | None:
    if len(values) != len(KS):
        return None
    numbers = []
    for value in values:
        if value is None or not math.isfinite(value) or value <= 0.0:
            return None
        numbers.append(float(value))
    mean = sum(numbers) / len(numbers)
    if not math.isfinite(mean) or mean <= 0.0:
        return None
    variance = sum((value - mean) ** 2 for value in numbers) / len(numbers)
    return math.sqrt(variance) / mean


def _median(values: Sequence[float]) -> float | None:
    ordered = sorted(float(value) for value in values)
    if not ordered:
        return None
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[middle]
    return (ordered[middle - 1] + ordered[middle]) / 2.0


def _diagnostics(
    plan: Mapping[str, Any],
    parsed_cells: Mapping[str, Mapping[str, Any]],
    parsed_combines: Mapping[str, Mapping[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    diagnostics: list[dict[str, Any]] = []
    block_rows: list[dict[str, Any]] = []
    sg_gates: dict[str, Any] = {}
    for sg in SG_NAMES:
        windows = _sg_windows(sg)
        parameter = plan["parameters"]["per_sg"][sg]
        mode = parameter["mode"]
        primary_k = parameter["primary_k"]
        c_values = [
            parsed_combines[f"sg{sg}_k{k}"]["c_log"] for k in KS
        ]
        cv = _cv(c_values)
        cv_ok = cv is not None and cv <= CROSS_K_CV_LIMIT
        k_rows = []
        for k in KS:
            combines = parsed_combines[f"sg{sg}_k{k}"]
            blocks = {recipient: 0 for recipient in EXPECTED_DONORS}
            chunk_counts = {recipient: 0.0 for recipient in EXPECTED_DONORS}
            for window_name in windows:
                parsed = parsed_cells[f"{window_name}_k{k}"]
                for recipient in EXPECTED_DONORS:
                    blocks[recipient] += int(parsed["region_blocks"][recipient])
                    chunk_counts[recipient] += float(
                        parsed["chunkcount_row_sums"][recipient]
                    )
            blocks_values = [blocks[recipient] for recipient in EXPECTED_DONORS]
            chunk_values = [chunk_counts[recipient] for recipient in EXPECTED_DONORS]
            floor_ok = all(
                blocks[recipient] <= math.floor(chunk_counts[recipient] / k)
                for recipient in EXPECTED_DONORS
            )
            recipient_ge20 = sum(value >= OLD_BLOCK_FLOOR for value in blocks_values)
            c_log = combines["c_log"]
            c_factor = combines["c_factor"]
            warnings = list(combines["warnings"])
            row = {
                "sg": sg,
                "k": k,
                "parameter_mode": mode,
                "ne": parameter["ne"],
                "mu": parameter["mu"],
                "primary_k": primary_k,
                "windows_expected": 5,
                "windows_complete": 5,
                "recipients": 24,
                "recipients_ge20": recipient_ge20,
                "all_recipients_ge20": recipient_ge20 == 24,
                "blocks_min": min(blocks_values),
                "blocks_median": _median(blocks_values),
                "blocks_max": max(blocks_values),
                "chunk_count_min": min(chunk_values),
                "chunk_count_median": _median(chunk_values),
                "chunk_count_max": max(chunk_values),
                "blocks_le_floor_chunk_count_over_k": floor_ok,
                "c_log": c_log,
                "c_factor": c_factor,
                "warning_count": len(warnings),
                "c_positive_finite": bool(combines["c_positive_finite"]),
                "c_valid": bool(combines["c_valid"]),
                "cross_k_cv": cv,
                "cross_k_cv_le_0.25": bool(cv_ok),
                "old_gate_pass": bool(
                    recipient_ge20 == 24
                    and combines["c_valid"]
                    and cv_ok
                ),
                "combine_prefix": combines.get("combine_prefix"),
                "combine_chunkcounts_path": combines.get("combine_chunkcounts_path"),
                "combine_status_sha256": combines.get("combine_status_sha256"),
            }
            k_rows.append(row)
            diagnostics.append(row)
            for recipient in EXPECTED_DONORS:
                across = [
                    sum(
                        float(parsed_cells[f"{window_name}_k{kk}"]["chunkcount_row_sums"][recipient])
                        for window_name in windows
                    )
                    for kk in KS
                ]
                block_rows.append(
                    {
                        "sg": sg,
                        "k": k,
                        "recipient": recipient,
                        "parameter_mode": mode,
                        "primary_k": primary_k,
                        "windows_present": 5,
                        "num_regions": blocks[recipient],
                        "chunk_count_c": chunk_counts[recipient],
                        "chunk_count_max_abs_diff_across_k": _max_count_difference(across),
                        "blocks_le_floor_c_over_k": (
                            blocks[recipient] <= math.floor(chunk_counts[recipient] / k)
                        ),
                        "meets_20_blocks": blocks[recipient] >= OLD_BLOCK_FLOOR,
                    }
                )
        old_gate = all(row["old_gate_pass"] for row in k_rows)
        sg_gates[sg] = {
            "parameter_mode": mode,
            "ne": parameter["ne"],
            "mu": parameter["mu"],
            "primary_k": primary_k,
            "windows_complete": 5,
            "c_by_k": {str(k): parsed_combines[f"sg{sg}_k{k}"]["c_log"] for k in KS},
            "c_factor_by_k": {str(k): parsed_combines[f"sg{sg}_k{k}"]["c_factor"] for k in KS},
            "cross_k_cv": cv,
            "cross_k_cv_limit": CROSS_K_CV_LIMIT,
            "old_gate_pass": old_gate,
            "recipients_ge20_by_k": {
                str(row["k"]): row["recipients_ge20"] for row in k_rows
            },
        }
    formal_all = all(sg_gates[sg]["parameter_mode"] == "formal" for sg in SG_NAMES)
    old_gate_all = all(sg_gates[sg]["old_gate_pass"] for sg in SG_NAMES)
    summary = {
        "formal_all": formal_all,
        "old_gate_pass": old_gate_all,
        "sg_gates": sg_gates,
        "exploratory_primary_k": EXPLORATORY_PRIMARY_K,
    }
    return diagnostics, block_rows, summary


def _run_stage(
    *,
    execute: bool,
    fine_report: Path | None = None,
    conditional_exploratory: bool = False,
    root: Path = C_ROOT,
) -> dict[str, Any]:
    if not execute:
        raise Refusal("Real R100 c calibration requires explicit --execute")
    _validate_fresh_root(root)
    parameters = _resolve_parameters(
        fine_report=fine_report,
        conditional_exploratory=conditional_exploratory,
    )
    baseline = _baseline()
    script_entry = sp._source_entry(SCRIPT, None, "R100 c runner")
    plan = _build_plan(parameters, baseline, script_entry, root)
    if plan["parameters"] != parameters:
        raise Refusal("R100 plan parameter resolution differs")
    grid._check_space(root, grid.STAGE_RESERVE_BYTES)
    grid._create_fresh_stage_root(root)
    plan_path = root / "plan.json"
    grid._write_json_exclusive(plan_path, plan)
    completed: list[dict[str, Any]] = []
    current: Mapping[str, Any] | None = None
    started_utc = grid._utc()
    try:
        for cell in plan["cells"]:
            current = cell
            row = _run_record(cell, _validate_cp_outputs)
            completed.append(row)
            current = None
            grid._check_space(root, reserve=0)
        parsed_cells = {
            cell["cell_id"]: _verify_record(cell, _validate_cp_outputs)
            for cell in plan["cells"]
        }
        count_consistency = _validate_count_consistency(parsed_cells)
        for combine in plan["combines"]:
            # Re-verify the exact five CP cell outputs before each merge.
            for input_cell in combine["input_cells"]:
                _verify_record(
                    next(cell for cell in plan["cells"] if cell["cell_id"] == input_cell),
                    _validate_cp_outputs,
                )
            current = combine
            row = _run_record(combine, _validate_combine_outputs)
            completed.append(row)
            current = None
            grid._check_space(root, reserve=0)
        final_baseline = _baseline()
        if _baseline_digest(final_baseline) != _baseline_digest(baseline):
            raise Refusal("R100 baseline changed during execution")
        if parameters["fine_report"] is not None:
            report_entry = sp._source_entry(
                Path(parameters["fine_report"]["path"]),
                parameters["fine_report"]["sha256"],
                "fine-grid score report",
            )
            if report_entry != parameters["fine_report"]:
                raise Refusal("R100 fine-report source changed during execution")
        parsed_cells = {
            cell["cell_id"]: _verify_record(cell, _validate_cp_outputs)
            for cell in plan["cells"]
        }
        count_consistency = _validate_count_consistency(parsed_cells)
        parsed_combines: dict[str, dict[str, Any]] = {}
        for combine in plan["combines"]:
            parsed_combines[combine["combine_id"]] = _verify_record(
                combine, _validate_combine_outputs
            )
            combine["combine_prefix"] = combine["prefix"]
            combine["combine_chunkcounts_path"] = str(
                Path(str(combine["prefix"]) + ".chunkcounts.out")
            )
            combine["combine_status_sha256"] = si.sha256_file(
                Path(combine["status_path"])
            )
        for combine_id, parsed in parsed_combines.items():
            record = next(item for item in plan["combines"] if item["combine_id"] == combine_id)
            parsed["combine_prefix"] = record["combine_prefix"]
            parsed["combine_chunkcounts_path"] = record["combine_chunkcounts_path"]
            parsed["combine_status_sha256"] = record["combine_status_sha256"]
        diagnostics, block_rows, gate_summary = _diagnostics(
            plan, parsed_cells, parsed_combines
        )
        diagnostics_path = root / "diagnostics.tsv"
        blocks_path = root / "blocks.tsv"
        diagnostics_text = _tsv_text(diagnostics, DIAGNOSTIC_COLUMNS)
        blocks_text = _tsv_text(block_rows, BLOCK_COLUMNS)
        sp._write_exclusive(diagnostics_path, diagnostics_text)
        sp._write_exclusive(blocks_path, blocks_text)
        summary = {
            "format": SUMMARY_FORMAT,
            "analysis_step": "R100",
            "status": "COMPLETED",
            "error": None,
            "failed_step": None,
            "stage_root": str(root),
            "plan_sha256": si.sha256_file(plan_path),
            "fingerprint": plan["fingerprint"],
            "script": plan["script"],
            "parameters": plan["parameters"],
            "grid": plan["grid"],
            "baseline": plan["baseline"],
            "completed_cp_cells": sum(
                1 for row in completed if row["kind"] == "cp_k"
            ),
            "validated_cp_cells": sum(
                1
                for row in completed
                if row["kind"] == "cp_k" and row.get("validated") is True
            ),
            "completed_combines": sum(
                1 for row in completed if row["kind"] == "combine"
            ),
            "validated_combines": sum(
                1
                for row in completed
                if row["kind"] == "combine" and row.get("validated") is True
            ),
            "count_consistency": count_consistency,
            "combine_prefixes": {
                sg: {
                    str(k): next(
                        item["prefix"]
                        for item in plan["combines"]
                        if item["sg"] == sg and item["k"] == k
                    )
                    for k in KS
                }
                for sg in SG_NAMES
            },
            "diagnostics": {
                "path": str(diagnostics_path),
                "sha256": si.sha256_file(diagnostics_path),
                "bytes": diagnostics_path.stat().st_size,
                "rows": len(diagnostics),
                "columns": list(DIAGNOSTIC_COLUMNS),
            },
            "blocks": {
                "path": str(blocks_path),
                "sha256": si.sha256_file(blocks_path),
                "bytes": blocks_path.stat().st_size,
                "rows": len(block_rows),
                "columns": list(BLOCK_COLUMNS),
            },
            "sg_gates": gate_summary["sg_gates"],
            "formal_all": gate_summary["formal_all"],
            "old_gate_pass": gate_summary["old_gate_pass"],
            "exploratory_primary_k": EXPLORATORY_PRIMARY_K,
            "limits": plan["limits"],
            "metadata": {
                "single_process_per_call": True,
                "timeout_seconds": grid.STAGE_CP_LIMIT_SECONDS,
                "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
                "stop_on_structural_failure": True,
                "cp_calls": 45,
                "combine_calls": 9,
            },
            "started_utc": started_utc,
            "finished_utc": grid._utc(),
            "disk_free_bytes_after": shutil.disk_usage(root).free,
        }
        grid._write_json_exclusive(root / "summary.json", summary)
        return summary
    except BaseException as exc:
        if current is not None and Path(current["status_path"]).exists():
            try:
                failed_row = _read_json(
                    Path(current["status_path"]),
                    f"failed record {current.get('cell_id', current.get('combine_id'))}",
                )
                if failed_row.get("validated") is False:
                    completed.append(failed_row)
            except Exception:
                pass
        if not (root / "summary.json").exists():
            failure_summary = {
                "format": SUMMARY_FORMAT,
                "analysis_step": "R100",
                "status": "FAILED",
                "error": str(exc),
                "failed_step": (
                    current.get("cell_id", current.get("combine_id"))
                    if current is not None
                    else None
                ),
                "stage_root": str(root),
                "plan_sha256": si.sha256_file(plan_path),
                "fingerprint": plan["fingerprint"],
                "script": plan["script"],
                "parameters": plan["parameters"],
                "grid": plan["grid"],
                "baseline": plan["baseline"],
                "completed_cp_cells": sum(
                    1 for row in completed if row.get("kind") == "cp_k"
                ),
                "validated_cp_cells": sum(
                    1
                    for row in completed
                    if row.get("kind") == "cp_k" and row.get("validated") is True
                ),
                "completed_combines": sum(
                    1 for row in completed if row.get("kind") == "combine"
                ),
                "validated_combines": sum(
                    1
                    for row in completed
                    if row.get("kind") == "combine" and row.get("validated") is True
                ),
                "formal_all": bool(parameters["formal_all"]),
                "old_gate_pass": False,
                "limits": plan["limits"],
                "started_utc": started_utc,
                "finished_utc": grid._utc(),
            }
            grid._write_json_exclusive(root / "summary.json", failure_summary)
        raise


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="R100 LR24 MAC2 c-factor calibration harness"
    )
    sub = parser.add_subparsers(dest="action", required=True)
    for action, help_text in (
        ("plan", "real no-execute dry run"),
        ("run", "execute the 45 CP cells and nine independent combines"),
    ):
        child = sub.add_parser(action, help=help_text)
        group = child.add_mutually_exclusive_group(required=True)
        group.add_argument(
            "--fine-report",
            type=Path,
            help="R98S fine-grid score JSON report; accepted winners are formal",
        )
        group.add_argument(
            "--conditional-exploratory",
            action="store_true",
            help="use only pre-fixed Ne=100, mu=0.01 as conditional exploration",
        )
        if action == "run":
            child.add_argument(
                "--execute",
                action="store_true",
                help="required explicit authorization to invoke fs cp/combine",
            )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        sp._single_core_limit()
        if args.action == "plan":
            payload = _dry_run_payload(
                fine_report=args.fine_report,
                conditional_exploratory=args.conditional_exploratory,
            )
            print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
            return 0
        if args.action == "run":
            if not args.execute:
                raise Refusal("run requires explicit --execute")
            summary = _run_stage(
                execute=True,
                fine_report=args.fine_report,
                conditional_exploratory=args.conditional_exploratory,
            )
            print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
            return 0
        raise Refusal(f"Unknown action: {args.action}")
    except Exception as exc:
        print(json.dumps({"status": "FAILED", "error": str(exc)}, sort_keys=True))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
