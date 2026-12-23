#!/usr/bin/env python3
"""R98 frozen 5x5 local fine-grid refinement for the LR24 OOB surface.

The coarse R92/R94b work is complete and accepted independently for each
subgenome at the unique interior point Ne=100, mutation=0.01.  This module
implements the already-frozen local refinement rule: each of the five windows
per subgenome uses the twenty-five exact log10 offsets in the 53run freeze.
The fifteen center cells are verified and reused read-only from R96.  The other
360 cells are fresh, serial, single-core ChromoPainter invocations.

The module does not score, select a point, change any threshold, calibrate c,
invoke k/c, run FineStructure non-CP, read chr6/chr7, write to old roots, or
delete anything.  Its final output is a 375-cell x 24-recipient long table for
an independent scorer.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shlex
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Mapping, Sequence

import lr24_oob_grid as grid
import predictive_grid_official as official
import stability_inputs as si
import stability_pilot as sp

Refusal = official.Refusal

ROOT = grid.ROOT
RUN_DIR = grid.RUN_DIR
INPUT_ROOT = grid.INPUT_ROOT
PILOT_ROOT = grid.PILOT_ROOT
REMAINING_ROOT = grid.REMAINING_ROOT
SCORE_ROOT = grid.SCORE_ROOT
OOB_PLAN = grid.OOB_PLAN
OOB_FINE_PLAN = RUN_DIR / "OOB_FINE_PLAN.md"
FINE_ROOT = RUN_DIR / "oob_fine_v1"
FINE_ROOT_NAME = FINE_ROOT.name
SCRIPT = Path(__file__).resolve()
RUNNER_DIR = SCRIPT.parent
TEST_SCRIPT = RUNNER_DIR / "test_lr24_oob_fine.py"
LONG_TABLE = FINE_ROOT / "long.tsv"

FINE_STAGE_FORMAT = "wheat_cp_lr24_oob_fine_grid_v1_stage"
FINE_CELL_FORMAT = "wheat_cp_lr24_oob_fine_grid_v1_cell"
FINE_REUSE_FORMAT = "wheat_cp_lr24_oob_fine_grid_v1_center_reuse"
FINE_DRY_RUN_FORMAT = "wheat_cp_lr24_oob_fine_grid_v1_dry_run"
FINE_READBACK_FORMAT = "wheat_cp_lr24_oob_fine_grid_v1_readback"

LOG10_OFFSETS = (-0.5, -0.25, 0.0, 0.25, 0.5)
FROZEN_FINE_RULE = (
    "For each interior coarse local maximum, exact log10 offsets "
    "-0.5,-0.25,0,0.25,0.5 on both axes; no adaptive extension."
)
CENTER_NE = 100.0
CENTER_MU = 0.01
CENTER_INDEX = 2
FINE_NE = tuple(10.0 ** (2.0 + offset) for offset in LOG10_OFFSETS)
FINE_MU = tuple(10.0 ** (-2.0 + offset) for offset in LOG10_OFFSETS)

LONG_HEADER = (
    "window",
    "sg",
    "ne",
    "mu",
    "recipient",
    "observed_snps",
    "logL",
)
LONG_ROW_COUNT = 375 * 24

OLD_R94B_RUNNER_SHA = "5c546607f68c9b95d497f75ba3eef554b8193ad0c680c59cad457a9acf4c2cc4"
OLD_R94B_TEST_SHA = "da66d718b9e76265c075f2bdb09c95e993475c75090d30ae27c68ee2c204d11a"
R93F_VERIFIER_SHA = "0288fea9ff82fce54675b8b9c151f803474ecbb2299094d98fd5e8eec3604dc5"
R93F_TEST_SHA = "5b1d2fa217839c14c1970e5af867e47a8717c87694c5510eef23ebb46fd7216a"
R94S_SCORER_SHA = "4dbc7a095eeca2a816a997c18687dc42a3d50524d469c9760f027c2e58887dcf"
R94S_TEST_SHA = "81a3c71f937ce28f6b34e6a5f4c5d2725bfa07a69da77849c400d8a139980919"
OLD_OOB_PLAN_SHA = "8ade8a956a71be064181f3063c01bcd5249c90d229a7bc1c62f2213d4e17f7df"
INPUT_MANIFEST_SHA = "4cc364fb1d23cf68bd5711c292835721787393a23c7f394e9178988efafb22d5"
FREEZE_SHA = "974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948"

R96_PILOT_PLAN_SHA = "75675708026bf22b160e09a1e4fa9715901c4c052f049b24410e5ef98cf31b05"
R96_PILOT_SUMMARY_SHA = "d94d26a257c008e78d8349b51342b5a72c38b4fefa106f2916f93b1964e1ca36"
R96_PILOT_VERIFICATION_SHA = "0afb3e293bc9de79263d08de43fca766eef5e698110604660fbb429278a38fae"
R96_REMAINING_PLAN_SHA = "4c50a6e3d86a7092e6cf20bcd127ef0226fa2ee0fc2a51f964c353c4492b4ac6"
R96_REMAINING_SUMMARY_SHA = "6b5e91a85c05a39ffede343001351ff85e0763f99c522c638cf4a780a8f1ff97"
R96_SCORE_PLAN_SHA = "ba2463e55065725ad45fbaff06222c463fa867bc35d3ee8113aa2f499cbfc9ca"
R96_SCORE_SUMMARY_SHA = "48b1557e51dd3c2e9720bb1fe0e0bed49294b2c04e5be92511b5de8be46bc106"
R96_SCORE_SG_SHA = {
    "A": "14b8406b04f7a9a7295619c8da4c20168d04b0528c6625fa1a1d92630df4e0a0",
    "B": "02af370c312af5dfae0eb74ee680b0f77d214ad41119e1af5639d8e44552d0e8",
    "D": "d81786fed2045d872725cf259f8d1ac30ce33b0bdbe402c355cd999fcac75e89",
}
R96_CENTER = (CENTER_NE, CENTER_MU)


def _source(path: Path, expected: str | None, role: str) -> dict[str, Any]:
    return sp._source_entry(path, expected, role)


def _baseline_file_specs() -> tuple[tuple[Path, str, str], ...]:
    return (
        (grid.SCRIPT, OLD_R94B_RUNNER_SHA, "R94b runner"),
        (grid.TEST_SCRIPT, OLD_R94B_TEST_SHA, "R94b tests"),
        (RUNNER_DIR / "lr24_oob_verify.py", R93F_VERIFIER_SHA, "R93F verifier"),
        (RUNNER_DIR / "test_lr24_oob_verify.py", R93F_TEST_SHA, "R93F tests"),
        (RUNNER_DIR / "lr24_oob_score.py", R94S_SCORER_SHA, "R94S scorer"),
        (RUNNER_DIR / "test_lr24_oob_score.py", R94S_TEST_SHA, "R94S tests"),
        (OOB_PLAN, OLD_OOB_PLAN_SHA, "R94b OOB plan"),
        (INPUT_ROOT / "manifest.json", INPUT_MANIFEST_SHA, "R92 input manifest"),
        (Path(sp.FREEZE), FREEZE_SHA, "53run freeze"),
        (PILOT_ROOT / "plan.json", R96_PILOT_PLAN_SHA, "R96 pilot plan"),
        (PILOT_ROOT / "summary.json", R96_PILOT_SUMMARY_SHA, "R96 pilot summary"),
        (
            PILOT_ROOT / "verification.json",
            R96_PILOT_VERIFICATION_SHA,
            "R96 pilot verification",
        ),
        (REMAINING_ROOT / "plan.json", R96_REMAINING_PLAN_SHA, "R96 remaining plan"),
        (
            REMAINING_ROOT / "summary.json",
            R96_REMAINING_SUMMARY_SHA,
            "R96 remaining summary",
        ),
        (SCORE_ROOT / "plan.json", R96_SCORE_PLAN_SHA, "R96 score plan"),
        (SCORE_ROOT / "summary.json", R96_SCORE_SUMMARY_SHA, "R96 score summary"),
        (SCORE_ROOT / "A.json", R96_SCORE_SG_SHA["A"], "R96 score A"),
        (SCORE_ROOT / "B.json", R96_SCORE_SG_SHA["B"], "R96 score B"),
        (SCORE_ROOT / "D.json", R96_SCORE_SG_SHA["D"], "R96 score D"),
    )


def _read_stage(path: Path, expected_sha: str, label: str) -> dict[str, Any]:
    entry = _source(path, expected_sha, label)
    if entry["sha256"] != expected_sha:
        raise Refusal(f"{label} SHA changed: {path}")
    return _read_json(path, label)


def _baseline(context: Mapping[str, Any]) -> dict[str, Any]:
    files = [
        _source(path, expected, role)
        for path, expected, role in _baseline_file_specs()
    ]
    if context["panel"]["manifest_sha256"] != INPUT_MANIFEST_SHA:
        raise Refusal("R92 manifest differs from the final old SHA")
    if context["freeze_entry"]["sha256"] != FREEZE_SHA:
        raise Refusal("53run freeze differs from the final old SHA")
    if context["runner"]["sha256"] != OLD_R94B_RUNNER_SHA:
        raise Refusal("R94b runner differs from the final old SHA")
    if context["plan_file"]["sha256"] != OLD_OOB_PLAN_SHA:
        raise Refusal("R94b plan differs from the final old SHA")
    if context["freeze"].get("fine_grid") != FROZEN_FINE_RULE:
        raise Refusal("53run fine-grid rule text differs from the frozen rule")

    pilot_plan = _read_stage(
        PILOT_ROOT / "plan.json", R96_PILOT_PLAN_SHA, "R96 pilot plan"
    )
    pilot_summary = _read_stage(
        PILOT_ROOT / "summary.json", R96_PILOT_SUMMARY_SHA, "R96 pilot summary"
    )
    verification = _read_stage(
        PILOT_ROOT / "verification.json",
        R96_PILOT_VERIFICATION_SHA,
        "R96 pilot verification",
    )
    remaining_plan = _read_stage(
        REMAINING_ROOT / "plan.json", R96_REMAINING_PLAN_SHA, "R96 remaining plan"
    )
    remaining_summary = _read_stage(
        REMAINING_ROOT / "summary.json",
        R96_REMAINING_SUMMARY_SHA,
        "R96 remaining summary",
    )
    score_plan = _read_stage(
        SCORE_ROOT / "plan.json", R96_SCORE_PLAN_SHA, "R96 score plan"
    )
    score_summary = _read_stage(
        SCORE_ROOT / "summary.json", R96_SCORE_SUMMARY_SHA, "R96 score summary"
    )

    if (
        pilot_plan.get("format") != grid.STAGE_FORMAT
        or pilot_plan.get("stage") != "pilot"
        or pilot_plan.get("cell_count") != 12
        or len(pilot_plan.get("cells", [])) != 12
        or pilot_plan.get("fingerprint") != context["fingerprint"]
    ):
        raise Refusal("R96 pilot plan is not the accepted old baseline")
    if (
        pilot_summary.get("format") != grid.STAGE_FORMAT
        or pilot_summary.get("stage") != "pilot"
        or pilot_summary.get("status") != "PASSED"
        or pilot_summary.get("cell_count") != 12
        or pilot_summary.get("validated_cells") != 12
        or pilot_summary.get("fingerprint") != context["fingerprint"]
    ):
        raise Refusal("R96 pilot summary is not the accepted old baseline")
    if (
        verification.get("format") != grid.VERIFICATION_FORMAT
        or verification.get("stage") != "pilot"
        or verification.get("all_pass") is not True
        or verification.get("cell_count") != 12
    ):
        raise Refusal("R96 pilot verification is not accepted")
    if (
        remaining_plan.get("format") != grid.STAGE_FORMAT
        or remaining_plan.get("stage") != "remaining"
        or remaining_plan.get("cell_count") != 288
        or len(remaining_plan.get("cells", [])) != 288
        or remaining_plan.get("fingerprint") != context["fingerprint"]
    ):
        raise Refusal("R96 remaining plan is not the accepted old baseline")
    if (
        remaining_summary.get("format") != grid.STAGE_FORMAT
        or remaining_summary.get("stage") != "remaining"
        or remaining_summary.get("status") != "PASSED"
        or remaining_summary.get("cell_count") != 288
        or remaining_summary.get("validated_cells") != 288
        or remaining_summary.get("fingerprint") != context["fingerprint"]
    ):
        raise Refusal("R96 remaining summary is not the accepted old baseline")
    if (
        score_plan.get("format") != grid.SCORE_PLAN_FORMAT
        or score_summary.get("format") != grid.SCORE_FORMAT
        or score_summary.get("status") != "PASSED"
        or score_summary.get("complete_300_cells") is not True
    ):
        raise Refusal("R96 score baseline is not complete and passed")

    winners: dict[str, dict[str, Any]] = {}
    accepted_by_sg = score_summary.get("accepted_by_sg", {})
    for sg in grid.SG_NAMES:
        path = SCORE_ROOT / f"{sg}.json"
        expected = R96_SCORE_SG_SHA[sg]
        payload = _read_stage(path, expected, f"R96 score {sg}")
        if (
            payload.get("format") != grid.SCORE_FORMAT
            or payload.get("sg") != sg
        ):
            raise Refusal(f"R96 score file format/SG differs: {sg}")
        report = payload.get("score")
        if not isinstance(report, Mapping):
            raise Refusal(f"R96 score report is missing: {sg}")
        winner = report.get("winner")
        if (
            report.get("accepted") is not True
            or report.get("failure_reasons") != []
            or not isinstance(winner, Mapping)
            or winner.get("accepted") is not True
            or winner.get("unique") is not True
            or winner.get("boundary") is not False
            or winner.get("failure_reasons") != []
            or float(winner.get("ne")) != CENTER_NE
            or float(winner.get("mu")) != CENTER_MU
            or accepted_by_sg.get(sg) is not True
        ):
            raise Refusal(
                f"R96 {sg} does not have the accepted unique interior peak "
                "Ne=100, mutation=0.01"
            )
        winners[sg] = {
            "accepted": True,
            "unique": True,
            "boundary": False,
            "ne": CENTER_NE,
            "mu": CENTER_MU,
            "score": float(winner["score"]),
            "gap_to_second": float(winner["gap_to_second"]),
            "second_ne": float(winner["second_ne"]),
            "second_mu": float(winner["second_mu"]),
        }

    return {
        "files": files,
        "r94b_context_fingerprint": context["fingerprint"],
        "r96": {
            "pilot": {
                "root": str(PILOT_ROOT),
                "plan_path": str(PILOT_ROOT / "plan.json"),
                "plan_sha256": R96_PILOT_PLAN_SHA,
                "summary_path": str(PILOT_ROOT / "summary.json"),
                "summary_sha256": R96_PILOT_SUMMARY_SHA,
                "verification_path": str(PILOT_ROOT / "verification.json"),
                "verification_sha256": R96_PILOT_VERIFICATION_SHA,
                "cell_count": 12,
            },
            "remaining": {
                "root": str(REMAINING_ROOT),
                "plan_path": str(REMAINING_ROOT / "plan.json"),
                "plan_sha256": R96_REMAINING_PLAN_SHA,
                "summary_path": str(REMAINING_ROOT / "summary.json"),
                "summary_sha256": R96_REMAINING_SUMMARY_SHA,
                "cell_count": 288,
            },
            "score": {
                "root": str(SCORE_ROOT),
                "plan_path": str(SCORE_ROOT / "plan.json"),
                "plan_sha256": R96_SCORE_PLAN_SHA,
                "summary_path": str(SCORE_ROOT / "summary.json"),
                "summary_sha256": R96_SCORE_SUMMARY_SHA,
                "sg_files": {sg: R96_SCORE_SG_SHA[sg] for sg in grid.SG_NAMES},
                "winners": winners,
                "complete_300_cells": True,
                "any_sg_accepted": True,
                "sg_independent": True,
            },
        },
    }


def _read_json(path: Path, label: str) -> dict[str, Any]:
    return grid._read_json_file(path, label)


def _center_expected_cell_id(window: str) -> str:
    return grid._cell_id(window, CENTER_NE, CENTER_MU)


def _verify_center_cell(
    context: Mapping[str, Any],
    stage: Mapping[str, Any],
    cell: Mapping[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    window_name = str(cell.get("window"))
    if window_name not in grid.EXPECTED_WINDOWS:
        raise Refusal(f"R96 center uses an unauthorized window: {window_name}")
    if (
        cell.get("stage") != "remaining"
        or cell.get("cell_id") != _center_expected_cell_id(window_name)
        or cell.get("subgenome") != window_name[-1]
        or int(cell.get("Ne")) != int(CENTER_NE)
        or float(cell.get("mu")) != CENTER_MU
    ):
        raise Refusal(f"R96 center plan cell differs: {cell.get('cell_id')}")
    window = context["panel"]["windows"][window_name]
    if Path(cell["prefix"]) != Path(cell["cell_dir"]) / "run":
        raise Refusal("R96 center prefix differs")
    expected_argv = grid._expected_argv(
        grid.CP_PATH, window, CENTER_NE, CENTER_MU, Path(cell["prefix"])
    )
    if (
        cell.get("argv") != expected_argv
        or cell.get("argv_sha256") != grid._argv_digest(expected_argv)
        or cell.get("cp_binary_sha256") != grid.CP_SHA
        or cell.get("time_binary_sha256") != grid.TIME_SHA
        or cell.get("runner_sha256") != OLD_R94B_RUNNER_SHA
        or int(cell.get("marker_count")) != int(window["sites"])
        or cell.get("input_sha256") != window["input_sha256"]
    ):
        raise Refusal(f"R96 center parameter/input record differs: {cell['cell_id']}")

    grid._verify_input_files(cell)
    status = grid._verify_cell_evidence(cell)
    parsed = grid._validate_cell_outputs(cell)
    center_dir = Path(cell["cell_dir"])
    for entry in status.get("output_files", []):
        entry_path = Path(entry["path"])
        if entry_path.parent != center_dir or not entry_path.is_file():
            raise Refusal(f"R96 center output path differs: {cell['cell_id']}")
    if (
        status.get("format") != grid.CELL_FORMAT
        or status.get("stage") != "remaining"
        or status.get("cell_id") != cell["cell_id"]
        or status.get("window") != window_name
        or status.get("subgenome") != window_name[-1]
        or status.get("Ne") != CENTER_NE
        or status.get("mu") != CENTER_MU
        or status.get("argv") != expected_argv
        or status.get("argv_sha256") != grid._argv_digest(expected_argv)
        or status.get("status") != "VALIDATED"
        or status.get("validated") is not True
        or status.get("cp_invoked") is not True
        or status.get("exit") != 0
        or status.get("timed_out") is not False
        or status.get("stop_reason") is not None
        or status.get("runner_sha256") != OLD_R94B_RUNNER_SHA
        or status.get("cp_binary_sha256") != grid.CP_SHA
        or status.get("time_binary_sha256") != grid.TIME_SHA
        or status.get("timeout_seconds") != float(grid.STAGE_CP_LIMIT_SECONDS)
        or status.get("address_space_bytes") != grid.STAGE_CP_ADDRESS_SPACE_BYTES
        or status.get("single_core") is not True
        or status.get("thread_env") != dict(official.THREAD_ENV)
    ):
        raise Refusal(f"R96 center status/parameter contract differs: {cell['cell_id']}")
    if status.get("empar_log_likelihood") != parsed["empar"]:
        raise Refusal(f"R96 center EMPAR readback differs: {cell['cell_id']}")
    if len(parsed["empar"]) != 24 or len(parsed["chunkcounts"]["shape"]) != 2:
        raise Refusal("R96 center EMPAR/chunkcount shape differs")
    if any(not math.isfinite(value) for value in parsed["empar"].values()):
        raise Refusal("R96 center EMPAR contains a nonfinite value")

    reference = {
        "format": FINE_REUSE_FORMAT,
        "mode": "reuse_center_read_only",
        "cell_id": cell["cell_id"],
        "window": window_name,
        "subgenome": window_name[-1],
        "Ne": CENTER_NE,
        "mu": CENTER_MU,
        "ne_text": official._param_text(CENTER_NE),
        "mu_text": official._param_text(CENTER_MU),
        "stage": "fine",
        "source_stage": "remaining",
        "source_stage_root": stage["root"],
        "source_plan_path": stage["plan_path"],
        "source_plan_sha256": stage["plan_sha256"],
        "source_summary_path": stage["summary_path"],
        "source_summary_sha256": stage["summary_sha256"],
        "source_cell_dir": cell["cell_dir"],
        "source_prefix": cell["prefix"],
        "source_status_path": cell["status_path"],
        "source_status_sha256": si.sha256_file(Path(cell["status_path"])),
        "source_plan_cell_sha256": grid._digest(cell),
        "source_argv": expected_argv,
        "source_argv_sha256": grid._argv_digest(expected_argv),
        "source_input_sha256": dict(cell["input_sha256"]),
        "source_cp_binary_sha256": grid.CP_SHA,
        "source_runner_sha256": OLD_R94B_RUNNER_SHA,
        "source_stdout_path": cell["stdout_path"],
        "source_stdout_sha256": status["stdout_sha256"],
        "source_output_files": list(status["output_files"]),
        "marker_count": int(cell["marker_count"]),
        "input_summary_sha256": window["summary_sha256"],
        "read_only_reuse": True,
    }
    data = {
        "empar": parsed["empar"],
        "empar_raw": parsed["empar_raw"],
        "observed_markers": int(cell["marker_count"]),
    }
    return reference, data


def _verify_centers(
    context: Mapping[str, Any],
    baseline: Mapping[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    stage = baseline["r96"]["remaining"]
    plan = _read_stage(
        Path(stage["plan_path"]), stage["plan_sha256"], "R96 remaining plan"
    )
    if plan.get("stage") != "remaining" or len(plan.get("cells", [])) != 288:
        raise Refusal("R96 remaining plan cannot supply the 15 centers")
    cells = plan["cells"]
    references: list[dict[str, Any]] = []
    data: dict[str, dict[str, Any]] = {}
    for window in grid.EXPECTED_WINDOWS:
        expected_id = _center_expected_cell_id(window)
        candidates = [
            cell
            for cell in cells
            if cell.get("window") == window
            and int(cell.get("Ne")) == int(CENTER_NE)
            and float(cell.get("mu")) == CENTER_MU
        ]
        if len(candidates) != 1 or candidates[0].get("cell_id") != expected_id:
            raise Refusal(f"R96 center is not unique in {window}")
        reference, parsed = _verify_center_cell(context, stage, candidates[0])
        references.append(reference)
        data[reference["cell_id"]] = parsed
    if len(references) != 15 or len(data) != 15:
        raise Refusal("R96 center reuse does not cover exactly 15 windows")
    if len({ref["cell_id"] for ref in references}) != 15:
        raise Refusal("R96 center cell IDs are not unique")
    return references, data


def _fine_grid_metadata() -> dict[str, Any]:
    return {
        "center_ne": CENTER_NE,
        "center_mu": CENTER_MU,
        "center_index": CENTER_INDEX,
        "log10_offsets": list(LOG10_OFFSETS),
        "fine_ne": list(FINE_NE),
        "fine_mu": list(FINE_MU),
        "per_window_cells": 25,
        "window_count": len(grid.EXPECTED_WINDOWS),
        "window_cell_count": 375,
        "per_sg_cells": 125,
        "new_cell_count": 360,
        "reused_center_count": 15,
        "rule": FROZEN_FINE_RULE,
    }


def _fine_fingerprint(
    context: Mapping[str, Any],
    baseline: Mapping[str, Any],
    script_entry: Mapping[str, Any],
    plan_entry: Mapping[str, Any],
) -> dict[str, Any]:
    stage = baseline["r96"]
    return {
        "analysis_step": "R98",
        "r94b_context_fingerprint": context["fingerprint"],
        "fine_script_sha256": script_entry["sha256"],
        "fine_plan_file_sha256": plan_entry["sha256"],
        "input_manifest_sha256": context["panel"]["manifest_sha256"],
        "freeze_sha256": context["freeze_entry"]["sha256"],
        "r96_pilot_plan_sha256": stage["pilot"]["plan_sha256"],
        "r96_remaining_plan_sha256": stage["remaining"]["plan_sha256"],
        "r96_score_summary_sha256": stage["score"]["summary_sha256"],
    }


def _new_cell_record(
    index: int,
    window_name: str,
    ne: float,
    mu: float,
    ne_index: int,
    mu_index: int,
    window: Mapping[str, Any],
    root: Path,
    runner_sha: str,
) -> dict[str, Any]:
    cell_id = grid._cell_id(window_name, ne, mu)
    cell_dir = root / "cells" / cell_id
    prefix = cell_dir / "run"
    argv = grid._expected_argv(grid.CP_PATH, window, ne, mu, prefix)
    if len(argv) != 24:
        raise Refusal("R98 argv must have 24 tokens")
    if argv[3:8] != ["-a", "0", "0", "-i", "0"]:
        raise Refusal("R98 argv is not -a 0 0 -i 0")
    if argv[8] != "-n" or argv[10] != "-M" or argv[12] != "-s" or argv[14] != "-S":
        raise Refusal("R98 argv fixed-parameter shape differs")
    if any(token in argv for token in ("-f", "-k", "-u", "-c")):
        raise Refusal("R98 argv contains a forbidden mode flag")
    time_argv = [str(grid.TIME_PATH), "-v", *argv]
    return {
        "format": FINE_CELL_FORMAT,
        "stage": "fine",
        "index": index,
        "mode": "new_fresh_cell",
        "cell_id": cell_id,
        "window": window_name,
        "subgenome": window_name[-1],
        "Ne": float(ne),
        "mu": float(mu),
        "ne_text": official._param_text(float(ne)),
        "mu_text": official._param_text(float(mu)),
        "fine_grid": {
            "ne_index": ne_index,
            "mu_index": mu_index,
            "ne_log10_offset": LOG10_OFFSETS[ne_index],
            "mu_log10_offset": LOG10_OFFSETS[mu_index],
            "center": False,
        },
        "stage_root": str(root),
        "cell_dir": str(cell_dir),
        "prefix": str(prefix),
        "argv": argv,
        "argv_sha256": grid._argv_digest(argv),
        "time_argv": time_argv,
        "time_argv_sha256": grid._argv_digest(time_argv),
        "command": shlex.join(time_argv),
        "stdout_path": str(cell_dir / "stdout.log"),
        "status_path": str(cell_dir / "status.json"),
        "run_cwd": str(RUN_DIR),
        "input_sha256": dict(window["input_sha256"]),
        "input_paths": {
            name: entry["path"] for name, entry in window["input_entries"].items()
        },
        "input_summary_sha256": window["summary_sha256"],
        "marker_count": int(window["sites"]),
        "recipient_count": grid.PARAMETER_CONTRACT[0],
        "effective_donor_count": grid.PARAMETER_CONTRACT[2],
        "seed": grid.SEED,
        "cp_binary_path": str(grid.CP_PATH),
        "cp_binary_sha256": grid.CP_SHA,
        "time_binary_path": str(grid.TIME_PATH),
        "time_binary_sha256": grid.TIME_SHA,
        "runner_sha256": runner_sha,
        "expected_outputs": [
            {"suffix": suffix, "path": str(prefix) + suffix}
            for suffix in grid.CP_OUTPUT_SUFFIXES
        ],
        "limits": {
            "single_core": True,
            "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
            "timeout_seconds": grid.STAGE_CP_LIMIT_SECONDS,
        },
    }


def _reuse_cell_entry(
    index: int,
    reference: Mapping[str, Any],
) -> dict[str, Any]:
    return {
        "format": FINE_REUSE_FORMAT,
        "stage": "fine",
        "index": index,
        "mode": "reuse_center_read_only",
        "cell_id": reference["cell_id"],
        "window": reference["window"],
        "subgenome": reference["subgenome"],
        "Ne": reference["Ne"],
        "mu": reference["mu"],
        "ne_text": reference["ne_text"],
        "mu_text": reference["mu_text"],
        "fine_grid": {
            "ne_index": CENTER_INDEX,
            "mu_index": CENTER_INDEX,
            "ne_log10_offset": LOG10_OFFSETS[CENTER_INDEX],
            "mu_log10_offset": LOG10_OFFSETS[CENTER_INDEX],
            "center": True,
        },
        "marker_count": int(reference["marker_count"]),
        "reuse_sha256": grid._digest(reference),
    }


def _build_cells(
    context: Mapping[str, Any],
    references: Sequence[Mapping[str, Any]],
    root: Path,
    runner_sha: str,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    by_window = {reference["window"]: reference for reference in references}
    if set(by_window) != set(grid.EXPECTED_WINDOWS) or len(references) != 15:
        raise Refusal("Fine centers do not cover the 15 frozen windows")
    cells: list[dict[str, Any]] = []
    counts = {sg: 0 for sg in grid.SG_NAMES}
    index = 0
    for window_name in grid.EXPECTED_WINDOWS:
        window = context["panel"]["windows"][window_name]
        for ne_index, ne in enumerate(FINE_NE):
            for mu_index, mu in enumerate(FINE_MU):
                index += 1
                if ne_index == CENTER_INDEX and mu_index == CENTER_INDEX:
                    cell = _reuse_cell_entry(index, by_window[window_name])
                else:
                    cell = _new_cell_record(
                        index,
                        window_name,
                        ne,
                        mu,
                        ne_index,
                        mu_index,
                        window,
                        root,
                        runner_sha,
                    )
                cells.append(cell)
                counts[window_name[-1]] += 1
    if len(cells) != 375 or len({cell["cell_id"] for cell in cells}) != 375:
        raise Refusal("Fine grid did not produce 375 unique window-cells")
    if counts != {sg: 125 for sg in grid.SG_NAMES}:
        raise Refusal(f"Fine per-subgenome cell counts differ: {counts}")
    new_count = sum(
        1 for cell in cells if cell["format"] == FINE_CELL_FORMAT
    )
    reuse_count = sum(
        1 for cell in cells if cell["format"] == FINE_REUSE_FORMAT
    )
    if new_count != 360 or reuse_count != 15:
        raise Refusal("Fine new/reused cell split differs from 360/15")
    return cells, counts


def _build_plan(
    context: Mapping[str, Any],
    baseline: Mapping[str, Any],
    references: Sequence[Mapping[str, Any]],
    root: Path,
    script_entry: Mapping[str, Any],
    plan_entry: Mapping[str, Any],
) -> dict[str, Any]:
    cells, counts = _build_cells(context, references, root, script_entry["sha256"])
    expected = _fine_grid_metadata()
    plan = {
        "format": FINE_STAGE_FORMAT,
        "analysis_step": "R98",
        "stage": "fine",
        "mode": "planned; real execution requires explicit --execute",
        "stage_root": str(root),
        "generated_utc": grid._utc(),
        "requires_explicit_execute": True,
        "script": dict(script_entry),
        "plan_file": dict(plan_entry),
        "fingerprint": _fine_fingerprint(context, baseline, script_entry, plan_entry),
        "fine_rule": expected["rule"],
        "fine_grid": expected,
        "input": {
            "root": context["panel"]["root"],
            "manifest": context["panel"]["manifest_entry"],
            "summary_sha256": context["panel"]["summary_sha256"],
        },
        "freeze": context["freeze_entry"],
        "baseline": baseline,
        "sg_windows": {
            sg: [window for window in grid.EXPECTED_WINDOWS if window[-1] == sg]
            for sg in grid.SG_NAMES
        },
        "sg_cell_counts": counts,
        "center_reuse": {
            "read_only": True,
            "source_stage": "remaining",
            "verified_count": 15,
            "cells": [dict(reference) for reference in references],
            "cells_sha256": grid._digest(list(references)),
        },
        "cell_count": 375,
        "new_cell_count": 360,
        "reused_center_count": 15,
        "cells_sha256": grid._digest([cell["cell_id"] for cell in cells]),
        "cells": cells,
        "long_table": {
            "path": str(root / "long.tsv"),
            "header": list(LONG_HEADER),
            "cell_count": 375,
            "recipient_count": 24,
            "row_count": LONG_ROW_COUNT,
        },
        "resources": {
            "single_core": True,
            "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
            "timeout_seconds": grid.STAGE_CP_LIMIT_SECONDS,
            "thread_env": dict(official.THREAD_ENV),
        },
        "policy": {
            "exact_25_per_window": True,
            "auto_expansion": False,
            "scoring_performed": False,
            "scoring_deferred": True,
            "combine_invoked": False,
            "k_c_invoked": False,
            "stop_on_first_error": True,
            "retain_failures": True,
            "fresh_new_cells": True,
            "read_only_center_reuse": True,
        },
        "limits": "R98 fine-grid command execution only: 15 verified R96 centers "
        "reused read-only and 360 fresh LR24 OOB cells; no scoring, threshold "
        "change, k/c, CL/joint, c calibration, FS non-CP, chr6/chr7, or protected "
        "sample use.",
    }
    return plan


def _run_fine_cell(record: Mapping[str, Any]) -> dict[str, Any]:
    timeout = float(grid.STAGE_CP_LIMIT_SECONDS)
    cp_path = Path(record["argv"][0])
    cp_sha = record["cp_binary_sha256"]
    time_path = Path(record["time_binary_path"])
    time_sha = record["time_binary_sha256"]
    runner_sha = record.get("runner_sha256")
    sp._source_entry(cp_path, cp_sha, "cp_binary")
    sp._source_entry(time_path, time_sha, "time_wrapper", allow_root=True)
    if runner_sha is not None:
        sp._source_entry(SCRIPT, runner_sha, "R98 fine runner")
    grid._verify_input_files(record)
    stage_root = Path(record["stage_root"])
    grid._check_space(stage_root, grid.STAGE_RESERVE_BYTES)
    cell_dir = Path(record["cell_dir"])
    if cell_dir.parent != stage_root / "cells":
        raise Refusal("Cell directory location differs")
    if cell_dir.exists() or cell_dir.is_symlink():
        raise FileExistsError(f"Fresh cell directory required: {cell_dir}")
    status_path = Path(record["status_path"])
    stdout_path = Path(record["stdout_path"])
    if status_path.exists() or status_path.is_symlink():
        raise FileExistsError(f"Fresh cell status required: {status_path}")
    if stdout_path.exists() or stdout_path.is_symlink():
        raise FileExistsError(f"Fresh cell stdout required: {stdout_path}")
    grid._create_fresh_cell_dir(cell_dir)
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
    deadline = started + timeout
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
                raise Refusal("CP child cwd differs from the planned cwd")
            while True:
                try:
                    proc.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    pass
                if proc.returncode is not None:
                    break
                if time.monotonic() >= deadline:
                    timed_out = True
                    stop_reason = f"job timeout after {timeout:g}s"
                    official._stop_process_group(proc)
                    break
                try:
                    grid._check_space(stage_root, 0)
                except OSError as exc:
                    stop_reason = str(exc)
                    official._stop_process_group(proc)
                    break
        if proc.returncode != 0 or stop_reason:
            raise Refusal(stop_reason or f"Official CP exited with status {proc.returncode}")
        parsed = grid._validate_cell_outputs(record)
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
            stdout_entry = sp._source_entry(stdout_path, None, "cell stdout")
            stdout_sha = stdout_entry["sha256"]
            try:
                resources = sp._parse_resources(stdout_path.read_text())
            except Exception as exc:
                scan_error = str(exc)
        except Exception as exc:
            scan_error = str(exc)
    try:
        output_files = grid._scan_cell_files(cell_dir, exclude_status=True)
    except Exception as exc:
        output_files = []
        scan_error = scan_error or str(exc)
    row: dict[str, Any] = {
        "format": FINE_CELL_FORMAT,
        "stage": "fine",
        "cell_id": record["cell_id"],
        "window": record["window"],
        "subgenome": record["subgenome"],
        "Ne": record["Ne"],
        "mu": record["mu"],
        "fine_grid": dict(record["fine_grid"]),
        "argv": record["argv"],
        "argv_sha256": record["argv_sha256"],
        "cell_dir": record["cell_dir"],
        "stdout_path": record["stdout_path"],
        "status_path": record["status_path"],
        "cp_binary_path": str(cp_path),
        "cp_binary_sha256": cp_sha,
        "time_binary_path": str(time_path),
        "time_binary_sha256": time_sha,
        "runner_sha256": runner_sha,
        "cp_invoked": cp_invoked,
        "exit": proc.returncode if proc is not None else None,
        "timed_out": timed_out,
        "stop_reason": stop_reason,
        "timeout_seconds": timeout,
        "child_cwd": child_cwd,
        "single_core": True,
        "selected_cpu": selected_cpu,
        "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
        "thread_env": dict(official.THREAD_ENV),
        "elapsed_seconds": time.monotonic() - started,
        "stdout_sha256": stdout_sha,
        "output_files": output_files,
        "output_disk_bytes": sum(entry["bytes"] for entry in output_files),
        "disk_free_bytes_after": shutil.disk_usage(cell_dir).free,
        "finished_utc": grid._utc(),
        "validated": failure is None and parsed is not None,
        "status": "VALIDATED" if failure is None and parsed is not None else "FAILED",
    }
    if resources is not None:
        row["resources"] = resources
    if scan_error is not None:
        row["scan_error"] = scan_error
    if parsed is not None:
        row.update(
            {
                "stdout_parse": parsed["stdout"],
                "empar_log_likelihood": parsed["empar"],
                "empar_raw": parsed["empar_raw"],
                "chunkcounts": parsed["chunkcounts"],
            }
        )
    if failure is not None:
        row["error"] = str(failure)
    grid._write_json_exclusive(status_path, row)
    if failure is not None:
        raise failure
    if parsed is None:
        raise Refusal(f"Cell did not produce validated outputs: {record['cell_id']}")
    return row


def _verify_new_cell(
    record: Mapping[str, Any],
    expected_script_sha: str,
) -> tuple[dict[str, Any], dict[str, Any]]:
    if (
        record.get("format") != FINE_CELL_FORMAT
        or record.get("stage") != "fine"
        or record.get("mode") != "new_fresh_cell"
        or record.get("runner_sha256") != expected_script_sha
    ):
        raise Refusal(f"Fine new-cell plan record differs: {record.get('cell_id')}")
    cell_dir = Path(record["cell_dir"])
    if (
        cell_dir.parent != Path(record["stage_root"]) / "cells"
        or Path(record["prefix"]) != cell_dir / "run"
    ):
        raise Refusal(f"Fine new-cell location differs: {record.get('cell_id')}")
    grid._verify_input_files(record)
    status_path = Path(record["status_path"])
    status = _read_json(status_path, f"fine cell status {record['cell_id']}")
    if (
        status.get("cell_dir") != record["cell_dir"]
        or status.get("stdout_path") != record["stdout_path"]
        or status.get("status_path") != record["status_path"]
    ):
        raise Refusal(f"Fine status path record differs: {record['cell_id']}")
    expected_names = {
        Path(entry["path"]).name for entry in status.get("output_files", [])
    }
    current = grid._scan_cell_files(cell_dir, exclude_status=True)
    if expected_names != {entry["name"] for entry in current}:
        raise Refusal(f"Fine raw output set changed: {record['cell_id']}")
    for entry in status.get("output_files", []):
        if Path(entry["path"]).parent != cell_dir:
            raise Refusal(f"Fine raw output path differs: {record['cell_id']}")
        matches = [item for item in current if item["name"] == Path(entry["path"]).name]
        if (
            len(matches) != 1
            or matches[0]["sha256"] != entry["sha256"]
            or matches[0]["bytes"] != entry["bytes"]
        ):
            raise Refusal(f"Fine raw output changed: {record['cell_id']}/{entry['name']}")
    stdout_entries = [
        entry
        for entry in status.get("output_files", [])
        if Path(entry["path"]).name == "stdout.log"
    ]
    if (
        len(stdout_entries) != 1
        or stdout_entries[0].get("sha256") != status.get("stdout_sha256")
    ):
        raise Refusal(f"Fine stdout hash differs: {record['cell_id']}")

    window = None
    for candidate_window in grid.EXPECTED_WINDOWS:
        if candidate_window == record["window"]:
            window = candidate_window
            break
    if window is None or record.get("window")[-1] != record.get("subgenome"):
        raise Refusal("Fine cell window/subgenome differs")
    if grid._expected_argv(
        grid.CP_PATH,
        {"phase_path": record["input_paths"]["donors.phase"], "ids_path": record["input_paths"]["donors.ids"], "rec_path": record["input_paths"]["donors.rec"]},
        float(record["Ne"]),
        float(record["mu"]),
        Path(record["prefix"]),
    ) != record["argv"]:
        raise Refusal(f"Fine cell argv is not the expected fixed grid argv: {record['cell_id']}")
    if (
        status.get("format") != FINE_CELL_FORMAT
        or status.get("stage") != "fine"
        or status.get("cell_id") != record["cell_id"]
        or status.get("window") != record["window"]
        or status.get("subgenome") != record["subgenome"]
        or status.get("Ne") != record["Ne"]
        or status.get("mu") != record["mu"]
        or status.get("fine_grid") != record["fine_grid"]
        or status.get("argv") != record["argv"]
        or status.get("argv_sha256") != record["argv_sha256"]
        or status.get("cp_invoked") is not True
        or status.get("exit") != 0
        or status.get("timed_out") is not False
        or status.get("stop_reason") is not None
        or status.get("validated") is not True
        or status.get("status") != "VALIDATED"
        or status.get("runner_sha256") != expected_script_sha
        or status.get("cp_binary_sha256") != record["cp_binary_sha256"]
        or status.get("time_binary_sha256") != record["time_binary_sha256"]
        or status.get("timeout_seconds") != float(grid.STAGE_CP_LIMIT_SECONDS)
        or status.get("address_space_bytes") != grid.STAGE_CP_ADDRESS_SPACE_BYTES
        or status.get("single_core") is not True
        or status.get("thread_env") != dict(official.THREAD_ENV)
    ):
        raise Refusal(f"Fine status/parameter contract differs: {record['cell_id']}")
    parsed = grid._validate_cell_outputs(record)
    if status.get("empar_log_likelihood") != parsed["empar"]:
        raise Refusal(f"Fine EMPAR readback differs from status: {record['cell_id']}")
    if any(not math.isfinite(value) for value in parsed["empar"].values()):
        raise Refusal(f"Fine EMPAR contains a nonfinite value: {record['cell_id']}")
    return status, parsed


def _long_rows(
    plan: Mapping[str, Any],
    center_data: Mapping[str, Mapping[str, Any]],
    new_data: Mapping[str, Mapping[str, Any]],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    seen: set[str] = set()
    for cell in plan["cells"]:
        cell_id = cell["cell_id"]
        if cell_id in seen:
            raise Refusal(f"Duplicate fine cell in long table: {cell_id}")
        seen.add(cell_id)
        source = center_data.get(cell_id) if cell["format"] == FINE_REUSE_FORMAT else new_data.get(cell_id)
        if not isinstance(source, Mapping):
            raise Refusal(f"Fine cell data missing for long table: {cell_id}")
        empar = source.get("empar")
        raw = source.get("empar_raw")
        if not isinstance(empar, Mapping) or not isinstance(raw, Mapping):
            raise Refusal(f"Fine EMPAR data missing for long table: {cell_id}")
        observed = int(source.get("observed_markers"))
        if (
            observed <= 0
            or observed != int(cell["marker_count"])
            or set(empar) != set(grid.EXPECTED_DONORS)
            or set(raw) != set(grid.EXPECTED_DONORS)
        ):
            raise Refusal(f"Fine long-table recipient/observed set differs: {cell_id}")
        for recipient in grid.EXPECTED_DONORS:
            value = float(empar[recipient])
            raw_value = raw[recipient]
            if (
                not math.isfinite(value)
                or not isinstance(raw_value, Mapping)
                or not isinstance(raw_value.get("log_likelihood"), str)
            ):
                raise Refusal(f"Fine long-table logL is not finite: {cell_id}/{recipient}")
            rows.append(
                {
                    "window": cell["window"],
                    "sg": cell["subgenome"],
                    "ne": cell["ne_text"],
                    "mu": cell["mu_text"],
                    "recipient": recipient,
                    "observed_snps": observed,
                    "logL": raw_value["log_likelihood"],
                }
            )
    if len(seen) != 375 or len(rows) != LONG_ROW_COUNT:
        raise Refusal(f"Fine long-table count differs: cells={len(seen)} rows={len(rows)}")
    return rows


def _long_table_text(rows: Sequence[Mapping[str, Any]]) -> str:
    lines = ["\t".join(LONG_HEADER)]
    for row in rows:
        lines.append(
            "\t".join(
                [
                    str(row["window"]),
                    str(row["sg"]),
                    str(row["ne"]),
                    str(row["mu"]),
                    str(row["recipient"]),
                    str(row["observed_snps"]),
                    str(row["logL"]),
                ]
            )
        )
    return "\n".join(lines) + "\n"


def _summary_row(row: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "cell_id": row["cell_id"],
        "status": row["status"],
        "validated": row["validated"],
        "argv_sha256": row["argv_sha256"],
        "status_sha256": si.sha256_file(Path(row["status_path"])),
        "stdout_sha256": row.get("stdout_sha256"),
        "exit": row.get("exit"),
        "resources": row.get("resources"),
    }


def _resource_summary(rows: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    resources = [row["resources"] for row in rows if isinstance(row.get("resources"), Mapping)]
    return {
        "sum_user_seconds": sum(float(item.get("user_seconds", 0.0)) for item in resources),
        "sum_system_seconds": sum(float(item.get("system_seconds", 0.0)) for item in resources),
        "sum_cpu_seconds": sum(float(item.get("cpu_seconds", 0.0)) for item in resources),
        "sum_elapsed_seconds": sum(float(item.get("elapsed_seconds", 0.0)) for item in resources),
        "max_rss_kbytes": max((int(item.get("max_rss_kbytes", 0)) for item in resources), default=0),
        "max_percent_cpu": max((float(item.get("percent_cpu", 0.0)) for item in resources), default=0.0),
        "timeout_seconds": grid.STAGE_CP_LIMIT_SECONDS,
        "single_core": True,
        "address_space_bytes": grid.STAGE_CP_ADDRESS_SPACE_BYTES,
    }


def _summary_payload(
    root: Path,
    plan: Mapping[str, Any],
    plan_path: Path,
    rows: Sequence[Mapping[str, Any]],
    *,
    status: str,
    error: str | None,
    failed_cell: str | None,
    long_table: Mapping[str, Any] | None,
    started_utc: str,
) -> dict[str, Any]:
    return {
        "format": FINE_STAGE_FORMAT,
        "analysis_step": "R98",
        "stage": "fine",
        "status": status,
        "error": error,
        "failed_cell": failed_cell,
        "stage_root": str(root),
        "plan_sha256": si.sha256_file(plan_path),
        "fingerprint": plan["fingerprint"],
        "script": plan["script"],
        "plan_file": plan["plan_file"],
        "input": plan["input"],
        "freeze": plan["freeze"],
        "baseline": plan["baseline"],
        "fine_grid": plan["fine_grid"],
        "sg_cell_counts": plan["sg_cell_counts"],
        "cell_count": 375,
        "new_cell_count": 360,
        "reused_center_count": 15,
        "completed_new_cells": len(rows),
        "validated_new_cells": sum(1 for row in rows if row.get("validated") is True),
        "completed_cells": 15 + len(rows),
        "validated_cells": 15 + sum(1 for row in rows if row.get("validated") is True),
        "center_reuse": {
            "read_only": True,
            "count": 15,
            "cells_sha256": plan["center_reuse"]["cells_sha256"],
        },
        "cells": [_summary_row(row) for row in rows],
        "resources": _resource_summary(rows),
        "resource_scope": "360 fresh R98 cells only; 15 centers are reused R96 outputs",
        "cp_invoked": any(row.get("cp_invoked") for row in rows),
        "combine_invoked": False,
        "k_c_invoked": False,
        "scoring_performed": False,
        "auto_expansion": False,
        "fine_grid_started": True,
        "c_calibration_started": False,
        "automatic_next_step": None,
        "long_table": dict(long_table) if long_table is not None else None,
        "started_utc": started_utc,
        "finished_utc": grid._utc(),
        "disk_free_bytes_after": shutil.disk_usage(root).free,
        "limits": plan["limits"],
    }


def _run_fine_stage(
    *,
    execute: bool,
    root: Path = FINE_ROOT,
    plan_file: Path = OOB_FINE_PLAN,
) -> dict[str, Any]:
    if not execute:
        raise Refusal("Actual fine-grid execution requires explicit --execute")
    grid._validate_fresh_stage_root(root, RUN_DIR, FINE_ROOT_NAME)
    context = grid._load_context(include_legacy=False)
    baseline = _baseline(context)
    references, center_data = _verify_centers(context, baseline)
    script_entry = _source(SCRIPT, None, "R98 fine runner")
    plan_entry = _source(plan_file, None, "R98 fine plan")
    plan = _build_plan(
        context, baseline, references, root, script_entry, plan_entry
    )
    if len(plan["cells"]) != 375:
        raise Refusal("Fine plan cell count differs")
    grid._check_space(root)
    grid._create_fresh_stage_root(root)
    plan_path = root / "plan.json"
    grid._write_json_exclusive(plan_path, plan)
    rows: list[dict[str, Any]] = []
    new_data: dict[str, dict[str, Any]] = {}
    current: Mapping[str, Any] | None = None
    started_utc = grid._utc()
    long_table: dict[str, Any] | None = None
    try:
        for cell in plan["cells"]:
            if cell["format"] == FINE_REUSE_FORMAT:
                continue
            current = cell
            row = _run_fine_cell(cell)
            rows.append(row)
            new_data[cell["cell_id"]] = {
                "empar": row["empar_log_likelihood"],
                "empar_raw": row["empar_raw"],
                "observed_markers": int(cell["marker_count"]),
            }
            current = None
            grid._check_space(root, reserve=0)
        final_context = grid._load_context(include_legacy=False)
        if final_context["fingerprint"] != context["fingerprint"]:
            raise Refusal("R94b source/input fingerprint changed during R98")
        final_baseline = _baseline(final_context)
        if grid._digest(final_baseline) != grid._digest(baseline):
            raise Refusal("R96 old baseline changed during R98")
        final_references, final_center_data = _verify_centers(final_context, final_baseline)
        if grid._digest(final_references) != plan["center_reuse"]["cells_sha256"]:
            raise Refusal("Reused R96 centers changed during R98")
        for cell in plan["cells"]:
            if cell["format"] == FINE_REUSE_FORMAT:
                continue
            status, parsed = _verify_new_cell(cell, script_entry["sha256"])
            new_data[cell["cell_id"]] = {
                "empar": parsed["empar"],
                "empar_raw": parsed["empar_raw"],
                "observed_markers": int(cell["marker_count"]),
            }
        center_data = final_center_data
        long_rows = _long_rows(plan, center_data, new_data)
        long_text = _long_table_text(long_rows)
        long_path = root / "long.tsv"
        sp._write_exclusive(long_path, long_text)
        readback_text = long_path.read_text()
        if readback_text != long_text:
            raise Refusal("Fine long-table readback differs from the written table")
        long_table = {
            "path": str(long_path),
            "sha256": si.sha256_file(long_path),
            "bytes": long_path.stat().st_size,
            "header": list(LONG_HEADER),
            "cell_count": 375,
            "recipient_count": 24,
            "row_count": len(long_rows),
        }
        summary = _summary_payload(
            root,
            plan,
            plan_path,
            rows,
            status="PASSED",
            error=None,
            failed_cell=None,
            long_table=long_table,
            started_utc=started_utc,
        )
        grid._write_json_exclusive(root / "summary.json", summary)
        return summary
    except BaseException as exc:
        if current is not None and Path(current["status_path"]).exists():
            try:
                failed_row = _read_json(
                    Path(current["status_path"]), f"failed cell {current['cell_id']}"
                )
                if failed_row.get("validated") is False:
                    rows.append(failed_row)
            except Exception:
                pass
        if not (root / "summary.json").exists():
            summary = _summary_payload(
                root,
                plan,
                plan_path,
                rows,
                status="FAILED",
                error=str(exc),
                failed_cell=current["cell_id"] if current is not None else None,
                long_table=long_table,
                started_utc=started_utc,
            )
            grid._write_json_exclusive(root / "summary.json", summary)
        raise


def _readback(
    *,
    root: Path = FINE_ROOT,
    plan_file: Path = OOB_FINE_PLAN,
) -> dict[str, Any]:
    grid._validate_existing_stage_root(root, RUN_DIR, FINE_ROOT_NAME)
    plan_path = root / "plan.json"
    summary_path = root / "summary.json"
    plan = _read_json(plan_path, "fine plan")
    summary = _read_json(summary_path, "fine summary")
    context = grid._load_context(include_legacy=False)
    baseline = _baseline(context)
    references, center_data = _verify_centers(context, baseline)
    script_entry = _source(SCRIPT, None, "R98 fine runner")
    plan_entry = _source(plan_file, None, "R98 fine plan")
    if (
        plan.get("format") != FINE_STAGE_FORMAT
        or plan.get("stage") != "fine"
        or plan.get("stage_root") != str(root)
        or plan.get("script") != script_entry
        or plan.get("plan_file") != plan_entry
        or plan.get("fingerprint")
        != _fine_fingerprint(context, baseline, script_entry, plan_entry)
        or plan.get("cell_count") != 375
        or plan.get("new_cell_count") != 360
        or plan.get("reused_center_count") != 15
    ):
        raise Refusal("Fine plan binds a different source/root/script/plan baseline")
    if plan.get("baseline") != baseline:
        raise Refusal("Fine plan baseline differs from the current R96 baseline")
    if plan.get("center_reuse", {}).get("cells") != references:
        raise Refusal("Fine center reuse references differ from the current R96 centers")
    if plan.get("center_reuse", {}).get("cells_sha256") != grid._digest(references):
        raise Refusal("Fine center reuse digest differs")
    expected_cells, _ = _build_cells(
        context, references, root, script_entry["sha256"]
    )
    if plan.get("cells") != expected_cells:
        raise Refusal("Fine 375-cell plan differs from the frozen 5x5 construction")
    if plan.get("cells_sha256") != grid._digest(
        [cell["cell_id"] for cell in plan["cells"]]
    ):
        raise Refusal("Fine cells SHA differs")
    if (
        summary.get("format") != FINE_STAGE_FORMAT
        or summary.get("stage") != "fine"
        or summary.get("status") != "PASSED"
        or summary.get("stage_root") != str(root)
        or summary.get("plan_sha256") != si.sha256_file(plan_path)
        or summary.get("fingerprint") != plan["fingerprint"]
        or summary.get("script") != script_entry
        or summary.get("plan_file") != plan_entry
        or summary.get("cell_count") != 375
        or summary.get("new_cell_count") != 360
        or summary.get("reused_center_count") != 15
        or summary.get("completed_new_cells") != 360
        or summary.get("validated_new_cells") != 360
        or summary.get("completed_cells") != 375
        or summary.get("validated_cells") != 375
        or summary.get("center_reuse", {}).get("cells_sha256")
        != plan["center_reuse"]["cells_sha256"]
        or summary.get("baseline") != baseline
        or summary.get("fine_grid") != plan["fine_grid"]
        or summary.get("error") is not None
        or summary.get("failed_cell") is not None
        or summary.get("cp_invoked") is not True
        or summary.get("auto_expansion") is not False
        or summary.get("k_c_invoked") is not False
    ):
        raise Refusal("Fine summary does not match the complete plan/baseline")
    if summary.get("scoring_performed") is not False:
        raise Refusal("Fine summary must not record scoring")

    new_data: dict[str, dict[str, Any]] = {}
    statuses: dict[str, Mapping[str, Any]] = {}
    for cell in plan["cells"]:
        if cell["format"] == FINE_REUSE_FORMAT:
            continue
        status, parsed = _verify_new_cell(cell, script_entry["sha256"])
        statuses[cell["cell_id"]] = status
        new_data[cell["cell_id"]] = {
            "empar": parsed["empar"],
            "empar_raw": parsed["empar_raw"],
            "observed_markers": int(cell["marker_count"]),
        }
        if status.get("format") != FINE_CELL_FORMAT or status.get("runner_sha256") != script_entry["sha256"]:
            raise Refusal(f"Fine cell runner binding differs: {cell['cell_id']}")
    if len(new_data) != 360 or len(statuses) != 360:
        raise Refusal("Fine readback did not validate exactly 360 fresh cells")
    recomputed_rows = _long_rows(plan, center_data, new_data)
    recomputed_text = _long_table_text(recomputed_rows)
    long_path = root / "long.tsv"
    if (
        plan["long_table"].get("path") != str(long_path)
        or plan["long_table"].get("header") != list(LONG_HEADER)
        or plan["long_table"].get("row_count") != LONG_ROW_COUNT
        or plan["long_table"].get("cell_count") != 375
        or plan["long_table"].get("recipient_count") != 24
    ):
        raise Refusal("Fine long-table plan metadata differs")
    sp._assert_real_file(long_path, "fine long table")
    if long_path.read_text() != recomputed_text:
        raise Refusal("Fine long-table readback differs from validated raw outputs")
    expected_long = {
        "path": str(long_path),
        "sha256": si.sha256_file(long_path),
        "bytes": long_path.stat().st_size,
        "header": list(LONG_HEADER),
        "cell_count": 375,
        "recipient_count": 24,
        "row_count": LONG_ROW_COUNT,
    }
    if summary.get("long_table") != expected_long:
        raise Refusal("Fine summary long-table hash/size/count differs")
    if (summary.get("cells") or []) != [
        _summary_row(
            {
                **statuses[cell["cell_id"]],
                "cell_id": cell["cell_id"],
            }
        )
        for cell in plan["cells"]
        if cell["format"] == FINE_CELL_FORMAT
    ]:
        raise Refusal("Fine summary cell evidence differs from the current raw outputs")

    return {
        "format": FINE_READBACK_FORMAT,
        "analysis_step": "R98",
        "status": "PASSED",
        "root": str(root),
        "plan_sha256": si.sha256_file(plan_path),
        "summary_sha256": si.sha256_file(summary_path),
        "fingerprint": plan["fingerprint"],
        "unique_window_cells": 375,
        "reused_centers": 15,
        "fresh_cells": 360,
        "long_rows": len(recomputed_rows),
        "long_table": expected_long,
        "scoring_performed": False,
        "cp_invoked_by_readback": False,
        "limits": "Readback validates the complete 375-cell grid and long table; "
        "no scoring, threshold change, k/c, c calibration, deletion, or new CP.",
    }


def _fresh_root_check(root: Path) -> dict[str, Any]:
    grid._validate_fresh_stage_root(root, RUN_DIR, FINE_ROOT_NAME)
    return {
        "path": str(root),
        "fresh_and_not_symlink": True,
    }


def _dry_run_payload(context: Mapping[str, Any]) -> dict[str, Any]:
    baseline = _baseline(context)
    references, _ = _verify_centers(context, baseline)
    script_entry = _source(SCRIPT, None, "R98 fine runner")
    plan_entry = _source(OOB_FINE_PLAN, None, "R98 fine plan")
    plan = _build_plan(
        context, baseline, references, FINE_ROOT, script_entry, plan_entry
    )
    fresh = _fresh_root_check(FINE_ROOT)
    return {
        "format": FINE_DRY_RUN_FORMAT,
        "analysis_step": "R98",
        "status": "PASSED",
        "mode": "real no-CP dry run",
        "cp_invoked": False,
        "files_written": False,
        "scoring_performed": False,
        "baseline": {
            "old_files_verified": len(baseline["files"]),
            "old_file_roles": [entry["role"] for entry in baseline["files"]],
            "r94b_context_fingerprint": context["fingerprint"],
            "r92_manifest_sha256": context["panel"]["manifest_sha256"],
            "freeze_sha256": context["freeze_entry"]["sha256"],
            "r96_winners_by_sg": baseline["r96"]["score"]["winners"],
            "r96_complete_300": baseline["r96"]["score"]["complete_300_cells"],
        },
        "fine_rule": plan["fine_rule"],
        "fine_grid": plan["fine_grid"],
        "sg_cell_counts": plan["sg_cell_counts"],
        "center_reuse": {
            "verified_count": 15,
            "read_only": True,
            "source_stage": "remaining",
            "cell_ids": [ref["cell_id"] for ref in references],
            "cells_sha256": plan["center_reuse"]["cells_sha256"],
        },
        "fresh_root": fresh,
        "long_table": plan["long_table"],
        "plan_digest_without_timestamp": grid._digest(
            {key: value for key, value in plan.items() if key != "generated_utc"}
        ),
        "checks": {
            "final_old_sha_verified": True,
            "r96_unique_interior_winners_verified": True,
            "center_status_input_parameter_output_hashes_verified": True,
            "center_read_only_reused": True,
            "exact_5x5_grid": True,
            "complete_375_window_cells": True,
            "new_fresh_360_cells": True,
            "per_sg_125_cells": True,
            "no_scoring": True,
            "no_auto_expansion": True,
            "no_k_c": True,
            "no_protected_or_chr6_chr7": True,
        },
        "commands": {
            "execute": (
                "/data/home/tusr1/miniconda3/envs/stats/bin/python -B "
                "/data/home/tusr1/git/script/scripts/wheat_panel/lr24_oob_fine.py run --execute"
            ),
            "readback": (
                "/data/home/tusr1/miniconda3/envs/stats/bin/python -B "
                "/data/home/tusr1/git/script/scripts/wheat_panel/lr24_oob_fine.py readback"
            ),
        },
        "scoring": {
            "performed": False,
            "authority": "separate independent scorer",
            "long_table_columns": list(LONG_HEADER),
        },
        "resources": plan["resources"],
        "storage": {
            "data_free_bytes": shutil.disk_usage("/data").free,
            "data1_free_bytes": shutil.disk_usage("/data1").free,
            "max_stage_bytes": grid.MAX_STAGE_BYTES,
            "reserve_bytes": grid.STAGE_RESERVE_BYTES,
            "free_space_floor_bytes": grid.FREE_SPACE_FLOOR_BYTES,
        },
        "limits": plan["limits"],
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="R98 frozen 5x5 LR24 OOB fine-grid harness"
    )
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("plan", help="real no-CP dry run over the accepted R96 baseline")
    run = sub.add_parser("run", help="execute exactly the 360 fresh fine-grid cells")
    run.add_argument(
        "--execute",
        action="store_true",
        help="required explicit authorization to invoke the official CP binary",
    )
    sub.add_parser("readback", help="read-only verification of a complete fine run")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        sp._single_core_limit()
        if args.action == "plan":
            context = grid._load_context(include_legacy=False)
            payload = _dry_run_payload(context)
            print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
            return 0
        if args.action == "run":
            if not args.execute:
                raise Refusal("run requires explicit --execute")
            summary = _run_fine_stage(execute=True)
            print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
            return 0
        if args.action == "readback":
            payload = _readback()
            print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
            return 0
        raise Refusal(f"Unknown action: {args.action}")
    except Exception as exc:
        print(json.dumps({"status": "FAILED", "error": str(exc)}, sort_keys=True))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
