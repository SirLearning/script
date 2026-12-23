#!/usr/bin/env python3
"""Post-hoc recovery of the R75 official fine-grid summary.

R75 completed all 250 official ChromoPainter calls, but the production run
failed while aggregating status rows.  This entry reuses those immutable
status rows and raw official files without starting a subprocess.  It verifies
the SHA-bound R75 plan, the exact 250-status manifest, task and input hashes,
raw EMprobs, recipient identities and every status-to-file relationship before
recomputing the production summary and 2750-point vector verification.

The default action is a read-only in-memory dry run.  --execute writes a new
summary and readable TSVs only under the authorized recovery output root.  The
R75 output tree is read-only.  Formal selection remains false.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
from pathlib import Path
from typing import Any

import predictive_grid_official as official
import predictive_grid_run as coarse
from cp_likelihood_toy import RUN
from inventory import sha256

Refusal = official.Refusal

R75_OUTPUT_ROOT = RUN / "cp" / "predictive_grid_official_v1"
RECOVERY_OUTPUT_ROOT = RUN / "cp" / "predictive_grid_recovery_v1"
R75_PLAN_PATH = R75_OUTPUT_ROOT / "plan.json"
R75_PLAN_SHA256 = "8b5510ceb5f0f9953ec47ba839e2bfa450f0e1a73bbdb24947360d8b6bc180da"
R75_STATUS_MANIFEST_SHA256 = (
    "2748f645338d80d5464ee3a57f4b14f4ccd526bc9331cc7563234026d932a94a"
)
R75_PRODUCTION_SCRIPT_SHA256 = (
    "04eb376c92a6a2871ff890339f056f299a6d97830bc4e3a9b341dc03e1ca7508"
)
EXPECTED_STATUS_COUNT = 250


def _reject(message: str) -> None:
    raise Refusal(message)


def _regular_dir(path: Path, label: str) -> Path:
    path = Path(path)
    if path.is_symlink() or not path.is_dir() or path.resolve() != path:
        _reject(f"{label} must be a real non-symlink directory: {path}")
    return path


def _regular_file(path: Path, label: str) -> Path:
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        _reject(f"Missing or symlinked {label}: {path}")
    return path


def _status_manifest(files: list[Path], root: Path) -> str:
    digest = hashlib.sha256()
    for path in sorted(files):
        relative = path.relative_to(root).as_posix()
        digest.update(relative.encode())
        digest.update(b"\0")
        digest.update(official.sha256(path).encode())
        digest.update(b"\n")
    return digest.hexdigest()


def _status_files(root: Path) -> list[Path]:
    files = sorted(root.rglob("run.status.json"))
    if any(path.is_symlink() or not path.is_file() for path in files):
        _reject("R75 status set contains a symlink or non-file")
    return files


def _verify_r75_root() -> None:
    run = _regular_dir(Path(RUN), "RUN")
    cp = _regular_dir(run / "cp", "RUN/cp")
    root = _regular_dir(R75_OUTPUT_ROOT, "R75 output root")
    official._check_path_within(cp, root, "R75 output root")
    plan_path = _regular_file(R75_PLAN_PATH, "R75 plan")
    summary_path = root / "summary.json"
    if summary_path.exists() or summary_path.is_symlink():
        _reject("R75 summary.json unexpectedly exists; the failed site must remain unchanged")


def _verify_plan_binding(plan: dict[str, Any], plan_path: Path) -> dict[str, Any]:
    if sha256(plan_path) != R75_PLAN_SHA256:
        _reject("R75 plan SHA-256 differs from the reviewed anchor")
    if plan.get("stage") != "official_fine_plan":
        _reject("R75 plan stage differs")
    if plan.get("formal_selection") is not False or plan.get("official_grid") is not True:
        _reject("R75 plan lost formal-selection safety flags")
    if plan.get("primary") != "official_cp" or plan.get("vector_role") != "comparison_only":
        _reject("R75 plan ranking contract differs")
    if plan.get("official_i") != official.OFFICIAL_I or plan.get("seed") != official.SEED:
        _reject("R75 plan frozen flags differ")
    if plan.get("mode") != "official_cp_fixed_fine_grid":
        _reject("R75 plan mode differs")
    if plan.get("output_root") != str(R75_OUTPUT_ROOT):
        _reject("R75 plan output root differs from the failed site")
    if plan.get("official_cwd") != str(RUN):
        _reject("R75 plan official cwd differs")
    if plan.get("thread_env") != official.THREAD_ENV:
        _reject("R75 plan thread environment differs")
    if plan.get("job_timeout_seconds") != official.JOB_TIMEOUT_SECONDS:
        _reject("R75 plan job timeout differs")
    if plan.get("job_count") != EXPECTED_STATUS_COUNT or len(plan.get("groups", [])) != 2:
        _reject("R75 plan does not contain exactly 250 jobs in two groups")
    verification = plan.get("verification", {})
    if (
        verification.get("point_count") != 2750
        or verification.get("official_ranking") is not True
        or verification.get("vector_ranking") is not False
    ):
        _reject("R75 plan 2750-point verification contract differs")

    current = official._dependency_hashes()
    plan_dependencies = plan.get("dependencies")
    binding = plan.get("binding")
    if not isinstance(plan_dependencies, dict) or not isinstance(binding, dict):
        _reject("R75 plan lacks dependency binding")
    if set(plan_dependencies) != set(current):
        _reject("R75 plan dependency closure differs")
    plan_self = plan_dependencies.get("predictive_grid_official.py")
    if not isinstance(plan_self, dict):
        _reject("R75 plan lacks the production implementation binding")
    if plan_self.get("sha256") != R75_PRODUCTION_SCRIPT_SHA256:
        _reject("R75 production implementation SHA-256 differs from the reviewed source")
    if plan_self.get("path") != str(Path(official.__file__).resolve()):
        _reject("R75 production implementation path differs")
    for name, record in current.items():
        if name == "predictive_grid_official.py":
            continue
        if plan_dependencies.get(name) != record:
            _reject(f"R75 dependency changed: {name}")
    if binding.get("dependencies") != plan_dependencies:
        _reject("R75 binding dependency closure differs")
    if binding.get("script") != plan_self:
        _reject("R75 binding production implementation differs")
    if binding.get("planner") != current["predictive_grid_refine.py"]:
        _reject("R75 planner binding differs")
    if binding.get("math") != current["predictive_grid_math.py"]:
        _reject("R75 math binding differs")
    if binding.get("frozen") != official._frozen_binding():
        _reject("R75 frozen threshold binding differs")

    cp_path = official._require_regular_file(Path(plan["cp_path"]), "official CP binary")
    actual_cp = sha256(cp_path)
    if actual_cp != official.EXPECTED_CP_SHA256:
        _reject("Official CP binary SHA-256 differs from the frozen binary")
    if plan.get("cp_sha256") != actual_cp:
        _reject("R75 plan CP SHA-256 differs")
    if binding.get("official_cp") != {"path": str(cp_path), "sha256": actual_cp}:
        _reject("R75 official CP binding differs")

    coarse_binding = binding.get("coarse_results")
    if not isinstance(coarse_binding, dict):
        _reject("R75 coarse-results binding is missing")
    coarse_path = official._require_regular_file(
        Path(coarse_binding.get("path", "")), "coarse results"
    )
    if sha256(coarse_path) != official.EXPECTED_COARSE_RESULTS_SHA256:
        _reject("Coarse results SHA-256 differs from the frozen file")
    official._verify_coarse_results(coarse_path.parent)
    expected_summaries = {
        f"{cohort}/{subgenome}": official.EXPECTED_COARSE_SUMMARY_SHA256[
            (cohort, subgenome)
        ]
        for cohort in coarse.COHORTS
        for subgenome in coarse.SUBGENOMES
    }
    if (
        coarse_binding.get("sha256") != official.EXPECTED_COARSE_RESULTS_SHA256
        or coarse_binding.get("summary_sha256") != expected_summaries
        or binding.get("coarse_combined_sha256")
        != official.EXPECTED_COMBINED_COARSE_SHA256
    ):
        _reject("R75 coarse-results binding differs")
    contract = coarse.load_contract()
    if dict(contract.manifest_sha256) != plan.get("manifest_sha256"):
        _reject("R75 plan contract manifest differs")
    return {
        "current_production_sha256": current["predictive_grid_official.py"]["sha256"],
        "r75_production_sha256": plan_self["sha256"],
        "cp_sha256": actual_cp,
        "coarse_path": str(coarse_path),
        "coarse_root": str(coarse_path.parent),
    }


def _verify_groups(
    plan: dict[str, Any],
    contract: coarse.Contract,
    roots: coarse.MaskRoots,
) -> tuple[dict[str, dict[str, coarse.WindowMask]], list[dict[str, Any]], set[str]]:
    masks_by_group: dict[str, dict[str, coarse.WindowMask]] = {}
    jobs_out: list[dict[str, Any]] = []
    status_paths: set[str] = set()
    seen_prefixes: set[str] = set()
    seen_jobs: set[tuple[str, str, str, int]] = set()
    for group in plan["groups"]:
        cohort = group.get("cohort")
        subgenome = group.get("subgenome")
        if (cohort, subgenome) not in official.EXPECTED_PLANNED_GROUPS:
            _reject("R75 group is not one of the two planned D groups")
        if group.get("status") != "planned" or group.get("formal_selection") is not False:
            _reject("R75 group status differs")
        common = group.get("common_recipients")
        if (
            not isinstance(common, list)
            or len(common) != official.EXPECTED_COMMON_RECIPIENTS
            or len(set(common)) != len(common)
        ):
            _reject("R75 group does not have 11 unique common recipients")
        spec = contract.cohorts.get(cohort)
        if spec is None or not set(common) <= set(spec.tune):
            _reject("R75 group recipients are not the frozen tune set")
        donors = list(spec.donors)
        if group.get("donor_count") != len(donors):
            _reject("R75 group donor count differs")
        windows = group.get("windows")
        cells = group.get("fine_cells")
        if (
            not isinstance(windows, list)
            or len(windows) != 5
            or len(set(windows)) != 5
            or list(windows) != list(contract.subgenomes.get(subgenome, ()))
        ):
            _reject("R75 group windows differ from the frozen subgenome")
        if (
            not isinstance(cells, list)
            or len(cells) != 25
            or len({(float(cell[0]), float(cell[1])) for cell in cells}) != 25
        ):
            _reject("R75 group does not have its 25-cell grid")
        ne_axis = sorted({float(cell[0]) for cell in cells})
        mu_axis = sorted({float(cell[1]) for cell in cells})
        if (
            len(ne_axis) != 5
            or len(mu_axis) != 5
            or {(float(cell[0]), float(cell[1])) for cell in cells}
            != {(ne, mu) for ne in ne_axis for mu in mu_axis}
            or (float(cells[12][0]), float(cells[12][1])) != official.EXPECTED_PEAK
        ):
            _reject("R75 group lost its local 5x5 grid or frozen center")
        if group.get("classes") is not None:
            _reject("R75 D group has unexpected joint classes")
        if group.get("coarse_gate", {}).get("winner", {}).get("cell") != list(
            official.EXPECTED_PEAK
        ):
            _reject("R75 group coarse gate is not anchored at 1000/0.001")
        config = group.get("config")
        if not isinstance(config, dict) or not isinstance(config.get("text"), str):
            _reject("R75 group config text is missing")
        expected_config_path = R75_OUTPUT_ROOT / cohort / subgenome / f"{cohort}.donors"
        config_path = Path(config.get("path", ""))
        if config_path != expected_config_path:
            _reject("R75 config path differs from the frozen layout")
        official._check_path_within(R75_OUTPUT_ROOT, config_path, "R75 config path")
        actual_config = _regular_file(config_path, "R75 config")
        if sha256(actual_config) != config.get("sha256"):
            _reject("R75 config SHA-256 differs")
        if sha256(actual_config) != official._text_sha256(config["text"]):
            _reject("R75 config text differs")
        official._validate_config(donors, common, config["text"], contract.training_ids)
        if group.get("coarse_summary_sha256") != official.EXPECTED_COARSE_SUMMARY_SHA256[
            (cohort, subgenome)
        ]:
            _reject("R75 group coarse summary SHA-256 differs")

        masks = [
            coarse.load_window_mask(cohort, chromosome, contract, roots)
            for chromosome in windows
        ]
        masks_by_window = {mask.chromosome: mask for mask in masks}
        masks_by_group[f"{cohort}/{subgenome}"] = masks_by_window
        for mask in masks:
            record = official._verify_mask(
                mask,
                cohort=cohort,
                chromosome=mask.chromosome,
                plan=group,
                contract=contract,
                common=common,
            )
            stored = next(
                (item for item in group["masks"] if item["chromosome"] == mask.chromosome),
                None,
            )
            if stored is None or any(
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
                _reject("R75 mask record differs from the loaded mask")
            if mask.summary_sha256 != group["mask_summary_sha256"].get(mask.chromosome):
                _reject("R75 group mask summary hash differs")
            if dict(mask.input_sha256) != group["input_sha256"].get(mask.chromosome):
                _reject("R75 group input hash differs")

        jobs = group.get("jobs")
        if not isinstance(jobs, list) or len(jobs) != 125:
            _reject("R75 group does not contain 125 jobs")
        if group.get("job_count") != 125:
            _reject("R75 group job count differs")
        if group.get("recipient_count") != official.EXPECTED_COMMON_RECIPIENTS:
            _reject("R75 group recipient count differs")
        peaks = group.get("peaks")
        if not isinstance(peaks, list) or len(peaks) != 1:
            _reject("R75 group must retain exactly one fine peak")
        peak = peaks[0]
        coarse_peak = peak.get("coarse_peak")
        if (
            not isinstance(coarse_peak, dict)
            or coarse_peak.get("Ne") != official.EXPECTED_PEAK[0]
            or coarse_peak.get("mu") != official.EXPECTED_PEAK[1]
            or peak.get("is_coarse_winner") is not True
            or peak.get("fine_cells") != cells
        ):
            _reject("R75 group peak record differs")
        if len({(item["chromosome"], item["cell_index"]) for item in jobs}) != 125:
            _reject("R75 group job cell identities are duplicated")
        for job in jobs:
            chromosome = job.get("chromosome")
            cell_index = job.get("cell_index")
            if (
                not isinstance(chromosome, str)
                or not isinstance(cell_index, int)
                or cell_index not in range(25)
                or chromosome not in windows
            ):
                _reject("R75 job cell identity is invalid")
            if (
                job.get("donor_count") != len(donors)
                or job.get("recipient_count") != official.EXPECTED_COMMON_RECIPIENTS
                or not isinstance(job.get("recipients"), list)
                or len(job["recipients"]) != official.EXPECTED_COMMON_RECIPIENTS
                or len(set(job["recipients"])) != len(job["recipients"])
                or set(job["recipients"]) != set(common)
                or job.get("batch") is not True
                or job.get("official_i") != official.OFFICIAL_I
                or job.get("seed") != official.SEED
            ):
                _reject("R75 job recipients or flags differ")
            if float(job.get("Ne")) != float(cells[cell_index][0]) or float(job.get("mu")) != float(cells[cell_index][1]):
                _reject("R75 job parameters differ from its cell")
            expected_dir = (
                R75_OUTPUT_ROOT
                / cohort
                / subgenome
                / "jobs"
                / chromosome
                / f"cell_{cell_index:02d}"
            )
            expected_prefix = expected_dir / "run"
            if Path(job.get("job_dir", "")) != expected_dir or Path(job.get("prefix", "")) != expected_prefix:
                _reject("R75 job directory/prefix differs")
            official._check_path_within(R75_OUTPUT_ROOT, expected_prefix, "R75 job prefix")
            if str(expected_prefix) in seen_prefixes:
                _reject("R75 job prefix is duplicated")
            seen_prefixes.add(str(expected_prefix))
            global_key = (cohort, subgenome, chromosome, cell_index)
            if global_key in seen_jobs:
                _reject("R75 job identity is duplicated")
            seen_jobs.add(global_key)
            expected_paths = {
                "stdout_path": str(expected_prefix) + ".stdout",
                "status_path": str(expected_prefix) + ".status.json",
                "emprob_path": str(expected_prefix) + ".EMprobs.out",
                "chunkcounts_path": str(expected_prefix) + ".chunkcounts.out",
            }
            for field, expected_path in expected_paths.items():
                if job.get(field) != expected_path:
                    _reject(f"R75 job output path differs: {field}")
            status_paths.add(job["status_path"])
            mask = masks_by_window[chromosome]
            expected_phase = Path(mask.directory) / f"{cohort}.phase"
            expected_ids = Path(mask.directory) / f"{cohort}.ids"
            expected_rec = Path(mask.directory) / f"{cohort}.rec"
            if (
                Path(job.get("phase_path", "")) != expected_phase
                or Path(job.get("ids_path", "")) != expected_ids
                or Path(job.get("rec_path", "")) != expected_rec
            ):
                _reject("R75 job input paths differ from the loaded mask")
            for field, path in (
                ("phase_sha256", expected_phase),
                ("ids_sha256", expected_ids),
                ("rec_sha256", expected_rec),
            ):
                if job.get(field) != mask.artifact_sha256.get(str(path)):
                    _reject(f"R75 job input hash differs: {field}")
            if (
                job.get("config_path") != str(config_path)
                or job.get("config_sha256") != config.get("sha256")
            ):
                _reject("R75 job config record differs")
            expected_argv = official._official_argv(
                cp_path=Path(plan["cp_path"]),
                config_path=config_path,
                ne=job["Ne"],
                mu=job["mu"],
                phase_path=expected_phase,
                ids_path=expected_ids,
                rec_path=expected_rec,
                prefix=expected_prefix,
            )
            if job.get("argv") != expected_argv:
                _reject("R75 job argv differs from the frozen command")
            official._validate_argv_contract(job["argv"])
            if job.get("mask_summary_sha256") != group["mask_summary_sha256"].get(chromosome):
                _reject("R75 job mask summary hash differs")
            if job.get("mask_input_sha256") != group["input_sha256"].get(chromosome):
                _reject("R75 job mask input hash differs")
            jobs_out.append(job)
    if len(masks_by_group) != 2:
        _reject("R75 does not have exactly two groups")
    if len(jobs_out) != EXPECTED_STATUS_COUNT or len(status_paths) != EXPECTED_STATUS_COUNT:
        _reject("R75 does not have exactly 250 unique job/status paths")
    if len(seen_prefixes) != EXPECTED_STATUS_COUNT or len(seen_jobs) != EXPECTED_STATUS_COUNT:
        _reject("R75 does not have 250 unique job identities")
    return masks_by_group, jobs_out, status_paths


def _verify_and_load_statuses(
    plan: dict[str, Any],
    jobs: list[dict[str, Any]],
    masks_by_group: dict[str, dict[str, coarse.WindowMask]],
    status_paths: set[str],
) -> list[dict[str, Any]]:
    files = _status_files(R75_OUTPUT_ROOT)
    if len(files) != EXPECTED_STATUS_COUNT:
        _reject(f"R75 status file count is not 250: {len(files)}")
    manifest = _status_manifest(files, R75_OUTPUT_ROOT)
    if manifest != R75_STATUS_MANIFEST_SHA256:
        _reject("R75 250-status manifest SHA-256 differs from the reviewed anchor")
    found_paths = {str(path) for path in files}
    if found_paths != status_paths:
        missing = sorted(status_paths - found_paths)
        extra = sorted(found_paths - status_paths)
        _reject(
            "R75 status set differs from the plan "
            f"(missing={len(missing)}, extra={len(extra)})"
        )
    if len({str(path) for path in files}) != len(files):
        _reject("R75 status paths are duplicated")

    rows: list[dict[str, Any]] = []
    for job in jobs:
        status_path = Path(job["status_path"])
        if _regular_file(status_path, "R75 status") != status_path:
            _reject("R75 status path is invalid")
        try:
            status = json.loads(status_path.read_text())
        except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise Refusal(f"Cannot parse R75 status: {status_path}") from exc
        if not isinstance(status, dict):
            _reject("R75 status is not an object")
        if status.get("job") != job:
            _reject("R75 status job record differs from the plan")
        if status.get("cohort") != job["cohort"] or status.get("subgenome") != job["subgenome"]:
            _reject("R75 status group identity differs")
        if status.get("chromosome") != job["chromosome"] or status.get("cell_index") != job["cell_index"]:
            _reject("R75 status cell identity differs")
        if float(status.get("Ne")) != float(job["Ne"]) or float(status.get("mu")) != float(job["mu"]):
            _reject("R75 status parameters differ")
        if status.get("argv") != job["argv"]:
            _reject("R75 status argv differs")
        if status.get("exit") != 0 or status.get("validated") is not True:
            _reject("R75 status did not complete successfully")
        if (
            status.get("timed_out") is not False
            or status.get("stop_reason") is not None
            or status.get("space_stop") is not None
        ):
            _reject("R75 status has a failed terminal flag")
        if status.get("timeout_seconds") != official.JOB_TIMEOUT_SECONDS:
            _reject("R75 status timeout differs")
        if status.get("child_cwd") != str(RUN):
            _reject("R75 status child cwd differs")
        recipients = official._row_recipients(status)
        if set(recipients) != set(job["recipients"]) or len(recipients) != 11:
            _reject("R75 status nested job recipients differ")
        if "recipients" in status and set(status["recipients"]) != set(recipients):
            _reject("R75 status has conflicting top-level recipients")
        expected_keys = set(recipients)
        for field in ("normalized", "likelihoods", "calls"):
            mapping = status.get(field)
            if not isinstance(mapping, dict) or set(mapping) != expected_keys:
                _reject(f"R75 status {field} does not cover exactly 11 recipients")
        mask = masks_by_group[f"{job['cohort']}/{job['subgenome']}"][job["chromosome"]]
        validated = official._validate_job_outputs(job, mask)
        if validated.get("validated") is not True:
            _reject("R75 raw job files did not validate")
        for key, expected in validated.items():
            if status.get(key) != expected:
                _reject(f"R75 status differs from raw files: {key}")
        if status.get("job") != job:
            _reject("R75 status job changed during validation")
        rows.append(status)
    if len(rows) != EXPECTED_STATUS_COUNT:
        _reject("R75 validated status count is not 250")
    return rows


def _review(summary: dict[str, Any]) -> dict[str, Any]:
    groups = []
    for group in summary["groups"]:
        peak = group["official_peaks"][0]
        selected = peak.get("selected_point_check") or {}
        groups.append(
            {
                "cohort": group["cohort"],
                "subgenome": group["subgenome"],
                "top_two": peak["top_two"],
                "gap": peak["gap"],
                "gap_required": peak["gap_required"],
                "gap_pass": peak["gap_pass"],
                "winner": peak["winner"],
                "accepted": peak["accepted"],
                "reason": peak["reason"],
                "eligible": peak["eligible"],
                "boundary_count": peak["boundary_count"],
                "boundary_cells": peak["boundary_cells"],
                "top_cell_is_edge": peak["top_cell_is_edge"],
                "leave_chromosome_same": peak.get("leave_chromosome_same"),
                "leave_chromosome_required": peak.get(
                    "leave_chromosome_required"
                ),
                "leave_recipient_same": peak.get("leave_recipient_same"),
                "leave_recipient_fraction": peak.get("leave_recipient_fraction"),
                "leave_recipient_required": peak.get("leave_recipient_required"),
                "pooling_crosscheck": peak["pooling_crosscheck"],
                "selected_point_max_abs": selected.get("max_abs_difference"),
                "selected_point_max_per_call": selected.get(
                    "max_per_call_difference"
                ),
                "all_point": {
                    "point_count": group["all_point_check"]["point_count"],
                    "max_abs_difference": group["all_point_check"][
                        "max_abs_difference"
                    ],
                    "max_per_call_difference": group["all_point_check"][
                        "max_per_call_difference"
                    ],
                    "vector_pooled_max_abs_difference": group[
                        "all_point_check"
                    ]["vector_pooled_max_abs_difference"],
                    "passed": group["all_point_check"]["passed"],
                },
            }
        )
    return {
        "stage": summary["stage"],
        "mode": summary["mode"],
        "formal_selection": summary["formal_selection"],
        "job_count": summary["job_count"],
        "completed_job_count": summary["completed_job_count"],
        "all_jobs_validated": summary["all_jobs_validated"],
        "all_crosschecks_passed": summary["all_crosschecks_passed"],
        "verification_point_count": summary["verification_point_count"],
        "max_official_vector_abs": summary["max_official_vector_abs"],
        "max_official_vector_per_call": summary["max_official_vector_per_call"],
        "max_vector_pooled_abs": summary["max_vector_pooled_abs"],
        "max_selected_point_abs": summary["max_selected_point_abs"],
        "max_selected_point_per_call": summary["max_selected_point_per_call"],
        "any_fine_gate_pass": summary["any_fine_gate_pass"],
        "fine_gate_pass_count": summary["fine_gate_pass_count"],
        "scripts": {
            "source_plan_sha256": summary["plan_sha256"],
            "source_production_script_sha256": summary["script_sha256"],
            "recovery_script_sha256": summary["recovery"]["recovery_script_sha256"],
            "production_module_sha256": summary["recovery"][
                "production_module_sha256"
            ],
        },
        "groups": groups,
    }


def _format(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return f"{value:.17g}"
    if isinstance(value, (list, dict)):
        return json.dumps(value, separators=(",", ":"), allow_nan=False)
    return str(value)


def _tsv(header: list[str], rows: list[list[Any]]) -> bytes:
    handle = io.StringIO(newline="")
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    for row in rows:
        writer.writerow([_format(value) for value in row])
    return handle.getvalue().encode()


def _render(summary: dict[str, Any]) -> dict[str, bytes]:
    gate_header = [
        "cohort",
        "subgenome",
        "peak_index",
        "top1_Ne",
        "top1_mu",
        "top1_value",
        "top2_Ne",
        "top2_mu",
        "top2_value",
        "gap",
        "gap_required",
        "gap_pass",
        "winner_cell",
        "winner_value",
        "winner_reason",
        "winner_accepted",
        "boundary_count",
        "top_cell_is_edge",
        "leave_chromosome_same",
        "leave_chromosome_required",
        "leave_recipient_same",
        "leave_recipient_fraction",
        "leave_recipient_required",
        "accepted",
        "reason",
        "eligible",
        "point_count",
        "all_point_max_abs",
        "all_point_max_per_call",
        "vector_pooled_max_abs",
        "selected_point_max_abs",
        "selected_point_max_per_call",
    ]
    gate_rows = []
    surface_header = [
        "cohort",
        "subgenome",
        "peak_index",
        "rank",
        "cell_index",
        "Ne",
        "mu",
        "official_value",
        "is_top1",
        "is_top2",
        "is_boundary",
        "is_winner",
    ]
    surface_rows = []
    point_header = [
        "cohort",
        "subgenome",
        "peak_index",
        "window",
        "cell_index",
        "cell_Ne",
        "cell_mu",
        "recipient",
        "calls",
        "official_log_likelihood",
        "vector_log_likelihood",
        "official_normalized",
        "vector_normalized",
        "absolute_difference",
        "per_call_difference",
    ]
    point_rows = []
    for group in summary["groups"]:
        peak = group["official_peaks"][0]
        top1, top2 = peak["top_two"]
        winner = peak["winner"]
        winner_cell = winner.get("cell")
        boundary = {(cell[0], cell[1]) for cell in peak["boundary_cells"]}
        ranking = {
            (float(item["Ne"]), float(item["mu"])): index + 1
            for index, item in enumerate(peak["ranking"])
        }
        surface = {
            (float(item["Ne"]), float(item["mu"])): float(item["value"])
            for item in peak["surface"]
        }
        winner_value = (
            surface.get((float(winner_cell[0]), float(winner_cell[1])))
            if winner_cell is not None
            else None
        )
        all_point = group["all_point_check"]
        selected = peak.get("selected_point_check") or {}
        gate_rows.append(
            [
                group["cohort"],
                group["subgenome"],
                0,
                top1["Ne"],
                top1["mu"],
                top1["value"],
                top2["Ne"],
                top2["mu"],
                top2["value"],
                peak["gap"],
                peak["gap_required"],
                peak["gap_pass"],
                winner_cell,
                winner_value,
                winner.get("reason"),
                winner.get("accepted"),
                peak["boundary_count"],
                peak["top_cell_is_edge"],
                peak.get("leave_chromosome_same"),
                peak.get("leave_chromosome_required"),
                peak.get("leave_recipient_same"),
                peak.get("leave_recipient_fraction"),
                peak.get("leave_recipient_required"),
                peak["accepted"],
                peak["reason"],
                peak["eligible"],
                all_point["point_count"],
                all_point["max_abs_difference"],
                all_point["max_per_call_difference"],
                all_point["vector_pooled_max_abs_difference"],
                selected.get("max_abs_difference"),
                selected.get("max_per_call_difference"),
            ]
        )
        for cell_index, cell in enumerate(
            (float(item[0]), float(item[1])) for item in group["fine_cells"]
        ):
            surface_rows.append(
                [
                    group["cohort"],
                    group["subgenome"],
                    0,
                    ranking.get(cell),
                    cell_index,
                    cell[0],
                    cell[1],
                    surface.get(cell),
                    cell == (float(top1["Ne"]), float(top1["mu"])),
                    cell == (float(top2["Ne"]), float(top2["mu"])),
                    cell in boundary,
                    winner_cell is not None
                    and cell == (float(winner_cell[0]), float(winner_cell[1])),
                ]
            )
        for check in all_point["checks"]:
            point_rows.append(
                [
                    group["cohort"],
                    group["subgenome"],
                    0,
                    check["window"],
                    check["cell_index"],
                    check["cell"][0],
                    check["cell"][1],
                    check["recipient"],
                    check["calls"],
                    check["official_log_likelihood"],
                    check["vector_log_likelihood"],
                    check["official_normalized"],
                    check["vector_normalized"],
                    check["absolute_difference"],
                    check["per_call_difference"],
                ]
            )
    summary_bytes = (
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    ).encode()
    return {
        "summary.json": summary_bytes,
        "fine_gate.tsv": _tsv(gate_header, gate_rows),
        "fine_surface.tsv": _tsv(surface_header, surface_rows),
        "point_differences.tsv": _tsv(point_header, point_rows),
    }


def _validate_recovery_output(
    output_root: Path,
    *,
    cwd: Path,
    run_root: Path,
    execute: bool,
) -> tuple[Path, Path]:
    run_root = Path(run_root)
    cwd = Path(cwd)
    if (
        not run_root.is_absolute()
        or run_root.is_symlink()
        or not run_root.is_dir()
        or run_root.resolve() != run_root
    ):
        _reject("Recovery requires the absolute non-symlink RUN directory")
    if (
        not cwd.is_absolute()
        or cwd != run_root
        or cwd.is_symlink()
        or not cwd.is_dir()
        or cwd.resolve() != run_root
    ):
        _reject("Recovery requires the absolute frozen RUN cwd")
    base = run_root / "cp"
    if base.is_symlink() or not base.is_dir() or base.resolve() != base:
        _reject("Recovery requires a real RUN/cp directory")
    output_root = Path(output_root)
    if not output_root.is_absolute():
        _reject("Recovery output root must be absolute")
    official._check_path_within(base, output_root, "Recovery output root")
    if execute:
        if run_root == RUN and output_root != RECOVERY_OUTPUT_ROOT:
            _reject(
                "Recovery execute is authorized only for "
                f"{RECOVERY_OUTPUT_ROOT}"
            )
        if output_root.exists() or output_root.is_symlink():
            raise FileExistsError(
                f"Fresh recovery output root required: {output_root}"
            )
    elif output_root.is_symlink():
        _reject("Recovery dry-run output root is a symlink")
    return output_root, cwd


def recover(
    *,
    output_root: Path = RECOVERY_OUTPUT_ROOT,
    cwd: Path = RUN,
    run_root: Path = RUN,
    execute: bool = False,
) -> dict[str, Any]:
    output_root_path, cwd_path = _validate_recovery_output(
        output_root, cwd=cwd, run_root=run_root, execute=execute
    )
    _verify_r75_root()
    plan = json.loads(R75_PLAN_PATH.read_text())
    contract = coarse.load_contract()
    roots = coarse.MaskRoots()
    binding = _verify_plan_binding(plan, R75_PLAN_PATH)
    masks_by_group, jobs, status_paths = _verify_groups(plan, contract, roots)
    rows = _verify_and_load_statuses(plan, jobs, masks_by_group, status_paths)
    summary = official.summarize_official_plan(
        plan,
        rows,
        masks_by_group,
        plan_sha256=R75_PLAN_SHA256,
        script_sha256=R75_PRODUCTION_SCRIPT_SHA256,
        cp_sha256=binding["cp_sha256"],
        output_root=R75_OUTPUT_ROOT,
    )
    summary["status_manifest_sha256"] = R75_STATUS_MANIFEST_SHA256
    summary["recovery"] = {
        "summary_kind": "posthoc_status_reuse",
        "verification_only": True,
        "official_cp_invoked": False,
        "no_subprocess": True,
        "formal_selection": False,
        "source_plan_sha256": R75_PLAN_SHA256,
        "source_status_manifest_sha256": R75_STATUS_MANIFEST_SHA256,
        "source_production_script_sha256": R75_PRODUCTION_SCRIPT_SHA256,
        "source_output_root": str(R75_OUTPUT_ROOT),
        "recovery_script_sha256": sha256(Path(__file__).resolve()),
        "production_module_sha256": binding["current_production_sha256"],
        "recovery_output_root": str(output_root_path),
        "status_file_count": len(rows),
        "all_status_rows_match_raw_files": True,
        "all_task_and_input_hashes_verified": True,
        "duplicate_or_omitted_statuses": False,
        "tamper_detected": False,
    }
    rendered = _render(summary)
    hashes = {name: sha256_bytes(data) for name, data in rendered.items()}
    if execute:
        output_root_path.mkdir(parents=True)
        for name, data in rendered.items():
            with (output_root_path / name).open("xb") as handle:
                handle.write(data)
    review = _review(summary)
    report: dict[str, Any] = {
        "dry_run": not execute,
        "executed": execute,
        "output_written": execute,
        "official_cp_invoked": False,
        "cwd": str(cwd_path),
        "source_output_root": str(R75_OUTPUT_ROOT),
        "recovery_output_root": str(output_root_path),
        "source_plan_sha256": R75_PLAN_SHA256,
        "source_status_manifest_sha256": R75_STATUS_MANIFEST_SHA256,
        "source_production_script_sha256": R75_PRODUCTION_SCRIPT_SHA256,
        "production_module_sha256": binding["current_production_sha256"],
        "recovery_script_sha256": summary["recovery"]["recovery_script_sha256"],
        "status_file_count": len(rows),
        "all_status_rows_match_raw_files": True,
        "all_task_and_input_hashes_verified": True,
        "duplicate_or_omitted_statuses": False,
        "tamper_detected": False,
        "summary_sha256": hashes["summary.json"],
        "output_sha256": hashes,
        "report": review,
    }
    if execute:
        report["summary_path"] = str(output_root_path / "summary.json")
        report["tsv_paths"] = [
            str(output_root_path / name)
            for name in ("fine_gate.tsv", "fine_surface.tsv", "point_differences.tsv")
        ]
    return report


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "The default action is a read-only dry run that recomputes the "
            "complete 250-job summary in memory. --execute writes summary.json "
            "and readable TSVs only to the authorized recovery output root. "
            "No official CP binary or subprocess is invoked."
        ),
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="write new summary/TSV files to the fresh authorized recovery root",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="explicitly request the default read-only in-memory recovery",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=RECOVERY_OUTPUT_ROOT,
        help="fresh authorized recovery output root under RUN/cp",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.execute and args.dry_run:
        print("refused: --execute and --dry-run are mutually exclusive", file=sys.stderr)
        return 2
    try:
        report = recover(
            output_root=args.output_root,
            cwd=Path.cwd(),
            execute=bool(args.execute),
        )
    except (Refusal, FileExistsError, FileNotFoundError, json.JSONDecodeError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
