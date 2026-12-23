#!/usr/bin/env python3
"""Synthetic tests for the official CP fine-grid implementation.

These tests never invoke the official ChromoPainter binary and never read the
real training masks.  They exercise 17g command construction, log/precision
validation, independent pooling, the 2750-point normalized vector verification,
local 5x5 boundary rejection, LOCO 4/5 and leave-recipient 9/11 thresholds,
gate-failure evidence retention, the SHA-bound 12-summary coarse baseline,
dependency/threshold binding and the fresh-output-root guard.
"""

from __future__ import annotations

import copy
import hashlib
import json
import signal
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import predictive_grid_math as grid_math
import predictive_grid_official as official
import predictive_grid_recover as recover
import predictive_grid_refine as refine
import predictive_grid_run as grid
from inventory import sha256


def _official_contract() -> grid.Contract:
    lr24_donors = tuple(f"L{index:02d}" for index in range(24))
    lr23_donors = tuple(f"T{index:02d}" for index in range(23))
    tune = tuple(f"R{index:02d}" for index in range(11))
    manifest = {
        "freeze": "1" * 64,
        "export": "2" * 64,
        "keep": "3" * 64,
        "map_plan": "4" * 64,
        "v4_plan": "5" * 64,
    }
    return grid.Contract(
        cohorts={
            "lr24": grid.CohortSpec("lr24", lr24_donors, tune),
            "lr23_transfer": grid.CohortSpec(
                "lr23_transfer", lr23_donors, tune
            ),
        },
        subgenomes={
            "A": tuple(f"chr{number}A" for number in range(1, 6)),
            "B": tuple(f"chr{number}B" for number in range(1, 6)),
            "D": tuple(f"chr{number}D" for number in range(1, 6)),
        },
        training_ids=frozenset(lr24_donors + lr23_donors + tune),
        manifest_sha256=manifest,
    )


def _fine_cells() -> list[list[float]]:
    return [
        [float(ne), float(mu)]
        for ne, mu in refine.fine_cells_for_peak(official.EXPECTED_PEAK)
    ]


def _write_coarse_results(root: Path) -> Path:
    path = Path(root) / "coarse_results.tsv"
    lines = ["subgenome\tcohort\tsummary_sha256\tsummary_path\n"]
    for (cohort, subgenome), digest in official.EXPECTED_COARSE_SUMMARY_SHA256.items():
        lines.append(
            f"{subgenome}\t{cohort}\t{digest}\t"
            f"/fake/{cohort}/{subgenome}/summary.json\n"
        )
    path.write_text("".join(lines))
    return path


def _coarse_surface() -> list[dict[str, float]]:
    return [
        {
            "Ne": float(ne),
            "mu": float(mu),
            "value": 1.0 if (ne, mu) == official.EXPECTED_PEAK else 0.0,
        }
        for ne, mu in grid_math.CELLS
    ]


def _rejected_plan(
    cohort: str,
    subgenome: str,
    reason: str,
    common: list[str],
) -> dict:
    return {
        "cohort": cohort,
        "subgenome": subgenome,
        "coarse_summary_sha256": official.EXPECTED_COARSE_SUMMARY_SHA256[
            (cohort, subgenome)
        ],
        "status": "rejected",
        "reason": reason,
        "common_recipients": list(common),
        "coarse_gate": {
            "eligible": False,
            "accepted": False,
            "reason": reason,
            "passed": False,
        },
        "fine_grid": None,
        "peaks": [],
        "fine_union_cells": [],
        "formal_selection": False,
        "official_validation_required": True,
        "official_comparison_required": True,
    }


def _planned_plan(
    contract: grid.Contract,
    cohort: str,
    subgenome: str,
    mask_hashes: dict[str, str],
    input_hashes: dict[str, dict[str, str]],
) -> dict:
    cells = _fine_cells()
    gate = {
        "eligible": True,
        "accepted": True,
        "reason": "pass",
        "winner": {
            "accepted": True,
            "reason": "unique_interior",
            "cell": [1000.0, 0.001],
            "gap": 0.002,
        },
        "common_recipient_count": 11,
        "leave_chromosome_same": 5,
        "leave_recipient_same": 11,
        "leave_recipient_fraction": 1.0,
        "leave_chromosome_required": 4,
        "leave_recipient_required": 9,
        "passed": True,
    }
    return {
        "cohort": cohort,
        "subgenome": subgenome,
        "coarse_summary_sha256": official.EXPECTED_COARSE_SUMMARY_SHA256[
            (cohort, subgenome)
        ],
        "status": "planned",
        "windows": list(contract.subgenomes[subgenome]),
        "common_recipients": list(contract.cohorts[cohort].tune),
        "classes": None,
        "manifest_sha256": dict(contract.manifest_sha256),
        "mask_summary_sha256": dict(mask_hashes),
        "input_sha256": {
            chromosome: dict(values)
            for chromosome, values in input_hashes.items()
        },
        "formal_selection": False,
        "official_validation_required": True,
        "official_comparison_required": True,
        "coarse_gate": gate,
        "coarse_surface": _coarse_surface(),
        "fine_grid": {
            "declaration": official.EXPECTED_FINE_GRID,
            "offsets_log10": list(refine.FINE_OFFSETS),
            "step_log10": refine.FINE_STEP_LOG10,
            "half_width_log10": refine.FINE_HALF_WIDTH_LOG10,
            "adaptive_extension": False,
            "cells_per_peak": 25,
            "peak_count": 1,
        },
        "peaks": [
            {
                "coarse_peak": {"Ne": 1000.0, "mu": 0.001, "value": 1.0},
                "is_coarse_winner": True,
                "fine_cells": cells,
            }
        ],
        "fine_union_cells": cells,
    }


def _make_masks(contract: grid.Contract, root: Path) -> dict:
    masks = {}
    for cohort in ("lr24", "lr23_transfer"):
        spec = contract.cohorts[cohort]
        for chromosome in contract.subgenomes["D"]:
            directory = Path(root) / cohort / chromosome
            directory.mkdir(parents=True)
            phase_path = directory / f"{cohort}.phase"
            ids_path = directory / f"{cohort}.ids"
            rec_path = directory / f"{cohort}.rec"
            phase_path.write_text("synthetic phase\n")
            ids_path.write_text("synthetic ids\n")
            rec_path.write_text("synthetic rec\n")
            artifacts = {
                str(path): sha256(path)
                for path in (phase_path, ids_path, rec_path)
            }
            masks[(cohort, chromosome)] = types.SimpleNamespace(
                cohort=cohort,
                chromosome=chromosome,
                directory=directory,
                summary_sha256="a" * 64,
                manifest_sha256=dict(contract.manifest_sha256),
                input_sha256={"/fake/map.json": "4" * 64},
                artifact_sha256=artifacts,
                markers=100,
                donors=tuple(spec.donors),
                recipients=tuple(spec.tune),
                ineligible=(),
                calls=tuple(100 for _ in spec.tune),
                positions=tuple(1000 + index * 10000 for index in range(100)),
                rates=tuple(0.0 for _ in range(100)),
                donor_sequences=tuple("0" * 100 for _ in spec.donors),
                recipient_sequences=tuple("0" * 100 for _ in spec.tune),
            )
    return masks


def _loader(masks: dict):
    def load(cohort, chromosome, contract, roots):
        return masks[(cohort, chromosome)]

    return load


def _all_plans(contract: grid.Contract, masks: dict) -> list[dict]:
    plans = []
    for cohort in grid.COHORTS:
        for subgenome in grid.SUBGENOMES:
            key = (cohort, subgenome)
            if key in official.EXPECTED_PLANNED_GROUPS:
                mask_hashes = {
                    chromosome: masks[(cohort, chromosome)].summary_sha256
                    for chromosome in contract.subgenomes[subgenome]
                }
                input_hashes = {
                    chromosome: dict(
                        masks[(cohort, chromosome)].input_sha256
                    )
                    for chromosome in contract.subgenomes[subgenome]
                }
                plans.append(
                    _planned_plan(
                        contract, cohort, subgenome, mask_hashes, input_hashes
                    )
                )
            else:
                common = (
                    list(contract.cohorts[cohort].tune)
                    if cohort in contract.cohorts
                    else (["C0", "C1"] if cohort == "cl8" else ["J0", "J1", "J2", "J3"])
                )
                plans.append(
                    _rejected_plan(
                        cohort,
                        subgenome,
                        official.EXPECTED_REJECTED_GROUPS[key],
                        common,
                    )
                )
    return plans


def _build_plan(
    contract: grid.Contract,
    masks: dict,
    temp: Path,
    *,
    plans: list[dict] | None = None,
    check_fresh: bool = False,
    output_root: Path | None = None,
) -> dict:
    if output_root is None:
        output_root = temp / "cp" / "official_v1"
    return official.plan_official_all(
        contract=contract,
        roots=grid.MaskRoots(
            frozen=temp / "frozen", extension=temp / "extension"
        ),
        plans=plans if plans is not None else _all_plans(contract, masks),
        output_root=output_root,
        check_fresh=check_fresh,
        cp_path=Path(__file__).resolve(),
        expected_cp_sha256=None,
        mask_loader=_loader(masks),
    )


def _run_plan(
    contract: grid.Contract,
    temp: Path,
    plan: dict,
    *,
    cwd: Path | None = None,
    run_root: Path | None = None,
) -> dict:
    return official.run_plan(
        plan,
        contract=contract,
        roots=grid.MaskRoots(
            frozen=temp / "frozen", extension=temp / "extension"
        ),
        expected_cp_sha256=None,
        cwd=temp if cwd is None else cwd,
        run_root=temp if run_root is None else run_root,
        space_gate=lambda _: None,
        preexec=None,
    )


def _fake_job(temp: Path) -> dict:
    return {
        "job_dir": str(temp / "job"),
        "stdout_path": str(temp / "job.stdout"),
        "status_path": str(temp / "job.status.json"),
        "emprob_path": str(temp / "job.EMprobs.out"),
        "chunkcounts_path": str(temp / "job.chunkcounts.out"),
        "argv": ["fake"],
        "cohort": "lr24",
        "subgenome": "D",
        "chromosome": "chr1",
        "cell_index": 0,
        "Ne": 1000.0,
        "mu": 0.001,
    }


class _FakeProcess:
    def __init__(self, returncode: int | None = None, *, wait_raises: bool = False):
        self.pid = 4321
        self.returncode = returncode
        self.wait_raises = wait_raises
        self.wait_timeouts: list[float | None] = []

    def wait(self, timeout: float | None = None) -> int | None:
        self.wait_timeouts.append(timeout)
        if self.wait_raises:
            raise subprocess.TimeoutExpired("fake", timeout)
        return self.returncode

    def poll(self) -> int | None:
        return self.returncode


def _valid_stdout(
    argv: list[str],
    donor_count: int,
    recipient_count: int,
    ne: float = 1000.0,
    mu: float = 0.001,
) -> str:
    lines = ["Running in cp mode", *argv[1:]]
    lines.extend(
        [
            "Assigning parameters from command line",
            f" num donor pops = {donor_count}",
            f"  Using individuals [1 - {recipient_count}] as recipients",
            "  Number of EM-runs = 0",
            f"  N_e value = {ne:.6f}",
            f"  Global mutation value = {mu:.6f}",
            "ChromoPainter completed successfully.",
            f'Command being timed: "{" ".join(argv)}"',
            "Exit status: 0",
        ]
    )
    return "\n".join(lines) + "\n"


def _valid_emprob(
    recipients: list[str],
    ne: float = 1000.0,
    mu: float = 0.001,
) -> str:
    return "".join(
        f"EMPAR for {iid}\n0 -1.2345678901 {ne:.10f} {mu:.10f}\n"
        for iid in recipients
    )


def _valid_chunkcounts(donors, recipients) -> str:
    lines = ["Recipient " + " ".join(donors)]
    for iid in recipients:
        lines.append(
            iid + " " + " ".join("100.000000" for _ in donors)
        )
    return "\n".join(lines) + "\n"


class OfficialPlanningTest(unittest.TestCase):
    def test_plan_builds_250_explicit_batch_calls_without_writing(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            before = sorted(str(path) for path in temp.rglob("*"))
            plan = _build_plan(contract, masks, temp)
            after = sorted(str(path) for path in temp.rglob("*"))
            self.assertEqual(before, after)
            self.assertEqual(plan["stage"], "official_fine_plan")
            self.assertEqual(plan["primary"], "official_cp")
            self.assertEqual(plan["vector_role"], "comparison_only")
            self.assertFalse(plan["formal_selection"])
            self.assertTrue(plan["official_grid"])
            self.assertTrue(plan["official_validation_required"])
            self.assertTrue(plan["official_comparison_required"])
            self.assertTrue(plan["reserved_validation_required"])
            self.assertEqual(plan["official_i"], 0)
            self.assertEqual(plan["seed"], 20261219)
            self.assertEqual(
                plan["job_timeout_seconds"], official.JOB_TIMEOUT_SECONDS
            )
            self.assertEqual(
                plan["planned_groups"], ["lr24/D", "lr23_transfer/D"]
            )
            self.assertEqual(plan["counts"], {"planned": 2, "rejected": 10})
            self.assertEqual(plan["job_count"], 250)
            self.assertEqual(
                plan["jobs_by_group"], {"lr24/D": 125, "lr23_transfer/D": 125}
            )
            self.assertEqual(plan["task_axes"]["calls"], 250)
            self.assertEqual(plan["task_axes"]["recipient_cell_values"], 2750)
            self.assertEqual(plan["task_axes"]["verification_points"], 2750)
            self.assertEqual(plan["task_axes"]["parameter_format"], "17g roundtrip")
            self.assertTrue(plan["verification"]["official_ranking"])
            self.assertEqual(
                plan["verification"]["vector_role"], "verification_only"
            )
            self.assertFalse(plan["verification"]["vector_ranking"])
            self.assertTrue(
                plan["verification"]["same_value_normalized_forward"]
            )
            self.assertEqual(plan["verification"]["point_count"], 2750)
            self.assertEqual(plan["verification"]["abs_tol"], 1e-6)
            self.assertEqual(plan["verification"]["per_call_tol"], 1e-8)
            self.assertEqual(plan["thresholds"]["vector_pooled_tol"], 1e-8)
            self.assertEqual(
                plan["coarse_baseline"]["combined_sha256"],
                official.EXPECTED_COMBINED_COARSE_SHA256,
            )
            self.assertEqual(
                plan["coarse_baseline"]["summary_sha256"],
                plan["coarse_baseline"]["expected_summary_sha256"],
            )
            self.assertEqual(len(plan["rejected_groups"]), 10)
            self.assertEqual(len(plan["groups"]), 2)
            self.assertFalse(plan["output_root_exists"])
            self.assertFalse(Path(plan["output_root"]).exists())
            self.assertEqual(plan["thresholds"]["margin"], 0.001)
            self.assertEqual(plan["manifest_sha256"], contract.manifest_sha256)
            self.assertEqual(plan["fine_grid"]["cells_per_peak"], 25)
            self.assertFalse(plan["fine_grid"]["adaptive_extension"])

            for group in plan["groups"]:
                self.assertFalse(group["formal_selection"])
                self.assertEqual(group["recipient_count"], 11)
                self.assertEqual(len(group["common_recipients"]), 11)
                self.assertEqual(group["coarse_gate"]["winner"]["cell"], [1000.0, 0.001])
                self.assertEqual(len(group["masks"]), 5)
                self.assertEqual(group["job_count"], 125)
                self.assertEqual(len(group["jobs"]), 125)
                self.assertEqual(
                    group["donor_count"],
                    official.EXPECTED_DONOR_COUNTS[group["cohort"]],
                )
                self.assertFalse(Path(group["config"]["path"]).exists())
                config_lines = group["config"]["text"].splitlines()
                self.assertEqual(
                    len(config_lines), group["donor_count"] + 11
                )
                self.assertEqual(
                    group["config"]["sha256"],
                    hashlib.sha256(group["config"]["text"].encode()).hexdigest(),
                )
                donor_roles = [
                    line.split("\t")[1] for line in config_lines
                ]
                self.assertEqual(
                    donor_roles.count("D"), group["donor_count"]
                )
                self.assertEqual(donor_roles.count("R"), 11)
                for line in config_lines:
                    iid, role = line.split("\t")
                    self.assertIn(
                        (iid, role),
                        [
                            (item, "D") for item in group["masks"][0]["donors"]
                        ]
                        + [
                            (item, "R") for item in group["common_recipients"]
                        ],
                    )
                    self.assertIn(iid, contract.training_ids)
                config_path = group["config"]["path"]
                for job in group["jobs"]:
                    argv = job["argv"]
                    self.assertEqual(argv[0], str(Path(__file__).resolve()))
                    self.assertEqual(argv[1:3], ["cp", "-j"])
                    self.assertEqual(argv[3], "-f")
                    self.assertEqual(argv[4], config_path)
                    self.assertEqual(argv[5:7], ["0", "0"])
                    self.assertEqual(argv[7:9], ["-i", "0"])
                    self.assertEqual(argv[9], "-n")
                    self.assertEqual(argv[10], job["ne_text"])
                    self.assertEqual(
                        job["ne_text"], format(job["Ne"], ".17g")
                    )
                    self.assertEqual(float(job["ne_text"]), job["Ne"])
                    self.assertEqual(argv[11], "-M")
                    self.assertEqual(argv[12], job["mu_text"])
                    self.assertEqual(
                        job["mu_text"], format(job["mu"], ".17g")
                    )
                    self.assertEqual(float(job["mu_text"]), job["mu"])
                    self.assertEqual(argv[13:17], ["-s", "0", "-S", "20261219"])
                    self.assertEqual(argv[17], "-g")
                    self.assertEqual(argv[18], job["phase_path"])
                    self.assertEqual(argv[19], "-t")
                    self.assertEqual(argv[20], job["ids_path"])
                    self.assertEqual(argv[21], "-r")
                    self.assertEqual(argv[22], job["rec_path"])
                    self.assertEqual(argv[23], "-o")
                    self.assertEqual(argv[24], job["prefix"])
                    self.assertTrue(job["batch"])
                    self.assertEqual(job["official_i"], 0)
                    self.assertEqual(job["seed"], 20261219)
                    self.assertEqual(job["recipient_count"], 11)
                    self.assertEqual(len(job["recipients"]), 11)
                    self.assertEqual(len(set(job["recipients"])), 11)
                    self.assertNotIn("-a", argv)
                    self.assertNotIn("-in", argv)
                    self.assertNotIn("-iM", argv)
                    self.assertNotIn("-e", argv)
                self.assertEqual(group["jobs"][0]["cell_index"], 0)
                self.assertAlmostEqual(
                    group["jobs"][0]["Ne"],
                    316.22776601683796,
                    places=12,
                )
                self.assertAlmostEqual(
                    group["jobs"][0]["mu"],
                    0.00031622776601683794,
                    places=18,
                )
                center = group["jobs"][12]
                self.assertEqual(center["Ne"], 1000.0)
                self.assertEqual(center["mu"], 0.001)
                self.assertEqual(center["cell_index"], 12)
                self.assertAlmostEqual(
                    group["jobs"][-1]["Ne"],
                    3162.2776601683795,
                    places=9,
                )
                self.assertAlmostEqual(
                    group["jobs"][-1]["mu"],
                    0.0031622776601683794,
                    places=15,
                )
            self.assertEqual(
                plan["groups"][0]["config"]["donor_count"], 24
            )
            self.assertEqual(
                plan["groups"][1]["config"]["donor_count"], 23
            )

    def test_compact_plan_exposes_center_command(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plan = _build_plan(contract, masks, temp)
            compact = official._compact_plan(plan)
            self.assertEqual(compact["job_count"], 250)
            self.assertEqual(compact["official_i"], 0)
            self.assertEqual(compact["seed"], 20261219)
            self.assertEqual(
                compact["job_timeout_seconds"],
                official.JOB_TIMEOUT_SECONDS,
            )
            self.assertEqual(compact["time_bin"], "/usr/bin/time")
            self.assertFalse(compact["formal_selection"])
            self.assertFalse(compact["output_root_exists"])
            for group in compact["groups"]:
                center = group["center_job"]
                self.assertEqual(center["Ne"], 1000.0)
                self.assertEqual(center["mu"], 0.001)
                self.assertEqual(len(center["recipients"]), 11)
                self.assertEqual(center["argv"][3], "-f")
                self.assertEqual(center["argv"][4], group["config"]["path"])
                self.assertEqual(center["argv"][5:7], ["0", "0"])
                self.assertEqual(center["argv"][7:9], ["-i", "0"])
                self.assertEqual(
                    group["common_recipient_count"], 11
                )
                self.assertEqual(len(group["fine_cells"]), 25)

    def test_plan_command_contract_rejects_tampering(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plan = _build_plan(contract, masks, temp)
            argv = plan["groups"][0]["jobs"][0]["argv"]
            official._validate_argv_contract(argv)
            bad = list(argv)
            bad[5] = "1"
            with self.assertRaises(official.Refusal):
                official._validate_argv_contract(bad)
            bad = list(argv)
            bad[8] = "1"
            with self.assertRaises(official.Refusal):
                official._validate_argv_contract(bad)
            bad = list(argv)
            bad[10] = "1000.00"
            with self.assertRaises(official.Refusal):
                official._validate_argv_contract(bad)
            bad = list(argv)
            bad.append("-a")
            with self.assertRaises(official.Refusal):
                official._validate_argv_contract(bad)
            bad = list(argv)
            bad[23] = "-e"
            with self.assertRaises(official.Refusal):
                official._validate_argv_contract(bad)

    def test_plan_rejects_scope_hash_peak_and_recipient_changes(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            base = _all_plans(contract, masks)
            cases = []

            scope = copy.deepcopy(base)
            for plan in scope:
                if (plan["cohort"], plan["subgenome"]) == ("lr24", "A"):
                    plan["status"] = "planned"
            cases.append(scope)

            summary = copy.deepcopy(base)
            for plan in summary:
                if (plan["cohort"], plan["subgenome"]) == ("lr24", "D"):
                    plan["coarse_summary_sha256"] = "0" * 64
            cases.append(summary)

            peak = copy.deepcopy(base)
            for plan in peak:
                if (plan["cohort"], plan["subgenome"]) == ("lr24", "D"):
                    plan["peaks"][0]["coarse_peak"]["Ne"] = 100.0
            cases.append(peak)

            common = copy.deepcopy(base)
            for plan in common:
                if (plan["cohort"], plan["subgenome"]) == ("lr24", "D"):
                    plan["common_recipients"] = plan["common_recipients"][:10]
            cases.append(common)

            cells = copy.deepcopy(base)
            for plan in cells:
                if (plan["cohort"], plan["subgenome"]) == ("lr24", "D"):
                    plan["peaks"][0]["fine_cells"][0] = [1.0, 1.0]
            cases.append(cells)

            for plans in cases:
                with self.subTest(plans=plans[0].get("status")):
                    with self.assertRaises(official.Refusal):
                        _build_plan(contract, masks, temp, plans=plans)
                    self.assertFalse((temp / "cp" / "official_v1").exists())

    def test_plan_requires_fresh_root_when_requested(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            output = temp / "cp" / "official_v1"
            output.mkdir(parents=True)
            with self.assertRaises(FileExistsError):
                _build_plan(contract, masks, temp, check_fresh=True)

    def test_plan_records_dependency_hashes_and_frozen_binding(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plan = _build_plan(contract, masks, temp)
            binding = plan["binding"]
            self.assertEqual(
                binding["planner"]["sha256"],
                official.EXPECTED_DEPENDENCY_SHA256["predictive_grid_refine.py"],
            )
            self.assertEqual(
                binding["math"]["sha256"],
                official.EXPECTED_DEPENDENCY_SHA256["predictive_grid_math.py"],
            )
            self.assertEqual(
                binding["planner"],
                binding["dependencies"]["predictive_grid_refine.py"],
            )
            self.assertEqual(
                binding["math"],
                binding["dependencies"]["predictive_grid_math.py"],
            )
            self.assertEqual(binding["dependencies"], plan["dependencies"])
            self.assertEqual(
                len(binding["dependencies"]),
                len(official.EXPECTED_DEPENDENCY_SHA256) + 1,
            )
            for record in binding["dependencies"].values():
                self.assertRegex(record["sha256"], r"^[0-9a-f]{64}$")
                self.assertTrue(record["path"].endswith(".py"))
            self.assertEqual(binding["frozen"], official._frozen_binding())
            self.assertEqual(binding["frozen"]["fine_offsets_log10"], [-0.5, -0.25, 0.0, 0.25, 0.5])
            self.assertEqual(binding["frozen"]["margin"], 0.001)
            self.assertEqual(binding["frozen"]["min_common_recipients"], 5)
            self.assertEqual(binding["frozen"]["leave_chromosome_required"], 4)
            self.assertEqual(binding["frozen"]["leave_recipient_fraction"], 0.8)
            self.assertEqual(binding["frozen"]["leave_recipient_required_for_11"], 9)
            self.assertEqual(
                binding["coarse_results"]["sha256"],
                official.EXPECTED_COARSE_RESULTS_SHA256,
            )
            self.assertEqual(
                binding["coarse_results"]["summary_sha256"],
                plan["coarse_baseline"]["expected_summary_sha256"],
            )
            self.assertEqual(
                binding["script"]["sha256"],
                official._dependency_hashes()["predictive_grid_official.py"]["sha256"],
            )

    def test_coarse_results_file_locks_all_12_summary_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            results = _write_coarse_results(temp)
            file_sha = sha256(results)
            found = official._verify_coarse_results(
                temp, expected_results_sha256=file_sha
            )
            self.assertEqual(found, official.EXPECTED_COARSE_SUMMARY_SHA256)
            with self.assertRaises(official.Refusal):
                official._verify_coarse_results(
                    temp, expected_results_sha256="0" * 64
                )
            first_digest = next(iter(official.EXPECTED_COARSE_SUMMARY_SHA256.values()))
            results.write_text(
                results.read_text().replace(first_digest, "0" * 64, 1)
            )
            with self.assertRaises(official.Refusal):
                official._verify_coarse_results(
                    temp, expected_results_sha256=sha256(results)
                )
            lines = results.read_text().splitlines(keepends=True)
            results.write_text("".join(lines[:-1]))
            with self.assertRaises(official.Refusal):
                official._verify_coarse_results(
                    temp, expected_results_sha256=sha256(results)
                )

    def test_load_frozen_vector_plans_passes_all_12_expected_hashes(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plans = _all_plans(contract, masks)
            by_key = {
                (plan["cohort"], plan["subgenome"]): plan for plan in plans
            }
            results = _write_coarse_results(temp)
            file_sha = sha256(results)
            calls = []

            def fake_plan_refinement(
                cohort,
                subgenome,
                *,
                contract,
                roots,
                coarse_root,
                expected_coarse_summary_sha256,
            ):
                calls.append(
                    (cohort, subgenome, expected_coarse_summary_sha256)
                )
                return by_key[(cohort, subgenome)]

            with mock.patch.object(
                refine, "plan_refinement", side_effect=fake_plan_refinement
            ):
                loaded_contract, loaded_roots, loaded_plans = (
                    official.load_frozen_vector_plans(
                        contract=contract,
                        roots=grid.MaskRoots(
                            frozen=temp / "frozen",
                            extension=temp / "extension",
                        ),
                        coarse_root=temp,
                        expected_results_sha256=file_sha,
                    )
                )
            self.assertEqual(len(calls), 12)
            for cohort, subgenome, expected in calls:
                self.assertEqual(
                    expected,
                    official.EXPECTED_COARSE_SUMMARY_SHA256[
                        (cohort, subgenome)
                    ],
                )
            self.assertEqual(len(loaded_plans), 12)
            self.assertIs(loaded_contract, contract)
            self.assertEqual(
                loaded_roots.frozen,
                temp / "frozen",
            )

            bad_plan = copy.deepcopy(by_key[("lr24", "D")])
            bad_plan["coarse_summary_sha256"] = "0" * 64

            def fake_bad_plan_refinement(
                cohort,
                subgenome,
                *,
                contract,
                roots,
                coarse_root,
                expected_coarse_summary_sha256,
            ):
                if (cohort, subgenome) == ("lr24", "D"):
                    return bad_plan
                return by_key[(cohort, subgenome)]

            with mock.patch.object(
                refine, "plan_refinement", side_effect=fake_bad_plan_refinement
            ):
                with self.assertRaises(official.Refusal):
                    official.load_frozen_vector_plans(
                        contract=contract,
                        roots=grid.MaskRoots(
                            frozen=temp / "frozen",
                            extension=temp / "extension",
                        ),
                        coarse_root=temp,
                        expected_results_sha256=file_sha,
                    )


class OfficialLogPrecisionTest(unittest.TestCase):
    def test_valid_job_outputs_are_strictly_parsed(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plan = _build_plan(contract, masks, temp)
            job = plan["groups"][0]["jobs"][12]
            mask = masks[("lr24", "chr1D")]
            job_dir = Path(job["job_dir"])
            job_dir.mkdir(parents=True)
            Path(job["stdout_path"]).write_text(
                _valid_stdout(
                    job["argv"],
                    job["donor_count"],
                    job["recipient_count"],
                    job["Ne"],
                    job["mu"],
                )
            )
            Path(job["emprob_path"]).write_text(
                _valid_emprob(job["recipients"], job["Ne"], job["mu"])
            )
            Path(job["chunkcounts_path"]).write_text(
                _valid_chunkcounts(mask.donors, job["recipients"])
            )
            validated = official._validate_job_outputs(job, mask)
            self.assertTrue(validated["validated"])
            self.assertEqual(validated["likelihoods"]["R00"], -1.2345678901)
            self.assertAlmostEqual(
                validated["normalized"]["R00"], -0.012345678901
            )
            self.assertEqual(validated["calls"]["R00"], 100)
            self.assertEqual(validated["log"]["donor_count"], 24)
            self.assertEqual(validated["log"]["recipient_count"], 11)
            self.assertEqual(validated["log"]["exit_status"], 0)
            self.assertEqual(validated["log"]["log_ne_text"], "1000.000000")
            self.assertEqual(validated["log"]["log_mu_text"], "0.001000")
            self.assertEqual(
                validated["parameter_tokens"]["Ne"], "1000.0000000000"
            )
            self.assertEqual(
                validated["parameter_tokens"]["mu"], "0.0010000000"
            )
            self.assertEqual(
                validated["parameter_tokens"]["decimal_places"], 10
            )
            self.assertTrue(
                validated["parameter_tokens"]["all_rows_same_parameter"]
            )
            self.assertEqual(validated["chunkcounts_header"][0], "Recipient")
            self.assertEqual(
                validated["stdout_sha256"], sha256(Path(job["stdout_path"]))
            )

    def test_production_summary_reads_real_status_nested_job_recipients(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plan = _build_plan(contract, masks, temp)
            rows = []
            for group in plan["groups"]:
                for job in group["jobs"]:
                    mask = masks[(job["cohort"], job["chromosome"])]
                    Path(job["job_dir"]).mkdir(parents=True, exist_ok=True)
                    Path(job["stdout_path"]).write_text(
                        _valid_stdout(
                            job["argv"],
                            job["donor_count"],
                            job["recipient_count"],
                            job["Ne"],
                            job["mu"],
                        )
                    )
                    Path(job["emprob_path"]).write_text(
                        _valid_emprob(job["recipients"], job["Ne"], job["mu"])
                    )
                    Path(job["chunkcounts_path"]).write_text(
                        _valid_chunkcounts(mask.donors, job["recipients"])
                    )
                    validated = official._validate_job_outputs(job, mask)
                    row = {
                        "job": job,
                        "cohort": job["cohort"],
                        "subgenome": job["subgenome"],
                        "chromosome": job["chromosome"],
                        "cell_index": job["cell_index"],
                        "Ne": job["Ne"],
                        "mu": job["mu"],
                        "argv": job["argv"],
                        "exit": 0,
                        "timed_out": False,
                        "stop_reason": None,
                        "space_stop": None,
                        "timeout_seconds": plan["job_timeout_seconds"],
                        "child_cwd": str(temp),
                    }
                    row.update(validated)
                    self.assertNotIn("recipients", row)
                    self.assertEqual(
                        official._row_recipients(row), job["recipients"]
                    )
                    rows.append(row)

            def score_arrays(donors, recipients, positions, rates, cells=()):
                return (
                    np.full(
                        (len(recipients), len(cells)),
                        -1.2345678901,
                        dtype=float,
                    ),
                    np.full(
                        (len(recipients), len(cells)),
                        -0.012345678901,
                        dtype=float,
                    ),
                    np.array([100] * len(recipients), dtype=int),
                )

            masks_by_group = {
                f"{group['cohort']}/{group['subgenome']}": {
                    window: masks[(group["cohort"], window)]
                    for window in group["windows"]
                }
                for group in plan["groups"]
            }
            summary = official.summarize_official_plan(
                plan,
                rows,
                masks_by_group,
                plan_sha256="a" * 64,
                script_sha256="b" * 64,
                cp_sha256="c" * 64,
                output_root=Path(plan["output_root"]),
                score_arrays=score_arrays,
            )
            self.assertEqual(summary["job_count"], 250)
            self.assertEqual(summary["completed_job_count"], 250)
            self.assertTrue(summary["all_jobs_validated"])
            self.assertFalse(summary["formal_selection"])
            self.assertEqual(summary["verification_point_count"], 2750)
            self.assertEqual(summary["max_official_vector_abs"], 0.0)
            self.assertEqual(
                summary["groups"][0]["all_point_check"]["point_count"], 1375
            )
            self.assertEqual(
                summary["groups"][0]["official_peaks"][0]["winner"]["reason"],
                "edge",
            )
            self.assertFalse(summary["any_fine_gate_pass"])

    def test_stdout_rejects_command_and_log_mismatches(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            plan = _build_plan(contract, masks, temp)
            job = plan["groups"][0]["jobs"][12]
            text = _valid_stdout(
                job["argv"],
                job["donor_count"],
                job["recipient_count"],
                job["Ne"],
                job["mu"],
            )
            bad_cases = [
                text.replace("Running in cp mode", "Running in other mode", 1),
                text.replace("num donor pops = 24", "num donor pops = 23", 1),
                text.replace(
                    "Using individuals [1 - 11]", "Using individuals [1 - 10]", 1
                ),
                text.replace("Number of EM-runs = 0", "Number of EM-runs = 1", 1),
                text.replace("Exit status: 0", "Exit status: 1", 1),
                "\n".join(
                    line
                    for line in text.splitlines()
                    if "Command being timed" not in line
                ),
                text.replace(job["argv"][4], "/tmp/other.config", 1),
            ]
            for bad in bad_cases:
                with self.assertRaises(official.Refusal):
                    official._parse_stdout(
                        bad,
                        job["argv"],
                        job["donor_count"],
                        job["recipient_count"],
                        job["Ne"],
                        job["mu"],
                    )

    def test_emprob_requires_ten_decimals_and_exact_parameters(self):
        recipients = [f"R{index:02d}" for index in range(11)]
        text = _valid_emprob(recipients)
        official._parse_emprob(text, recipients, 1000.0, 0.001)
        bad_cases = [
            text.replace("-1.2345678901", "-1.234567890", 1),
            text.replace("1000.0000000000", "1000.0000001", 1),
            text.replace("0.0010000000", "0.0010001000", 1),
            text.replace("0 -1.2345678901", "0 -1.2345678901 extra", 1),
            text.replace("EMPAR for R00", "EMPAR for X00", 1),
            text.replace("-1.2345678901", "nan", 1),
        ]
        for bad in bad_cases:
            with self.assertRaises(official.Refusal):
                official._parse_emprob(bad, recipients, 1000.0, 0.001)

    def test_chunkcounts_requires_exact_donor_and_recipient_sets(self):
        donors = [f"L{index:02d}" for index in range(24)]
        recipients = [f"R{index:02d}" for index in range(11)]
        text = _valid_chunkcounts(donors, recipients)
        official._parse_chunkcounts(text, donors, recipients)
        bad_cases = [
            text.replace(donors[0], "X00", 1),
            text.replace(recipients[0], "X00", 1),
            text + "extra\n",
        ]
        for bad in bad_cases:
            with self.assertRaises(official.Refusal):
                official._parse_chunkcounts(bad, donors, recipients)


    def test_likelihood_thresholds_are_absolute_and_per_call(self):
        official._compare_likelihood(0.0, 5e-7, 50, "boundary_ok")
        with self.assertRaises(official.Refusal):
            official._compare_likelihood(0.0, 7e-7, 50, "per_call_exceeded")
        with self.assertRaises(official.Refusal):
            official._compare_likelihood(0.0, 1.1e-6, 100, "absolute_exceeded")


class OfficialPoolingTest(unittest.TestCase):
    def setUp(self):
        self.cells = tuple(
            (float(ne), float(mu))
            for ne, mu in refine.fine_cells_for_peak(
                official.EXPECTED_PEAK
            )
        )
        self.windows = tuple(f"chr{number}D" for number in range(1, 6))
        self.recipients = tuple(f"R{index:02d}" for index in range(11))
        self.center = self.cells[12]
        self.neighbor = self.cells[13]

    def _scores(self, target_map, recipients=None):
        recipients = self.recipients if recipients is None else recipients
        scores = {}
        for window in self.windows:
            for recipient in recipients:
                for cell in self.cells:
                    scores[(window, recipient, cell)] = float(
                        target_map.get(cell, 0.0)
                    )
        return scores

    def _check(self, scores, recipients=None, classes=None):
        recipients = self.recipients if recipients is None else recipients
        official_result = official._pool_official(
            scores,
            self.windows,
            recipients,
            self.cells,
            classes=classes,
        )
        cross = official._crosscheck_pooling(
            official_result,
            scores,
            self.windows,
            recipients,
            self.cells,
            classes,
        )
        self.assertTrue(cross["winner_match"])
        self.assertTrue(cross["leaveout_match"])
        self.assertEqual(cross["surface_cells"], 25)
        self.assertEqual(len(official_result["surface"]), 25)
        return official_result

    def test_pooling_matches_refine_for_interior_pass(self):
        result = self._check(self._scores({self.center: 1.0}))
        self.assertTrue(result["eligible"])
        self.assertTrue(result["accepted"])
        self.assertEqual(result["reason"], "pass")
        self.assertEqual(result["winner"]["cell"], self.center)
        self.assertEqual(result["leave_chromosome_same"], 5)
        self.assertEqual(result["leave_recipient_same"], 11)
        self.assertEqual(result["leave_recipient_required"], 9)
        self.assertAlmostEqual(result["winner"]["gap"], 1.0)

    def test_pooling_retains_edge_evidence(self):
        result = self._check(self._scores({self.cells[0]: 1.0}))
        self.assertFalse(result["accepted"])
        self.assertEqual(result["reason"], "fine_not_identifiable")
        self.assertEqual(result["winner"]["reason"], "edge")
        self.assertEqual(result["winner"]["cell"], self.cells[0])
        self.assertEqual(len(result["surface"]), 25)

    def test_pooling_retains_near_tie_evidence(self):
        result = self._check(
            self._scores({self.center: 1.0, self.neighbor: 0.9995})
        )
        self.assertFalse(result["accepted"])
        self.assertEqual(result["winner"]["reason"], "near_tie")
        self.assertLess(result["winner"]["gap"], 0.001)

    def test_pooling_detects_leave_one_chromosome_instability(self):
        recipients = self.recipients
        scores = {}
        for index, window in enumerate(self.windows):
            for recipient in recipients:
                for cell in self.cells:
                    if index < 3:
                        value = 1.0 if cell == self.center else 0.0
                    else:
                        value = 1.2 if cell == self.neighbor else 0.0
                    scores[(window, recipient, cell)] = value
        result = self._check(scores)
        self.assertFalse(result["accepted"])
        self.assertEqual(result["reason"], "leaveout_instability")
        self.assertEqual(result["leave_chromosome_same"], 2)
        self.assertEqual(result["winner"]["cell"], self.center)
        self.assertEqual(result["leave_recipient_same"], 11)

    def test_pooling_handles_fewer_than_five_recipients(self):
        recipients = self.recipients[:4]
        scores = self._scores({self.center: 1.0}, recipients=recipients)
        result = self._check(scores, recipients=recipients)
        self.assertFalse(result["eligible"])
        self.assertFalse(result["accepted"])
        self.assertEqual(result["reason"], "fewer_than_five_recipients")

    def test_pooling_handles_joint_class_balancing(self):
        recipients = self.recipients[:6]
        classes = {
            recipients[0]: "CL",
            recipients[1]: "CL",
            recipients[2]: "CL",
            recipients[3]: "LR",
            recipients[4]: "LR",
            recipients[5]: "LR",
        }
        result = self._check(
            self._scores({self.center: 1.0}, recipients=recipients),
            recipients=recipients,
            classes=classes,
        )
        self.assertTrue(result["accepted"])
        self.assertEqual(result["winner"]["cell"], self.center)

    def test_local_ranking_rejects_boundary_but_accepts_noncenter_interior(self):
        interior = self.cells[7]
        self.assertNotEqual(interior, self.center)
        edge = self.cells[0]
        result = self._check(self._scores({interior: 1.0}))
        self.assertTrue(result["accepted"])
        self.assertEqual(result["winner"]["cell"], interior)
        self.assertEqual(result["winner"]["reason"], "unique_interior")
        edge_result = self._check(self._scores({edge: 1.0}))
        self.assertFalse(edge_result["accepted"])
        self.assertEqual(edge_result["winner"]["reason"], "edge")
        self.assertEqual(edge_result["winner"]["cell"], edge)

    def test_loco_threshold_four_of_five_passes(self):
        scores = {}
        for index, window in enumerate(self.windows):
            for recipient in self.recipients:
                for cell in self.cells:
                    if cell == self.center:
                        value = 1.0 if index == 0 else 0.0
                    elif cell == self.neighbor:
                        value = 0.2 if index != 0 else 0.0
                    else:
                        value = 0.0
                    scores[(window, recipient, cell)] = value
        result = self._check(scores)
        self.assertTrue(result["accepted"])
        self.assertEqual(result["winner"]["cell"], self.center)
        self.assertEqual(result["leave_chromosome_same"], 4)
        self.assertEqual(result["leave_recipient_same"], 11)

    def test_loco_threshold_three_of_five_rejects(self):
        scores = {}
        for index, window in enumerate(self.windows):
            for recipient in self.recipients:
                for cell in self.cells:
                    if cell == self.center:
                        value = 1.0 if index < 2 else 0.0
                    elif cell == self.neighbor:
                        value = 0.5 if index >= 2 else 0.0
                    else:
                        value = 0.0
                    scores[(window, recipient, cell)] = value
        result = self._check(scores)
        self.assertFalse(result["accepted"])
        self.assertEqual(result["reason"], "leaveout_instability")
        self.assertEqual(result["winner"]["cell"], self.center)
        self.assertEqual(result["leave_chromosome_same"], 3)

    def test_leave_recipient_threshold_nine_of_eleven_passes(self):
        strong = set(self.recipients[:2])
        scores = {}
        for window in self.windows:
            for recipient in self.recipients:
                for cell in self.cells:
                    if recipient in strong:
                        value = 5.0 if cell == self.center else 0.0
                    else:
                        value = 0.6 if cell == self.neighbor else 0.0
                    scores[(window, recipient, cell)] = value
        result = self._check(scores)
        self.assertTrue(result["accepted"])
        self.assertEqual(result["winner"]["cell"], self.center)
        self.assertEqual(result["leave_recipient_same"], 9)
        self.assertEqual(result["leave_recipient_required"], 9)

    def test_leave_recipient_threshold_eight_of_eleven_rejects(self):
        strong = set(self.recipients[:3])
        scores = {}
        for window in self.windows:
            for recipient in self.recipients:
                for cell in self.cells:
                    if recipient in strong:
                        value = 2.0 if cell == self.center else 0.0
                    else:
                        value = 0.6 if cell == self.neighbor else 0.0
                    scores[(window, recipient, cell)] = value
        result = self._check(scores)
        self.assertFalse(result["accepted"])
        self.assertEqual(result["reason"], "leaveout_instability")
        self.assertEqual(result["winner"]["cell"], self.center)
        self.assertEqual(result["leave_recipient_same"], 8)

    def test_peak_result_keeps_surface_boundary_and_gap_on_failure(self):
        scores = self._scores({self.cells[0]: 1.0})
        official_result = official._pool_official(
            scores, self.windows, self.recipients, self.cells
        )
        cross = official._crosscheck_pooling(
            official_result,
            scores,
            self.windows,
            self.recipients,
            self.cells,
            None,
        )
        group = {
            "windows": list(self.windows),
            "common_recipients": list(self.recipients),
        }
        peak = {
            "coarse_peak": {"Ne": 1000.0, "mu": 0.001, "value": 1.0},
            "is_coarse_winner": True,
            "fine_cells": [
                [float(ne), float(mu)] for ne, mu in self.cells
            ],
        }
        result = official._build_peak_result(
            group=group,
            peak=peak,
            official=official_result,
            pooling_crosscheck=cross,
            selected_point=None,
        )
        self.assertFalse(result["accepted"])
        self.assertEqual(result["winner"]["reason"], "edge")
        self.assertEqual(len(result["surface"]), 25)
        self.assertEqual(len(result["top_two"]), 2)
        self.assertEqual(result["boundary_count"], 16)
        self.assertTrue(result["top_cell_is_edge"])
        self.assertGreater(result["gap"], 0.0)
        self.assertTrue(result["gap_pass"])
        self.assertEqual(result["gap_required"], 0.001)
        self.assertEqual(len(result["ranking"]), 25)

    def test_selected_point_crosscheck_matches_and_rejects(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            masks = _make_masks(contract, Path(tmp))
            group = {
                "windows": list(self.windows),
                "common_recipients": list(self.recipients),
                "classes": None,
            }
            fake_calls = np.array([100] * len(self.recipients), dtype=int)
            fake_log = np.array(
                [[-100.0 - index] for index in range(len(self.recipients))],
                dtype=float,
            )
            fake_normalized = fake_log / 100.0

            def score_arrays(donors, recipients, positions, rates, cells=()):
                return fake_log.copy(), fake_normalized.copy(), fake_calls.copy()

            official_selected = {
                (window, recipient): {
                    "log_likelihood": -100.0 - index,
                    "calls": 100,
                }
                for window in self.windows
                for index, recipient in enumerate(self.recipients)
            }
            pooled = float(np.mean(fake_normalized[:, 0]))
            official_surface = {self.center: pooled}
            result = official._selected_point_check(
                group=group,
                cell=self.center,
                masks={window: masks[("lr24", window)] for window in self.windows},
                official_selected=official_selected,
                official_surface=official_surface,
                score_arrays=score_arrays,
            )
            self.assertTrue(result["passed"])
            self.assertEqual(result["recipient_checks"], 55)
            self.assertEqual(result["max_abs_difference"], 0.0)
            self.assertAlmostEqual(result["pooled_difference"], 0.0)

            changed = copy.deepcopy(official_selected)
            key = (self.windows[0], self.recipients[0])
            changed[key]["log_likelihood"] += 1e-3
            with self.assertRaises(official.Refusal):
                official._selected_point_check(
                    group=group,
                    cell=self.center,
                    masks={
                        window: masks[("lr24", window)]
                        for window in self.windows
                    },
                    official_selected=changed,
                    official_surface=official_surface,
                    score_arrays=score_arrays,
                )

            with self.assertRaises(official.Refusal):
                official._selected_point_check(
                    group=group,
                    cell=self.center,
                    masks={
                        window: masks[("lr24", window)]
                        for window in self.windows
                    },
                    official_selected=official_selected,
                    official_surface={self.center: pooled + 1e-6},
                    score_arrays=score_arrays,
                )


    def test_all_point_verification_covers_2750_points_and_rejects_mismatch(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            masks = _make_masks(contract, Path(tmp))
            group = {
                "windows": list(self.windows),
                "common_recipients": list(self.recipients),
                "classes": None,
            }
            cells = self.cells

            def value(window_index, recipient_index, cell_index):
                return (
                    -100.0
                    - 10.0 * window_index
                    - recipient_index
                    - 0.001 * cell_index
                )

            official_rows = {}
            for window_index, window in enumerate(self.windows):
                for cell_index, cell in enumerate(cells):
                    likelihoods = {
                        recipient: value(window_index, recipient_index, cell_index)
                        for recipient_index, recipient in enumerate(
                            self.recipients
                        )
                    }
                    official_rows[(window, cell_index)] = {
                        "chromosome": window,
                        "cell_index": cell_index,
                        "Ne": cell[0],
                        "mu": cell[1],
                        "recipients": list(self.recipients),
                        "likelihoods": likelihoods,
                        "calls": {
                            recipient: 100 for recipient in self.recipients
                        },
                        "normalized": {
                            recipient: likelihoods[recipient] / 100.0
                            for recipient in self.recipients
                        },
                    }
            official_scores = {
                (window, recipient, cells[cell_index]): official_rows[
                    (window, cell_index)
                ]["normalized"][recipient]
                for window in self.windows
                for cell_index in range(len(cells))
                for recipient in self.recipients
            }
            official_surface = official._aggregate_official(
                official_scores,
                self.windows,
                self.recipients,
                cells,
                None,
            )

            def make_score_arrays():
                state = {"window": 0}

                def score_arrays(donors, recipients, positions, rates, cells=()):
                    window_index = state["window"]
                    state["window"] += 1
                    log = np.array(
                        [
                            [
                                value(
                                    window_index,
                                    recipient_index,
                                    cell_index,
                                )
                                for cell_index in range(len(cells))
                            ]
                            for recipient_index in range(
                                len(self.recipients)
                            )
                        ],
                        dtype=float,
                    )
                    return (
                        log,
                        log / 100.0,
                        np.array([100] * len(self.recipients), dtype=int),
                    )

                return score_arrays

            window_masks = {
                window: masks[("lr24", window)] for window in self.windows
            }
            result = official._all_point_check(
                group=group,
                masks=window_masks,
                official_rows=official_rows,
                cells=cells,
                official_surface=official_surface,
                score_arrays=make_score_arrays(),
            )
            self.assertTrue(result["passed"])
            self.assertTrue(result["verification_only"])
            self.assertTrue(result["same_value_normalized_forward"])
            self.assertEqual(result["window_count"], 5)
            self.assertEqual(result["recipient_count"], 11)
            self.assertEqual(result["cell_count"], 25)
            self.assertEqual(result["point_count"], 1375)
            self.assertEqual(2 * result["point_count"], 2750)
            self.assertEqual(len(result["checks"]), 1375)
            self.assertEqual(result["max_abs_difference"], 0.0)
            self.assertEqual(result["max_per_call_difference"], 0.0)
            self.assertEqual(result["vector_pooled_max_abs_difference"], 0.0)
            self.assertEqual(
                result["checks"][0]["official_normalized"],
                result["checks"][0]["vector_normalized"],
            )

            bad_rows = copy.deepcopy(official_rows)
            bad_rows[(self.windows[0], 0)]["likelihoods"][
                self.recipients[0]
            ] += 2e-6
            with self.assertRaises(official.Refusal):
                official._all_point_check(
                    group=group,
                    masks=window_masks,
                    official_rows=bad_rows,
                    cells=cells,
                    official_surface=official_surface,
                    score_arrays=make_score_arrays(),
                )


class OfficialExecutionGuardTest(unittest.TestCase):
    def test_run_plan_refuses_existing_output_root_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            output = Path(plan["output_root"])
            output.mkdir()
            with self.assertRaises(FileExistsError):
                official.run_plan(
                    plan,
                    contract=contract,
                    roots=grid.MaskRoots(
                        frozen=temp / "frozen", extension=temp / "extension"
                    ),
                    expected_cp_sha256=None,
                    cwd=temp,
                    run_root=temp,
                    space_gate=lambda _: None,
                    preexec=None,
                )
            self.assertEqual(list(output.iterdir()), [])

    def test_run_plan_refuses_non_11_unique_recipients_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            job = plan["groups"][0]["jobs"][0]
            job["recipients"] = job["recipients"][:10]
            with self.assertRaises(official.Refusal):
                official.run_plan(
                    plan,
                    contract=contract,
                    roots=grid.MaskRoots(
                        frozen=temp / "frozen", extension=temp / "extension"
                    ),
                    expected_cp_sha256=None,
                    cwd=temp,
                    run_root=temp,
                    space_gate=lambda _: None,
                    preexec=None,
                )
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_changed_cp_hash_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            plan["cp_sha256"] = "0" * 64
            with self.assertRaises(official.Refusal):
                official.run_plan(
                    plan,
                    contract=contract,
                    roots=grid.MaskRoots(
                        frozen=temp / "frozen", extension=temp / "extension"
                    ),
                    expected_cp_sha256=None,
                    cwd=temp,
                    run_root=temp,
                    space_gate=lambda _: None,
                    preexec=None,
                )
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_changed_dependency_binding_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            plan["binding"]["dependencies"][
                "predictive_grid_refine.py"
            ]["sha256"] = "0" * 64
            with self.assertRaises(official.Refusal):
                official.run_plan(
                    plan,
                    contract=contract,
                    roots=grid.MaskRoots(
                        frozen=temp / "frozen", extension=temp / "extension"
                    ),
                    expected_cp_sha256=None,
                    cwd=temp,
                    run_root=temp,
                    space_gate=lambda _: None,
                    preexec=None,
                )
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_changed_frozen_threshold_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            plan["binding"]["frozen"]["margin"] = 0.002
            with self.assertRaises(official.Refusal):
                official.run_plan(
                    plan,
                    contract=contract,
                    roots=grid.MaskRoots(
                        frozen=temp / "frozen", extension=temp / "extension"
                    ),
                    expected_cp_sha256=None,
                    cwd=temp,
                    run_root=temp,
                    space_gate=lambda _: None,
                    preexec=None,
                )
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_output_roots_outside_or_equal_to_run_cp(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            outside = temp / "outside"
            for output in (outside / "official_v1", temp / "cp"):
                with self.subTest(output=str(output)):
                    plan = _build_plan(
                        contract, masks, temp, output_root=output
                    )
                    with self.assertRaises(official.Refusal):
                        _run_plan(contract, temp, plan)
            self.assertFalse(outside.exists())

    def test_run_plan_refuses_symlinked_output_root_component_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            outside = temp / "outside"
            outside.mkdir()
            (temp / "cp" / "escape").symlink_to(outside, target_is_directory=True)
            plan = _build_plan(
                contract,
                masks,
                temp,
                output_root=temp / "cp" / "escape" / "official_v1",
            )
            with self.assertRaises(official.Refusal):
                _run_plan(contract, temp, plan)
            self.assertFalse((outside / "official_v1").exists())

    def test_run_plan_refuses_relative_or_non_run_cwd_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            for cwd in (temp / "other", Path(".")):
                with self.subTest(cwd=str(cwd)):
                    with self.assertRaises(official.Refusal):
                        _run_plan(contract, temp, plan, cwd=cwd)
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_changed_job_timeout_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            plan["job_timeout_seconds"] = 1.0
            with self.assertRaises(official.Refusal):
                _run_plan(contract, temp, plan)
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_job_count_and_window_cell_tampering(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            short = copy.deepcopy(plan)
            short["groups"][0]["jobs"].pop()
            duplicate = copy.deepcopy(plan)
            jobs = duplicate["groups"][0]["jobs"]
            jobs[1]["chromosome"] = jobs[0]["chromosome"]
            jobs[1]["cell_index"] = jobs[0]["cell_index"]
            wrong_group = copy.deepcopy(plan)
            wrong_group["groups"][0]["subgenome"] = "A"
            wrong_windows = copy.deepcopy(plan)
            wrong_windows["groups"][0]["windows"][0] = "chr1A"
            for label, bad in (
                ("short group", short),
                ("duplicate cell", duplicate),
                ("wrong group", wrong_group),
                ("wrong windows", wrong_windows),
            ):
                with self.subTest(case=label):
                    with self.assertRaises(official.Refusal):
                        _run_plan(contract, temp, bad)
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_outside_or_duplicate_prefix_before_execution(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            outside = copy.deepcopy(plan)
            outside["groups"][0]["jobs"][0]["prefix"] = str(
                temp / "outside" / "run"
            )
            duplicate = copy.deepcopy(plan)
            jobs = duplicate["groups"][0]["jobs"]
            jobs[1]["prefix"] = jobs[0]["prefix"]
            for label, bad in (("outside", outside), ("duplicate", duplicate)):
                with self.subTest(case=label):
                    with self.assertRaises(official.Refusal):
                        _run_plan(contract, temp, bad)
            self.assertFalse((temp / "outside").exists())
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_refuses_changed_job_command_and_parameters(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)
            changed_command = copy.deepcopy(plan)
            changed_command["groups"][0]["jobs"][0]["argv"][8] = "1"
            changed_parameter = copy.deepcopy(plan)
            job = changed_parameter["groups"][0]["jobs"][0]
            job["Ne"] = 1001.0
            job["argv"][10] = "1001"
            for label, bad in (
                ("command", changed_command),
                ("parameter", changed_parameter),
            ):
                with self.subTest(case=label):
                    with self.assertRaises(official.Refusal):
                        _run_plan(contract, temp, bad)
            self.assertFalse(Path(plan["output_root"]).exists())

    def test_run_plan_stops_after_first_job_failure_and_preserves_site(self):
        contract = _official_contract()
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            masks = _make_masks(contract, temp)
            (temp / "cp").mkdir()
            plan = _build_plan(contract, masks, temp)

            def verify_mask(mask: object, **kwargs: object) -> dict:
                group = kwargs["plan"]
                return next(
                    item
                    for item in group["masks"]
                    if item["chromosome"] == kwargs["chromosome"]
                )

            with mock.patch.object(
                official.coarse, "load_window_mask", _loader(masks)
            ), mock.patch.object(
                official, "_verify_mask", side_effect=verify_mask
            ), mock.patch.object(
                official,
                "_run_job",
                side_effect=official.Refusal("simulated official failure"),
            ) as run:
                with self.assertRaises(official.Refusal):
                    _run_plan(contract, temp, plan)
            self.assertEqual(run.call_count, 1)
            output = Path(plan["output_root"])
            self.assertTrue((output / "plan.json").is_file())
            self.assertTrue(
                Path(plan["groups"][0]["config"]["path"]).is_file()
            )
            self.assertFalse((output / "summary.json").exists())

    def test_help_documents_output_root_cwd_and_timeout_safety(self):
        help_text = official._parser().format_help()
        self.assertIn("strictly under RUN/cp", help_text)
        self.assertIn("absolute RUN", help_text)
        self.assertIn("1800 s timeout", help_text)
        self.assertIn("preserving the output site", help_text)


class OfficialJobSafetyTest(unittest.TestCase):
    def test_stop_process_group_only_targets_the_child_pid(self):
        proc = _FakeProcess(returncode=None, wait_raises=True)
        with mock.patch.object(official.os, "killpg") as killpg:
            official._stop_process_group(proc, grace=0.001)
        self.assertEqual(
            [call.args for call in killpg.call_args_list],
            [(proc.pid, signal.SIGTERM), (proc.pid, signal.SIGKILL)],
        )

    def test_run_job_success_path_writes_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            job = _fake_job(temp)
            proc = _FakeProcess(returncode=0)
            with mock.patch.object(
                official.subprocess, "Popen", return_value=proc
            ), mock.patch.object(
                official.os, "readlink", return_value=str(temp)
            ), mock.patch.object(
                official,
                "_validate_job_outputs",
                return_value={"normalized": {"A": 1.0}, "recipients": ["A"]},
            ) as validate:
                row = official._run_job(
                    job,
                    None,
                    cwd=temp,
                    space_gate=lambda _: None,
                    preexec=None,
                    timeout_seconds=5.0,
                )
            self.assertTrue(row["validated"])
            self.assertEqual(row["exit"], 0)
            self.assertEqual(row["normalized"], {"A": 1.0})
            self.assertFalse(row["timed_out"])
            self.assertTrue(Path(job["status_path"]).is_file())
            validate.assert_called_once()

    def test_run_job_timeout_path_stops_and_preserves_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            job = _fake_job(temp)
            proc = _FakeProcess(returncode=None, wait_raises=True)

            def stop(process: object, *, grace: float = 0.0) -> None:
                process.returncode = -signal.SIGTERM

            with mock.patch.object(
                official.subprocess, "Popen", return_value=proc
            ), mock.patch.object(
                official.os, "readlink", return_value=str(temp)
            ), mock.patch.object(
                official, "_stop_process_group", side_effect=stop
            ) as stopped, mock.patch.object(
                official, "_validate_job_outputs"
            ) as validate:
                with self.assertRaises(official.Refusal):
                    official._run_job(
                        job,
                        None,
                        cwd=temp,
                        space_gate=lambda _: None,
                        preexec=None,
                        timeout_seconds=0.001,
                    )
            self.assertTrue(stopped.called)
            validate.assert_not_called()
            status = json.loads(Path(job["status_path"]).read_text())
            self.assertTrue(status["timed_out"])
            self.assertFalse(status["validated"])
            self.assertIn("timeout", status["stop_reason"])
            self.assertTrue(Path(job["stdout_path"]).is_file())


class OfficialRecoveryTest(unittest.TestCase):
    def test_status_manifest_detects_omission_extra_duplicate_and_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("a", "b"):
                directory = root / name
                directory.mkdir()
                (directory / "run.status.json").write_text(
                    json.dumps({"name": name})
                )
            files = sorted(root.rglob("run.status.json"))
            baseline = recover._status_manifest(files, root)
            self.assertEqual(len(files), 2)
            self.assertNotEqual(
                recover._status_manifest(files[:-1], root), baseline
            )
            self.assertNotEqual(
                recover._status_manifest(files + [files[0]], root), baseline
            )
            files[0].write_text(json.dumps({"name": "tampered"}))
            self.assertNotEqual(
                recover._status_manifest(files, root), baseline
            )
            extra = root / "c" / "run.status.json"
            extra.parent.mkdir()
            extra.write_text("{}")
            self.assertNotEqual(
                recover._status_manifest(
                    sorted(root.rglob("run.status.json")), root
                ),
                baseline,
            )

    def test_recovery_has_no_subprocess_execution(self):
        source = Path(recover.__file__).read_text()
        self.assertNotIn("import subprocess", source)
        for token in ("subprocess.run", "subprocess.Popen", "os.system", "os.spawn"):
            self.assertNotIn(token, source)

    def test_recovery_uses_nested_job_recipients_for_real_status_shape(self):
        row = {"job": {"recipients": [f"R{index:02d}" for index in range(11)]}}
        self.assertNotIn("recipients", row)
        self.assertEqual(
            recover.official._row_recipients(row), row["job"]["recipients"]
        )
        with self.assertRaises(official.Refusal):
            recover.official._row_recipients(
                {"recipients": row["job"]["recipients"]}
            )

    def test_recovery_execute_requires_authorized_output_root(self):
        with self.assertRaises(official.Refusal):
            recover._validate_recovery_output(
                recover.RUN / "cp" / "predictive_grid_not_authorized",
                cwd=recover.RUN,
                run_root=recover.RUN,
                execute=True,
            )


if __name__ == "__main__":
    unittest.main()
