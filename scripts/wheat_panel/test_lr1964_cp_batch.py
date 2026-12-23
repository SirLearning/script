"""In-memory tests for the 1964-LR batch dispatcher.

These tests deliberately avoid the plan generator, ChromoPainter, temporary
files, and the real 57run_wheat_lr1964 plan/output tree.
"""

from __future__ import annotations

import copy
import hashlib
import io
import json
import unittest
from contextlib import redirect_stdout
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import lr1964_cp_batch as batch


PLAN_SHA = "a" * 64
RUNNER_SHA = "b" * 64
PARAMETERS_SHA = "c" * 64
BINARY_SHA = (
    "91bc60c09eb0f02cd9625b2d342c93f4f7258a61e490ffc0986ed51a2e5c6b80"
)


def _hex(label: str) -> str:
    return hashlib.sha256(label.encode("utf-8")).hexdigest()


def _ranges() -> list[tuple[int, int]]:
    return [
        (start, min(start + 47, 1964))
        for start in range(1, 1965, 48)
    ]


def _parameters(chunks: float = 5.0) -> dict:
    return {
        "schema": "wheat_cp_lr1964_cp_parameters_v1",
        "ne": 123.5,
        "mutation": 0.017,
        "expected_chunks_per_region": chunks,
        "seed": 20261219,
        "fold": True,
        "cp_binary_sha256": BINARY_SHA,
        "fixed": {
            "em_runs": 0,
            "samples": 0,
            "all_vs_all": True,
            "donor_file": False,
            "haploid": False,
            "unlinked": False,
        },
    }


def _plan(parameters: dict | None = None) -> dict:
    params = _parameters() if parameters is None else parameters
    cpus = list(range(32))
    jobs = []
    for chrom in batch.EXPECTED_CHROMS:
        for start, end in _ranges():
            cpu = cpus[len(jobs) % len(cpus)]
            output_dir = str(
                batch.RUNS_BASE
                / chrom
                / f"{start:04d}-{end:04d}__{PARAMETERS_SHA[:12]}-fold"
            )
            jobs.append(
                {
                    "tag": f"{chrom}:{start:04d}-{end:04d}",
                    "chromosome": chrom,
                    "recipient_range": [start, end],
                    "recipient_count": end - start + 1,
                    "output_dir": output_dir,
                    "status_file": str(Path(output_dir) / "status.json"),
                    "status": "pending",
                    "parameters": copy.deepcopy(params),
                    "parameters_sha256": PARAMETERS_SHA,
                    "input_provenance_sha256": _hex(f"input:{chrom}"),
                    "cp_argv": ["/fixed/chromopainter", "-fold"],
                    "command": ["/bin/sh", "-c", "must never be executed"],
                    "command_sha256": _hex(f"command:{len(jobs)}"),
                    "cpu": cpu,
                    "fold_requested": True,
                    "fold_used": False,
                    "fold_runtime_verified": False,
                    "all_vs_all": True,
                    "haploid_flag": False,
                    "donor_file": False,
                }
            )
    plan = {
        "schema": batch.PLAN_SCHEMA,
        "stage": "production_plan_only",
        "dry_run": False,
        "provenance_verified": True,
        "target": "all",
        "chromosomes": list(batch.EXPECTED_CHROMS),
        "expected_chromosomes": list(batch.EXPECTED_CHROMS),
        "full_all_chromosome_target": True,
        "parameters": copy.deepcopy(params),
        "parameters_sha256": PARAMETERS_SHA,
        "fold_requested": True,
        "fold_used": False,
        "fold_runtime_verified": False,
        "cp_binary": {"sha256": BINARY_SHA, "fold_supported": True},
        "resources": {
            "timeout_seconds": 7200.0,
            "min_free_bytes": 100 * 1024**3,
            "max_address_space_bytes": 8 * 1024**3,
        },
        "cpus": cpus,
        "cpu_assignment": "round_robin_by_job_order",
        "range_size": 48,
        "range_count_per_chromosome": 41,
        "cohort_recipients": 1964,
        "job_count": 861,
        "jobs": jobs,
        "coverage": {
            "expected_per_chromosome": 1964,
            "covered_per_chromosome": {
                chrom: 1964 for chrom in batch.EXPECTED_CHROMS
            },
            "non_overlapping": True,
        },
        "input_provenances": {
            chrom: {"chromosome": chrom}
            for chrom in batch.EXPECTED_CHROMS
        },
    }
    return plan


def _spec(plan: dict | None = None):
    value = _plan() if plan is None else plan
    return batch.validate_plan_document(
        value,
        plan_path=batch.PLANS_BASE / "synthetic__48__test-fold" / "plan.json",
        plan_sha256=PLAN_SHA,
        runner_sha256=RUNNER_SHA,
        allowed_cpus=set(range(32)),
    )


def _accepted_status(job, spec) -> dict:
    output_names = {f"cp.{name}" for name in batch.CP_OUTPUT_SUFFIXES}
    return {
        "schema": "wheat_cp_lr1964_shard_v1",
        "stage": "single_shard",
        "dry_run": False,
        "status": "complete",
        "validated": True,
        "runtime_verified": True,
        "self_exclusion_runtime_verified": True,
        "empar_runtime_verified": True,
        "exit_code": 0,
        "timed_out": False,
        "disk_reserve_hit": False,
        "launch_skipped": False,
        "launch_error": None,
        "chromosome": job.chromosome,
        "recipient_range": [job.start, job.end],
        "recipient_count": job.end - job.start + 1,
        "output_dir": str(job.output_dir),
        "cpu": job.cpu,
        "parameters": spec.parameters,
        "parameters_sha256": job.parameters_sha256,
        "runner_sha256": spec.runner_sha256,
        "input_provenance_sha256": job.input_provenance_sha256,
        "fold_requested": True,
        "fold_used": True,
        "fold_runtime_verified": True,
        "fold_log_line": (
            "Using exact block-fold (-fold, Ustar=24): synthetic"
        ),
        "input_unchanged_after_run": True,
        "command_sha256": job.command_sha256,
        "cp_binary": {"sha256": spec.binary_sha256},
        "resources": spec.resources,
        "log_sha256": "1" * 64,
        "provenance_manifest_sha256": "2" * 64,
        "output_sha256": {
            name: "3" * 64 for name in sorted(output_names)
        },
        "cp_output_file_count": len(output_names),
        "all_vs_all": True,
        "haploid_flag": False,
        "donor_file": False,
        "unlinked_flag": False,
    }


def _acceptance_fixture(job, spec):
    status = _accepted_status(job, spec)
    contents: dict[str, str] = {}
    for name in batch.SHA_SUM_FILES:
        contents[name] = f"synthetic content for {name}\n"
    contents["cp.stdout"] = "synthetic ChromoPainter stdout\n"
    contents["provenance.json"] = '{"synthetic":true}\n'
    for name in batch.CP_OUTPUT_FILES:
        status["output_sha256"][name] = hashlib.sha256(
            contents[name].encode("utf-8")
        ).hexdigest()
    status["log_sha256"] = hashlib.sha256(
        contents["cp.stdout"].encode("utf-8")
    ).hexdigest()
    status["provenance_manifest_sha256"] = hashlib.sha256(
        contents["provenance.json"].encode("utf-8")
    ).hexdigest()
    status_text = json.dumps(
        status,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    )
    contents["status.json"] = status_text
    sums_text = "".join(
        f"{hashlib.sha256(contents[name].encode('utf-8')).hexdigest()}  {name}\n"
        for name in sorted(batch.SHA_SUM_FILES)
    )
    return status, contents, status_text, sums_text


def _acceptance_read_text(job, status_text, sums_text):
    status_path = job.output_dir / "status.json"
    sums_path = job.output_dir / "SHA256SUMS"

    def read_text(path, encoding=None, errors=None):
        if path == status_path:
            return status_text
        if path == sums_path:
            return sums_text
        raise AssertionError(f"unexpected in-memory read: {path}")

    return read_text


def _acceptance_sha256(contents):
    def sha256(path):
        return hashlib.sha256(contents[path.name].encode("utf-8")).hexdigest()

    return sha256


def _canonical_runner_case():
    helper = batch._load_runner_helper()
    parameters = helper.Parameters(
        ne=10.0,
        mutation=0.002,
        region_chunks=2.0,
        seed=20261219,
        fold=True,
    )
    cpu = min(batch.os.sched_getaffinity(0))
    chrom = "chr1D"
    start, end = 1, 48
    output_dir = helper.default_shard_output_dir(
        chrom, start, end, parameters
    )
    plan_path = helper.default_plan_dir("all", 48, parameters) / "plan.json"
    cp_argv = helper.build_cp_argv(
        chrom,
        helper.CP_INPUT_BASE / chrom,
        output_dir / "cp",
        start,
        end,
        parameters,
        fold=True,
    )
    command = helper.full_command(cp_argv, cpu=cpu)
    job = batch.Job(
        tag=f"{chrom}:{start:04d}-{end:04d}",
        chromosome=chrom,
        start=start,
        end=end,
        cpu=cpu,
        output_dir=output_dir,
        parameters_sha256=parameters.sha256(),
        command_sha256=helper._json_sha256(command),
        input_provenance_sha256=_hex("synthetic input"),
    )
    spec = batch.BatchSpec(
        plan_path=plan_path,
        plan_sha256=PLAN_SHA,
        runner_sha256=RUNNER_SHA,
        parameters=parameters.as_dict(),
        parameters_sha256=parameters.sha256(),
        resources={
            "timeout_seconds": 7200.0,
            "min_free_bytes": 100 * 1024**3,
            "max_address_space_bytes": 8 * 1024**3,
        },
        binary_sha256=BINARY_SHA,
        cpus=tuple(range(32)),
        jobs=(job,),
        dispatch_dir=batch.DISPATCH_BASE / PLAN_SHA,
    )
    return helper, spec


class _CaptureStringIO(io.StringIO):
    def close(self):
        pass


def _process(pid: int):
    process = mock.MagicMock()
    process.pid = pid
    process.poll.return_value = 0
    return process


class PlanValidationTests(unittest.TestCase):
    def test_accepts_full_21_chromosome_fold_k5_32cpu_plan(self):
        spec = _spec()
        self.assertEqual(spec.plan_sha256, PLAN_SHA)
        self.assertEqual(spec.runner_sha256, RUNNER_SHA)
        self.assertEqual(spec.binary_sha256, BINARY_SHA)
        self.assertEqual(spec.cpus, tuple(range(32)))
        self.assertEqual(len(spec.jobs), 861)
        self.assertEqual(spec.job_count, 861)
        self.assertEqual(spec.dispatch_dir, batch.DISPATCH_BASE / PLAN_SHA)
        self.assertEqual(spec.parameters["ne"], 123.5)
        self.assertEqual(spec.parameters["mutation"], 0.017)
        self.assertEqual(spec.parameters["expected_chunks_per_region"], 5.0)
        self.assertEqual(spec.parameters["seed"], 20261219)
        self.assertIs(spec.parameters["fold"], True)
        self.assertEqual(
            {job.chromosome for job in spec.jobs},
            set(batch.EXPECTED_CHROMS),
        )

    def test_accepts_k2_and_rejects_other_k_values(self):
        spec = _spec(_plan(_parameters(2.0)))
        self.assertEqual(spec.parameters["expected_chunks_per_region"], 2.0)
        self.assertEqual(spec.cpus, tuple(range(32)))
        self.assertEqual(len(spec.jobs), 861)
        self.assertEqual(spec.parameters["seed"], 20261219)
        for chunks in (0.0, 1.0, 2.0000000000001, 2.5, 3.0, 5.0000000000001, 100.0, True):
            with self.subTest(chunks=chunks):
                with self.assertRaises(batch.BatchError):
                    batch._validate_parameters(_parameters(chunks), "test parameters")

    def test_rejects_wrong_or_mixed_parameters(self):
        cases = []
        plan = _plan()
        plan["parameters"]["fold"] = False
        cases.append(plan)
        plan = _plan()
        plan["parameters"]["expected_chunks_per_region"] = 100.0
        cases.append(plan)
        plan = _plan()
        plan["parameters"]["seed"] = 7
        cases.append(plan)
        plan = _plan()
        plan["range_size"] = 24
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["parameters"]["ne"] = 999.0
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["parameters_sha256"] = "d" * 64
        cases.append(plan)
        for case in cases:
            with self.subTest(case=case["parameters"]):
                with self.assertRaises(batch.BatchError):
                    _spec(case)

    def test_rejects_wrong_cpu_count_rotation_or_affinity(self):
        plan = _plan()
        plan["cpus"] = list(range(31))
        with self.assertRaises(batch.BatchError):
            _spec(plan)

        plan = _plan()
        plan["cpus"][1] = 0
        with self.assertRaises(batch.BatchError):
            _spec(plan)

        plan = _plan()
        plan["jobs"][0]["cpu"] = 5
        with self.assertRaises(batch.BatchError):
            _spec(plan)

        plan = _plan()
        plan["cpus"][0] = 32
        with self.assertRaises(batch.BatchError):
            batch.validate_plan_document(
                plan,
                plan_path=batch.PLANS_BASE / "synthetic" / "plan.json",
                plan_sha256=PLAN_SHA,
                runner_sha256=RUNNER_SHA,
                allowed_cpus=set(range(32)),
            )

    def test_rejects_non_fold_jobs_or_unsafe_paths(self):
        cases = []
        plan = _plan()
        plan["jobs"][0]["fold_requested"] = False
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["cp_argv"] = ["/fixed/chromopainter"]
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["cp_argv"] = ["/fixed/chromopainter", "-fold", "-foldU"]
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["output_dir"] = "/tmp/outside"
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["output_dir"] = str(batch.RUNS_BASE / "chr1D" / "duplicate")
        plan["jobs"][1]["output_dir"] = str(
            batch.RUNS_BASE / "chr1D" / "duplicate"
        )
        cases.append(plan)
        plan = _plan()
        plan["jobs"][0]["output_dir"] = str(batch.CP_SHARD_BASE / "probe" / "x")
        cases.append(plan)
        for case in cases:
            with self.subTest(job=case["jobs"][0]["tag"]):
                with self.assertRaises(batch.BatchError):
                    _spec(case)

    def test_rejects_bad_count_or_coverage(self):
        plan = _plan()
        plan["jobs"].pop()
        plan["job_count"] -= 1
        with self.assertRaises(batch.BatchError):
            _spec(plan)

        plan = _plan()
        plan["jobs"][0]["recipient_range"] = [2, 48]
        with self.assertRaises(batch.BatchError):
            _spec(plan)


class SchedulingTests(unittest.TestCase):
    def test_runner_command_uses_only_validated_scalars_and_fixed_paths(self):
        spec = _spec()
        job = spec.jobs[0]
        command = batch.build_runner_command(job, spec)
        self.assertEqual(command[0], str(batch.PYTHON))
        self.assertEqual(command[1], "-B")
        self.assertEqual(command[2], str(batch.RUNNER))
        self.assertEqual(command[3], "run")
        self.assertIn("--fold", command)
        self.assertEqual(command[command.index("--chrom") + 1], job.chromosome)
        self.assertEqual(command[command.index("--start") + 1], str(job.start))
        self.assertEqual(command[command.index("--end") + 1], str(job.end))
        self.assertEqual(command[command.index("--cpu") + 1], str(job.cpu))
        self.assertEqual(command[command.index("-n") + 1], "123.5")
        self.assertEqual(command[command.index("-M") + 1], "0.017")
        self.assertEqual(command[command.index("-k") + 1], "5")
        self.assertEqual(command[command.index("--seed") + 1], "20261219")
        self.assertEqual(command[command.index("--output-dir") + 1], str(job.output_dir))
        self.assertNotIn("/bin/sh", command)
        self.assertFalse(any("taskset" in token for token in command))

    def test_phases_are_D_then_A_then_B_with_a_four_shard_pilot(self):
        spec = _spec()
        phases = batch.build_phases(spec.jobs)
        self.assertEqual(
            [(phase.name, phase.limit, len(phase.jobs)) for phase in phases],
            [
                ("D-pilot", 4, 4),
                ("D", 32, 283),
                ("A", 32, 287),
                ("B", 32, 287),
            ],
        )
        self.assertTrue(
            all(job.chromosome.endswith("D") for job in phases[0].jobs)
        )
        self.assertEqual(
            [job.tag for job in phases[0].jobs],
            [
                "chr1D:0001-0048",
                "chr1D:0049-0096",
                "chr1D:0097-0144",
                "chr1D:0145-0192",
            ],
        )
        self.assertEqual(
            [phase.name for phase in phases],
            ["D-pilot", "D", "A", "B"],
        )


class StatusValidationTests(unittest.TestCase):
    def test_accepts_only_real_complete_fold_status_fields(self):
        spec = _spec()
        job = spec.jobs[0]
        status = _accepted_status(job, spec)
        batch.validate_status_document(status, job, spec)
        self.assertNotIn("fold_line_present", status)

        bad_statuses = []
        for field, value in (
            ("status", "failed"),
            ("validated", False),
            ("runtime_verified", False),
            ("exit_code", 1),
            ("fold_runtime_verified", False),
            ("fold_used", False),
            ("input_unchanged_after_run", False),
            ("runner_sha256", "f" * 64),
            ("command_sha256", "f" * 64),
            ("cpu", job.cpu + 1),
            ("parameters_sha256", "f" * 64),
        ):
            changed = copy.deepcopy(status)
            changed[field] = value
            bad_statuses.append(changed)
        changed = copy.deepcopy(status)
        changed["output_sha256"].pop(next(iter(changed["output_sha256"])))
        bad_statuses.append(changed)
        changed = copy.deepcopy(status)
        changed["fold_log_line"] = None
        bad_statuses.append(changed)
        for changed in bad_statuses:
            with self.assertRaises(batch.BatchError):
                batch.validate_status_document(changed, job, spec)


class ArtifactAcceptanceTests(unittest.TestCase):
    def test_accept_job_runs_real_validation_with_in_memory_artifacts(self):
        spec = _spec()
        job = spec.jobs[0]
        _, contents, status_text, sums_text = _acceptance_fixture(job, spec)
        with mock.patch.object(batch, "_require_regular_owned_file"), \
                mock.patch.object(
                    Path,
                    "read_text",
                    new=_acceptance_read_text(job, status_text, sums_text),
                ), \
                mock.patch.object(
                    batch,
                    "_sha256_file",
                    side_effect=_acceptance_sha256(contents),
                ):
            accepted = batch._accept_job(job, spec)
        self.assertEqual(
            accepted,
            hashlib.sha256(contents["status.json"].encode("utf-8")).hexdigest(),
        )

    def test_load_status_lstat_read_and_json_errors_are_batch_errors(self):
        spec = _spec()
        job = spec.jobs[0]
        with mock.patch.object(
            batch.os, "lstat", side_effect=FileNotFoundError("status missing")
        ):
            with self.assertRaises(batch.BatchError):
                batch._load_status(job)
        with mock.patch.object(batch, "_require_regular_owned_file"), \
                mock.patch.object(
                    Path, "read_text", side_effect=OSError("status read failed")
                ):
            with self.assertRaises(batch.BatchError):
                batch._load_status(job)
        with mock.patch.object(batch, "_require_regular_owned_file"), \
                mock.patch.object(Path, "read_text", return_value="{"):
            with self.assertRaises(batch.BatchError):
                batch._load_status(job)

    def test_verify_artifacts_converts_mid_hash_and_missing_read_errors(self):
        spec = _spec()
        job = spec.jobs[0]
        status, contents, status_text, sums_text = _acceptance_fixture(job, spec)
        read_text = _acceptance_read_text(job, status_text, sums_text)
        actual_sha = _acceptance_sha256(contents)

        def fail_on_provenance(path):
            if path.name == "provenance.json":
                raise FileNotFoundError("provenance disappeared midway")
            return actual_sha(path)

        with mock.patch.object(batch, "_require_regular_owned_file"), \
                mock.patch.object(Path, "read_text", new=read_text), \
                mock.patch.object(
                    batch, "_sha256_file", side_effect=fail_on_provenance
                ):
            with self.assertRaises(batch.BatchError) as context:
                batch.verify_shard_artifacts(job, spec, status)
        self.assertIn("provenance disappeared midway", str(context.exception))

        def missing_sums(path, encoding=None, errors=None):
            raise FileNotFoundError("SHA256SUMS disappeared")

        with mock.patch.object(batch, "_require_regular_owned_file"), \
                mock.patch.object(Path, "read_text", new=missing_sums):
            with self.assertRaises(batch.BatchError):
                batch.verify_shard_artifacts(job, spec, status)

        def malformed_sums(path, encoding=None, errors=None):
            return "not a valid checksum line"

        with mock.patch.object(batch, "_require_regular_owned_file"), \
                mock.patch.object(Path, "read_text", new=malformed_sums):
            with self.assertRaises(batch.BatchError):
                batch.verify_shard_artifacts(job, spec, status)


class CliTests(unittest.TestCase):
    def test_precheck_and_dry_run_do_not_claim_or_run(self):
        spec = _spec()
        common = [
            "--plan",
            str(spec.plan_path),
            "--plan-sha256",
            PLAN_SHA,
            "--runner-sha256",
            RUNNER_SHA,
        ]
        with mock.patch.object(batch, "preflight", return_value=spec), \
                mock.patch.object(
                    batch,
                    "claim_dispatch_dir",
                    side_effect=AssertionError("must not claim"),
                ), \
                mock.patch.object(
                    batch,
                    "run_batch",
                    side_effect=AssertionError("must not launch"),
                ):
            buffer = io.StringIO()
            with redirect_stdout(buffer):
                code = batch.main(["precheck", *common])
            self.assertEqual(code, 0)
            payload = json.loads(buffer.getvalue())
            self.assertEqual(payload["action"], "precheck")
            self.assertFalse(payload["dry_run"])

            buffer = io.StringIO()
            with redirect_stdout(buffer):
                code = batch.main(["run", "--dry-run", *common])
            self.assertEqual(code, 0)
            payload = json.loads(buffer.getvalue())
            self.assertEqual(payload["action"], "run")
            self.assertTrue(payload["dry_run"])

    def test_exclusive_claim_refuses_existing_dispatch_directory(self):
        spec = _spec()
        with mock.patch.object(
            Path, "mkdir", side_effect=FileExistsError("already exists")
        ):
            with self.assertRaises(batch.BatchError):
                batch.claim_dispatch_dir(spec)

    def test_runner_interface_requires_fold_flag(self):
        help_text = (
            "usage: lr1964_cp_shard.py run --chrom CHROM --start START "
            "--end END --fold --cpu CPU --output-dir DIR -n NE -M MUTATION "
            "-k K --seed SEED --timeout-seconds N --min-free-gib N "
            "--max-address-space-gib N"
        )
        completed = SimpleNamespace(
            returncode=0, stdout=help_text, stderr=""
        )
        with mock.patch.object(batch.subprocess, "run", return_value=completed):
            batch.check_runner_interface()
        with mock.patch.object(
            batch.subprocess,
            "run",
            return_value=SimpleNamespace(
                returncode=0,
                stdout="usage: run --chrom --start --end --cpu --output-dir",
                stderr="",
            ),
        ):
            with self.assertRaises(batch.BatchError):
                batch.check_runner_interface()


class RunnerContractTests(unittest.TestCase):
    def test_real_runner_helpers_verify_official_binary_paths_and_command_hash(self):
        helper, spec = _canonical_runner_case()
        binary = helper.load_cp_binary()
        self.assertEqual(binary["sha256"], BINARY_SHA)
        self.assertTrue(binary["fold_supported"])
        batch._verify_plan_against_runner(spec, helper=helper)

        with self.assertRaises(batch.BatchError):
            batch._verify_plan_against_runner(
                replace(
                    spec,
                    jobs=(replace(spec.jobs[0], command_sha256="f" * 64),),
                ),
                helper=helper,
            )
        with self.assertRaises(batch.BatchError):
            batch._verify_plan_against_runner(
                replace(
                    spec,
                    jobs=(
                        replace(
                            spec.jobs[0],
                            output_dir=spec.jobs[0].output_dir.parent / "wrong",
                        ),
                    ),
                ),
                helper=helper,
            )
        with self.assertRaises(batch.BatchError):
            batch._verify_plan_against_runner(
                replace(
                    spec,
                    plan_path=spec.plan_path.parent.parent / "other" / "plan.json",
                ),
                helper=helper,
            )
        with mock.patch.object(
            helper,
            "load_cp_binary",
            return_value={"sha256": "0" * 64, "fold_supported": True},
        ):
            with self.assertRaises(batch.BatchError):
                batch._verify_plan_against_runner(spec, helper=helper)

    def test_plan_gate_requires_exactly_one_plan(self):
        spec = _spec()
        path = spec.plan_path
        other = batch.PLANS_BASE / "other-plan" / "plan.json"
        with mock.patch.object(
            batch, "_scanned_plan_files", return_value=(path,)
        ):
            batch._verify_single_plan(path)
        for candidates in ((path, other), (other,), ()):
            with self.subTest(candidates=candidates), mock.patch.object(
                batch, "_scanned_plan_files", return_value=candidates
            ):
                with self.assertRaises(batch.BatchError):
                    batch._verify_single_plan(path)


class PreflightErrorTests(unittest.TestCase):
    def test_plan_read_error_is_a_batch_error(self):
        spec = _spec()
        with mock.patch.object(batch, "_verify_shared_root"), \
                mock.patch.object(batch, "_verify_plan_file"), \
                mock.patch.object(batch, "_verify_single_plan"), \
                mock.patch.object(
                    Path, "read_bytes", side_effect=OSError("plan read failed")
                ):
            with self.assertRaises(batch.BatchError):
                batch.preflight(
                    str(spec.plan_path),
                    PLAN_SHA,
                    RUNNER_SHA,
                )

    def test_plan_json_parse_error_is_a_batch_error(self):
        spec = _spec()
        malformed = b"{"
        with mock.patch.object(batch, "_verify_shared_root"), \
                mock.patch.object(batch, "_verify_plan_file"), \
                mock.patch.object(batch, "_verify_single_plan"), \
                mock.patch.object(batch, "_verify_plan_checksum"), \
                mock.patch.object(batch, "_verify_runner_file"), \
                mock.patch.object(
                    batch.os, "sched_getaffinity", return_value=set(range(32))
                ), \
                mock.patch.object(Path, "read_bytes", return_value=malformed):
            with self.assertRaises(batch.BatchError):
                batch.preflight(
                    str(spec.plan_path),
                    batch._sha256_bytes(malformed),
                    RUNNER_SHA,
                )


class RunLoopTests(unittest.TestCase):
    def test_signal_stop_with_pending_jobs_does_not_launch_or_spin(self):
        spec = _spec()
        phase = batch.Phase("test", tuple(spec.jobs[:2]), 2)
        stop = {"requested": True, "signal": 15}
        events = io.StringIO()
        with mock.patch.object(
            batch.time, "sleep", side_effect=AssertionError("must not poll forever")
        ), mock.patch.object(
            batch, "_launch", side_effect=AssertionError("must not launch")
        ):
            with self.assertRaises(batch.BatchError):
                batch._run_phase(spec, phase, events, stop)

    def test_launch_failure_with_pending_jobs_breaks_after_drain(self):
        spec = _spec()
        phase = batch.Phase("test", tuple(spec.jobs[:2]), 2)
        stop = {"requested": False, "signal": None}
        events = io.StringIO()
        with mock.patch.object(batch, "_check_disk_reserve"), \
                mock.patch.object(batch, "_sha256_file", return_value=spec.runner_sha256), \
                mock.patch.object(batch, "_lexists", return_value=False), \
                mock.patch.object(
                    batch, "_launch", side_effect=batch.BatchError("synthetic launch failure")
                ) as launch, \
                mock.patch.object(
                    batch.time, "sleep", side_effect=AssertionError("must not poll forever")
                ):
            with self.assertRaises(batch.BatchError):
                batch._run_phase(spec, phase, events, stop)
        self.assertEqual(launch.call_count, 1)

    def test_first_error_drains_active_verifies_all_and_counts_accepts(self):
        spec = _spec()
        phase = batch.Phase("test", tuple(spec.jobs[:5]), 4)
        jobs = phase.jobs
        events = io.StringIO()
        launch_results = [
            (_process(100 + index), mock.MagicMock()) for index in range(4)
        ]

        def launch(run_spec, job):
            return launch_results.pop(0)

        accepted_hashes = {
            jobs[0].tag: "a" * 64,
            jobs[3].tag: "d" * 64,
        }

        def accept(job, run_spec):
            if job.tag == jobs[1].tag:
                raise FileNotFoundError("midway missing artifact")
            if job.tag == jobs[2].tag:
                raise batch.BatchError("later acceptance error")
            return accepted_hashes[job.tag]

        with mock.patch.object(batch, "_check_disk_reserve"), \
                mock.patch.object(batch, "_sha256_file", return_value=spec.runner_sha256), \
                mock.patch.object(batch, "_lexists", return_value=False), \
                mock.patch.object(batch, "_launch", side_effect=launch) as launch_mock, \
                mock.patch.object(batch, "_accept_job", side_effect=accept) as accept_mock, \
                mock.patch.object(
                    batch.time, "sleep", side_effect=AssertionError("must not poll forever")
                ):
            with self.assertRaises(batch.PhaseFailure) as context:
                batch._run_phase(
                    spec,
                    phase,
                    events,
                    {"requested": False, "signal": None},
                )
        self.assertEqual(launch_mock.call_count, 4)
        self.assertEqual(accept_mock.call_count, 4)
        self.assertEqual(len(context.exception.accepted), 2)
        self.assertIn(jobs[1].tag, str(context.exception))
        self.assertIn("midway missing artifact", str(context.exception))
        self.assertNotIn("later acceptance error", str(context.exception))
        parsed = [
            json.loads(line)
            for line in events.getvalue().splitlines()
            if line
        ]
        self.assertEqual(parsed[-1]["event"], "phase_failed")
        self.assertEqual(parsed[-1]["accepted"], 2)
        self.assertEqual(
            [event["job"] for event in parsed if event["event"] == "accepted"],
            [jobs[0].tag, jobs[3].tag],
        )

    def test_dispatch_oserror_after_launch_stops_new_work_and_drains(self):
        spec = _spec()
        phase = batch.Phase("test", tuple(spec.jobs[:3]), 2)
        events = io.StringIO()
        first_log = mock.MagicMock()

        def launch(run_spec, job):
            if job.tag == phase.jobs[0].tag:
                return _process(200), first_log
            raise OSError("synthetic dispatch failure")

        with mock.patch.object(batch, "_check_disk_reserve"), \
                mock.patch.object(batch, "_sha256_file", return_value=spec.runner_sha256), \
                mock.patch.object(batch, "_lexists", return_value=False), \
                mock.patch.object(batch, "_launch", side_effect=launch) as launch_mock, \
                mock.patch.object(
                    batch,
                    "_accept_job",
                    return_value="c" * 64,
                ) as accept_mock, \
                mock.patch.object(
                    batch.time, "sleep", side_effect=AssertionError("must not poll forever")
                ):
            with self.assertRaises(batch.PhaseFailure) as context:
                batch._run_phase(
                    spec,
                    phase,
                    events,
                    {"requested": False, "signal": None},
                )
        self.assertEqual(launch_mock.call_count, 2)
        self.assertEqual(accept_mock.call_count, 1)
        self.assertEqual(len(context.exception.accepted), 1)
        self.assertIn("synthetic dispatch failure", str(context.exception))
        parsed = [
            json.loads(line)
            for line in events.getvalue().splitlines()
            if line
        ]
        self.assertEqual(parsed[-1]["event"], "phase_failed")
        self.assertEqual(parsed[-1]["accepted"], 1)

    def test_failed_batch_counts_accepts_from_failed_phase(self):
        spec = _spec()
        phase = batch.Phase("test", tuple(spec.jobs[:1]), 1)
        accepted = [
            {"job": "synthetic-a", "status_sha256": "a" * 64},
            {"job": "synthetic-b", "status_sha256": "b" * 64},
        ]
        events = _CaptureStringIO()
        with mock.patch.object(batch, "claim_dispatch_dir"), \
                mock.patch.object(batch, "build_phases", return_value=(phase,)), \
                mock.patch.object(
                    batch,
                    "_run_phase",
                    side_effect=batch.PhaseFailure(
                        "synthetic first failure", accepted
                    ),
                ), \
                mock.patch.object(batch, "_install_signals", return_value={}), \
                mock.patch.object(batch, "_restore_signals"), \
                mock.patch.object(Path, "mkdir"), \
                mock.patch.object(Path, "open", return_value=events):
            with self.assertRaises(batch.PhaseFailure):
                batch.run_batch(spec)
        parsed = [
            json.loads(line)
            for line in events.getvalue().splitlines()
            if line
        ]
        self.assertEqual(parsed[-1]["event"], "batch_failed")
        self.assertEqual(parsed[-1]["accepted"], 2)


if __name__ == "__main__":
    unittest.main()
