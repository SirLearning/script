#!/usr/bin/env python3
"""Synthetic, in-memory tests for the 1964 CP combine stage.

These tests create no fixtures on disk and never launch ChromoPainter or
`fs combine`.  They test the plan/status interface adapters, streaming matrix
merge, success parsing, formal num.regions checks, plan construction, and the
explicit-execute CLI gate.
"""
from __future__ import annotations

import contextlib
import copy
import dataclasses
import hashlib
import io
import json
import sys
import types
import unittest
from pathlib import Path
from unittest import mock


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import lr1964_cp_combine as combine  # noqa: E402
import lr1964_cp_input as cp_input  # noqa: E402
import lr1964_cp_shard as sh  # noqa: E402

IDS = tuple(f"I{number:04d}" for number in range(1, 1965))
PARAMETERS = sh.Parameters(ne=100.0, mutation=0.01, region_chunks=10.0, seed=20261219)
CONTRACT = combine.CombineContract(1964, IDS)
RESOURCES = sh.ResourceOptions()


def _sha(text: str | bytes) -> str:
    raw = text.encode("utf-8") if isinstance(text, str) else text
    return hashlib.sha256(raw).hexdigest()


def _environment() -> dict:
    """A synthetic plan/status interface record; no hashes are read from disk."""
    return {
        "combiner": {
            "path": str(Path(combine.__file__).resolve()),
            "sha256": "1" * 64,
        },
        "shard_runner": {
            "path": str(Path(sh.__file__).resolve()),
            "sha256": "a" * 64,
        },
        "cp_input_builder": {
            "path": str(Path(cp_input.__file__).resolve()),
            "sha256": "b" * 64,
        },
        "official_fs": {
            "path": str(cp_input.CP_BIN),
            "sha256": sh.CP_BINARY_SHA256,
            "source_commit": combine.OFFICIAL_FS_SOURCE_COMMIT,
            "source_manifest_sha256": combine.OFFICIAL_FS_SOURCE_MANIFEST_SHA256,
        },
        "tools": {
            "time": {"path": sh.TIME_PATH, "sha256": "2" * 64},
            "taskset": {"path": sh.TASKSET_PATH, "sha256": "3" * 64},
            "env": {"path": sh.ENV_PATH, "sha256": "4" * 64},
        },
    }


def _job(chrom: str = "chr1A", parameters: sh.Parameters = PARAMETERS) -> dict:
    output_dir = sh.OUTPUT_BASE / "runs" / f"fixture_{chrom}_0001-0002"
    input_dir = cp_input.OUTPUT_BASE / chrom
    cp_argv = sh.build_cp_argv(
        chrom,
        input_dir,
        output_dir / "cp",
        1,
        2,
        parameters,
        fold=parameters.fold,
    )
    command = sh.full_command(cp_argv)
    return {
        "tag": f"{chrom}:0001-0002",
        "chromosome": chrom,
        "recipient_range": [1, 2],
        "recipient_count": 2,
        "input_dir": str(input_dir),
        "output_dir": str(output_dir),
        "output_prefix": str(output_dir / "cp"),
        "status_file": str(output_dir / "status.json"),
        "parameters": parameters.as_dict(),
        "parameters_sha256": parameters.sha256(),
        "cp_argv": cp_argv,
        "command": command,
        "command_sha256": combine._json_sha256(command),
        "cpu": 0,
        "fold_requested": parameters.fold,
        "fold_used": False,
        "fold_runtime_verified": False,
        "all_vs_all": True,
        "haploid_flag": False,
        "donor_file": False,
        "expected_donor_columns": 1964,
        "expected_donor_individuals_per_recipient": 1963,
        "input_provenance_sha256": "5" * 64,
    }


def _status(
    job: dict,
    environment: dict,
    parameters: sh.Parameters = PARAMETERS,
) -> dict:
    chrom = job["chromosome"]
    cohort_sha = "6" * 64
    ids_sha = "7" * 64
    source_path = combine.RUN_ROOT / "_synthetic_cohort_ids.tsv"
    provenance = {
        "chromosome": chrom,
        "input_dir": job["input_dir"],
        "input_schema": cp_input.SCHEMA,
        "input_status": "prepared_not_run",
        "file_sha256": {"lr.ids": ids_sha},
        "individuals": 1964,
        "haplotypes": 3928,
        "donor_populations": 1964,
        "donor_individuals_per_recipient": 1963,
        "donor_haplotypes_per_recipient": 3926,
        "self_exclusion_runtime_verified": False,
        "builder": {
            "path": environment["cp_input_builder"]["path"],
            "sha256": environment["cp_input_builder"]["sha256"],
            "verified_against_current_file": True,
        },
        "cohort_ids_source": {
            "path": str(source_path),
            "sha256": cohort_sha,
            "rehashed_verified": True,
            "order_equals_lr_ids": True,
        },
    }
    provenance_sha = combine._json_sha256(provenance)
    status = {
        "schema": sh.SCHEMA,
        "stage": "single_shard",
        "status": "complete",
        "dry_run": False,
        "validated": True,
        "runtime_verified": True,
        "self_exclusion_runtime_verified": True,
        "empar_runtime_verified": True,
        "input_unchanged_after_run": True,
        "error": None,
        "chromosome": chrom,
        "recipient_range": job["recipient_range"],
        "recipient_count": 2,
        "input_dir": job["input_dir"],
        "output_dir": job["output_dir"],
        "output_prefix": job["output_prefix"],
        "parameters": parameters.as_dict(),
        "parameters_sha256": parameters.sha256(),
        "cp_binary": {
            "path": environment["official_fs"]["path"],
            "sha256": environment["official_fs"]["sha256"],
        },
        "runner_sha256": environment["shard_runner"]["sha256"],
        "input_provenance": provenance,
        "input_provenance_sha256": provenance_sha,
        "expected": {
            "individuals": 1964,
            "haplotypes": 3928,
            "donor_populations": 1964,
            "donor_individuals_per_recipient": 1963,
            "donor_haplotypes_per_recipient": 3926,
            "empar_headers_per_recipient": 1,
            "empar_iteration_rows_per_recipient": 1,
            "diploid_haplotypes_per_recipient": 2,
        },
        "all_vs_all": True,
        "haploid_flag": False,
        "donor_file": False,
        "unlinked_flag": False,
        "fold_requested": parameters.fold,
        "fold_used": parameters.fold,
        "fold_runtime_verified": parameters.fold,
        "checks": {
            "self_excluded_all_rows": True,
            "nonnegative_all_counts": True,
            "donor_order_equals_lr_ids": True,
            "recipient_order_validated": True,
        },
        "cp_argv": list(job["cp_argv"]),
        "command": list(job["command"]),
        "output_sha256": {
            f"cp.{suffix}": _sha(f"fixture {chrom} {suffix}")
            for suffix in combine.COMBINE_INPUT_SUFFIXES
        },
    }
    job["input_provenance_sha256"] = provenance_sha
    return status


def _pieces(suffix: str, header: str, rows: list[str]) -> list[tuple[combine.SourceMeta, io.BytesIO]]:
    # Split every matrix into two contiguous recipient ranges.  Each piece has
    # its own complete header, exactly as a real shard file does.
    midpoint = len(rows) // 2
    result: list[tuple[combine.SourceMeta, io.BytesIO]] = []
    for index, start_row, end_row in ((1, 0, midpoint), (2, midpoint, len(rows))):
        body = "".join(rows[start_row:end_row])
        raw = (header + body).encode("utf-8")
        result.append(
            (
                combine.SourceMeta(
                    tag=f"piece{index}",
                    suffix=suffix,
                    start=start_row + 1,
                    end=end_row,
                    expected_sha256=_sha(raw),
                ),
                io.BytesIO(raw),
            )
        )
    return result


def _snapshots(
    parameters: sh.Parameters = PARAMETERS,
    subgenomes: tuple[str, ...] = combine.SUBGENOMES,
) -> list[combine.ShardSnapshot]:
    result: list[combine.ShardSnapshot] = []
    for chrom in (
        chrom
        for subgenome in subgenomes
        for chrom in combine.CHROMOSOMES
        if chrom.endswith(subgenome)
    ):
        for start, end in sh.split_ranges(1964, 982):
            tag = f"{chrom}:{start:04d}-{end:04d}"
            output_dir = sh.OUTPUT_BASE / "runs" / f"fixture_{chrom}_{start:04d}-{end:04d}"
            result.append(
                combine.ShardSnapshot(
                    tag=tag,
                    chromosome=chrom,
                    start=start,
                    end=end,
                    status_file=str(output_dir / "status.json"),
                    status_sha256=_sha(tag + " status"),
                    output_prefix=str(output_dir / "cp"),
                    declared_sha256=tuple(
                        (suffix, _sha(f"{tag} {suffix}"))
                        for suffix in combine.COMBINE_INPUT_SUFFIXES
                    ),
                    parameters_sha256=parameters.sha256(),
                    input_provenance_sha256="8" * 64,
                )
            )
    return result


class CombineContractTests(unittest.TestCase):
    def test_interface_contract_and_five_inputs_are_exact(self) -> None:
        self.assertEqual(
            combine.COMBINE_INPUT_SUFFIXES,
            (
                "chunkcounts.out",
                "chunklengths.out",
                "mutationprobs.out",
                "regionchunkcounts.out",
                "regionsquaredchunkcounts.out",
            ),
        )
        self.assertEqual(len(combine.CHROMOSOMES), 21)
        self.assertEqual(combine.REGION_SUFFIXES, ("regionchunkcounts.out", "regionsquaredchunkcounts.out"))

    def test_environment_hashes_are_plan_data_not_compile_time_pins(self) -> None:
        environment = _environment()
        combine._validate_environment(environment)
        changed = copy.deepcopy(environment)
        changed["shard_runner"]["sha256"] = "d" * 64
        combine._validate_environment(changed)
        self.assertNotEqual(
            environment["shard_runner"]["sha256"],
            changed["shard_runner"]["sha256"],
        )

    def test_production_helper_requires_1964_ids(self) -> None:
        self.assertEqual(combine.production_contract(IDS).individuals, 1964)
        with self.assertRaises(combine.CombineError):
            combine.production_contract(IDS[:24])

    def test_plan_coverage_rejects_gaps_and_duplicates(self) -> None:
        snapshots = _snapshots()
        combine._plan_coverage(CONTRACT, snapshots)
        with self.assertRaises(combine.CombineError):
            combine._plan_coverage(CONTRACT, snapshots[:-1])
        duplicate = copy.copy(snapshots[0])
        with self.assertRaises(combine.CombineError):
            combine._plan_coverage(CONTRACT, [snapshots[0], duplicate, *snapshots[1:]])


class PlanInputProvenanceTests(unittest.TestCase):
    def _plan_and_jobs(self) -> tuple[dict, list[dict]]:
        environment = _environment()
        job_list: list[dict] = []
        provenances: dict = {}
        for chrom in combine.CHROMOSOMES:
            job = _job(chrom)
            provenance = {
                "chromosome": chrom,
                "input_dir": job["input_dir"],
                "input_schema": cp_input.SCHEMA,
                "input_status": "prepared_not_run",
                "builder": {
                    "path": environment["cp_input_builder"]["path"],
                    "sha256": environment["cp_input_builder"]["sha256"],
                    "verified_against_current_file": True,
                },
            }
            job["input_provenance_sha256"] = combine._json_sha256(provenance)
            provenances[chrom] = provenance
            job_list.append(job)
        plan = {
            "input_provenances": provenances,
            "independent_hashes": {
                "input_provenance_per_chromosome": {
                    chrom: combine._json_sha256(provenance)
                    for chrom, provenance in provenances.items()
                }
            },
        }
        return plan, job_list

    def test_plan_jobs_bind_actual_provenance_without_current_script_drift(self) -> None:
        plan, job_list = self._plan_and_jobs()
        combine._validate_plan_input_provenances(plan, job_list)
        bad = copy.deepcopy(plan)
        bad["input_provenances"]["chr1A"]["builder"]["sha256"] = "0" * 64
        with self.assertRaises(combine.CombineError):
            combine._validate_plan_input_provenances(bad, job_list)
        bad_job = copy.deepcopy(job_list)
        bad_job[0]["input_provenance_sha256"] = "0" * 64
        with self.assertRaises(combine.CombineError):
            combine._validate_plan_input_provenances(plan, bad_job)


class InterfaceCarryingTests(unittest.TestCase):
    def test_observed_environment_uses_plan_and_status_hashes(self) -> None:
        builder_path = str(Path(cp_input.__file__).resolve())
        sources = combine.CombineSources(
            shard_plan_path=sh.PLANS_BASE / "fixture" / "plan.json",
            shard_plan_sha256="1" * 64,
            shard_plan_summary={},
            parameters=PARAMETERS,
            contract=CONTRACT,
            cohort_ids_path=cp_input.OUTPUT_BASE / "chr1A" / "lr.ids",
            cohort_ids_sha256="2" * 64,
            cohort_ids_source_path=str(combine.RUN_ROOT / "_synthetic_cohort_ids.tsv"),
            cohort_ids_source_sha256="3" * 64,
            snapshots=(),
            shard_runner_sha256="c" * 64,
            cp_input_builder_path=builder_path,
            cp_input_builder_sha256="d" * 64,
        )
        environment = _environment()
        observed = combine._observed_environment(environment, sources)
        self.assertEqual(observed["shard_runner"]["sha256"], "c" * 64)
        self.assertEqual(observed["shard_runner"]["path"], environment["shard_runner"]["path"])
        self.assertEqual(observed["cp_input_builder"]["sha256"], "d" * 64)
        self.assertEqual(observed["cp_input_builder"]["path"], builder_path)
        self.assertEqual(observed["combiner"], environment["combiner"])
        self.assertEqual(environment["shard_runner"]["sha256"], "a" * 64)
        self.assertEqual(environment["cp_input_builder"]["sha256"], "b" * 64)


class MergeTests(unittest.TestCase):
    def test_chunkcounts_merge_removes_piece_headers_and_verifies_hashes(self) -> None:
        header = combine._matrix_header(("S1", "S2", "S3", "S4"), False).decode("utf-8")
        rows = ["S1 0 1 2 3\n", "S2 1 0 4 5\n", "S3 2 4 0 6\n", "S4 3 5 6 0\n"]
        pieces = _pieces("chunkcounts.out", header, rows)
        output = io.BytesIO()
        result = combine.merge_matrix_streams(
            pieces,
            ids=("S1", "S2", "S3", "S4"),
            suffix="chunkcounts.out",
            region_column=False,
            output=output,
        )
        expected = header + "".join(rows)
        self.assertEqual(output.getvalue().decode("utf-8"), expected)
        self.assertEqual(result.sha256, _sha(expected))
        self.assertEqual(result.rows, 4)
        self.assertEqual(result.source_count, 2)
        self.assertFalse(result.region_counts)

    def test_region_merge_sums_num_regions_and_rejects_hash_mismatch(self) -> None:
        ids = ("S1", "S2", "S3", "S4")
        header = combine._matrix_header(ids, True).decode("utf-8")
        rows = ["S1 2 10 1 0 0\n", "S2 3 0 10 2 1\n", "S3 4 1 2 10 3\n", "S4 5 0 1 3 10\n"]
        pieces = _pieces("regionchunkcounts.out", header, rows)
        output = io.BytesIO()
        result = combine.merge_matrix_streams(
            pieces,
            ids=ids,
            suffix="regionchunkcounts.out",
            region_column=True,
            output=output,
        )
        self.assertEqual(result.region_counts, (2.0, 3.0, 4.0, 5.0))
        bad = _pieces("regionchunkcounts.out", header, rows)
        bad[1] = (bad[1][0].__class__(**{
            **bad[1][0].__dict__,
            "expected_sha256": "0" * 64,
        }), bad[1][1])
        with self.assertRaises(combine.CombineError):
            combine.merge_matrix_streams(
                bad,
                ids=ids,
                suffix="regionchunkcounts.out",
                region_column=True,
                output=io.BytesIO(),
            )

    def test_final_combined_matrix_checks_cfactor_shape_and_domains(self) -> None:
        header = combine._matrix_header(("S1", "S2", "S3", "S4"), False).decode("utf-8")
        rows = ["S1 0 1 2 3\n", "S2 1 0 4 5\n", "S3 2 4 0 6\n", "S4 3 5 6 0\n"]
        raw = ("#Cfactor 2.5\n" + header + "".join(rows)).encode()
        result = combine.inspect_combined_matrix(
            io.BytesIO(raw),
            ids=("S1", "S2", "S3", "S4"),
            suffix="chunkcounts.out",
            region_column=False,
            with_cfactor=True,
        )
        self.assertEqual(result.c_factor, 2.5)
        self.assertEqual(result.rows, 4)
        self.assertEqual(result.sha256, _sha(raw))
        with self.assertRaises(combine.CombineError):
            combine.inspect_combined_matrix(
                io.BytesIO(("#Cfactor 2.5\n" + header + rows[0].replace("2", "-2") + "".join(rows[1:])).encode()),
                ids=("S1", "S2", "S3", "S4"),
                suffix="chunkcounts.out",
                region_column=False,
                with_cfactor=True,
            )
        region_raw = (
            combine._matrix_header(("S1", "S2", "S3", "S4"), True)
            + b"S1 2 10 1 0 0\nS2 3 0 10 2 1\nS3 4 1 2 10 3\nS4 5 0 1 3 10\n"
        )
        region = combine.inspect_combined_matrix(
            io.BytesIO(region_raw),
            ids=("S1", "S2", "S3", "S4"),
            suffix="regionchunkcounts.out",
            region_column=True,
            with_cfactor=False,
        )
        self.assertEqual(region.region_counts, (2.0, 3.0, 4.0, 5.0))
        self.assertIsNone(region.c_factor)


class CombineLogTests(unittest.TestCase):
    def _success_text(self, prefix: str, c_value: str = "3.5") -> str:
        return "\n".join(
            [
                f"/usr/bin/time -v /usr/bin/taskset -c 0 official combine -o {prefix} a b c d e f g",
                "Successfully summed 7 file root(s) containing 1964 individuals, "
                f"to new file root {prefix}",
                "Successfully written chunkcounts file "
                f"{prefix}.chunkcounts.out with c value {c_value}",
                'When using these files with fineSTRUCTURE there is now no need to specify "c".',
                "ChromoCombine completed successfully.",
            ]
        )

    def test_success_path_checks_roots_count_c_and_warnings(self) -> None:
        prefix = "/data/fixture/sgA/combine"
        info = combine.parse_combine_stdout(
            self._success_text(prefix),
            output_prefix=prefix,
            expected_roots=7,
            expected_individuals=1964,
            c_factor=3.5,
        )
        self.assertEqual(info["stdout_c"], 3.5)
        with self.assertRaises(combine.CombineError):
            combine.parse_combine_stdout(
                self._success_text(prefix, c_value="0"),
                output_prefix=prefix,
                expected_roots=7,
                expected_individuals=1964,
                c_factor=0.0,
            )
        with self.assertRaises(combine.CombineError):
            combine.parse_combine_stdout(
                self._success_text(prefix) + "\nWARNING: c has not been correctly estimated.",
                output_prefix=prefix,
                expected_roots=7,
                expected_individuals=1964,
                c_factor=3.5,
            )
        with self.assertRaises(combine.CombineError):
            combine.parse_combine_stdout(
                self._success_text(prefix),
                output_prefix=prefix,
                expected_roots=8,
                expected_individuals=1964,
                c_factor=3.5,
            )
        with self.assertRaises(combine.CombineError):
            combine.parse_combine_stdout(
                self._success_text(prefix),
                output_prefix=prefix,
                expected_roots=7,
                expected_individuals=1964,
                c_factor=3.6,
            )

    def test_num_regions_check_reports_forward_reverse_and_both_files(self) -> None:
        stage = [(1.0, 2.0), (3.0, 4.0)]
        self.assertEqual(combine._sum_vectors(stage), (4.0, 6.0))
        self.assertEqual(combine._sum_vectors(stage, reverse=True), (4.0, 6.0))
        self.assertTrue(combine._region_close((4.0, 6.0), (4.0, 6.0))[0])
        self.assertFalse(combine._region_close((4.0, 6.0), (4.1, 6.0))[0])
        reverse_ok, reverse_max = combine._reverse_num_regions((4.0, 6.0), stage)
        self.assertTrue(reverse_ok)
        self.assertEqual(reverse_max, 0.0)
        self.assertFalse(combine._reverse_num_regions((4.0, 6.0), [(1.0, 2.0), (2.0, 4.0)])[0])


class StatusAdapterTests(unittest.TestCase):
    def test_complete_1964_shard_status_is_accepted_and_bad_modes_rejected(self) -> None:
        environment = _environment()
        job = _job()
        status = _status(job, environment)
        result = combine.validate_shard_status(
            status,
            job,
            contract=CONTRACT,
            parameters=PARAMETERS,
            binary=environment["official_fs"],
            status_sha256="9" * 64,
            expected_ids_sha256="7" * 64,
        )
        self.assertEqual(result.snapshot.start, 1)
        self.assertEqual(result.snapshot.end, 2)
        self.assertEqual(len(result.snapshot.declared()), 5)
        dynamic = copy.deepcopy(status)
        dynamic["runner_sha256"] = "f" * 64
        dynamic_result = combine.validate_shard_status(
            dynamic, job, contract=CONTRACT, parameters=PARAMETERS,
            binary=environment["official_fs"],
            status_sha256="9" * 64, expected_ids_sha256="7" * 64,
        )
        self.assertEqual(dynamic_result.shard_runner_sha256, "f" * 64)
        # A production shard status is accepted with or without the optional
        # dry_run marker, but an explicit dry-run status is never accepted.
        compat = copy.deepcopy(status)
        del compat["dry_run"]
        combine.validate_shard_status(
            compat, job, contract=CONTRACT, parameters=PARAMETERS,
            binary=environment["official_fs"],
            status_sha256="9" * 64, expected_ids_sha256="7" * 64,
        )
        dry = copy.deepcopy(status)
        dry["dry_run"] = True
        with self.assertRaises(combine.CombineError):
            combine.validate_shard_status(
                dry, job, contract=CONTRACT, parameters=PARAMETERS,
                binary=environment["official_fs"],
                status_sha256="9" * 64, expected_ids_sha256="7" * 64,
            )
        for field_name, value in (("validated", False), ("runtime_verified", False)):
            bad = copy.deepcopy(status)
            bad[field_name] = value
            with self.assertRaises(combine.CombineError):
                combine.validate_shard_status(
                    bad, job, contract=CONTRACT, parameters=PARAMETERS,
                    binary=environment["official_fs"],
                    status_sha256="9" * 64, expected_ids_sha256="7" * 64,
                )
        bad = copy.deepcopy(status)
        bad["command"] = [*bad["command"], "--unexpected"]
        with self.assertRaises(combine.CombineError):
            combine.validate_shard_status(
                bad, job, contract=CONTRACT, parameters=PARAMETERS,
                binary=environment["official_fs"],
                status_sha256="9" * 64, expected_ids_sha256="7" * 64,
            )
        bad = copy.deepcopy(status)
        bad["cp_argv"].append("-C")
        with self.assertRaises(combine.CombineError):
            combine.validate_shard_status(
                bad, job, contract=CONTRACT, parameters=PARAMETERS,
                binary=environment["official_fs"],
                status_sha256="9" * 64, expected_ids_sha256="7" * 64,
            )
        bad = copy.deepcopy(status)
        del bad["output_sha256"]["cp.chunkcounts.out"]
        with self.assertRaises(combine.CombineError):
            combine.validate_shard_status(
                bad, job, contract=CONTRACT, parameters=PARAMETERS,
                binary=environment["official_fs"],
                status_sha256="9" * 64, expected_ids_sha256="7" * 64,
            )


class FoldAndCpuCommandTests(unittest.TestCase):
    def test_plan_cpu_set_accepts_recorded_nonzero_host_cpu(self) -> None:
        self.assertEqual(combine._plan_allowed_cpus({"cpus": [0, 1]}), (0, 1))
        with self.assertRaises(combine.CombineError):
            combine._plan_allowed_cpus({"cpus": [0, 0]})
        with self.assertRaises(combine.CombineError):
            combine._plan_allowed_cpus({"cpus": []})

    def test_fold_status_accepts_recorded_nonzero_single_core(self) -> None:
        environment = _environment()
        fold_parameters = sh.Parameters(
            ne=100.0,
            mutation=0.01,
            region_chunks=10.0,
            seed=20261219,
            fold=True,
        )
        job = _job(parameters=fold_parameters)
        command = list(job["command"])
        position = command.index(sh.TASKSET_PATH) + 2
        command[position] = "1"
        job["command"] = command
        job["command_sha256"] = combine._json_sha256(command)
        job["cpu"] = 1
        status = _status(job, environment, fold_parameters)
        result = combine.validate_shard_status(
            status,
            job,
            contract=CONTRACT,
            parameters=fold_parameters,
            binary=environment["official_fs"],
            status_sha256="9" * 64,
            expected_ids_sha256="7" * 64,
            allowed_cpus=(0, 1),
        )
        self.assertEqual(result.snapshot.start, 1)
        self.assertTrue(status["fold_used"])
        with self.assertRaises(combine.CombineError):
            combine._validate_recorded_cp_command(
                job,
                fold_parameters,
                "fixture",
                allowed_cpus=(0,),
            )
        bad = copy.deepcopy(status)
        bad["cpu"] = 0
        with self.assertRaises(combine.CombineError):
            combine.validate_shard_status(
                bad,
                job,
                contract=CONTRACT,
                parameters=fold_parameters,
                binary=environment["official_fs"],
                status_sha256="9" * 64,
                expected_ids_sha256="7" * 64,
                allowed_cpus=(0, 1),
            )
        bad = copy.deepcopy(status)
        bad["fold_used"] = False
        with self.assertRaises(combine.CombineError):
            combine.validate_shard_status(
                bad,
                job,
                contract=CONTRACT,
                parameters=fold_parameters,
                binary=environment["official_fs"],
                status_sha256="9" * 64,
                expected_ids_sha256="7" * 64,
                allowed_cpus=(0, 1),
            )
        bad = copy.deepcopy(job)
        bad["command"] = [*bad["command"][:-1], "--unexpected"]
        with self.assertRaises(combine.CombineError):
            combine._validate_recorded_cp_command(
                bad,
                fold_parameters,
                "fixture",
                allowed_cpus=(0, 1),
            )


class SourceIsolationTests(unittest.TestCase):
    def test_d_source_load_never_reads_a_or_b_ids_or_statuses(self) -> None:
        jobs = []
        for chrom in combine.CHROMOSOMES:
            for start, end in sh.split_ranges(1964, 982):
                jobs.append({
                    "tag": f"{chrom}:{start}-{end}",
                    "chromosome": chrom,
                    "recipient_range": [start, end],
                    "input_dir": str(cp_input.OUTPUT_BASE / chrom),
                    "status_file": str(sh.OUTPUT_BASE / chrom / "status.json"),
                    "output_prefix": str(sh.OUTPUT_BASE / chrom / "cp"),
                    "input_provenance_sha256": "8" * 64,
                })
        summary = {
            "target": "all",
            "job_count": 42,
            "chromosomes": list(combine.CHROMOSOMES),
            "parameters_sha256": PARAMETERS.sha256(),
            "cpus": [0],
        }
        ids_bytes = "\n".join(f"{item}\t{item}\t1" for item in IDS).encode("utf-8")
        builder_path = str(Path(combine.__file__).resolve())
        builder_sha = "b" * 64
        read_ids: list[str] = []
        read_statuses: list[str] = []

        def fake_read_bytes(path: Path, label: str) -> bytes:
            self.assertTrue(label.startswith("CP input v2 lr.ids"))
            chrom = Path(path).parent.name
            self.assertTrue(chrom.endswith("D"), chrom)
            read_ids.append(chrom)
            return ids_bytes

        def fake_read_json(path: Path, label: str) -> tuple[dict, str]:
            self.assertTrue(label.startswith("shard status"))
            chrom = Path(path).parent.name
            self.assertTrue(chrom.endswith("D"), chrom)
            read_statuses.append(chrom)
            return {"fixture": True}, "9" * 64

        def fake_validate_status(
            status: dict,
            job: dict,
            *,
            contract: combine.CombineContract,
            parameters: sh.Parameters,
            binary: dict,
            status_sha256: str,
            expected_ids_sha256: str,
            allowed_cpus: tuple[int, ...] | None = None,
        ) -> combine.ValidatedShard:
            self.assertEqual(contract.subgenomes, ("D",))
            self.assertEqual(allowed_cpus, (0,))
            snapshot = combine.ShardSnapshot(
                tag=job["tag"],
                chromosome=job["chromosome"],
                start=job["recipient_range"][0],
                end=job["recipient_range"][1],
                status_file=job["status_file"],
                status_sha256=status_sha256,
                output_prefix=job["output_prefix"],
                declared_sha256=tuple(
                    (suffix, "9" * 64) for suffix in combine.COMBINE_INPUT_SUFFIXES
                ),
                parameters_sha256=parameters.sha256(),
                input_provenance_sha256=job["input_provenance_sha256"],
            )
            return combine.ValidatedShard(
                snapshot=snapshot,
                cohort_ids_sha256=expected_ids_sha256,
                cohort_ids_source_path=str(combine.RUN_ROOT / "_synthetic_cohort_ids.tsv"),
                cohort_ids_source_sha256="c" * 64,
                shard_runner_sha256="a" * 64,
                input_builder_path=builder_path,
                input_builder_sha256=builder_sha,
            )

        with (
            mock.patch.object(combine, "_load_plan_file", return_value=({}, "d" * 64)),
            mock.patch.object(
                combine,
                "_validate_shard_plan",
                return_value=(PARAMETERS, jobs, summary),
            ),
            mock.patch.object(combine, "_validate_plan_binary"),
            mock.patch.object(
                combine,
                "_validate_plan_input_provenances",
                return_value=(builder_path, builder_sha),
            ),
            mock.patch.object(combine, "_read_bytes", side_effect=fake_read_bytes),
            mock.patch.object(combine, "_read_json", side_effect=fake_read_json),
            mock.patch.object(combine, "_require_owned_file"),
            mock.patch.object(combine, "validate_shard_status", side_effect=fake_validate_status),
        ):
            sources = combine._load_sources(
                sh.PLANS_BASE / "fixture" / "plan.json", {}, ("D",)
            )
        self.assertEqual(set(read_ids), {f"chr{number}D" for number in range(1, 8)})
        self.assertEqual(len(read_statuses), 14)
        self.assertEqual(set(read_statuses), {f"chr{number}D" for number in range(1, 8)})
        self.assertEqual(sources.contract.subgenomes, ("D",))
        self.assertEqual(sources.contract.chromosomes, tuple(f"chr{number}D" for number in range(1, 8)))
        self.assertEqual(len(sources.snapshots), 14)
        self.assertEqual(sources.shard_plan_summary["job_count"], 42)
        self.assertEqual(sources.shard_plan_summary["selected_subgenomes"], ["D"])
        self.assertEqual(sources.shard_plan_summary["selected_job_count"], 14)


class SourceBindingTests(unittest.TestCase):
    def test_current_runner_artifact_must_match_status_runner(self) -> None:
        environment = _environment()
        self.assertEqual(environment["shard_runner"]["sha256"], "a" * 64)
        matching = types.SimpleNamespace(shard_runner_sha256="a" * 64)
        combine._require_current_runner_artifact(environment, matching)
        ignored = types.SimpleNamespace(shard_runner_sha256="f" * 64)
        with self.assertRaisesRegex(
            combine.CombineError, "actual runner artifact"
        ):
            combine._require_current_runner_artifact(environment, ignored)

    def test_missing_shard_status_stops_source_loading(self) -> None:
        jobs = []
        for number in range(1, 8):
            chrom = f"chr{number}D"
            output_dir = sh.OUTPUT_BASE / "runs" / f"fixture_{chrom}_0001-1964"
            jobs.append({
                "tag": f"{chrom}:0001-1964",
                "chromosome": chrom,
                "recipient_range": [1, 1964],
                "input_dir": str(cp_input.OUTPUT_BASE / chrom),
                "status_file": str(output_dir / "status.json"),
                "output_prefix": str(output_dir / "cp"),
                "input_provenance_sha256": "8" * 64,
            })
        summary = {
            "target": "all",
            "job_count": 861,
            "chromosomes": list(combine.CHROMOSOMES),
            "parameters_sha256": PARAMETERS.sha256(),
            "cpus": [0],
        }
        ids_bytes = "\n".join(f"{item}\t{item}\t1" for item in IDS).encode("utf-8")
        builder_path = str(Path(combine.__file__).resolve())
        builder_sha = "b" * 64
        with (
            mock.patch.object(combine, "_load_plan_file", return_value=({}, "d" * 64)),
            mock.patch.object(
                combine,
                "_validate_shard_plan",
                return_value=(PARAMETERS, jobs, summary),
            ),
            mock.patch.object(combine, "_validate_plan_binary"),
            mock.patch.object(
                combine,
                "_validate_plan_input_provenances",
                return_value=(builder_path, builder_sha),
            ),
            mock.patch.object(combine, "_read_bytes", return_value=ids_bytes),
            mock.patch.object(
                combine,
                "_read_json",
                side_effect=combine.CombineError("Missing shard status for fixture"),
            ),
            mock.patch.object(combine, "_require_owned_file"),
        ):
            with self.assertRaisesRegex(combine.CombineError, "Missing shard status"):
                combine._load_sources(
                    sh.PLANS_BASE / "fixture" / "plan.json",
                    {},
                    ("D",),
                    expected_shard_plan_sha256="d" * 64,
                    expected_runner_sha256="a" * 64,
                )


class TargetSubgenomeTests(unittest.TestCase):
    def test_selection_defaults_all_and_is_canonical_subset(self) -> None:
        self.assertEqual(combine._target_subgenomes(), combine.SUBGENOMES)
        self.assertEqual(combine._target_subgenomes(["D", "A"]), ("A", "D"))
        self.assertEqual(combine._target_subgenomes(["D"]), ("D",))
        for bad in ([], ["A", "A"], ["C"], "C"):
            with self.assertRaises(combine.CombineError):
                combine._target_subgenomes(bad)

    def test_plan_cli_accepts_one_subgenome_without_disk_access(self) -> None:
        args = combine._build_parser().parse_args([
            "plan",
            "--shard-plan", "/synthetic/plan.json",
            "--output-dir", "/synthetic/out",
            "--run-dir", "/synthetic/run",
            "--subgenome", "D",
        ])
        self.assertEqual(args.subgenome, ["D"])

    def test_cli_accepts_cpu_and_external_sha_bindings(self) -> None:
        parser = combine._build_parser()
        plan_sha = "a" * 64
        runner_sha = "b" * 64
        plan_args = parser.parse_args([
            "plan",
            "--shard-plan", "/synthetic/plan.json",
            "--output-dir", "/synthetic/out",
            "--run-dir", "/synthetic/run",
            "--shard-plan-sha256", plan_sha,
            "--runner-sha256", runner_sha,
            "--cpu", "7",
        ])
        self.assertEqual(plan_args.shard_plan_sha256, plan_sha)
        self.assertEqual(plan_args.runner_sha256, runner_sha)
        self.assertEqual(plan_args.cpu, 7)
        run_args = parser.parse_args([
            "run",
            "--plan", "/synthetic/plan.json",
            "--execute",
            "--shard-plan-sha256", plan_sha,
            "--runner-sha256", runner_sha,
            "--cpu", "7",
        ])
        self.assertTrue(run_args.execute)
        self.assertEqual(run_args.shard_plan_sha256, plan_sha)
        self.assertEqual(run_args.runner_sha256, runner_sha)
        self.assertEqual(run_args.cpu, 7)
        defaults = parser.parse_args([
            "plan",
            "--shard-plan", "/synthetic/plan.json",
            "--output-dir", "/synthetic/out",
            "--run-dir", "/synthetic/run",
        ])
        self.assertEqual(defaults.cpu, 0)
        self.assertIsNone(defaults.shard_plan_sha256)
        self.assertIsNone(defaults.runner_sha256)

    def test_d_contract_has_seven_d_chromosomes_but_cohort_stays_1964(self) -> None:
        contract = combine.production_contract(IDS, ("D",))
        self.assertEqual(contract.individuals, 1964)
        self.assertEqual(contract.subgenomes, ("D",))
        self.assertEqual(contract.chromosomes, tuple(f"chr{number}D" for number in range(1, 8)))
        with self.assertRaises(combine.CombineError):
            combine.CombineContract(
                1964,
                IDS,
                chromosomes=tuple(f"chr{number}A" for number in range(1, 8)),
                subgenomes=("D",),
            )


class PlanBuilderTests(unittest.TestCase):
    def _build(self, **overrides: object) -> dict:
        summary = {
            "path": str(sh.PLANS_BASE / "fixture_plan" / "plan.json"),
            "sha256": "a" * 64,
            "target": "all",
            "job_count": 42,
            "chromosomes": list(combine.CHROMOSOMES),
            "selected_subgenomes": list(combine.SUBGENOMES),
            "selected_chromosomes": list(combine.CHROMOSOMES),
            "selected_job_count": 42,
            "parameters_sha256": PARAMETERS.sha256(),
        }
        values: dict = {
            "contract": CONTRACT,
            "parameters": PARAMETERS,
            "shard_plan_summary": summary,
            "shards": _snapshots(),
            "cohort_ids_path": cp_input.OUTPUT_BASE / "chr1A" / "lr.ids",
            "cohort_ids_sha256": "b" * 64,
            "cohort_ids_source_path": combine.RUN_ROOT / "_synthetic_cohort_ids.tsv",
            "cohort_ids_source_sha256": "c" * 64,
            "environment": _environment(),
            "resources": RESOURCES,
            "plan_dir": combine.PLANS_BASE / "fixture_plan",
            "run_dir": combine.RUNS_BASE / "fixture_run",
            "created_utc": "2026-12-21T00:00:00Z",
        }
        values.update(overrides)
        return combine.build_combine_plan(**values)

    def test_plan_is_deterministic_seven_roots_no_C_and_keeps_1964_by_1964(self) -> None:
        first = self._build()
        second = self._build()
        self.assertEqual(combine._json_bytes(first), combine._json_bytes(second))
        self.assertEqual(first["semantics"]["rows_and_columns_preserved"], [1964, 1964])
        self.assertEqual(first["semantics"]["five_files_concatenated_and_hashed_independently_per_chromosome"], True)
        self.assertFalse(first["semantics"]["legacy_24_c_used"])
        self.assertFalse(first["semantics"]["complete_genome_flag_C_used"])
        self.assertEqual(first["target_subgenomes"], list(combine.SUBGENOMES))
        self.assertEqual(first["shard_plan"]["job_count"], 42)
        self.assertIn("not a clustering K", first["cp_region_chunks"]["meaning"])
        self.assertTrue(first["execution_gate"]["plan_does_not_execute"])
        self.assertEqual(list(first["subgenomes"]), list(combine.SUBGENOMES))
        for subgenome in combine.SUBGENOMES:
            sub = first["subgenomes"][subgenome]
            self.assertEqual(len(sub["chromosomes"]), 7)
            self.assertEqual(len(sub["merge"]), 7)
            self.assertEqual(len(sub["combine"]["roots"]), 7)
            self.assertEqual(len(sub["combine"]["argv"]), 11)
            self.assertEqual(sub["combine"]["argv"][0], str(cp_input.CP_BIN))
            self.assertEqual(sub["combine"]["argv"][1], "combine")
            self.assertEqual(sub["combine"]["argv"][2], "-o")
            self.assertEqual(sub["combine"]["argv"][3], sub["combine"]["output_prefix"])
            self.assertNotIn("-C", sub["combine"]["argv"])
            self.assertNotIn("-C", sub["combine"]["command"])
            self.assertNotIn("-k", sub["combine"]["argv"])
            for record in sub["merge"]:
                self.assertEqual(set(record["files"]), set(combine.COMBINE_INPUT_SUFFIXES))
                self.assertEqual(record["rows"], 1964)
                self.assertEqual(record["columns"], 1964)
                self.assertEqual(len(record["shards"]), 2)

    def test_plan_requires_all_1964_and_rejects_wrong_job_count(self) -> None:
        with self.assertRaises(combine.CombineError):
            self._build(contract=combine.CombineContract(24, IDS[:24]))
        with self.assertRaises(combine.CombineError):
            self._build(shards=_snapshots()[:-1])

    def test_d_only_plan_accepts_d_statuses_from_the_all_21_shard_plan(self) -> None:
        d_contract = combine.production_contract(IDS, ("D",))
        d_summary = {
            "path": str(sh.PLANS_BASE / "fixture_plan" / "plan.json"),
            "sha256": "a" * 64,
            "target": "all",
            "job_count": 42,
            "chromosomes": list(combine.CHROMOSOMES),
            "selected_subgenomes": ["D"],
            "selected_chromosomes": [f"chr{number}D" for number in range(1, 8)],
            "selected_job_count": 14,
            "parameters_sha256": PARAMETERS.sha256(),
        }
        plan = self._build(
            contract=d_contract,
            shards=_snapshots(subgenomes=("D",)),
            shard_plan_summary=d_summary,
        )
        self.assertEqual(plan["target_subgenomes"], ["D"])
        self.assertEqual(plan["target_chromosomes"], [f"chr{number}D" for number in range(1, 8)])
        self.assertEqual(plan["cohort"]["subgenomes"], ["D"])
        self.assertEqual(list(plan["subgenomes"]), ["D"])
        self.assertEqual(plan["shard_plan"]["job_count"], 42)
        self.assertEqual(plan["shard_plan"]["selected_job_count"], 14)
        self.assertEqual(len(plan["shard_plan"]["selected_chromosomes"]), 7)
        d = plan["subgenomes"]["D"]
        self.assertEqual(len(d["merge"]), 7)
        self.assertEqual(len(d["combine"]["roots"]), 7)
        self.assertNotIn("-C", d["combine"]["argv"])
        self.assertTrue(all(item["chromosome"].endswith("D") for item in d["merge"]))
        self.assertTrue(all(
            all(shard["chromosome"].endswith("D") for shard in item["shards"])
            for item in d["merge"]
        ))

    def test_plan_binding_and_single_cpu_are_explicit(self) -> None:
        expected = "a" * 64
        plan = self._build(
            shard_plan_sha256=expected,
            runner_sha256=expected,
            cpu=0,
        )
        binding = plan["sha_binding"]
        self.assertEqual(binding["expected_shard_plan_sha256"], expected)
        self.assertEqual(binding["actual_shard_plan_sha256"], expected)
        self.assertEqual(binding["expected_runner_sha256"], expected)
        self.assertEqual(binding["actual_runner_sha256"], expected)
        self.assertTrue(binding["verified"])
        self.assertEqual(
            binding["runner_sha256_source"],
            "completed_shard_status_runner_sha256",
        )
        self.assertEqual(plan["cpu"], 0)
        self.assertIn("--shard-plan-sha256", plan["driver_argv"])
        self.assertIn("--runner-sha256", plan["driver_argv"])
        self.assertEqual(plan["driver_argv"][plan["driver_argv"].index("--cpu") + 1], "0")
        for subgenome in plan["subgenomes"].values():
            self.assertEqual(sh.command_cpu(subgenome["combine"]["command"]), 0)
        with self.assertRaises(combine.CombineError):
            self._build(
                shard_plan_sha256="0" * 64,
                runner_sha256=expected,
                cpu=0,
            )
        with self.assertRaises(combine.CombineError):
            self._build(
                shard_plan_sha256=expected,
                runner_sha256="0" * 64,
                cpu=0,
            )
        # A scheduler-selected idle core is recorded and used throughout the
        # proposed run, not left as a hidden CPU-0 default.
        with mock.patch.object(
            sh, "validate_cpu", side_effect=lambda value, affinity=None: value
        ):
            one = self._build(
                shard_plan_sha256=expected,
                runner_sha256=expected,
                cpu=1,
            )
        self.assertEqual(one["cpu"], 1)
        self.assertEqual(sh.command_cpu(one["driver_argv"]), 1)
        for subgenome in one["subgenomes"].values():
            self.assertEqual(sh.command_cpu(subgenome["combine"]["command"]), 1)

    def test_fold_parameters_are_accepted_from_recorded_shard_plan(self) -> None:
        fold_parameters = sh.Parameters(
            ne=100.0,
            mutation=0.01,
            region_chunks=10.0,
            seed=20261219,
            fold=True,
        )
        summary = {
            "path": str(sh.PLANS_BASE / "fixture_fold_plan" / "plan.json"),
            "sha256": "a" * 64,
            "target": "all",
            "job_count": 42,
            "chromosomes": list(combine.CHROMOSOMES),
            "selected_subgenomes": list(combine.SUBGENOMES),
            "selected_chromosomes": list(combine.CHROMOSOMES),
            "selected_job_count": 42,
            "parameters_sha256": fold_parameters.sha256(),
        }
        plan = self._build(
            parameters=fold_parameters,
            shards=_snapshots(fold_parameters),
            shard_plan_summary=summary,
        )
        self.assertTrue(plan["parameters"]["fold"])
        self.assertEqual(plan["parameters_sha256"], fold_parameters.sha256())


class ExecutePlanIntegrationTests(unittest.TestCase):
    """In-memory integration coverage with a mocked official fs executable."""

    small_n = 4

    def _fixture(self) -> tuple[dict, combine.CombineSources, str]:
        ids = IDS[: self.small_n]
        chromosomes = tuple(f"chr{number}D" for number in range(1, 8))
        contract = combine.CombineContract(
            self.small_n,
            ids,
            chromosomes=chromosomes,
            subgenomes=("D",),
        )
        shards = []
        for chrom in chromosomes:
            output_dir = sh.OUTPUT_BASE / "runs" / f"fixture_{chrom}_0001-{self.small_n:04d}"
            shards.append(
                combine.ShardSnapshot(
                    tag=f"{chrom}:0001-{self.small_n:04d}",
                    chromosome=chrom,
                    start=1,
                    end=self.small_n,
                    status_file=str(output_dir / "status.json"),
                    status_sha256=_sha(f"{chrom} status"),
                    output_prefix=str(output_dir / "cp"),
                    declared_sha256=tuple(
                        (suffix, _sha(f"{chrom} {suffix}"))
                        for suffix in combine.COMBINE_INPUT_SUFFIXES
                    ),
                    parameters_sha256=PARAMETERS.sha256(),
                    input_provenance_sha256="8" * 64,
                )
            )
        summary = {
            "path": str(sh.PLANS_BASE / "fixture_execution_plan" / "plan.json"),
            "sha256": "a" * 64,
            "target": "all",
            "job_count": 861,
            "chromosomes": list(combine.CHROMOSOMES),
            "selected_subgenomes": ["D"],
            "selected_chromosomes": list(chromosomes),
            "selected_job_count": len(shards),
            "parameters_sha256": PARAMETERS.sha256(),
        }
        environment = _environment()
        with mock.patch.object(combine, "EXPECTED_INDIVIDUALS", self.small_n):
            plan = combine.build_combine_plan(
                contract=contract,
                parameters=PARAMETERS,
                shard_plan_summary=summary,
                shards=shards,
                cohort_ids_path=cp_input.OUTPUT_BASE / "chr1D" / "lr.ids",
                cohort_ids_sha256="b" * 64,
                cohort_ids_source_path=combine.RUN_ROOT / "_synthetic_cohort_ids.tsv",
                cohort_ids_source_sha256="c" * 64,
                environment=environment,
                resources=RESOURCES,
                plan_dir=combine.PLANS_BASE / "fixture_execution_plan",
                run_dir=combine.RUNS_BASE / "fixture_execution_run",
                created_utc="2026-12-21T00:00:00Z",
                shard_plan_sha256="a" * 64,
                runner_sha256="a" * 64,
                cpu=0,
            )
        sources = combine.CombineSources(
            shard_plan_path=sh.PLANS_BASE / "fixture_execution_plan" / "plan.json",
            shard_plan_sha256="a" * 64,
            shard_plan_summary=summary,
            parameters=PARAMETERS,
            contract=contract,
            cohort_ids_path=cp_input.OUTPUT_BASE / "chr1D" / "lr.ids",
            cohort_ids_sha256="b" * 64,
            cohort_ids_source_path=str(combine.RUN_ROOT / "_synthetic_cohort_ids.tsv"),
            cohort_ids_source_sha256="c" * 64,
            snapshots=tuple(shards),
            shard_runner_sha256="a" * 64,
            cp_input_builder_path=environment["cp_input_builder"]["path"],
            cp_input_builder_sha256=environment["cp_input_builder"]["sha256"],
        )
        return plan, sources, combine._json_sha256(plan)

    def _execute_in_memory(
        self,
        plan: dict,
        sources: combine.CombineSources,
        plan_sha: str,
        *,
        preload_output: bool = False,
    ) -> types.SimpleNamespace:
        files: dict[Path, bytes] = {}
        directories: set[Path] = set()
        run_calls: list[list[str]] = []
        created_directories: list[Path] = []
        ids = sources.contract.ids
        if preload_output:
            files[Path(plan["subgenomes"]["D"]["combine"]["outputs"]["chunkcounts.out"])] = b"existing\n"

        def fake_lexists(value: object) -> bool:
            path = Path(value)
            return path in files or path in directories

        def fake_create(path: Path, base: Path, label: str) -> Path:
            target = Path(path)
            if target in files or target in directories:
                raise combine.CombineError(f"{label} already exists")
            created_directories.append(target)
            directories.add(target)
            return target

        def fake_write_bytes(path: Path, data: bytes, label: str) -> str:
            files[Path(path)] = data
            return hashlib.sha256(data).hexdigest()

        def fake_write_json(path: Path, value: object, label: str) -> str:
            data = combine._json_bytes(value, pretty=True)
            return fake_write_bytes(path, data, label)

        def fake_open_exclusive(path: Path, label: str) -> io.BytesIO:
            return io.BytesIO()

        def fake_open_input(path: Path, label: str) -> io.BytesIO:
            return io.BytesIO(files[Path(path)])

        def fake_read_bytes(path: Path, label: str) -> bytes:
            target = Path(path)
            if target not in files:
                raise combine.CombineError(f"missing virtual file: {target}")
            return files[target]

        def fake_merge(
            source_generator: object,
            *,
            ids: tuple[str, ...],
            suffix: str,
            region_column: bool,
            output: object,
        ) -> combine.MatrixMergeResult:
            return combine.MatrixMergeResult(
                suffix=suffix,
                sha256=_sha(f"merged {suffix}"),
                bytes=1,
                rows=len(ids),
                donor_columns=len(ids),
                source_count=1,
                region_counts=(2.0,) * len(ids) if region_column else None,
            )

        def combined_bytes(suffix: str) -> bytes:
            region = suffix in combine.REGION_SUFFIXES
            raw = b"#Cfactor 3.5\n" if suffix == "chunkcounts.out" else b""
            raw += combine._matrix_header(ids, region)
            for row_index, row_id in enumerate(ids):
                cells = [
                    "1" if column_index == row_index else "0"
                    for column_index in range(len(ids))
                ]
                prefix = f"{row_id} 14 " if region else f"{row_id} "
                raw += (prefix + " ".join(cells) + "\n").encode("utf-8")
            return raw

        def fake_run_command(
            command: list[str],
            *,
            output_dir: Path,
            log_path: Path,
            timeout_seconds: float,
            min_free_bytes: int,
            max_address_space_bytes: int | None,
        ) -> dict:
            run_calls.append(list(command))
            prefix = command[command.index("-o") + 1]
            for suffix in combine.COMBINE_INPUT_SUFFIXES:
                files[Path(prefix + "." + suffix)] = combined_bytes(suffix)
            log = (
                "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:01.00\n"
                "Maximum resident set size (kbytes): 1000\n"
                "Exit status: 0\n"
                f"Successfully summed 7 file root(s) containing {len(ids)} individuals, "
                f"to new file root {prefix}\n"
                f"Successfully written chunkcounts file {prefix}.chunkcounts.out with c value 3.5\n"
                'When using these files with fineSTRUCTURE there is now no need to specify "c".\n'
                "ChromoCombine completed successfully.\n"
            )
            files[Path(log_path)] = log.encode("utf-8")
            return {
                "exit_code": 0,
                "timed_out": False,
                "disk_reserve_hit": False,
                "launch_skipped": False,
                "launch_error": None,
            }

        error: Exception | None = None
        result: dict | None = None
        with (
            mock.patch.multiple(
                combine,
                EXPECTED_INDIVIDUALS=self.small_n,
                _create_new_directory=fake_create,
                _require_owned_file=lambda path, label: None,
                _open_exclusive=fake_open_exclusive,
                _write_bytes_exclusive=fake_write_bytes,
                _write_json_exclusive=fake_write_json,
                _open_input_stream=fake_open_input,
                _read_bytes=fake_read_bytes,
                _run_command=fake_run_command,
                merge_matrix_streams=fake_merge,
            ),
            mock.patch.object(combine.os.path, "lexists", side_effect=fake_lexists),
            mock.patch.object(
                combine.shutil,
                "disk_usage",
                return_value=types.SimpleNamespace(free=10**18),
            ),
        ):
            try:
                result = combine.execute_plan(
                    plan,
                    plan_sha,
                    sources,
                    preflight_reproduced=True,
                )
            except Exception as exc:
                error = exc
        return types.SimpleNamespace(
            result=result,
            error=error,
            files=files,
            directories=directories,
            run_calls=run_calls,
            created_directories=created_directories,
        )

    def test_mock_official_fs_runs_execute_plan_to_completion(self) -> None:
        plan, sources, plan_sha = self._fixture()
        outcome = self._execute_in_memory(plan, sources, plan_sha)
        self.assertIsNone(outcome.error)
        self.assertEqual(outcome.result["status"], "complete")
        self.assertEqual(len(outcome.run_calls), 1)
        command = outcome.run_calls[0]
        self.assertEqual(sh.command_cpu(command), 0)
        self.assertNotIn("-C", command)
        self.assertEqual(
            command[command.index("-o") + 1],
            plan["subgenomes"]["D"]["combine"]["output_prefix"],
        )
        status_path = Path(plan["run_dir"]) / "status.json"
        status = json.loads(outcome.files[status_path].decode("utf-8"))
        self.assertEqual(status["status"], "complete")
        self.assertTrue(status["validated"])
        self.assertEqual(status["sha_binding"], plan["sha_binding"])
        self.assertEqual(status["cpu"], 0)
        self.assertEqual(status["shard_plan"]["job_count"], 861)
        self.assertEqual(status["plan_sha256"], plan_sha)

    def test_execute_plan_rejects_approved_plan_or_runner_hash_drift(self) -> None:
        plan, sources, plan_sha = self._fixture()
        cases = (
            ("shard_plan_sha256", "actual shard-plan"),
            ("shard_runner_sha256", "actual runner"),
        )
        for field, expected_fragment in cases:
            with self.subTest(field=field):
                drifted = dataclasses.replace(sources, **{field: "f" * 64})
                outcome = self._execute_in_memory(plan, drifted, plan_sha)
                self.assertIsNotNone(outcome.error)
                self.assertIn(expected_fragment, str(outcome.error))
                self.assertEqual(outcome.created_directories, [])
                self.assertEqual(outcome.run_calls, [])

    def test_execute_plan_refuses_existing_output_before_official_fs(self) -> None:
        plan, sources, plan_sha = self._fixture()
        outcome = self._execute_in_memory(
            plan,
            sources,
            plan_sha,
            preload_output=True,
        )
        self.assertIsNotNone(outcome.error)
        self.assertIn("already exists", str(outcome.error))
        self.assertEqual(outcome.run_calls, [])
        status_path = Path(plan["run_dir"]) / "status.json"
        status = json.loads(outcome.files[status_path].decode("utf-8"))
        self.assertEqual(status["status"], "failed")
        self.assertFalse(status["validated"])
        self.assertEqual(status["sha_binding"], plan["sha_binding"])
        self.assertEqual(status["cpu"], 0)


class CliGateTests(unittest.TestCase):
    def test_run_without_execute_reads_nothing_and_does_not_launch(self) -> None:
        missing = combine.PLANS_BASE / "definitely-not-a-real-plan" / "plan.json"
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            result = combine.main(["run", "--plan", str(missing)])
        self.assertEqual(result, 1)
        self.assertIn("--execute", stderr.getvalue())

    def test_plan_requires_explicit_sha_bindings_before_path_checks(self) -> None:
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            result = combine.main([
                "plan",
                "--shard-plan", "/synthetic/plan.json",
                "--output-dir", "/synthetic/out",
                "--run-dir", "/synthetic/run",
            ])
        self.assertEqual(result, 1)
        message = stderr.getvalue()
        self.assertIn("--shard-plan-sha256", message)
        self.assertIn("--runner-sha256", message)

    def test_run_execute_requires_explicit_sha_bindings_before_reading(self) -> None:
        missing = combine.PLANS_BASE / "definitely-not-a-real-plan" / "plan.json"
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            result = combine.main([
                "run",
                "--plan", str(missing),
                "--execute",
            ])
        self.assertEqual(result, 1)
        message = stderr.getvalue()
        self.assertIn("--shard-plan-sha256", message)
        self.assertIn("--runner-sha256", message)


if __name__ == "__main__":
    unittest.main()
