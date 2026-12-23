#!/usr/bin/env python3
"""Synthetic tests for lr1964_cp_shard, including full-size disk round trips.

Most tests are in-memory.  The full-size write/load tests deliberately create
exclusive new directories under the shared 57run_wheat_lr1964 root and leave
them in place; they create no CP/Beagle process and do not touch cp_input_v1.
Run single-core with the stats Python:

  taskset -c 0 env PYTHONDONTWRITEBYTECODE=1 \
    /data/home/tusr1/miniconda3/envs/stats/bin/python -B \
    /data/home/tusr1/git/script/scripts/wheat_panel/test_lr1964_cp_shard.py
"""
from __future__ import annotations

import contextlib
import gzip
import io
import json
import os
import sys
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import lr1964_cp_input as lr  # noqa: E402
import lr1964_cp_shard as sh  # noqa: E402


IDS = tuple(f"LR{i:04d}" for i in range(1, lr.EXPECTED_SAMPLES + 1))
FULL_SELECTED_MARKERS = 4175
SAMPLE_INPUT_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cp_input_v2/chr6D"
)
SAMPLE_OUTPUT_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cp_shard_v1/runs/chr6D/test"
)
REAL_DENSE_1_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cp_shard_v1/probe/chr6D/"
    "4d6a9a2ea4af-foldprobe/dense_1-1"
)


def parameters(**overrides) -> sh.Parameters:
    values = {
        "ne": 100.0,
        "mutation": 0.01,
        "region_chunks": 100.0,
        "seed": 20261219,
        "fold": False,
    }
    values.update(overrides)
    return sh.Parameters(**values)


def summary_fixture() -> dict:
    return {
        "schema": lr.SCHEMA,
        "chromosome": "chr6D",
        "status": "prepared_not_run",
        "counts": {
            "individuals": 1964,
            "haplotypes_in_phase": 3928,
            "selected_markers": 5,
        },
        "layout": {
            "individuals": 1964,
            "haplotypes": 3928,
            "phase_header_first_line": 3928,
            "phase_header_second_line": 5,
            "phase_rows": 3928,
        },
        "cohort": {
            "n_ids": 1964,
            "phase_sample_order_matches_cohort": True,
            "ids_population_field": lr.ID_POP_DESCRIPTION,
            "ids_include_field": "1",
        },
        "cp_mode": {
            "mode": "all-versus-all",
            "diploid": True,
            "haploid_flag": False,
            "all_vs_all_flag": "-a",
            "haps_per_individual": 2,
            "donor_individuals_per_recipient": 1963,
            "donor_haplotypes_per_recipient": 3926,
            "self_exclusion_runtime_verified": False,
        },
        "output_files": list(lr.OUTPUT_FILENAMES),
        "output_sha256": {name: "0" * 64 for name in lr.DATA_FILENAMES},
    }


def ids_text(ids: tuple[str, ...]) -> str:
    return "".join(f"{iid}\t{iid}\t1\n" for iid in ids)


def log_fixture(
    *,
    argv: list[str],
    start: int = 1,
    end: int = 3,
    recipient_ids: tuple[str, ...] = ("S1", "S2", "S3"),
    include_haploid: bool = False,
    include_fold_line: bool = False,
) -> str:
    lines = ["Running in cp mode", *argv[1:], "Assigning parameters from command line"]
    lines.append("Will condition each individual on every other individual...")
    if include_fold_line:
        lines.append(
            "Using exact block-fold (-fold, Ustar=24): synthetic fold log line"
        )
    if include_haploid:
        lines.append("Assuming all inds are haploid....")
    lines.extend(
        [
            " Number of EM-runs = 0",
            " Number of samples = 0",
            " N_e value = 100.000000",
            " Region size = 100.000000",
            " Global mutation value = 0.010000",
            " num donor pops = 1964",
            f" Using individuals [{start} - {end}] as recipients",
        ]
    )
    for offset, name in enumerate(recipient_ids):
        lines.append(
            f"Processing Recipient number {start + offset}, named {name}"
        )
    lines.append("ChromoPainter completed successfully.")
    return "\n".join(lines) + "\n"


def matrix_text(
    donors: tuple[str, ...],
    recipients: tuple[str, ...],
    *,
    extra_column: str | None = None,
    self_values: dict[str, str] | None = None,
) -> str:
    header = ["Recipient"]
    if extra_column is not None:
        header.append(extra_column)
    header.extend(donors)
    lines = [" ".join(header)]
    for recipient in recipients:
        own_value = (self_values or {}).get(recipient, "0")
        values = [own_value if donor == recipient else "2.5" for donor in donors]
        prefix = ["0"] if extra_column is not None else []
        lines.append(" ".join([recipient, *prefix, *values]))
    return "\n".join(lines) + "\n"


def empar_text(
    recipients: tuple[str, ...],
    *,
    rows_per_recipient: int = 1,
    nlls: tuple[float, float] = (-1.5, -2.5),
    ne: str = "100.0000000000",
    mutation: str = "0.0100000000",
) -> str:
    lines = []
    for recipient in recipients:
        lines.append(f"EMPAR for {recipient}")
        for iteration in range(rows_per_recipient):
            lines.append(
                f"{iteration} {nlls[0]:.10f} {nlls[1]:.10f} "
                f"{ne} {mutation}"
            )
    return "\n".join(lines) + "\n"


def empar_records(
    recipients: tuple[str, ...],
    *,
    nlls: tuple[float, float] = (-1.5, -2.5),
) -> list[dict]:
    return [
        {
            "recipient": recipient,
            "iteration": 0,
            "haplotype_log_likelihoods": [float(nlls[0]), float(nlls[1])],
            "log_likelihood_sum": float(nlls[0] + nlls[1]),
            "ne": 100.0,
            "mutation": 0.01,
        }
        for recipient in recipients
    ]


def cp_output_texts(
    donors: tuple[str, ...],
    recipients: tuple[str, ...],
) -> dict[str, str]:
    texts = {}
    for name in sh.CP_TEXT_SUFFIXES:
        if name.startswith("region") or name.startswith("regionsquared"):
            texts[name] = matrix_text(
                donors, recipients, extra_column="num.regions"
            )
        elif name == "EMprobs.out":
            texts[name] = empar_text(recipients)
        else:
            texts[name] = matrix_text(donors, recipients)
    return texts


def probe_resources() -> sh.ResourceOptions:
    return sh.ResourceOptions(
        timeout_seconds=sh.PROBE_TIMEOUT_SECONDS,
        max_address_space_bytes=sh.PROBE_MAX_ADDRESS_SPACE_BYTES,
    )


def make_exclusive_test_root(label: str) -> Path:
    lr._require_owned_real_directory(lr.RUN_ROOT, "run root")
    for attempt in range(32):
        candidate = lr.RUN_ROOT / (
            f"cp_input_v2_test_{label}_{os.getpid()}_"
            f"{time.time_ns()}_{attempt}"
        )
        if os.path.lexists(candidate):
            continue
        try:
            candidate.mkdir(mode=0o700)
        except FileExistsError:
            continue
        if candidate.is_symlink() or candidate.resolve(strict=True) != candidate:
            raise RuntimeError(f"Test root is not a real path: {candidate}")
        return candidate
    raise RuntimeError("Could not create a unique test directory")


_FULL_PREPARED: lr.PreparedInput | None = None


def full_1964_prepared() -> lr.PreparedInput:
    """Build the 1964 x 3928 x 4175 synthetic panel once per test process."""
    global _FULL_PREPARED
    if _FULL_PREPARED is not None:
        return _FULL_PREPARED
    n_sites = FULL_SELECTED_MARKERS
    positions = tuple(
        1_000_000 + (index - 1) * 500_001
        for index in range(1, n_sites + 1)
    )
    map_text = "".join(
        f"chr6D\tM{index}\t{index / 10.0:.1f}\t{positions[index - 1]}\n"
        for index in range(1, n_sites + 1)
    )
    header = (
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Dosage\">\n"
        + "\t".join(
            [
                "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
                "INFO", "FORMAT", *IDS,
            ]
        )
        + "\n"
    )
    base_calls = ["0|0:0.0"] * len(IDS)
    base_text = "\t".join(base_calls)
    site1_calls = list(base_calls)
    site1_calls[0] = "1|0:0.5"
    site1_calls[1] = "0|1:0.5"
    site2_calls = ["1|1:1.0"] * len(IDS)
    site2_calls[0] = "0|1:0.5"
    site2_calls[1] = "1|0:0.5"
    last_calls = ["1|1:1.0"] * len(IDS)
    last_calls[0] = "0|1:0.5"
    last_calls[1] = "1|0:0.5"

    def vcf_line(
        index: int,
        ref: str,
        alt: str,
        calls_text: str,
    ) -> str:
        return (
            f"chr6D\t{positions[index - 1]}\tM{index}\t{ref}\t{alt}\t.\t"
            f"PASS\t.\tGT:DS\t{calls_text}\n"
        )

    vcf_io = io.StringIO()
    vcf_io.write(header)
    vcf_io.write(vcf_line(1, "A", "G", "\t".join(site1_calls)))
    vcf_io.write(vcf_line(2, "C", "T", "\t".join(site2_calls)))
    for index in range(3, n_sites):
        vcf_io.write(vcf_line(index, "A", "G", base_text))
    vcf_io.write(
        vcf_line(n_sites, "G", "T", "\t".join(last_calls))
    )
    vcf_io.seek(0)
    prepared = lr.prepare_inputs(
        chrom="chr6D",
        cohort_ids=IDS,
        map_factory=lambda: io.StringIO(map_text),
        vcf_handle=vcf_io,
    )
    if len(prepared.selected) != n_sites:
        raise AssertionError(
            f"Full synthetic grid selected {len(prepared.selected)} markers, "
            f"expected {n_sites}"
        )
    _FULL_PREPARED = prepared
    return prepared


class Lr1964CpShardTests(unittest.TestCase):
    def test_parameters_are_explicit_and_hashes_are_stable(self):
        a = parameters()
        b = parameters(ne=100, mutation=0.010, region_chunks=100, seed=20261219)
        self.assertEqual(a.sha256(), b.sha256())
        self.assertEqual(a.base_sha256(), b.base_sha256())
        self.assertNotEqual(parameters(fold=True).sha256(), a.sha256())
        self.assertEqual(parameters(fold=True).base_sha256(), a.base_sha256())
        self.assertEqual(a.sha256(), sh._json_sha256(a.as_dict()))
        for bad in (
            {"ne": 0},
            {"ne": float("nan")},
            {"mutation": 0},
            {"mutation": 1},
            {"region_chunks": 0},
            {"seed": -1},
            {"seed": True},
            {"fold": 1},
        ):
            with self.assertRaises(sh.ShardError):
                parameters(**bad)

    def test_command_is_diploid_all_vs_all_with_explicit_values(self):
        argv = sh.build_cp_argv(
            "chr6D",
            SAMPLE_INPUT_DIR,
            SAMPLE_OUTPUT_DIR / "cp",
            1,
            1,
            parameters(),
            fold=False,
        )
        self.assertEqual(argv[0], str(lr.CP_BIN))
        self.assertEqual(argv[1], "cp")
        for forbidden in ("-j", "-f", "-fold", "-u"):
            self.assertNotIn(forbidden, argv)
        self.assertEqual(argv[argv.index("-a") + 1 : argv.index("-a") + 3], ["1", "1"])
        self.assertEqual(argv[argv.index("-i") + 1], "0")
        self.assertEqual(argv[argv.index("-n") + 1], "100")
        self.assertEqual(argv[argv.index("-M") + 1], "0.01")
        self.assertEqual(argv[argv.index("-k") + 1], "100")
        self.assertEqual(argv[argv.index("-s") + 1], "0")
        self.assertEqual(argv[argv.index("-S") + 1], "20261219")
        for flag in ("-g", "-t", "-r", "-o"):
            self.assertTrue(argv[argv.index(flag) + 1].startswith("/"))
        self.assertFalse(
            Path(argv[argv.index("-o") + 1]).is_relative_to(SAMPLE_INPUT_DIR)
        )

    def test_fold_is_optional_and_gated(self):
        with mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": True}
        ):
            folded = sh.build_cp_argv(
                "chr6D",
                SAMPLE_INPUT_DIR,
                SAMPLE_OUTPUT_DIR / "cp",
                1,
                1,
                parameters(fold=True),
                fold=True,
            )
        self.assertIn("-fold", folded)
        self.assertNotIn("-foldU", folded)
        with mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": False}
        ):
            with self.assertRaises(sh.ShardError):
                sh.build_cp_argv(
                    "chr6D",
                    SAMPLE_INPUT_DIR,
                    SAMPLE_OUTPUT_DIR / "cp",
                    1,
                    1,
                    parameters(fold=True),
                    fold=True,
                )
        with self.assertRaises(sh.ShardError):
            sh.build_cp_argv(
                "chr6D",
                SAMPLE_INPUT_DIR,
                SAMPLE_OUTPUT_DIR / "cp",
                1,
                1,
                parameters(fold=False),
                fold=True,
            )

    def test_runtime_command_uses_absolute_single_core_prefix(self):
        argv = sh.build_cp_argv(
            "chr6D",
            SAMPLE_INPUT_DIR,
            SAMPLE_OUTPUT_DIR / "cp",
            1,
            1,
            parameters(),
            fold=False,
        )
        command = sh.full_command(argv)
        self.assertEqual(command[0], "/usr/bin/time")
        self.assertEqual(command[1], "-v")
        self.assertEqual(command[2], "/usr/bin/taskset")
        self.assertEqual(command[3:5], ["-c", "0"])
        self.assertEqual(command[5], "/usr/bin/env")
        self.assertIn("OMP_NUM_THREADS=1", command)
        self.assertIn("OPENBLAS_NUM_THREADS=1", command)
        self.assertEqual(command[-len(argv):], argv)

    def test_cpu_validation_and_runtime_command_contract(self):
        argv = sh.build_cp_argv(
            "chr6D",
            SAMPLE_INPUT_DIR,
            SAMPLE_OUTPUT_DIR / "cp",
            1,
            1,
            parameters(fold=False),
            fold=False,
        )
        with mock.patch.object(sh.os, "sched_getaffinity", return_value={0, 5}):
            self.assertEqual(sh.validate_cpu(0), 0)
            self.assertEqual(sh.validate_cpu(5), 5)
            self.assertEqual(sh.validate_cpu(5, affinity={5, 7}), 5)
            for bad_cpu in (-1, 1.5, "1", True):
                with self.assertRaises(sh.ShardError):
                    sh.validate_cpu(bad_cpu)
            with self.assertRaises(sh.ShardError):
                sh.validate_cpu(7)
            with self.assertRaises(sh.ShardError):
                sh.validate_cpu(0, affinity=set())
            with self.assertRaises(sh.ShardError):
                sh.validate_cpu(0, affinity={5})

            default_command = sh.full_command(argv)
            self.assertEqual(default_command[3:5], ["-c", "0"])
            selected_command = sh.full_command(argv, cpu=5)
            self.assertEqual(selected_command[3:5], ["-c", "5"])
            self.assertEqual(selected_command[:4], default_command[:4])
            self.assertEqual(selected_command[5:], default_command[5:])
            self.assertEqual(sh.command_cpu(selected_command), 5)
            self.assertEqual(
                sh.validate_runtime_command(selected_command, argv, cpu=5), 5
            )
            with self.assertRaises(sh.ShardError):
                sh.validate_runtime_command(selected_command, argv, cpu=0)
            with self.assertRaises(sh.ShardError):
                sh.command_cpu(default_command[3:])
        with mock.patch.object(
            sh.os,
            "sched_getaffinity",
            side_effect=OSError("affinity unavailable"),
        ):
            with self.assertRaises(sh.ShardError):
                sh.validate_cpu(0)
        with mock.patch.object(sh.os, "sched_getaffinity", return_value=set()):
            with self.assertRaises(sh.ShardError):
                sh.validate_cpu(0)

    def test_run_and_plan_cpu_cli_contract(self):
        parser = sh._build_parser()
        run_args = parser.parse_args(
            [
                "run", "--chrom", "chr6D", "--start", "1", "--end", "1",
                "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
            ]
        )
        self.assertEqual(run_args.cpu, 0)
        selected_run_args = parser.parse_args(
            [
                "run", "--chrom", "chr6D", "--start", "1", "--end", "1",
                "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
                "--cpu", "5",
            ]
        )
        self.assertEqual(selected_run_args.cpu, 5)
        plan_args = parser.parse_args(
            [
                "plan", "--chrom", "chr6D", "--range-size", "24",
                "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
                "--cpu", "0", "--cpu", "5",
            ]
        )
        self.assertEqual(plan_args.cpu, [0, 5])
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                parser.parse_args(
                    [
                        "run", "--chrom", "chr6D", "--start", "1", "--end", "1",
                        "-n", "100", "-M", "0.01", "-k", "100",
                        "--seed", "20261219", "--cpu", "1.5",
                    ]
                )
            with self.assertRaises(SystemExit):
                parser.parse_args(
                    [
                        "probe", "--chrom", "chr6D",
                        "-n", "100", "-M", "0.01", "-k", "100",
                        "--seed", "20261219", "--cpu", "0",
                    ]
                )
        bad_run_args = parser.parse_args(
            [
                "run", "--chrom", "chr6D", "--start", "1", "--end", "1",
                "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
                "--cpu", "-1",
            ]
        )
        outside_run_args = parser.parse_args(
            [
                "run", "--chrom", "chr6D", "--start", "1", "--end", "1",
                "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
                "--cpu", "7",
            ]
        )
        with mock.patch.object(sh.os, "sched_getaffinity", return_value={0, 5}):
            with self.assertRaises(sh.ShardError):
                sh._execute_cli(bad_run_args)
            with self.assertRaises(sh.ShardError):
                sh._execute_cli(outside_run_args)
        with mock.patch.object(sh.os, "sched_getaffinity", return_value={5}):
            with self.assertRaises(sh.ShardError):
                sh._execute_cli(run_args)
        with mock.patch.object(sh.os, "sched_getaffinity", return_value={0}):
            with self.assertRaises(sh.ShardError):
                sh._execute_cli(plan_args)

        spec = sh.make_spec(
            "cpu-dry-run", "chr6D", 1, 1, parameters(), SAMPLE_OUTPUT_DIR
        )
        with mock.patch.object(
            sh.os, "sched_getaffinity", return_value={0, 5}
        ), mock.patch.object(
            sh, "validate_output_target", return_value=SAMPLE_OUTPUT_DIR
        ):
            payload = sh.dry_run_payload(
                spec,
                binary={"sha256": sh.CP_BINARY_SHA256, "fold_supported": True},
                resources=sh.ResourceOptions(),
                cpu=5,
            )
        self.assertEqual(payload["cpu"], 5)
        self.assertEqual(payload["command"][3:5], ["-c", "5"])
        self.assertEqual(sh.command_cpu(payload["command"]), 5)
        self.assertEqual(
            payload["command_sha256"], sh._json_sha256(payload["command"])
        )
        self.assertEqual(payload["command"][-len(payload["cp_argv"]):], payload["cp_argv"])

    def test_plan_cpu_assignment_is_declared_reproducible_and_validated(self):
        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        resources = sh.ResourceOptions()
        kwargs = {
            "target": "chr6D",
            "chromosomes": ("chr6D",),
            "range_size": 24,
            "parameters": parameters(),
            "binary": binary,
            "resources": resources,
            "provenances": None,
            "dry_run": True,
        }
        with mock.patch.object(sh.os, "sched_getaffinity", return_value={0, 5}):
            plan_a = sh.build_production_plan(cpus=(0, 5), **kwargs)
            plan_b = sh.build_production_plan(cpus=(0, 5), **kwargs)
            default_plan = sh.build_production_plan(**kwargs)
            self.assertEqual(plan_a["cpus"], [0, 5])
            self.assertEqual(default_plan["cpus"], [0])
            self.assertEqual(
                [job["cpu"] for job in plan_a["jobs"]],
                [0, 5] * (plan_a["job_count"] // 2),
            )
            self.assertTrue(all(job["cpu"] == 0 for job in default_plan["jobs"]))
            self.assertEqual(
                [job["command"] for job in plan_a["jobs"]],
                [job["command"] for job in plan_b["jobs"]],
            )
            self.assertEqual(
                plan_a["independent_hashes"]["per_job_command_sha256"],
                plan_b["independent_hashes"]["per_job_command_sha256"],
            )
            for job in plan_a["jobs"]:
                cpu = job["cpu"]
                self.assertEqual(job["command"][3:5], ["-c", str(cpu)])
                self.assertEqual(sh.command_cpu(job["command"]), cpu)
                self.assertEqual(
                    job["command_sha256"], sh._json_sha256(job["command"])
                )
                self.assertEqual(
                    sh.validate_runtime_command(
                        job["command"], job["cp_argv"], cpu=cpu
                    ),
                    cpu,
                )
                wrong_cpu = 5 if cpu == 0 else 0
                with self.assertRaises(sh.ShardError):
                    sh.validate_runtime_command(
                        job["command"], job["cp_argv"], cpu=wrong_cpu
                    )
            for bad_cpus in ((-1,), (True,), (0, 0), (0, 7), ()):
                with self.assertRaises(sh.ShardError):
                    sh.build_production_plan(cpus=bad_cpus, **kwargs)

    def test_production_fold_cli_and_directory_identity(self):
        parser = sh._build_parser()
        run_base = [
            "run", "--chrom", "chr6D", "--start", "1", "--end", "1",
            "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
        ]
        plan_base = [
            "plan", "--chrom", "chr6D", "--range-size", "24",
            "-n", "100", "-M", "0.01", "-k", "100", "--seed", "20261219",
        ]
        dense_run_args = parser.parse_args([*run_base, "--dry-run"])
        self.assertTrue(dense_run_args.dry_run)
        self.assertFalse(dense_run_args.fold)
        fold_run_args = parser.parse_args([*run_base, "--fold", "--dry-run"])
        self.assertTrue(fold_run_args.fold)
        dense_plan_args = parser.parse_args(plan_base)
        self.assertFalse(dense_plan_args.fold)
        fold_plan_args = parser.parse_args([*plan_base, "--fold", "--dry-run"])
        self.assertTrue(fold_plan_args.fold)

        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        with mock.patch.object(
            sh, "load_cp_binary", return_value=binary
        ), mock.patch.object(
            sh, "load_tooling"
        ), mock.patch.object(
            sh, "dry_run_payload", return_value={"status": "dry_run"}
        ) as dense_dry, mock.patch.object(
            sh, "load_cp_input",
            side_effect=AssertionError("dry-run must not load input"),
        ), mock.patch.object(
            sh, "execute_shard",
            side_effect=AssertionError("dry-run must not execute CP"),
        ), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(sh._execute_cli(dense_run_args), 0)
            self.assertFalse(dense_dry.call_args.args[0].parameters.fold)
        with mock.patch.object(
            sh, "load_cp_binary", return_value=binary
        ), mock.patch.object(
            sh, "load_tooling"
        ), mock.patch.object(
            sh, "dry_run_payload", return_value={"status": "dry_run"}
        ) as fold_dry, mock.patch.object(
            sh, "load_cp_input",
            side_effect=AssertionError("dry-run must not load input"),
        ), mock.patch.object(
            sh, "execute_shard",
            side_effect=AssertionError("dry-run must not execute CP"),
        ), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(sh._execute_cli(fold_run_args), 0)
            spec = fold_dry.call_args.args[0]
            self.assertTrue(spec.parameters.fold)
            self.assertTrue(Path(spec.output_dir).name.endswith("-fold"))
        with mock.patch.object(
            sh, "load_cp_binary", return_value=binary
        ), mock.patch.object(
            sh, "load_tooling"
        ), mock.patch.object(
            sh, "build_production_plan", return_value={"jobs": []}
        ) as plan_mock, mock.patch.object(
            sh, "validate_output_target"
        ), mock.patch.object(
            sh, "_plan_preflight_outputs"
        ), mock.patch.object(
            sh, "load_cp_input",
            side_effect=AssertionError("dry-run must not load input"),
        ), mock.patch.object(
            sh, "execute_shard",
            side_effect=AssertionError("dry-run must not execute CP"),
        ), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(sh._execute_cli(fold_plan_args), 0)
            self.assertTrue(
                plan_mock.call_args.kwargs["parameters"].fold
            )
        unsupported = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": False}
        with mock.patch.object(
            sh, "load_cp_binary", return_value=unsupported
        ), mock.patch.object(
            sh, "load_tooling"
        ), mock.patch.object(
            sh, "dry_run_payload"
        ) as unsupported_dry, mock.patch.object(
            sh, "load_cp_input",
            side_effect=AssertionError("dry-run must not load input"),
        ), mock.patch.object(
            sh, "execute_shard",
            side_effect=AssertionError("dry-run must not execute CP"),
        ), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(sh.ShardError):
                sh._execute_cli(fold_run_args)
            self.assertEqual(unsupported_dry.call_count, 0)

        dense = parameters()
        folded = parameters(fold=True)
        dense_shard = sh.default_shard_output_dir("chr6D", 1, 24, dense)
        folded_shard = sh.default_shard_output_dir("chr6D", 1, 24, folded)
        self.assertEqual(
            dense_shard,
            sh.RUNS_BASE / "chr6D" / f"0001-0024__{dense.sha256()[:12]}",
        )
        self.assertEqual(
            folded_shard,
            sh.RUNS_BASE / "chr6D" / f"0001-0024__{folded.sha256()[:12]}-fold",
        )
        self.assertNotEqual(dense_shard, folded_shard)
        dense_plan = sh.default_plan_dir("chr6D", 24, dense)
        folded_plan = sh.default_plan_dir("chr6D", 24, folded)
        self.assertEqual(
            dense_plan,
            sh.PLANS_BASE / f"chr6D__24__{dense.sha256()[:12]}",
        )
        self.assertEqual(
            folded_plan,
            sh.PLANS_BASE / f"chr6D__24__{folded.sha256()[:12]}-fold",
        )
        self.assertNotEqual(dense_plan, folded_plan)

    def test_execute_shard_records_cpu_and_refuses_result_overwrite(self):
        test_root = make_exclusive_test_root("cpu_shard")
        output_dir = test_root / "shard"
        spec = sh.make_spec(
            "cpu-execute", "chr6D", 1, 1, parameters(), output_dir
        )
        prov = sh.InputProvenance(
            chrom="chr6D",
            input_dir=SAMPLE_INPUT_DIR,
            ids=IDS,
            selected_markers=FULL_SELECTED_MARKERS,
            file_sha256={},
            summary_sha256="0" * 64,
            sha256sums_sha256="0" * 64,
            provenance={"chromosome": "chr6D", "stage": "synthetic_no_cp"},
            provenance_sha256="0" * 64,
        )
        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        resources = sh.ResourceOptions()
        runner_sha = sh.inventory.sha256(Path(sh.__file__).resolve())
        metrics = {
            "exit_code": None,
            "timed_out": False,
            "disk_reserve_hit": False,
            "wallclock_seconds": 0.0,
            "disk_free_before_bytes": 0,
            "disk_free_after_bytes": 0,
            "launch_skipped": False,
            "launch_error": "synthetic no-CP test",
        }
        with mock.patch.object(
            sh.os, "sched_getaffinity", return_value={0, 5}
        ), mock.patch.object(
            sh, "OUTPUT_BASE", test_root
        ), mock.patch.object(
            sh, "_run_process", return_value=metrics
        ) as run_mock, mock.patch.object(
            sh.subprocess,
            "Popen",
            side_effect=AssertionError("real CP launch is forbidden in tests"),
        ):
            with self.assertRaisesRegex(sh.ShardError, "synthetic no-CP"):
                sh.execute_shard(
                    spec,
                    prov,
                    binary,
                    resources,
                    runner_sha256=runner_sha,
                    cpu=5,
                )
            status = json.loads(
                (output_dir / "status.json").read_text(encoding="utf-8")
            )
            provenance = json.loads(
                (output_dir / "provenance.json").read_text(encoding="utf-8")
            )
            self.assertEqual(status["status"], "failed")
            self.assertFalse(status["validated"])
            self.assertEqual(status["cpu"], 5)
            self.assertEqual(provenance["cpu"], 5)
            self.assertEqual(status["command"], provenance["command"])
            self.assertEqual(status["command"][3:5], ["-c", "5"])
            self.assertEqual(
                status["command_sha256"],
                sh._json_sha256(status["command"]),
            )
            self.assertEqual(
                status["command"][-len(status["cp_argv"]):],
                status["cp_argv"],
            )
            self.assertEqual(
                sh.validate_runtime_command(
                    status["command"], status["cp_argv"], cpu=5
                ),
                5,
            )
            self.assertEqual(run_mock.call_count, 1)
            self.assertEqual(run_mock.call_args.args[0], status["command"])
            before = (output_dir / "status.json").read_bytes()
            with self.assertRaisesRegex(sh.ShardError, "already exists"):
                sh.execute_shard(
                    spec,
                    prov,
                    binary,
                    resources,
                    runner_sha256=runner_sha,
                    cpu=5,
                )
            self.assertEqual((output_dir / "status.json").read_bytes(), before)
            self.assertEqual(run_mock.call_count, 1)

    def test_execute_shard_fold_requires_and_records_exact_log_line(self):
        test_root = make_exclusive_test_root("fold_shard")
        output_dir = test_root / "fold"
        params = parameters(fold=True)
        spec = sh.make_spec(
            "fold-execute", "chr6D", 1, 1, params, output_dir
        )
        prov = sh.InputProvenance(
            chrom="chr6D",
            input_dir=SAMPLE_INPUT_DIR,
            ids=IDS,
            selected_markers=FULL_SELECTED_MARKERS,
            file_sha256={},
            summary_sha256="0" * 64,
            sha256sums_sha256="0" * 64,
            provenance={
                "chromosome": "chr6D",
                "stage": "synthetic_fold_no_cp",
                "phase": {},
            },
            provenance_sha256="0" * 64,
        )
        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        resources = sh.ResourceOptions()
        runner_sha = sh.inventory.sha256(Path(sh.__file__).resolve())
        recipients = ("LR0001",)
        with mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": True}
        ):
            cp_argv = sh.build_cp_argv(
                "chr6D",
                SAMPLE_INPUT_DIR,
                output_dir / "cp",
                1,
                1,
                params,
                fold=True,
            )
        fold_line = (
            "Using exact block-fold (-fold, Ustar=24): synthetic fold log line"
        )
        log_text = log_fixture(
            argv=cp_argv,
            start=1,
            end=1,
            recipient_ids=recipients,
            include_fold_line=True,
        ) + (
            " Elapsed (wall clock) time (h:mm:ss or m:ss): 0:01.00\n"
            " Maximum resident set size (kbytes): 1024\n"
            " Exit status: 0\n"
        )
        outputs = cp_output_texts(IDS, recipients)
        samples_header = "EM_iter = 0 nsamples = 0\n"

        def fake_run(command, *, output_dir, log_path, resources):
            self.assertEqual(command[-len(cp_argv):], cp_argv)
            log_path.write_text(log_text, encoding="utf-8")
            for suffix, text in outputs.items():
                (output_dir / f"cp.{suffix}").write_text(
                    text, encoding="utf-8"
                )
            with gzip.open(
                output_dir / "cp.samples.out.gz", "wt", encoding="utf-8"
            ) as handle:
                handle.write(samples_header)
            return {
                "exit_code": 0,
                "timed_out": False,
                "disk_reserve_hit": False,
                "wallclock_seconds": 1.0,
                "disk_free_before_bytes": 0,
                "disk_free_after_bytes": 0,
                "launch_skipped": False,
                "launch_error": None,
            }

        with mock.patch.object(
            sh.os, "sched_getaffinity", return_value={0, 5}
        ), mock.patch.object(
            sh, "OUTPUT_BASE", test_root
        ), mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": True}
        ), mock.patch.object(
            sh, "_run_process", side_effect=fake_run
        ) as run_mock, mock.patch.object(
            sh, "verify_inputs_unchanged", return_value=None
        ), mock.patch.object(
            sh.subprocess,
            "Popen",
            side_effect=AssertionError("real CP launch is forbidden in tests"),
        ):
            status = sh.execute_shard(
                spec,
                prov,
                binary,
                resources,
                runner_sha256=runner_sha,
                cpu=5,
            )
        self.assertEqual(run_mock.call_count, 1)
        self.assertEqual(status["status"], "complete")
        self.assertTrue(status["validated"])
        self.assertTrue(status["fold_requested"])
        self.assertTrue(status["fold_used"])
        self.assertTrue(status["fold_runtime_verified"])
        self.assertEqual(status["fold_log_line"], fold_line)
        self.assertTrue(status["checks"]["log"]["fold_line_present"])
        self.assertEqual(status["checks"]["log"]["fold_log_line"], fold_line)
        self.assertTrue(status["checks"]["log"]["fold_runtime_verified"])
        self.assertEqual(status["command"][3:5], ["-c", "5"])
        self.assertIn("-fold", status["cp_argv"])
        self.assertIn("-fold", status["command"])
        persisted = json.loads(
            (output_dir / "status.json").read_text(encoding="utf-8")
        )
        self.assertEqual(persisted["fold_log_line"], fold_line)
        self.assertTrue(persisted["input_unchanged_after_run"])

    def test_ids_require_individual_specific_population_id(self):
        text = ids_text(IDS)
        validated = sh.validate_ids_text(text)
        self.assertEqual(validated, IDS)
        self.assertEqual(len(validated), 1964)
        self.assertTrue(all(line.split("\t")[:2] == [iid, iid] for line, iid in zip(text.splitlines(), IDS)))
        for bad in (
            text.replace("LR0001\tLR0001\t1", "LR0001\tALL\t1"),
            text.replace("LR0001\tLR0001\t1", "LR0001\tLR0002\t1"),
            text.replace("LR0001\tLR0001\t1", "LR0001\tLR0001\t0"),
            text.replace("LR0001\tLR0001\t1", "LR0001\tLR0001"),
        ):
            with self.assertRaises(sh.ShardError):
                sh.validate_ids_text(bad)
        with self.assertRaises(sh.ShardError):
            sh.validate_ids_text("\n".join(text.splitlines()[:-1]) + "\n")
        with self.assertRaises(sh.ShardError):
            sh.validate_ids_text(
                text.replace("LR0002\tLR0002\t1", "LR0001\tLR0001\t1")
            )

    def test_phase_header_proves_3928_rows(self):
        header = [b"3928\n", b"3\n", b"P 100 200 300\n"]
        size = sum(len(line) for line in header) + 3928 * 4
        info = sh.validate_phase_header(header, size, 3)
        self.assertEqual(info["phase_rows"], 3928)
        self.assertEqual(info["phase_header_first_line"], 3928)
        with self.assertRaises(sh.ShardError):
            sh.validate_phase_header(header, size - 1, 3)
        with self.assertRaises(sh.ShardError):
            sh.validate_phase_header([b"3928\n", b"3\n", b"P 100 200 200\n"], size, 3)
        with self.assertRaises(sh.ShardError):
            sh.validate_phase_header([b"3928\n", b"2\n", b"P 100 200\n"], size, 2)

    def test_actual_builder_shape_matches_shard_summary_contract(self):
        prepared = lr.PreparedInput(
            chrom="chr6D",
            cohort_ids=IDS,
            selected=(
                lr.SelectedMarker(0, "M1", "0.0", 100, "A", "G"),
                lr.SelectedMarker(1, "M2", "0.1", 200, "A", "G"),
            ),
            hap_rows=tuple(bytearray(b"00") for _ in range(3928)),
            rec_rates=(0.0, 0.0),
            map_meta={"n_markers": 2},
            site_selection={},
            low_resolution={},
            genetic_length={},
            genotype_meta={},
        )
        summary = prepared.base_summary()
        summary["output_files"] = list(lr.OUTPUT_FILENAMES)
        summary["output_sha256"] = {
            name: "0" * 64 for name in lr.DATA_FILENAMES
        }
        contract = sh.validate_cp_summary(summary, "chr6D")
        self.assertEqual(contract["selected_markers"], 2)
        self.assertEqual(summary["cohort"]["ids_population_field"], lr.ID_POP_DESCRIPTION)
        lines = prepared.ids_bytes().decode("utf-8").splitlines()
        self.assertEqual(len(lines), 1964)
        self.assertTrue(all(line.split("\t")[:2] == [iid, iid] for line, iid in zip(lines, IDS)))
        header = prepared.phase_header_bytes().splitlines()
        self.assertEqual(header[0], b"3928")
        self.assertEqual(header[1], b"2")

    def test_summary_locks_diploid_all_vs_all_1964(self):
        summary = summary_fixture()
        contract = sh.validate_cp_summary(summary, "chr6D")
        self.assertEqual(contract["selected_markers"], 5)
        bad = summary_fixture()
        bad["cp_mode"]["diploid"] = False
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_summary(bad, "chr6D")
        bad = summary_fixture()
        bad["cp_mode"]["haploid_flag"] = True
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_summary(bad, "chr6D")
        bad = summary_fixture()
        bad["cohort"]["ids_population_field"] = "ALL"
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_summary(bad, "chr6D")
        bad = summary_fixture()
        bad["cp_mode"]["donor_individuals_per_recipient"] = 24
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_summary(bad, "chr6D")

    def test_manifest_parser_detects_repeats_and_malformation(self):
        digest = "a" * 64
        parsed = sh.parse_sha256sums(f"{digest}  lr.ids\n{digest}  lr.phase\n")
        self.assertEqual(parsed, {"lr.ids": digest, "lr.phase": digest})
        with self.assertRaises(sh.ShardError):
            sh.parse_sha256sums(f"{digest}  lr.ids\n{digest}  lr.ids\n")
        with self.assertRaises(sh.ShardError):
            sh.parse_sha256sums("not-a-hash  lr.ids\n")

    def test_input_manifest_does_not_require_its_own_hash(self):
        digest = "a" * 64
        actual = {name: digest for name in sh.CP_INPUT_FILE_NAMES}
        manifest = {
            name: digest
            for name in sh.CP_INPUT_FILE_NAMES
            if name != lr.SHA_FILENAME
        }
        sh.validate_input_manifest_hashes(manifest, actual)
        self.assertNotIn(lr.SHA_FILENAME, manifest)
        with self.assertRaises(sh.ShardError):
            sh.validate_input_manifest_hashes(
                {**manifest, lr.SHA_FILENAME: digest}, actual
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_input_manifest_hashes(
                {k: v for k, v in manifest.items() if k != lr.SUMMARY_FILENAME},
                actual,
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_input_manifest_hashes(
                {**manifest, "lr.ids": "b" * 64}, actual
            )

    def test_log_product_checks_and_command_identity(self):
        params = parameters()
        argv = sh.build_cp_argv(
            "chr6D",
            SAMPLE_INPUT_DIR,
            SAMPLE_OUTPUT_DIR / "cp",
            1,
            3,
            params,
            fold=False,
        )
        recipients = ("S1", "S2", "S3")
        text = log_fixture(argv=argv, recipient_ids=recipients)
        result = sh.validate_cp_log(
            text,
            cp_argv=argv,
            parameters=params,
            recipient_ids=recipients,
            start=1,
            end=3,
        )
        self.assertEqual(result["num_donor_pops"], 1964)
        self.assertEqual(result["processing_recipient_rows"], 3)
        self.assertEqual(result["em_runs_printed"], 0)
        self.assertEqual(result["em_runs_executed_at_i0"], 1)
        self.assertEqual(result["samples_printed"], 0)
        self.assertFalse(result["haploid_line_present"])
        self.assertFalse(result["fold_line_present"])
        self.assertFalse(result["fold_runtime_verified"])
        self.assertIsNone(result["fold_log_line"])
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_log(
                text.replace("Using individuals [1 - 3]", "Using individuals [1 - 2]"),
                cp_argv=argv,
                parameters=params,
                recipient_ids=recipients,
                start=1,
                end=3,
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_log(
                log_fixture(argv=argv, recipient_ids=recipients, include_haploid=True),
                cp_argv=argv,
                parameters=params,
                recipient_ids=recipients,
                start=1,
                end=3,
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_log(
                text.replace("N_e value = 100.000000", "N_e value = 101.000000"),
                cp_argv=argv,
                parameters=params,
                recipient_ids=recipients,
                start=1,
                end=3,
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_log(
                text.replace("ChromoPainter completed successfully.", "failed"),
                cp_argv=argv,
                parameters=params,
                recipient_ids=recipients,
                start=1,
                end=3,
            )

    def test_fold_log_evidence_is_required_only_for_fold_runs(self):
        params = parameters(fold=True)
        recipients = ("S1", "S2", "S3")
        with mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": True}
        ):
            argv = sh.build_cp_argv(
                "chr6D",
                SAMPLE_INPUT_DIR,
                SAMPLE_OUTPUT_DIR / "cp",
                1,
                3,
                params,
                fold=True,
            )
        result = sh.validate_cp_log(
            log_fixture(
                argv=argv,
                recipient_ids=recipients,
                include_fold_line=True,
            ),
            cp_argv=argv,
            parameters=params,
            recipient_ids=recipients,
            start=1,
            end=3,
        )
        self.assertTrue(result["fold_line_present"])
        self.assertTrue(result["fold_runtime_verified"])
        self.assertEqual(
            result["fold_log_line"],
            "Using exact block-fold (-fold, Ustar=24): synthetic fold log line",
        )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_log(
                log_fixture(argv=argv, recipient_ids=recipients),
                cp_argv=argv,
                parameters=params,
                recipient_ids=recipients,
                start=1,
                end=3,
            )
        dense_params = parameters()
        dense_argv = sh.build_cp_argv(
            "chr6D",
            SAMPLE_INPUT_DIR,
            SAMPLE_OUTPUT_DIR / "cp",
            1,
            3,
            dense_params,
            fold=False,
        )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_log(
                log_fixture(
                    argv=dense_argv,
                    recipient_ids=recipients,
                    include_fold_line=True,
                ),
                cp_argv=dense_argv,
                parameters=dense_params,
                recipient_ids=recipients,
                start=1,
                end=3,
            )

    def test_empar_has_one_five_field_diploid_row_and_retains_nlls(self):
        recipients = ("S1", "S2")
        result = sh.validate_empar(
            empar_text(recipients),
            recipients,
            parameters=parameters(),
        )
        self.assertEqual(result["empar_headers"], 2)
        self.assertEqual(result["empar_field_count"], 5)
        self.assertEqual(
            result["empar_field_order"],
            ["iteration", "logL_hap1", "logL_hap2", "N_e", "mutation"],
        )
        self.assertEqual(result["empar_iteration_rows_per_recipient"], 1)
        self.assertEqual(result["diploid_haplotypes_per_recipient"], 2)
        self.assertEqual(len(result["log_likelihood_records"]), 2)
        record = result["log_likelihood_records"][0]
        self.assertEqual(record["haplotype_log_likelihoods"], [-1.5, -2.5])
        self.assertEqual(record["log_likelihood_sum"], -4.0)
        self.assertEqual(record["ne"], 100.0)
        self.assertEqual(record["mutation"], 0.01)
        ordered = sh.validate_empar(
            empar_text(recipients, nlls=(-2.5, -1.5)),
            recipients,
            parameters=parameters(),
        )
        self.assertEqual(
            ordered["log_likelihood_records"][0]["haplotype_log_likelihoods"],
            [-2.5, -1.5],
        )
        with self.assertRaises(sh.ShardError):
            sh.validate_empar(
                empar_text(recipients, rows_per_recipient=2),
                recipients,
                parameters=parameters(),
            )

    def test_empar_rejects_four_fields_nan_wrong_parameters_and_order(self):
        recipients = ("S1", "S2")
        four_fields = "EMPAR for S1\n0 -1.5000000000 -2.5000000000 100.0000000000\n"
        with self.assertRaises(sh.ShardError):
            sh.validate_empar(four_fields, ("S1",), parameters=parameters())
        for nlls in (
            (float("nan"), -2.5),
            (-1.5, float("nan")),
            (float("inf"), -2.5),
        ):
            with self.assertRaises(sh.ShardError):
                sh.validate_empar(
                    empar_text(("S1",), nlls=nlls),
                    ("S1",),
                    parameters=parameters(),
                )
        for bad_parameters in (
            empar_text(("S1",), ne="nan"),
            empar_text(("S1",), ne="99.0000000000"),
            empar_text(("S1",), mutation="nan"),
            empar_text(("S1",), mutation="0.0200000000"),
        ):
            with self.assertRaises(sh.ShardError):
                sh.validate_empar(
                    bad_parameters, ("S1",), parameters=parameters()
                )
        with self.assertRaises(sh.ShardError):
            sh.validate_empar(
                empar_text(recipients), tuple(reversed(recipients)), parameters=parameters()
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_empar(
                empar_text(("S1",)).replace(
                    "0 -1.5000000000", "1 -1.5000000000"
                ),
                ("S1",),
                parameters=parameters(),
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_empar(
                empar_text(("S1",)).replace(
                    "0.0100000000", "0.0100000000 0.5"
                ),
                ("S1",),
                parameters=parameters(),
            )

    @unittest.skipUnless(
        REAL_DENSE_1_DIR.is_dir(),
        "real dense_1 probe artifact is absent",
    )
    def test_real_dense_1_five_column_empar_rows_donors_and_log_read_only(self):
        status = json.loads((REAL_DENSE_1_DIR / "status.json").read_text(encoding="utf-8"))
        self.assertEqual(status["status"], "failed")
        self.assertEqual(status["recipient_range"], [1, 1])
        ids = tuple(
            line.split("\t")[0]
            for line in (SAMPLE_INPUT_DIR / "lr.ids").read_text(
                encoding="utf-8"
            ).splitlines()
        )
        self.assertEqual(len(ids), lr.EXPECTED_SAMPLES)
        recipients = (ids[0],)
        parameter_data = status["parameters"]
        params = sh.Parameters(
            ne=parameter_data["ne"],
            mutation=parameter_data["mutation"],
            region_chunks=parameter_data["expected_chunks_per_region"],
            seed=parameter_data["seed"],
            fold=parameter_data["fold"],
        )
        log_text = (REAL_DENSE_1_DIR / "cp.stdout").read_text(encoding="utf-8")
        processing = sh.validate_cp_log(
            log_text,
            cp_argv=status["cp_argv"],
            parameters=params,
            recipient_ids=recipients,
            start=1,
            end=1,
        )
        self.assertEqual(processing["num_donor_pops"], 1964)
        self.assertEqual(processing["processing_recipient_rows"], 1)
        self.assertFalse(processing["haploid_line_present"])
        self.assertFalse(processing["fold_runtime_verified"])
        texts = {
            suffix: (REAL_DENSE_1_DIR / f"cp.{suffix}").read_text(
                encoding="utf-8"
            )
            for suffix in sh.CP_TEXT_SUFFIXES
        }
        with gzip.open(
            REAL_DENSE_1_DIR / "cp.samples.out.gz", "rt", encoding="utf-8"
        ) as samples_handle:
            samples_header = samples_handle.readline()
        self.assertIn("EM_iter = 0", samples_header)
        self.assertIn("nsamples = 0", samples_header)
        checks = sh.validate_cp_outputs(
            texts,
            donor_ids=ids,
            recipient_ids=recipients,
            parameters=params,
            samples_gzip_header=samples_header,
        )
        self.assertEqual(checks["expected_donor_columns"], 1964)
        self.assertEqual(checks["expected_recipient_rows"], 1)
        for name, matrix in checks["matrices"].items():
            if not isinstance(matrix, dict) or "donor_columns" not in matrix:
                continue
            self.assertEqual(matrix["rows"], 1, name)
            self.assertEqual(matrix["donor_columns"], 1964, name)
            self.assertEqual(matrix["self_zero_rows"], 1, name)
        empar = checks["empar"]
        self.assertEqual(empar["empar_field_count"], 5)
        record = empar["log_likelihood_records"][0]
        self.assertEqual(record["recipient"], ids[0])
        self.assertAlmostEqual(
            record["haplotype_log_likelihoods"][0],
            -311.8572418679,
            places=10,
        )
        self.assertAlmostEqual(
            record["haplotype_log_likelihoods"][1],
            -316.9660763035,
            places=10,
        )
        self.assertAlmostEqual(
            record["log_likelihood_sum"], -628.8233181714, places=10
        )

    def test_matrix_checks_header_order_self_exclusion_and_nonnegative(self):
        donors = ("A", "B", "C")
        recipients = ("A", "B")
        text = matrix_text(donors, recipients)
        result = sh.validate_count_matrix(
            text, donors, recipients, label="chunkcounts"
        )
        self.assertEqual(result["rows"], 2)
        self.assertEqual(result["donor_columns"], 3)
        self.assertEqual(result["self_zero_rows"], 2)
        with self.assertRaises(sh.ShardError):
            sh.validate_count_matrix(
                text.replace("A 0 2.5 2.5", "A 1.0 2.5 2.5"),
                donors,
                recipients,
                label="chunkcounts",
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_count_matrix(
                text.replace("A 0 2.5 2.5", "A 0 -1 2.5"),
                donors,
                recipients,
                label="chunkcounts",
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_count_matrix(
                text.replace("B 2.5 0 2.5", "C 2.5 0 2.5"),
                donors,
                recipients,
                label="chunkcounts",
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_count_matrix(
                "Recipient B A C\nA 0 2.5 2.5\nB 2.5 0 2.5\n",
                donors,
                recipients,
                label="chunkcounts",
            )
        region = matrix_text(donors, recipients, extra_column="num.regions")
        region_result = sh.validate_count_matrix(
            region,
            donors,
            recipients,
            label="regionchunkcounts",
            extra_column="num.regions",
        )
        self.assertEqual(region_result["extra_column"], "num.regions")

    def test_full_1964_donor_output_bundle_validation(self):
        recipients = ("LR0001", "LR0002")
        texts = cp_output_texts(IDS, recipients)
        samples = (
            "EM_iter = 0 (N_e = 0), nsamples = 0, N_e_start = 100.000000\n"
        )
        checks = sh.validate_cp_outputs(
            texts,
            donor_ids=IDS,
            recipient_ids=recipients,
            parameters=parameters(),
            samples_gzip_header=samples,
        )
        self.assertEqual(checks["expected_donor_columns"], 1964)
        self.assertEqual(checks["expected_recipient_rows"], 2)
        self.assertEqual(checks["empar"]["empar_headers"], 2)
        self.assertTrue(checks["self_excluded_all_rows"])
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_outputs(
                {
                    **texts,
                    "chunkcounts.out": matrix_text(IDS[:1963], recipients),
                },
                donor_ids=IDS,
                recipient_ids=recipients,
                parameters=parameters(),
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_outputs(
                {
                    **texts,
                    "chunkcounts.out": matrix_text(
                        IDS,
                        recipients,
                        self_values={recipients[0]: "2.5"},
                    ),
                },
                donor_ids=IDS,
                recipient_ids=recipients,
                parameters=parameters(),
            )
        with self.assertRaises(sh.ShardError):
            sh.validate_cp_outputs(
                {
                    **texts,
                    "EMprobs.out": empar_text(recipients, rows_per_recipient=2),
                },
                donor_ids=IDS,
                recipient_ids=recipients,
                parameters=parameters(),
            )

    def test_plan_ranges_are_nonoverlapping_and_use_same_parameters(self):
        ranges = sh.split_ranges(1964, 24)
        self.assertEqual(len(ranges), 82)
        self.assertEqual(ranges[0], (1, 24))
        self.assertEqual(ranges[-1], (1945, 1964))
        numbers = [n for start, end in ranges for n in range(start, end + 1)]
        self.assertEqual(numbers, list(range(1, 1965)))
        self.assertEqual(len(numbers), len(set(numbers)))
        with self.assertRaises(sh.ShardError):
            sh.split_ranges(1964, 1)
        with self.assertRaises(sh.ShardError):
            sh.split_ranges(1964, 1965)

        params = parameters()
        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        resources = sh.ResourceOptions()
        plan = sh.build_production_plan(
            target="chr6D",
            chromosomes=("chr6D",),
            range_size=24,
            parameters=params,
            binary=binary,
            resources=resources,
            provenances=None,
            dry_run=True,
        )
        self.assertEqual(plan["job_count"], 82)
        self.assertEqual(plan["coverage"]["covered_per_chromosome"]["chr6D"], 1964)
        self.assertTrue(plan["coverage"]["non_overlapping"])
        self.assertFalse(plan["combine"]["implemented"])
        self.assertFalse(plan["provenance_verified"])
        self.assertTrue(all(job["status"] == "pending" for job in plan["jobs"]))
        self.assertEqual(
            {job["parameters_sha256"] for job in plan["jobs"]}, {params.sha256()}
        )
        self.assertFalse(plan["fold_requested"])
        self.assertFalse(plan["fold_used"])
        self.assertFalse(plan["fold_runtime_verified"])
        self.assertTrue(all(not job["fold_requested"] for job in plan["jobs"]))
        self.assertTrue(all(not job["fold_used"] for job in plan["jobs"]))
        self.assertTrue(all("-j" not in job["cp_argv"] for job in plan["jobs"]))
        self.assertTrue(all("-fold" not in job["cp_argv"] for job in plan["jobs"]))
        self.assertEqual(len({job["output_dir"] for job in plan["jobs"]}), 82)

        fold_params = parameters(fold=True)
        with mock.patch.object(
            sh.os, "sched_getaffinity", return_value={0, 5}
        ), mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": True}
        ):
            fold_plan = sh.build_production_plan(
                target="chr6D",
                chromosomes=("chr6D",),
                range_size=24,
                parameters=fold_params,
                binary=binary,
                resources=resources,
                provenances=None,
                dry_run=True,
                cpus=(0, 5),
            )
            with self.assertRaises(sh.ShardError):
                sh.build_production_plan(
                    target="chr6D",
                    chromosomes=("chr6D",),
                    range_size=24,
                    parameters=fold_params,
                    binary={**binary, "fold_supported": False},
                    resources=resources,
                    provenances=None,
                    dry_run=True,
                )
        self.assertTrue(fold_plan["fold_requested"])
        self.assertFalse(fold_plan["fold_used"])
        self.assertFalse(fold_plan["fold_runtime_verified"])
        self.assertEqual(fold_plan["cpus"], [0, 5])
        self.assertEqual(
            [job["cpu"] for job in fold_plan["jobs"]],
            [0, 5] * (fold_plan["job_count"] // 2),
        )
        self.assertEqual(
            {job["parameters_sha256"] for job in fold_plan["jobs"]},
            {fold_params.sha256()},
        )
        self.assertTrue(all(job["fold_requested"] for job in fold_plan["jobs"]))
        self.assertTrue(all(not job["fold_used"] for job in fold_plan["jobs"]))
        self.assertTrue(
            all("-fold" in job["cp_argv"] for job in fold_plan["jobs"])
        )
        self.assertTrue(
            all(job["cp_argv"].count("-fold") == 1 for job in fold_plan["jobs"])
        )
        self.assertTrue(
            all("-fold" in job["command"] for job in fold_plan["jobs"])
        )
        self.assertTrue(
            all(Path(job["output_dir"]).name.endswith("-fold") for job in fold_plan["jobs"])
        )
        self.assertTrue(
            all(job["command"][3:5] == ["-c", str(job["cpu"])] for job in fold_plan["jobs"])
        )
        self.assertEqual(len({job["output_dir"] for job in fold_plan["jobs"]}), 82)
        self.assertTrue(
            {job["output_dir"] for job in plan["jobs"]}.isdisjoint(
                {job["output_dir"] for job in fold_plan["jobs"]}
            )
        )
        for target, chromosomes in (
            ("all", ("chr6D",)),
            ("chr6D", ("chr6D", "chr6A")),
            ("not-a-chrom", ("not-a-chrom",)),
            ("chr6D", ("chr6D", "chr6D")),
        ):
            with self.assertRaises(sh.ShardError):
                sh.build_production_plan(
                    target=target,
                    chromosomes=chromosomes,
                    range_size=24,
                    parameters=params,
                    binary=binary,
                    resources=resources,
                    provenances=None,
                    dry_run=True,
                )

    def test_all_chromosome_plan_uses_one_parameter_set(self):
        params = parameters()
        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        plan = sh.build_production_plan(
            target="all",
            chromosomes=tuple(lr.CHROMS),
            range_size=1964,
            parameters=params,
            binary=binary,
            resources=sh.ResourceOptions(),
            provenances=None,
            dry_run=True,
        )
        self.assertEqual(plan["job_count"], 21)
        self.assertEqual(len(plan["chromosomes"]), 21)
        self.assertTrue(plan["combine"]["all_21_chromosomes_in_plan"])
        self.assertEqual(
            {job["parameters_sha256"] for job in plan["jobs"]}, {params.sha256()}
        )

    def test_probe_defaults_are_dense_only_and_fold_is_explicit(self):
        params = parameters()
        root = Path("/tmp/synthetic-probe-root")
        dense = sh._probe_specs("chr6D", params, root, fold=False)
        self.assertEqual([spec.tag for spec in dense], ["dense_1", "dense_3"])
        self.assertEqual([(spec.start, spec.end) for spec in dense], [(1, 1), (1, 3)])
        self.assertTrue(all(not spec.parameters.fold for spec in dense))
        folded = sh._probe_specs("chr6D", params, root, fold=True)
        self.assertEqual(
            [spec.tag for spec in folded],
            ["dense_1", "dense_3", "fold_1", "fold_3"],
        )
        self.assertTrue(all(spec.parameters.fold for spec in folded[2:]))
        self.assertEqual([(spec.start, spec.end) for spec in folded[2:]], [(1, 1), (1, 3)])

    def test_fold_static_preflight_requires_runtime_markers(self):
        present = (
            b"-fold\0-foldU\0"
            b"Using exact block-fold (-fold, Ustar=\0"
            b"ERROR: -fold requires at least 2 loci\0"
        )
        self.assertTrue(sh.binary_supports_fold(present))
        self.assertFalse(sh.binary_supports_fold(b"-fold -foldU"))
        self.assertFalse(
            sh.binary_supports_fold(
                present.replace(b"Using exact block-fold", b"Using fold")
            )
        )

    def test_pinned_fs_static_fold_preflight_is_not_runtime_evidence(self):
        binary = sh.load_cp_binary()
        self.assertEqual(binary["sha256"], sh.CP_BINARY_SHA256)
        self.assertTrue(binary["fold_supported"])
        self.assertFalse(binary["fold_runtime_verified"])
        self.assertIn("-fold", binary["fold_support_check"])

    def test_estimate_uses_measured_one_and_three_recipient_runs(self):
        runs = {
            "dense_1": {
                "status": "complete",
                "validated": True,
                "fold_used": False,
                "wallclock_seconds": 10.0,
                "cp_output_bytes": 2000,
                "max_rss_bytes": 1000,
            },
            "dense_3": {
                "status": "complete",
                "validated": True,
                "fold_used": False,
                "wallclock_seconds": 24.0,
                "cp_output_bytes": 3000,
                "max_rss_bytes": 2000,
            },
        }
        estimate = sh.production_estimate(runs)
        self.assertTrue(estimate["available"])
        self.assertAlmostEqual(estimate["model"]["beta_seconds_per_recipient"], 7.0)
        self.assertAlmostEqual(estimate["model"]["alpha_seconds"], 3.0)
        candidate = {
            row["recipients_per_shard"]: row
            for row in estimate["candidates"]
        }[24]
        self.assertEqual(candidate["n_shards"], 82)
        self.assertAlmostEqual(candidate["estimated_shard_wall_seconds"], 171.0)
        self.assertAlmostEqual(candidate["estimated_full_cohort_wall_seconds"], 82 * 3.0 + 1964 * 7.0)
        self.assertNotIn(1, [row["recipients_per_shard"] for row in estimate["candidates"]])
        self.assertFalse(sh.production_estimate({"dense_1": runs["dense_1"]})["available"])
        for key, replacement in (
            ("status", "failed"),
            ("validated", False),
            ("fold_used", True),
        ):
            bad = {**runs, "dense_1": {**runs["dense_1"], key: replacement}}
            self.assertFalse(sh.production_estimate(bad)["available"])

    def test_fold_comparison_is_optional_and_from_validated_runs(self):
        runs = {
            "dense_1": {
                "status": "complete",
                "validated": True,
                "fold_used": False,
                "fold_runtime_verified": False,
                "wallclock_seconds": 10.0,
                "cp_output_bytes": 2000,
                "max_rss_bytes": 1000,
                "log_likelihood_records": empar_records(("S1",)),
            },
            "dense_3": {
                "status": "complete",
                "validated": True,
                "fold_used": False,
                "fold_runtime_verified": False,
                "wallclock_seconds": 24.0,
                "cp_output_bytes": 3000,
                "max_rss_bytes": 2000,
                "log_likelihood_records": empar_records(("S1", "S2", "S3")),
            },
            "fold_1": {
                "status": "complete",
                "validated": True,
                "fold_used": True,
                "fold_runtime_verified": True,
                "wallclock_seconds": 15.0,
                "cp_output_bytes": 2100,
                "max_rss_bytes": 1100,
                "log_likelihood_records": empar_records(("S1",)),
            },
            "fold_3": {
                "status": "complete",
                "validated": True,
                "fold_used": True,
                "fold_runtime_verified": True,
                "wallclock_seconds": 30.0,
                "cp_output_bytes": 3300,
                "max_rss_bytes": 2200,
                "log_likelihood_records": empar_records(("S1", "S2", "S3")),
            },
        }
        comparison = sh.fold_probe_comparison(runs)
        self.assertTrue(comparison["available"])
        self.assertAlmostEqual(comparison["fold_over_dense_wall_ratio_at_1"], 1.5)
        self.assertAlmostEqual(comparison["fold_over_dense_wall_ratio_at_3"], 1.25)
        self.assertAlmostEqual(comparison["fold_minus_dense_at_3"]["wallclock_seconds"], 6.0)
        prior_row = comparison["log_likelihood_comparison"]["pairs"]["1"]["rows"][0]
        self.assertEqual(
            prior_row["dense_haplotype_log_likelihoods"], [-1.5, -2.5]
        )
        self.assertEqual(
            prior_row["fold_haplotype_log_likelihoods"], [-1.5, -2.5]
        )
        self.assertEqual(prior_row["dense_log_likelihood_sum"], -4.0)
        self.assertEqual(prior_row["fold_log_likelihood_sum"], -4.0)
        self.assertTrue(prior_row["haplotype_matches"])
        self.assertTrue(prior_row["sum_matches"])
        self.assertTrue(comparison["log_likelihood_comparison"]["matches"])
        self.assertAlmostEqual(
            comparison["log_likelihood_comparison"]["pairs"]["3"][
                "max_abs_haplotype_difference"
            ],
            0.0,
        )
        self.assertFalse(
            sh.fold_probe_comparison(
                {key: value for key, value in runs.items() if key != "fold_3"}
            )["available"]
        )
        no_runtime = {
            **runs,
            "fold_1": {**runs["fold_1"], "fold_runtime_verified": False},
        }
        self.assertFalse(sh.fold_probe_comparison(no_runtime)["available"])
        swapped = {
            **runs,
            "fold_1": {
                **runs["fold_1"],
                "log_likelihood_records": empar_records(
                    ("S1",), nlls=(-2.5, -1.5)
                ),
            },
        }
        swapped_comparison = sh.fold_probe_comparison(swapped)
        self.assertFalse(swapped_comparison["available"])
        self.assertFalse(
            swapped_comparison["log_likelihood_comparison"]["matches"]
        )
        self.assertEqual(
            swapped_comparison["log_likelihood_comparison"]["pairs"]["1"][
                "rows"
            ][0]["haplotype_differences_fold_minus_dense"],
            [-1.0, 1.0],
        )
        changed = {
            **runs,
            "fold_1": {
                **runs["fold_1"],
                "log_likelihood_records": empar_records(
                    ("S1",), nlls=(-1.49, -2.5)
                ),
            },
        }
        self.assertFalse(sh.fold_probe_comparison(changed)["available"])
        reversed_recipients = {
            **runs,
            "fold_3": {
                **runs["fold_3"],
                "log_likelihood_records": empar_records(("S3", "S2", "S1")),
            },
        }
        reversed_comparison = sh.fold_probe_comparison(reversed_recipients)
        self.assertFalse(reversed_comparison["available"])
        self.assertFalse(
            reversed_comparison["log_likelihood_comparison"]["available"]
        )
        missing_nlls = {
            **runs,
            "fold_1": {
                **runs["fold_1"],
                "log_likelihood_records": None,
            },
        }
        self.assertFalse(sh.fold_probe_comparison(missing_nlls)["available"])

    def test_probe_job_summary_carries_both_nlls_and_their_sum(self):
        records = empar_records(("S1",))
        summary = sh._probe_job_summary(
            {
                "status": "complete",
                "validated": True,
                "checks": {"empar": {"log_likelihood_records": records}},
            }
        )
        self.assertEqual(summary["log_likelihood_records"], records)
        self.assertEqual(
            summary["log_likelihood_records"][0]["haplotype_log_likelihoods"],
            [-1.5, -2.5],
        )
        self.assertEqual(
            summary["log_likelihood_records"][0]["log_likelihood_sum"], -4.0
        )

    def test_dry_probe_is_dense_by_default_and_fold_requires_support(self):
        params = parameters()
        binary = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": True}
        resources = probe_resources()
        root = sh.PROBES_BASE / "synthetic-dry-probe"
        with mock.patch.object(
            sh, "validate_output_target", side_effect=lambda path, label=None: Path(path)
        ), mock.patch.object(
            sh, "load_cp_binary", return_value={"fold_supported": True}
        ):
            dense = sh.probe_dry_payload(
                "chr6D", params, root, fold=False, binary=binary, resources=resources
            )
            folded = sh.probe_dry_payload(
                "chr6D", params, root, fold=True, binary=binary, resources=resources
            )
        self.assertEqual(len(dense["jobs"]), 2)
        self.assertEqual(len(folded["jobs"]), 4)
        self.assertFalse(any(job["fold_used"] for job in dense["jobs"]))
        self.assertFalse(any(job["fold_used"] for job in folded["jobs"]))
        self.assertTrue(all(job["fold_requested"] for job in folded["jobs"][2:]))
        self.assertFalse(any(job["fold_requested"] for job in folded["jobs"][:2]))
        self.assertFalse(folded["fold_runtime_verified"])
        self.assertEqual(
            folded["resources"], probe_resources().as_dict()
        )
        self.assertFalse(folded["fold_comparison"]["available"])
        unsupported = {"sha256": sh.CP_BINARY_SHA256, "fold_supported": False}
        with mock.patch.object(
            sh, "validate_output_target", side_effect=lambda path, label=None: Path(path)
        ):
            with self.assertRaises(sh.ShardError):
                sh.probe_dry_payload(
                    "chr6D", params, root, fold=True, binary=unsupported, resources=resources
                )

    def test_probe_resources_are_forced_to_1800s_and_8gib(self):
        parser = sh._build_parser()
        base = [
            "probe", "--chrom", "chr6D", "-n", "100", "-M", "0.01",
            "-k", "100", "--seed", "20261219",
        ]
        with contextlib.redirect_stderr(io.StringIO()):
            for extra in (
                ["--timeout-seconds", "60"],
                ["--max-address-space-gib", "16"],
            ):
                with self.assertRaises(SystemExit):
                    parser.parse_args([*base, *extra])
        args = parser.parse_args(base)
        self.assertFalse(hasattr(args, "timeout_seconds"))
        self.assertFalse(hasattr(args, "max_address_space_gib"))
        resources = sh._resources_from_args(args)
        self.assertEqual(resources.timeout_seconds, 1800.0)
        self.assertEqual(resources.max_address_space_bytes, 8 * 1024**3)
        sh.validate_probe_resources(resources)
        for bad in (
            sh.ResourceOptions(),
            sh.ResourceOptions(
                timeout_seconds=1801,
                max_address_space_bytes=8 * 1024**3,
            ),
            sh.ResourceOptions(
                timeout_seconds=1800,
                max_address_space_bytes=7 * 1024**3,
            ),
        ):
            with self.assertRaises(sh.ShardError):
                sh.validate_probe_resources(bad)
        with self.assertRaises(sh.ShardError):
            sh.probe_dry_payload(
                "chr6D",
                parameters(),
                sh.PROBES_BASE / "synthetic-probe-resources",
                fold=False,
                binary={"sha256": sh.CP_BINARY_SHA256, "fold_supported": True},
                resources=sh.ResourceOptions(),
            )

    def test_time_parser_and_resource_monitor_guard(self):
        sample = (
            "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:01.50\n"
            "Maximum resident set size (kbytes): 2048\n"
            "Exit status: 0\n"
        )
        parsed = sh._parse_time_v(sample)
        self.assertAlmostEqual(parsed["wall_seconds_from_time"], 1.5)
        self.assertEqual(parsed["max_rss_bytes"], 2048 * 1024)
        self.assertEqual(parsed["time_exit_status"], 0)

        class FakeProcess:
            pid = 999999
            returncode = None

            def poll(self):
                return self.returncode

        process = FakeProcess()
        no_space = SimpleNamespace(free=10)
        with mock.patch.object(
            sh, "_terminate_process_group",
            side_effect=lambda p: setattr(p, "returncode", -15),
        ), mock.patch.object(
            sh.time, "monotonic", side_effect=[0.0, 1.0, 1.0]
        ), mock.patch.object(
            sh.shutil, "disk_usage", return_value=no_space
        ):
            result = sh._monitor_process(
                process,
                output_dir=Path("/tmp/no-write-monitor-target"),
                timeout_seconds=0.5,
                min_free_bytes=100,
            )
        self.assertTrue(result["timed_out"])
        self.assertFalse(result["disk_reserve_hit"])
        self.assertEqual(result["exit_code"], -15)

        process = FakeProcess()
        with mock.patch.object(
            sh, "_terminate_process_group",
            side_effect=lambda p: setattr(p, "returncode", -9),
        ), mock.patch.object(
            sh.time, "monotonic", side_effect=[0.0, 0.0, 0.0]
        ), mock.patch.object(
            sh.shutil, "disk_usage", return_value=no_space
        ):
            result = sh._monitor_process(
                process,
                output_dir=Path("/tmp/no-write-monitor-target"),
                timeout_seconds=10.0,
                min_free_bytes=100,
            )
        self.assertFalse(result["timed_out"])
        self.assertTrue(result["disk_reserve_hit"])
        self.assertEqual(result["exit_code"], -9)

    def test_dry_payload_skips_input_validation_and_never_runs_cp(self):
        params = parameters()
        spec = sh.make_spec(
            "test",
            "chr6D",
            1,
            1,
            params,
            SAMPLE_OUTPUT_DIR,
        )
        with mock.patch.object(sh, "validate_output_target", return_value=SAMPLE_OUTPUT_DIR):
            payload = sh.dry_run_payload(
                spec,
                binary={"sha256": sh.CP_BINARY_SHA256, "fold_supported": True},
                resources=sh.ResourceOptions(),
            )
        self.assertTrue(payload["dry_run"])
        self.assertFalse(payload["provenance_verified"])
        self.assertEqual(payload["recipient_range"], [1, 1])
        self.assertEqual(payload["status"], "dry_run")
        self.assertFalse(payload["fold_used"])
        self.assertFalse(payload["fold_runtime_verified"])
        self.assertFalse(payload["fold_requested"])
        self.assertNotIn("-j", payload["cp_argv"])
        self.assertNotIn("-fold", payload["cp_argv"])
        self.assertEqual(payload["command"][0], "/usr/bin/time")

    def test_output_roots_are_restricted(self):
        self.assertEqual(sh.PROBES_BASE, sh.OUTPUT_BASE / "probe_v2")
        with self.assertRaises(sh.ShardError):
            sh._require_under_tree(
                sh.PROBES_BASE / "wrong",
                sh.RUNS_BASE,
                "run output",
            )
        with self.assertRaises(sh.ShardError):
            sh._require_under_tree(
                sh.OUTPUT_BASE / "probe" / "chr6D",
                sh.PROBES_BASE,
                "probe output",
            )
        self.assertEqual(
            sh._require_under_tree(
                sh.RUNS_BASE / "chr6D" / "new",
                sh.RUNS_BASE,
                "run output",
            ),
            sh.RUNS_BASE / "chr6D" / "new",
        )
        self.assertEqual(
            sh._require_under_tree(
                sh.PROBES_BASE / "chr6D" / "new",
                sh.PROBES_BASE,
                "probe output",
            ),
            sh.PROBES_BASE / "chr6D" / "new",
        )

    def test_full_1964_recipient_matrix_self_exclusion_is_rowwise(self):
        matrix = matrix_text(IDS, IDS)
        checks = sh.validate_count_matrix(
            matrix,
            IDS,
            IDS,
            label="chunkcounts",
        )
        self.assertEqual(checks["rows"], 1964)
        self.assertEqual(checks["donor_columns"], 1964)
        self.assertEqual(checks["self_zero_rows"], 1964)
        del matrix
        bad = matrix_text(IDS, IDS, self_values={IDS[-1]: "2.5"})
        with self.assertRaises(sh.ShardError):
            sh.validate_count_matrix(bad, IDS, IDS, label="chunkcounts")
        del bad

    def test_full_1964_write_prepared_roundtrips_through_load_cp_input(self):
        prepared = full_1964_prepared()
        self.assertEqual(prepared.n_haplotypes, 3928)
        self.assertEqual(len(prepared.selected), FULL_SELECTED_MARKERS)
        test_root = make_exclusive_test_root("roundtrip")
        cohort_path = test_root / "cohort.ids"
        cohort_text = "".join(f"{iid}\n" for iid in IDS).encode("utf-8")
        with cohort_path.open("xb") as handle:
            handle.write(cohort_text)
        input_records = [
            {
                "role": "cohort_ids",
                "path": str(cohort_path),
                "sha256": sh.inventory.sha256(cohort_path),
                "bytes": len(cohort_text),
            }
        ]
        builder_path = Path(lr.__file__).resolve()
        builder_info = {
            "path": str(builder_path),
            "sha256": sh.inventory.sha256(builder_path),
        }
        out_dir = test_root / "chr6D"
        summary = lr.write_prepared(
            prepared,
            out_dir,
            input_records=input_records,
            builder_info=builder_info,
        )

        phase_lines = (out_dir / "lr.phase").read_bytes().splitlines()
        self.assertEqual(len(phase_lines), 3 + 3928)
        self.assertEqual(phase_lines[0], b"3928")
        self.assertEqual(phase_lines[1], b"4175")
        header_tokens = phase_lines[2].split()
        self.assertEqual(header_tokens[0], b"P")
        self.assertEqual(len(header_tokens), 1 + FULL_SELECTED_MARKERS)
        positions = [int(token) for token in header_tokens[1:]]
        self.assertEqual(
            positions,
            [
                1_000_000 + (index - 1) * 500_001
                for index in range(1, FULL_SELECTED_MARKERS + 1)
            ],
        )
        phase_rows = phase_lines[3:]
        self.assertEqual(len(phase_rows), 3928)
        self.assertTrue(all(len(row) == 4175 for row in phase_rows))
        zero_pad = b"0" * 4172
        expected_first_six = [
            b"10" + b"0" * 4173,
            b"01" + zero_pad + b"1",
            b"01" + zero_pad + b"1",
            b"10" + b"0" * 4173,
            b"01" + zero_pad + b"1",
            b"01" + zero_pad + b"1",
        ]
        self.assertEqual(phase_rows[:6], expected_first_six)
        self.assertEqual(phase_rows[-1], b"01" + zero_pad + b"1")

        ids_lines = (out_dir / "lr.ids").read_text(encoding="utf-8").splitlines()
        self.assertEqual(len(ids_lines), 1964)
        self.assertTrue(
            all(
                line.split("\t") == [iid, iid, "1"]
                for line, iid in zip(ids_lines, IDS)
            )
        )
        self.assertEqual(ids_lines[0], "LR0001\tLR0001\t1")
        self.assertEqual(ids_lines[-1], "LR1964\tLR1964\t1")

        marker_lines = (
            (out_dir / "markers.tsv").read_text(encoding="utf-8").splitlines()
        )
        self.assertEqual(len(marker_lines), 1 + FULL_SELECTED_MARKERS)
        self.assertEqual(marker_lines[0], "chrom\tpos\tid\tref\talt")
        self.assertEqual(marker_lines[1], "chr6D\t1000000\tM1\tA\tG")
        self.assertEqual(marker_lines[2], "chr6D\t1500001\tM2\tC\tT")
        self.assertEqual(
            marker_lines[-1],
            "chr6D\t2088004174\tM4175\tG\tT",
        )
        self.assertEqual(
            [int(line.split("\t")[1]) for line in marker_lines[1:]],
            positions,
        )

        rec_lines = (
            (out_dir / "lr.rec").read_text(encoding="utf-8").splitlines()
        )
        self.assertEqual(len(rec_lines), 1 + FULL_SELECTED_MARKERS)
        self.assertEqual(rec_lines[0], "start.pos recom.rate.perbp")
        self.assertEqual(
            [int(line.split("\t")[0]) for line in rec_lines[1:]],
            positions,
        )

        self.assertEqual(summary["schema"], lr.SCHEMA)
        self.assertEqual(summary["counts"]["selected_markers"], 4175)
        self.assertEqual(summary["layout"]["phase_rows"], 3928)
        self.assertEqual(summary["layout"]["phase_header_second_line"], 4175)
        self.assertEqual(summary["output_dir"], str(out_dir))
        self.assertEqual(summary["builder"], builder_info)
        self.assertIn(
            "0=REF and 1=ALT",
            summary["genotype_checks"]["allele_code_direction"],
        )
        self.assertTrue(summary["genotype_checks"]["phase_pair_order_matches_cohort"])
        self.assertEqual(
            summary["cp_mode"]["donor_individuals_per_recipient"], 1963
        )
        self.assertEqual(
            summary["cp_mode"]["donor_haplotypes_per_recipient"], 3926
        )
        self.assertFalse(summary["cp_mode"]["self_exclusion_runtime_verified"])
        self.assertTrue((out_dir / "summary.json").is_file())
        self.assertTrue((out_dir / "SHA256SUMS").is_file())

        with mock.patch.object(sh, "CP_INPUT_BASE", test_root):
            provenance = sh.load_cp_input("chr6D")
        self.assertEqual(provenance.ids, IDS)
        self.assertEqual(provenance.selected_markers, 4175)
        self.assertEqual(provenance.input_dir, out_dir)
        self.assertEqual(
            provenance.file_sha256["lr.phase"],
            summary["output_sha256"]["lr.phase"],
        )
        self.assertEqual(provenance.provenance["phase"]["phase_rows"], 3928)
        self.assertEqual(provenance.provenance["input_schema"], lr.SCHEMA)
        self.assertEqual(
            provenance.provenance["builder"]["sha256"], builder_info["sha256"]
        )
        self.assertFalse(
            provenance.provenance["self_exclusion_runtime_verified"]
        )
        self.assertTrue(
            provenance.provenance["self_exclusion_runtime_to_be_verified_by_shard"]
        )
        self.assertTrue(
            provenance.provenance["cohort_ids_source"]["rehashed_verified"]
        )
        self.assertEqual(
            provenance.provenance["source_inputs_declared"], input_records
        )

    def test_write_prepared_missing_header_never_publishes_summary(self):
        prepared = full_1964_prepared()
        test_root = make_exclusive_test_root("no-summary")
        out_dir = test_root / "chr6D"
        with mock.patch.object(
            prepared, "phase_header_bytes", return_value=b""
        ):
            with self.assertRaises(lr.InputBuildError) as caught:
                lr.write_prepared(
                    prepared,
                    out_dir,
                    input_records=[],
                    builder_info={},
                )
        self.assertIn("phase header", str(caught.exception))
        self.assertTrue((out_dir / "lr.phase").is_file())
        self.assertTrue((out_dir / "lr.ids").is_file())
        self.assertTrue((out_dir / "lr.rec").is_file())
        self.assertTrue((out_dir / "markers.tsv").is_file())
        self.assertFalse((out_dir / "summary.json").exists())
        self.assertFalse((out_dir / "SHA256SUMS").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
