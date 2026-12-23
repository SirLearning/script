#!/usr/bin/env python3
"""Tests for the R101 LR24 fineSTRUCTURE feasibility harness.

All tests are synthetic except read-only identity checks against the frozen R92
donor file, the installed official fs binary, the pinned R100 source script, the
pinned final R100 summary, and the independent fs_format_probe_v2 output.  No real fineSTRUCTURE run, ChromoPainter call,
genotype read, chr6/7 read, or real output-root write is performed.  Execution
paths are exercised only with a temporary fake fs script under a temporary
directory.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import lr24_fs as fs

MODE = "task-r101-test-mode"
PROBE_V2_CHAIN = (
    Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
    / "56run_wheat_cp_stability"
    / "fs_format_probe_v2"
    / "chains"
    / "A_k5_s4199_kn"
)


def _valid_matrix_lines(cfactor: str = "1.25") -> list[str]:
    lines = [f"#Cfactor {cfactor}", "Recipient " + " ".join(fs.EXPECTED_DONORS)]
    for index, name in enumerate(fs.EXPECTED_DONORS):
        values = ["0" if position == index else "1" for position in range(fs.N_DONORS)]
        lines.append(" ".join([name, *values]))
    return lines


def _matrix_text(lines: list[str]) -> str:
    return "\n".join(lines) + "\n"


def _labels_for_groups(group_count: int) -> dict[str, int]:
    return {
        name: (index // 8) + 1
        for index, name in enumerate(fs.EXPECTED_DONORS)
    } if group_count == 3 else {
        name: (index % group_count) + 1
        for index, name in enumerate(fs.EXPECTED_DONORS)
    }


def _coassign_matrix(labels: dict[str, int]) -> np.ndarray:
    matrix = np.zeros((fs.N_DONORS, fs.N_DONORS), dtype=float)
    for first in range(fs.N_DONORS):
        for second in range(fs.N_DONORS):
            if labels[fs.EXPECTED_DONORS[first]] == labels[fs.EXPECTED_DONORS[second]]:
                matrix[first, second] = 1.0
    return matrix


def _meancoincidence_text(labels: dict[str, int] | None = None) -> str:
    if labels is None:
        labels = _labels_for_groups(3)
    matrix = _coassign_matrix(labels)
    lines = ["coincidence," + ", ".join(fs.EXPECTED_DONORS)]
    for index, name in enumerate(fs.EXPECTED_DONORS):
        lines.append(
            name + "," + ", ".join(f"{matrix[index, column]:.6f}" for column in range(fs.N_DONORS))
        )
    return "\n".join(lines) + "\n"


def _maxstate_text(labels: dict[str, int] | None = None) -> str:
    if labels is None:
        labels = _labels_for_groups(3)
    groups: dict[int, list[str]] = {}
    for name in fs.EXPECTED_DONORS:
        groups.setdefault(labels[name], []).append(name)
    return (
        "<Pop>"
        + "".join("(" + ",".join(groups[key]) + ")" for key in sorted(groups))
        + "</Pop>\n"
    )


def _xml_text(
    *,
    cfactor: float = 1.25,
    burnin: int = 10,
    samples: int = 20,
    thin: int = 5,
    k_counts: dict[int, int] | None = None,
) -> str:
    if k_counts is None:
        k_counts = {3: 4}
    lines = [
        "<?xml version='1.0' encoding='UTF-8'?>",
        "<outputFile>",
        "<header>",
        f"<inflation>{cfactor}</inflation>",
        f"<burnin>{burnin}</burnin>",
        f"<mcmclength>{samples}</mcmclength>",
        f"<skip>{thin}</skip>",
        "</header>",
    ]
    number = 0
    for k, count in k_counts.items():
        for _ in range(count):
            lines.extend(
                [
                    "<Iteration>",
                    f"<K>{k}</K>",
                    f"<Number>{number}</Number>",
                    "</Iteration>",
                ]
            )
            number += thin
    lines.append("</outputFile>")
    return "\n".join(lines) + "\n"


def _matrix_file_path(root: Path, sg: str, k: int) -> Path:
    return root / "combine" / f"sg{sg}_k{k}" / "combine.chunkcounts.out"


def _status_file_path(root: Path, sg: str, k: int) -> Path:
    return _matrix_file_path(root, sg, k).parent / "status.json"


def _summary_file_path(root: Path) -> Path:
    return root / "summary.json"


def _r100_summary() -> dict:
    return {
        "analysis_step": "R100",
        "status": "COMPLETED",
        "error": None,
        "failed_step": None,
        "formal_all": False,
        "old_gate_pass": False,
        "exploratory_primary_k": 5,
        "completed_cp_cells": 45,
        "validated_cp_cells": 45,
        "completed_combines": 9,
        "validated_combines": 9,
        "script": {
            "path": str(fs.R100_SCRIPT),
            "sha256": fs.R100_SCRIPT_SHA256,
        },
        "sg_gates": {
            "A": {
                "parameter_mode": fs.UPSTREAM_MODE,
                "primary_k": fs.PRIMARY_MATRIX_K,
                "old_gate_pass": False,
                "windows_complete": 5,
                "recipients_ge20_by_k": {"5": 11, "10": 2, "20": 0},
            },
            "B": {
                "parameter_mode": fs.UPSTREAM_MODE,
                "primary_k": fs.PRIMARY_MATRIX_K,
                "old_gate_pass": False,
                "windows_complete": 5,
                "recipients_ge20_by_k": {"5": 4, "10": 1, "20": 0},
            },
            "D": {
                "parameter_mode": fs.UPSTREAM_MODE,
                "primary_k": fs.PRIMARY_MATRIX_K,
                "old_gate_pass": False,
                "windows_complete": 5,
                "recipients_ge20_by_k": {"5": 0, "10": 0, "20": 0},
            },
        },
    }


def _load_fixed(root: Path) -> dict:
    summary_path = _summary_file_path(root)
    return fs.load_fixed_matrices(
        combine_root=root / "combine",
        source_root=root,
        r100_summary=summary_path,
        r100_summary_sha256=hashlib.sha256(summary_path.read_bytes()).hexdigest(),
    )


def _r100_status(
    root: Path,
    sg: str,
    k: int,
    matrix_path: Path,
    *,
    matrix_sha: str | None = None,
    matrix_bytes: int | None = None,
) -> dict:
    if matrix_sha is None:
        matrix_sha = hashlib.sha256(matrix_path.read_bytes()).hexdigest()
    if matrix_bytes is None:
        matrix_bytes = matrix_path.stat().st_size
    work_dir = matrix_path.parent
    return {
        "format": "wheat_cp_lr24_c_v1_combine",
        "analysis_step": "R100",
        "kind": "combine",
        "combine_id": f"sg{sg}_k{k}",
        "sg": sg,
        "k": k,
        "validated": True,
        "status": "VALIDATED",
        "runner_sha256": fs.R100_SCRIPT_SHA256,
        "parameter_mode": fs.UPSTREAM_MODE,
        "primary_k": fs.PRIMARY_MATRIX_K,
        "stage_root": str(root),
        "work_dir": str(work_dir),
        "prefix": str(work_dir / "combine"),
        "output_files": [
            {
                "name": "combine.chunkcounts.out",
                "path": str(matrix_path),
                "sha256": matrix_sha,
                "bytes": matrix_bytes,
            }
        ],
    }


def _make_source_root(
    directory: Path,
    text: str | None = None,
    *,
    skip_matrix: tuple[str, int] | None = None,
    skip_status: tuple[str, int] | None = None,
    symlink_matrix_to: tuple[str, int] | None = None,
) -> Path:
    root = directory / "lr24_c_v1"
    root.mkdir()
    content = text if text is not None else _matrix_text(_valid_matrix_lines())
    for sg in fs.SG_ORDER:
        for k in fs.K_VALUES:
            key = (sg, k)
            matrix_path = _matrix_file_path(root, sg, k)
            matrix_path.parent.mkdir(parents=True)
            if key == skip_matrix:
                matrix_sha = "0" * 64
                matrix_bytes = 0
            else:
                matrix_path.write_text(content)
                matrix_sha = hashlib.sha256(matrix_path.read_bytes()).hexdigest()
                matrix_bytes = matrix_path.stat().st_size
            if key != skip_status:
                status = _r100_status(
                    root,
                    sg,
                    k,
                    matrix_path,
                    matrix_sha=matrix_sha,
                    matrix_bytes=matrix_bytes,
                )
                _status_file_path(root, sg, k).write_text(
                    json.dumps(status, indent=2) + "\n"
                )
    if symlink_matrix_to is not None:
        if skip_matrix is None:
            raise ValueError("symlink_matrix_to requires skip_matrix")
        matrix_path = _matrix_file_path(root, *skip_matrix)
        target = _matrix_file_path(root, *symlink_matrix_to)
        matrix_path.symlink_to(target)
    _summary_file_path(root).write_text(
        json.dumps(_r100_summary(), indent=2, sort_keys=True) + "\n"
    )
    return root


def _matrix_entries() -> dict[tuple[str, int], fs.MatrixEntry]:
    return {
        (sg, k): fs.MatrixEntry(
            sg=sg,
            k=k,
            path=Path(f"/tmp/{sg}_k{k}.chunkcounts.out"),
            sha256=f"{k:064x}",
            cfactor=1.25,
            row_sums=(23.0,) * fs.N_DONORS,
        )
        for sg in fs.SG_ORDER
        for k in fs.K_VALUES
    }


def _record(
    sg: str,
    k: int,
    seed: int,
    start: str,
    *,
    labels: dict[str, int] | None = None,
    complete: bool = True,
    k_counts: dict[int, int] | None = None,
    iterations: int | None = None,
    representative_k: int | None = None,
) -> fs.ChainRecord:
    if labels is None:
        labels = _labels_for_groups(3)
    if k_counts is None:
        k_counts = {3: 40}
    if iterations is None:
        iterations = sum(k_counts.values())
    if representative_k is None:
        representative_k = len(set(labels.values()))
    return fs.ChainRecord(
        chain_id=f"{sg}_k{k}_s{seed}_{start}",
        sg=sg,
        k=k,
        seed=seed,
        start=start,
        complete=complete,
        error=None if complete else "synthetic failure",
        iterations=iterations,
        k_counts=dict(k_counts),
        labels=dict(labels) if complete else None,
        representative_k=representative_k if complete else None,
        coassign=_coassign_matrix(labels) if complete else None,
    )


def _spec(
    sg: str,
    k: int,
    seed: int,
    start: str,
) -> dict:
    return {
        "chain_id": f"{sg}_k{k}_s{seed}_{start}",
        "sg": sg,
        "k": k,
        "seed": seed,
        "start": start,
        "role": "main" if k == 5 else "sensitivity",
    }


FAKE_FS_TEMPLATE = r'''#!/usr/bin/env python3
import sys
from pathlib import Path

args = sys.argv[1:]
if not args or args[0] != "finestructure":
    raise SystemExit("not finestructure mode")
if len(args) > 1 and args[1] == "-e":
    mode = args[2]
    matrix = Path(args[3])
    matrix_lines = matrix.read_text().splitlines()
    identities = matrix_lines[1].split()[1:]
    out = Path(args[5])
    if mode == "meancoincidence":
        groups = [identities[:8], identities[8:16], identities[16:]]
        lines = ["coincidence," + ", ".join(identities)]
        for first, name in enumerate(identities):
            values = []
            for second in range(len(identities)):
                same = any(name in group and identities[second] in group for group in groups)
                values.append("1" if first == second else ("0.9" if same else "0.05"))
            lines.append(name + "," + ", ".join(values))
        out.write_text("\n".join(lines) + "\n")
    elif mode == "maxstate":
        groups = [identities[:8], identities[8:16], identities[16:]]
        out.write_text(
            "<Pop>" + "".join("(" + ",".join(group) + ")" for group in groups)
            + "</Pop>\n"
        )
    else:
        raise SystemExit("unknown extraction")
    print("FineStructure completed successfully.")
    raise SystemExit(0)

options = {}
positional = []
index = 1
while index < len(args):
    token = args[index]
    if token in ("-x", "-y", "-z", "-s", "-I"):
        options[token] = args[index + 1]
        index += 2
    else:
        positional.append(token)
        index += 1
matrix, out = positional
if options.get("-I") != "n":
    raise SystemExit("missing verified -I n")
matrix = Path(matrix)
out = Path(out)
if not matrix.is_file():
    raise SystemExit("missing input")
identities = matrix.read_text().splitlines()[1].split()[1:]
cfactor = matrix.read_text().splitlines()[0].split()[1]
samples = int(options["-y"])
thin = int(options["-z"])
iteration_lines = [
    "<Iteration>\n<K>3</K>\n<Number>%d</Number>\n</Iteration>\n" % number
    for number in range(0, samples, thin)
]
if samples % thin == 0:
    iteration_lines.append(
        "<Iteration>\n<K>3</K>\n<Number>%d</Number>\n</Iteration>\n" % samples
    )
out.write_text(
    "<outputFile>\n<header>\n"
    + "<inflation>" + cfactor + "</inflation>\n"
    + "<burnin>" + options["-x"] + "</burnin>\n"
    + "<mcmclength>" + options["-y"] + "</mcmclength>\n"
    + "<skip>" + options["-z"] + "</skip>\n"
    + "</header>\n"
    + "".join(iteration_lines)
    + "</outputFile>\n"
)
print("FineStructure completed successfully.")
'''


def _fake_chain_fixture(directory: Path) -> dict:
    root = _make_source_root(directory)
    matrix_set = _load_fixed(root)
    output = directory / "lr24_fs_v1"
    specs = fs.build_chain_specs(
        matrix_set["entries"],
        output_root=output,
        burnin=10,
        samples=20,
        thin=5,
    )
    fake = directory / "fake_fs.py"
    fake.write_text(FAKE_FS_TEMPLATE)
    os.chmod(fake, 0o700)
    spec = specs[0]
    for key in ("chain_argv", "mean_argv", "maxstate_argv"):
        spec[key] = [str(fake), *spec[key][1:]]
    output.mkdir()
    return spec


class MatrixValidationTests(unittest.TestCase):
    def test_valid_matrix(self) -> None:
        parsed = fs.parse_chunkcounts_text(_matrix_text(_valid_matrix_lines()))
        self.assertEqual(parsed["cfactor"], 1.25)
        self.assertEqual(parsed["names"], fs.EXPECTED_DONORS)
        self.assertEqual(parsed["min_row_sum"], 23.0)
        self.assertEqual(parsed["max_row_sum"], 23.0)

    def test_matrix_errors(self) -> None:
        base = _valid_matrix_lines()
        cases: dict[str, list[str]] = {
            "missing_cfactor": base[1:],
            "zero_cfactor": ["#Cfactor 0", *base[1:]],
            "negative_cfactor": ["#Cfactor -1", *base[1:]],
            "nan_cfactor": ["#Cfactor nan", *base[1:]],
            "inf_cfactor": ["#Cfactor inf", *base[1:]],
            "bad_header": [base[0], "Recipients " + " ".join(fs.EXPECTED_DONORS), *base[2:]],
            "short_header": [base[0], "Recipient " + " ".join(fs.EXPECTED_DONORS[:23]), *base[2:]],
            "wrong_order_header": [
                base[0],
                "Recipient " + " ".join(reversed(fs.EXPECTED_DONORS)),
                *base[2:],
            ],
            "wrong_row_order": [*base[:2], base[3], base[2], *base[4:]],
            "nonzero_diagonal": [
                base[0],
                base[1],
                base[2].replace(" 0 ", " 1 ", 1),
                *base[3:],
            ],
            "negative_value": [
                base[0],
                base[1],
                base[2].replace(" 1 ", " -1 ", 1),
                *base[3:],
            ],
            "nonfinite_value": [
                base[0],
                base[1],
                base[2].replace(" 1 ", " nan ", 1),
                *base[3:],
            ],
            "zero_row": [
                base[0],
                base[1],
                base[2],
                " ".join([fs.EXPECTED_DONORS[1]] + ["0"] * fs.N_DONORS),
                *base[4:],
            ],
            "extra_row": [*base, base[-1]],
            "missing_row": base[:-1],
        }
        for label, lines in cases.items():
            with self.subTest(label=label):
                with self.assertRaises(fs.Refusal):
                    fs.parse_chunkcounts_text(_matrix_text(lines))

    def test_fixed_matrix_paths(self) -> None:
        for sg in fs.SG_ORDER:
            for k in fs.K_VALUES:
                expected = (
                    f"/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
                    f"56run_wheat_cp_stability/lr24_c_v1/combine/"
                    f"sg{sg}_k{k}/combine.chunkcounts.out"
                )
                self.assertEqual(str(fs.MATRIX_PATHS[(sg, k)]), expected)
                self.assertEqual(
                    str(fs.MATRIX_STATUS_PATHS[(sg, k)]),
                    str(Path(expected).parent / "status.json"),
                )

    def test_r100_identity(self) -> None:
        identity = fs.verify_r100_script()
        self.assertEqual(identity["sha256"], fs.R100_SCRIPT_SHA256)
        self.assertEqual(fs.R100_SCRIPT_SHA256[:8], "3f9ca485")

    def test_r100_summary_identity_and_failures(self) -> None:
        identity = fs.verify_r100_summary()
        self.assertEqual(identity["sha256"], fs.R100_SUMMARY_SHA256)
        self.assertEqual(fs.R100_SUMMARY_SHA256[:8], "ac26e1ec")
        self.assertFalse(identity["old_gate_pass"])
        self.assertFalse(identity["formal_all"])
        diagnostics = identity["diagnostics"]
        self.assertFalse(diagnostics["old_gate_pass"])
        self.assertEqual(diagnostics["failed_recipient_k_pairs_total"], 198)
        self.assertEqual(diagnostics["recipient_k_checks_total"], 216)
        self.assertEqual(diagnostics["failed_recipient_k_pairs_primary_k5"], 57)
        self.assertEqual(diagnostics["primary_k5_recipient_k_checks_total"], 72)
        self.assertEqual(
            diagnostics["failed_recipient_k_pairs_by_sg"],
            {"A": 59, "B": 67, "D": 72},
        )
        self.assertEqual(
            diagnostics["recipients_failing_20_blocks_by_k"]["A"],
            {"5": 13, "10": 22, "20": 24},
        )

    def test_fixed_matrix_set_valid(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(Path(temporary))
            loaded = _load_fixed(root)
            self.assertEqual(len(loaded["entries"]), 9)
            self.assertEqual(len(loaded["provenance_sha256"]), 64)
            self.assertEqual(loaded["r100_source"]["sha256"], fs.R100_SCRIPT_SHA256)
            self.assertFalse(loaded["upstream"]["fine_grid_threshold_passed"])
            self.assertEqual(loaded["upstream"]["mode"], "conditional_exploratory")
            self.assertEqual(loaded["upstream"]["primary_k"], 5)
            self.assertEqual(loaded["upstream"]["sensitivity_k"], [10, 20])
            entry = loaded["entries"][("A", 5)]
            self.assertEqual(entry.path, _matrix_file_path(root, "A", 5))
            self.assertEqual(
                loaded["provenance"][("A", 5)]["combine_status_path"],
                str(_status_file_path(root, "A", 5)),
            )

    def test_fixed_matrix_set_status_errors(self) -> None:
        cases = {
            "runner_sha": lambda status: status.update(runner_sha256="0" * 64),
            "not_validated": lambda status: status.update(validated=False),
            "failed_status": lambda status: status.update(status="FAILED"),
            "formal_mode": lambda status: status.update(parameter_mode="formal"),
            "primary_k": lambda status: status.update(primary_k=10),
            "stage_root": lambda status: status.update(stage_root="/tmp/other"),
            "work_dir": lambda status: status.update(work_dir="/tmp/other"),
            "prefix": lambda status: status.update(prefix="/tmp/other"),
            "combine_id": lambda status: status.update(combine_id="sgA_k10"),
            "wrong_sg": lambda status: status.update(sg="B"),
            "output_empty": lambda status: status.update(output_files=[]),
            "output_bad_sha": lambda status: status["output_files"][0].update(sha256="0" * 64),
            "output_bad_path": lambda status: status["output_files"][0].update(path="/tmp/other"),
            "output_bad_bytes": lambda status: status["output_files"][0].update(bytes=1),
        }
        for label, mutate in cases.items():
            with self.subTest(label=label), tempfile.TemporaryDirectory() as temporary:
                root = _make_source_root(Path(temporary))
                status_path = _status_file_path(root, "A", 5)
                status = json.loads(status_path.read_text())
                mutate(status)
                status_path.write_text(json.dumps(status))
                with self.assertRaises(fs.Refusal):
                    _load_fixed(root)
        with tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(Path(temporary), skip_status=("A", 5))
            _status_file_path(root, "A", 5).write_text("{")
            with self.assertRaises(fs.Refusal):
                _load_fixed(root)

    def test_fixed_matrix_set_file_errors(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(Path(temporary), skip_matrix=("A", 5))
            with self.assertRaises(fs.Refusal):
                _load_fixed(root)
        with tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(Path(temporary), skip_status=("A", 5))
            with self.assertRaises(fs.Refusal):
                _load_fixed(root)
        with tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(
                Path(temporary),
                skip_matrix=("A", 5),
                symlink_matrix_to=("B", 5),
            )
            with self.assertRaises(fs.Refusal):
                _load_fixed(root)
        with tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(
                Path(temporary),
                text=_matrix_text(_valid_matrix_lines("0")),
            )
            with self.assertRaises(fs.Refusal):
                _load_fixed(root)

    def test_fixed_matrix_set_summary_errors(self) -> None:
        cases = {
            "bad_json": lambda summary: None,
            "status": lambda summary: summary.update(status="FAILED"),
            "formal_all": lambda summary: summary.update(formal_all=True),
            "old_gate_pass": lambda summary: summary.update(old_gate_pass=True),
            "primary": lambda summary: summary.update(exploratory_primary_k=10),
            "script_sha": lambda summary: summary["script"].update(sha256="0" * 64),
            "script_path": lambda summary: summary["script"].update(path="/tmp/other.py"),
            "cp_cells": lambda summary: summary.update(validated_cp_cells=44),
            "combines": lambda summary: summary.update(validated_combines=8),
            "sg_keys": lambda summary: summary["sg_gates"].pop("D"),
            "sg_mode": lambda summary: summary["sg_gates"]["A"].update(parameter_mode="formal"),
            "sg_primary": lambda summary: summary["sg_gates"]["A"].update(primary_k=10),
            "sg_old_gate": lambda summary: summary["sg_gates"]["A"].update(old_gate_pass=True),
            "windows": lambda summary: summary["sg_gates"]["A"].update(windows_complete=4),
            "count_keys": lambda summary: summary["sg_gates"]["A"]["recipients_ge20_by_k"].pop("20"),
            "count_negative": lambda summary: summary["sg_gates"]["A"]["recipients_ge20_by_k"].update({"5": -1}),
            "count_too_large": lambda summary: summary["sg_gates"]["A"]["recipients_ge20_by_k"].update({"5": 25}),
            "count_bool": lambda summary: summary["sg_gates"]["A"]["recipients_ge20_by_k"].update({"5": True}),
            "count_string": lambda summary: summary["sg_gates"]["A"]["recipients_ge20_by_k"].update({"5": "11"}),
        }
        for label, mutate in cases.items():
            with self.subTest(label=label), tempfile.TemporaryDirectory() as temporary:
                root = _make_source_root(Path(temporary))
                summary_path = _summary_file_path(root)
                if label == "bad_json":
                    summary_path.write_text("{")
                else:
                    summary = json.loads(summary_path.read_text())
                    mutate(summary)
                    summary_path.write_text(json.dumps(summary, sort_keys=True) + "\n")
                with self.assertRaises(fs.Refusal):
                    _load_fixed(root)
        with self.subTest(label="pinned_hash"), tempfile.TemporaryDirectory() as temporary:
            root = _make_source_root(Path(temporary))
            summary_path = _summary_file_path(root)
            summary = json.loads(summary_path.read_text())
            summary["sg_gates"]["A"]["recipients_ge20_by_k"]["5"] = 10
            summary_path.write_text(json.dumps(summary, sort_keys=True) + "\n")
            with self.assertRaises(fs.Refusal):
                fs.load_fixed_matrices(
                    combine_root=root / "combine",
                    source_root=root,
                    r100_summary=summary_path,
                    r100_summary_sha256=fs.R100_SUMMARY_SHA256,
                )

    def test_r92_identity(self) -> None:
        parsed = fs._parse_r92_ids_text(
            "".join(f"{name}\t{name}\t1\n" for name in fs.EXPECTED_DONORS)
        )
        self.assertEqual(parsed, list(fs.EXPECTED_DONORS))
        with self.assertRaises(fs.Refusal):
            fs._parse_r92_ids_text(
                "".join(f"{name}\t{name}\t1\n" for name in reversed(fs.EXPECTED_DONORS))
            )
        if fs.R92_IDS.exists():
            identity = fs.verify_r92_identity(fs.R92_IDS)
            self.assertEqual(identity["ids"], list(fs.EXPECTED_DONORS))

    def test_fs_identity(self) -> None:
        if fs.FS_BIN.exists():
            identity = fs.verify_installed_fs(fs.FS_BIN)
            self.assertEqual(identity["sha256"], fs.FS_SHA256)

    def test_runtime_invariants_and_negative_provenance(self) -> None:
        matrix_set = fs.load_fixed_matrices()
        result = fs.verify_fixed_inputs(
            expected_provenance_sha256=matrix_set["provenance_sha256"]
        )
        self.assertEqual(result["fs_identity"]["sha256"], fs.FS_SHA256)
        self.assertEqual(result["r92_identity"]["sha256"], fs.R92_IDS_SHA256)
        self.assertEqual(result["matrix_set"]["r100_summary"]["sha256"], fs.R100_SUMMARY_SHA256)
        self.assertEqual(
            result["matrix_set"]["r100_diagnostics"]["failed_recipient_k_pairs_total"],
            198,
        )
        with self.assertRaises(fs.Refusal):
            fs.verify_fixed_inputs(expected_provenance_sha256="0" * 64)

    def test_binary_and_ids_negative_identity(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            fake_fs = directory / "fake_fs"
            fake_fs.write_bytes(b"not the installed fs binary")
            os.chmod(fake_fs, 0o700)
            with self.assertRaises(fs.Refusal):
                fs.verify_installed_fs(fake_fs)
            reversed_ids = directory / "donors.ids"
            reversed_ids.write_text(
                "".join(
                    f"{name}\t{name}\t1\n"
                    for name in reversed(fs.EXPECTED_DONORS)
                )
            )
            with self.assertRaises(fs.Refusal):
                fs.verify_r92_identity(reversed_ids)


class MetricTests(unittest.TestCase):
    def test_adjusted_rand_and_label_permutation(self) -> None:
        labels = [0, 0, 1, 1, 2, 2]
        permuted = [7, 7, 3, 3, 9, 9]
        self.assertAlmostEqual(fs.adjusted_rand(labels, labels), 1.0)
        self.assertAlmostEqual(fs.adjusted_rand(labels, permuted), 1.0)
        self.assertLess(
            fs.adjusted_rand([0, 0, 1, 1], [0, 1, 0, 1]),
            1.0,
        )
        self.assertEqual(fs.adjusted_rand([0, 0, 0, 0], [0, 1, 2, 3]), 0.0)
        self.assertEqual(fs.adjusted_rand([0, 0, 0, 0], [0, 0, 0, 0]), 1.0)
        self.assertEqual(fs.adjusted_rand([0, 1, 2, 3], [0, 1, 2, 3]), 1.0)
        with self.assertRaises(fs.Refusal):
            fs.adjusted_rand([0], [0])

    def test_coassign_parsing_and_difference(self) -> None:
        labels = _labels_for_groups(3)
        text = _meancoincidence_text(labels)
        parsed = fs.parse_meancoincidence_text(text)
        self.assertEqual(parsed["names"], fs.EXPECTED_DONORS)
        self.assertEqual(parsed["matrix"].shape, (fs.N_DONORS, fs.N_DONORS))
        self.assertTrue(np.allclose(np.diag(parsed["matrix"]), 1.0))
        stats = fs.coassign_pair_stats(parsed["matrix"], parsed["matrix"])
        self.assertEqual(stats["mean_abs_diff"], 0.0)
        self.assertEqual(stats["max_abs_diff"], 0.0)
        self.assertEqual(stats["agreement_at_half"], 1.0)

        other = fs.parse_meancoincidence_text(
            _meancoincidence_text(_labels_for_groups(4))
        )["matrix"]
        stats = fs.coassign_pair_stats(parsed["matrix"], other)
        self.assertGreater(stats["mean_abs_diff"], 0.0)
        self.assertGreaterEqual(stats["max_abs_diff"], stats["mean_abs_diff"])

        lines = text.splitlines()
        bad_diag = [lines[0], lines[1], lines[2].replace("1.000000", "0.900000", 1), *lines[3:]]
        with self.assertRaises(fs.Refusal):
            fs.parse_meancoincidence_text("\n".join(bad_diag) + "\n")

        bad_order = [lines[0].replace("coincidence," + fs.EXPECTED_DONORS[0], "coincidence," + fs.EXPECTED_DONORS[1]), *lines[1:]]
        with self.assertRaises(fs.Refusal):
            fs.parse_meancoincidence_text("\n".join(bad_order) + "\n")

        rows = [[float(value) for value in line.split(",")[1:]] for line in lines[1:]]
        rows[0][1] = 0.25
        asymmetric = ["coincidence," + ", ".join(fs.EXPECTED_DONORS)]
        for index, row in enumerate(rows):
            asymmetric.append(fs.EXPECTED_DONORS[index] + "," + ", ".join(str(value) for value in row))
        with self.assertRaises(fs.Refusal):
            fs.parse_meancoincidence_text("\n".join(asymmetric) + "\n")

        rows[0][1] = 0.0
        rows[1][2] = 2.0
        out_of_range = ["coincidence," + ", ".join(fs.EXPECTED_DONORS)]
        for index, row in enumerate(rows):
            out_of_range.append(fs.EXPECTED_DONORS[index] + "," + ", ".join(str(value) for value in row))
        with self.assertRaises(fs.Refusal):
            fs.parse_meancoincidence_text("\n".join(out_of_range) + "\n")

    def test_maxstate_and_label_permutation(self) -> None:
        labels = _labels_for_groups(3)
        parsed = fs.parse_maxstate_text(_maxstate_text(labels))
        self.assertEqual(parsed["cluster_count"], 3)
        reordered = fs.parse_maxstate_text(
            "<Pop>"
            + "".join(
                "(" + ",".join(name for name in fs.EXPECTED_DONORS if labels[name] == group) + ")"
                for group in (3, 1, 2)
            )
            + "</Pop>\n"
        )
        self.assertEqual(parsed["labels"], reordered["labels"])
        self.assertEqual(
            fs.canonical_labels(reordered["labels"]),
            reordered["labels"],
        )
        with self.assertRaises(fs.Refusal):
            fs.parse_maxstate_text("<Pop>(" + ",".join(fs.EXPECTED_DONORS) + ",ABD_0339)</Pop>")
        with self.assertRaises(fs.Refusal):
            fs.parse_maxstate_text("<Pop>(" + ",".join(fs.EXPECTED_DONORS[:23]) + ")</Pop>")

    def test_mcmc_xml_and_k_distribution(self) -> None:
        text = _xml_text(cfactor=1.25, k_counts={3: 4, 4: 1})
        parsed = fs.parse_mcmc_xml(
            text,
            expected_cfactor=1.25,
            expected_burnin=10,
            expected_samples=20,
            expected_thin=5,
        )
        self.assertEqual(parsed["iterations"], 5)
        self.assertEqual(parsed["k_counts"], {3: 4, 4: 1})
        distribution = fs.k_distribution_summary(parsed["k_counts"])
        self.assertEqual(distribution["mode_k"], 3)
        self.assertEqual(distribution["mode_fraction"], 0.8)
        with self.assertRaises(fs.Refusal):
            fs.parse_mcmc_xml(
                _xml_text(k_counts={3: 1}),
                expected_samples=20,
                expected_thin=5,
            )

        # Actual fines.cpp path: GlobalRunMCMC calls metropolis(0,burnin), then
        # additional single steps (numbers 0..4900), then appends <Number>5000.
        # The 5000/100 case must therefore have 51 blocks, not the 50-block guess.
        long_text = _xml_text(samples=5000, thin=100, k_counts={5: 51})
        long_parsed = fs.parse_mcmc_xml(
            long_text,
            expected_cfactor=1.25,
            expected_burnin=10,
            expected_samples=5000,
            expected_thin=100,
        )
        self.assertEqual(long_parsed["iterations"], 51)
        self.assertEqual(long_parsed["numbers"][0], 0)
        self.assertEqual(long_parsed["numbers"][-2:], [4900, 5000])
        with self.assertRaises(fs.Refusal):
            fs.parse_mcmc_xml(
                _xml_text(samples=5000, thin=100, k_counts={5: 50}),
                expected_samples=5000,
                expected_thin=100,
            )

        with self.assertRaises(fs.Refusal):
            fs.parse_mcmc_xml(
                _xml_text(cfactor=2.0),
                expected_cfactor=1.25,
            )
        with self.assertRaises(fs.Refusal):
            fs.parse_mcmc_xml(
                _xml_text(burnin=11),
                expected_burnin=10,
            )
        with self.assertRaises(fs.Refusal):
            fs.parse_mcmc_xml(_xml_text(k_counts={25: 1}))
        missing = "\n".join(
            line for line in _xml_text().splitlines() if not line.startswith("<inflation>")
        )
        with self.assertRaises(fs.Refusal):
            fs.parse_mcmc_xml(missing)

    def test_actual_probe_v2_outputs(self) -> None:
        if not PROBE_V2_CHAIN.is_dir():
            self.skipTest("independent fs_format_probe_v2 chain is not present")
        for stage in ("mcmc", "meancoincidence", "maxstate"):
            self.assertEqual((PROBE_V2_CHAIN / f"{stage}.exit").read_text().strip(), "0")
            self.assertEqual((PROBE_V2_CHAIN / f"{stage}.stderr").read_text(), "")
            self.assertIn(
                fs.FS_SUCCESS_MARKER,
                (PROBE_V2_CHAIN / f"{stage}.stdout").read_text(),
            )
        xml_text = (PROBE_V2_CHAIN / "mcmc.xml").read_text()
        parsed = fs.parse_mcmc_xml(
            xml_text,
            expected_cfactor=0.89909784,
            expected_burnin=5000,
            expected_samples=5000,
            expected_thin=100,
        )
        self.assertEqual(parsed["iterations"], 51)
        self.assertEqual(parsed["numbers"], list(range(0, 5001, 100)))
        self.assertEqual(parsed["inflation"], 0.89909784)
        first_block = re.search(
            r"<Iteration>(.*?)</Iteration>", xml_text, flags=re.S
        )
        self.assertIsNotNone(first_block)
        first_k = re.search(r"<K>(\d+)</K>", first_block.group(1))
        self.assertIsNotNone(first_k)
        self.assertEqual(int(first_k.group(1)), 23)
        self.assertNotEqual(int(first_k.group(1)), fs.N_DONORS)
        mean = fs.parse_meancoincidence_text(
            (PROBE_V2_CHAIN / "meancoincidence.csv").read_text()
        )
        self.assertEqual(mean["names"], fs.EXPECTED_DONORS)
        self.assertEqual(mean["matrix"].shape, (fs.N_DONORS, fs.N_DONORS))
        self.assertTrue(np.allclose(np.diag(mean["matrix"]), 1.0))
        maxstate = fs.parse_maxstate_text(
            (PROBE_V2_CHAIN / "maxstate.txt").read_text()
        )
        self.assertEqual(set(maxstate["labels"]), set(fs.EXPECTED_DONORS))

    def test_single_start_mode_and_seed_parser(self) -> None:
        self.assertEqual(fs.START_MODES, ("kn",))
        self.assertEqual(fs.START_TYPE, "kn")
        self.assertEqual(fs.START_FLAG, "-I")
        self.assertEqual(fs.START_FLAG_VALUE, "n")
        self.assertFalse(fs.CROSS_INITIALIZATION_TEST)
        self.assertEqual(
            fs.parse_seeds("4101,4102,4103,4104"),
            (4101, 4102, 4103, 4104),
        )
        with self.assertRaises(fs.Refusal):
            fs.parse_seeds("4101,4102")
        with self.assertRaises(fs.Refusal):
            fs.parse_seeds("4101,4101,4103,4104")


class PlanAndSummaryTests(unittest.TestCase):
    def test_chain_plan(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "lr24_fs_v1"
            specs = fs.build_chain_specs(
                _matrix_entries(),
                output_root=output,
                seeds=(4101, 4102, 4103, 4104),
                burnin=10,
                samples=20,
                thin=5,
            )
            self.assertEqual(len(specs), 36)
            self.assertEqual(specs[0]["chain_id"], "A_k5_s4101_kn")
            self.assertEqual(specs[-1]["chain_id"], "D_k20_s4104_kn")
            self.assertEqual(specs[0]["role"], "main")
            self.assertEqual(specs[-1]["role"], "sensitivity")
            self.assertEqual(specs[0]["start"], "kn")
            self.assertEqual(specs[0]["start_type"], fs.START_TYPE)
            self.assertEqual(specs[0]["start_flag"], ["-I", "n"])
            self.assertNotIn("start_path", specs[0])
            self.assertEqual(
                specs[0]["chain_argv"],
                [
                    str(fs.FS_BIN),
                    "finestructure",
                    "-s",
                    "4101",
                    "-I",
                    "n",
                    "-x",
                    "10",
                    "-y",
                    "20",
                    "-z",
                    "5",
                    specs[0]["matrix_path"],
                    str(specs[0]["mcmc_xml"]),
                ],
            )
            for spec in specs:
                self.assertEqual(spec["chain_argv"][:2], [str(fs.FS_BIN), "finestructure"])
                self.assertEqual(spec["chain_argv"][2:6], ["-s", str(spec["seed"]), "-I", "n"])
                self.assertNotIn("-c", spec["chain_argv"])
                self.assertNotIn("cp", spec["chain_argv"])
                self.assertNotIn("combine", spec["chain_argv"])
                self.assertFalse(any("start_state" in arg for arg in spec["chain_argv"]))
                self.assertEqual(spec["chain_argv"][-2], spec["matrix_path"])
                self.assertEqual(spec["chain_argv"][-1], str(spec["mcmc_xml"]))
                self.assertEqual(spec["mean_argv"][2:4], ["-e", "meancoincidence"])
                self.assertEqual(spec["maxstate_argv"][2:4], ["-e", "maxstate"])
                self.assertIsInstance(spec["burnin"], int)
                self.assertIsInstance(spec["samples"], int)
                self.assertIsInstance(spec["thin"], int)
            self.assertTrue(all(spec["start"] == "kn" for spec in specs))
            self.assertTrue(all(spec["single_start_type"] for spec in specs))
            self.assertTrue(all(spec["cross_initialization_test"] is False for spec in specs))
            self.assertTrue(all(spec["independent_seeds_claim"] for spec in specs))
            self.assertTrue(
                all(spec["independent_random_streams_claim"] is True for spec in specs)
            )
            self.assertTrue(all(spec["chain_design"] == fs.CHAIN_DESIGN for spec in specs))
            with self.assertRaises(fs.Refusal):
                fs.build_chain_specs(
                    _matrix_entries(),
                    output_root=output,
                    seeds=(4101, 4101, 4103, 4104),
                )
            with self.assertRaises(fs.Refusal):
                fs.build_chain_specs(
                    _matrix_entries(),
                    output_root=output,
                    seeds=(4101, 4102),
                )

    def test_check_and_manifest_payloads(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            root = _make_source_root(directory)
            matrix_set = _load_fixed(root)
            specs = fs.build_chain_specs(
                matrix_set["entries"],
                output_root=directory / "lr24_fs_v1",
                burnin=10,
                samples=20,
                thin=5,
            )
            args = SimpleNamespace(
                seeds="4101,4102,4103,4104",
                burnin=10,
                samples=20,
                thin=5,
                timeout=10.0,
            )
            r92_identity = {
                "path": str(fs.R92_IDS),
                "sha256": fs.R92_IDS_SHA256,
                "ids": list(fs.EXPECTED_DONORS),
            }
            fs_identity = {"path": str(fs.FS_BIN), "sha256": fs.FS_SHA256}
            check = fs._check_payload(
                matrix_set,
                r92_identity,
                fs_identity,
                specs,
                args,
            )
            self.assertEqual(check["status"], "ready_no_fs_executed")
            self.assertEqual(
                check["fixed_matrix_set"]["r100_source"]["sha256"],
                fs.R100_SCRIPT_SHA256,
            )
            self.assertFalse(
                check["fixed_matrix_set"]["upstream"]["fine_grid_threshold_passed"]
            )
            self.assertEqual(check["parameters"]["primary_k"], 5)
            self.assertEqual(check["parameters"]["sensitivity_k"], [10, 20])
            self.assertEqual(check["parameters"]["chain_design"], fs.CHAIN_DESIGN)
            self.assertEqual(check["parameters"]["start_type"], fs.START_TYPE)
            self.assertEqual(check["parameters"]["start_flag"], ["-I", "n"])
            self.assertTrue(check["parameters"]["single_start_type"])
            self.assertFalse(check["parameters"]["cross_initialization_test"])
            self.assertTrue(check["parameters"]["independent_seeds_claim"])
            self.assertTrue(check["parameters"]["independent_random_streams_claim"])
            self.assertEqual(check["r100_diagnostics"]["failed_recipient_k_pairs_total"], 198)
            self.assertEqual(check["r100_diagnostics"]["failed_recipient_k_pairs_primary_k5"], 57)
            manifest = fs._manifest_payload(
                matrix_set=matrix_set,
                matrix_entries=matrix_set["entries"],
                specs=specs,
                r92_identity=r92_identity,
                fs_identity=fs_identity,
                seeds=(4101, 4102, 4103, 4104),
                burnin=10,
                samples=20,
                thin=5,
                timeout=10.0,
            )
            self.assertEqual(manifest["status"], "prepared")
            self.assertEqual(
                manifest["fixed_matrix_set"]["provenance_sha256"],
                matrix_set["provenance_sha256"],
            )
            self.assertEqual(len(manifest["chains"]), 36)
            self.assertEqual(manifest["r100_diagnostics"]["failed_recipient_k_pairs_total"], 198)
            self.assertEqual(manifest["parameters"]["chain_design"], fs.CHAIN_DESIGN)
            self.assertEqual(manifest["parameters"]["start_type"], fs.START_TYPE)
            self.assertTrue(manifest["parameters"]["single_start_type"])
            self.assertFalse(manifest["parameters"]["cross_initialization_test"])
            self.assertTrue(manifest["parameters"]["independent_seeds_claim"])
            self.assertTrue(manifest["parameters"]["independent_random_streams_claim"])
            self.assertEqual(manifest["chains"][0]["start"], "kn")
            self.assertEqual(manifest["chains"][0]["start_type"], fs.START_TYPE)
            self.assertEqual(fs._parser().parse_args(["check"]).command, "check")

    def test_summary_gate_pass_and_degenerate_failure(self) -> None:
        specs = [
            _spec("A", 5, seed, start)
            for seed in fs.DEFAULT_SEEDS
            for start in fs.START_MODES
        ]
        records = [
            _record("A", 5, seed, start)
            for seed in fs.DEFAULT_SEEDS
            for start in fs.START_MODES
        ]
        result = fs.summarize_records(records, specs)
        summary = result["summary"]
        self.assertTrue(summary["all_expected_chains_complete"])
        self.assertTrue(summary["primary_k5_gate_pass"])
        self.assertTrue(summary["all_short_chain_gates_pass"])
        self.assertEqual(
            summary["status"],
            "conditional_exploratory_short_chain_gates_passed",
        )
        self.assertFalse(summary["formal_convergence_supported"])
        self.assertTrue(summary["conditional_exploratory"])
        self.assertEqual(summary["design"]["chain_design"], fs.CHAIN_DESIGN)
        self.assertEqual(summary["design"]["start_type"], fs.START_TYPE)
        self.assertEqual(summary["design"]["start_flag"], ["-I", "n"])
        self.assertTrue(summary["design"]["single_start_type"])
        self.assertFalse(summary["design"]["cross_initialization_test"])
        self.assertTrue(summary["design"]["independent_seeds_claim"])
        self.assertTrue(summary["design"]["independent_random_streams_claim"])
        self.assertEqual(summary["design"]["seeds"], sorted(fs.DEFAULT_SEEDS))
        self.assertEqual(summary["design"]["start_modes"], list(fs.START_MODES))
        self.assertEqual(len(result["tables"]["individual_labels"][1]), 4 * fs.N_DONORS)
        self.assertIn(("A", 5), result["consensus"])

        degenerate_specs = [_spec("A", 5, 4101, "kn")]
        degenerate_labels = {name: 1 for name in fs.EXPECTED_DONORS}
        degenerate_records = [
            _record(
                "A",
                5,
                4101,
                "kn",
                labels=degenerate_labels,
                representative_k=1,
                k_counts={1: 40},
            )
        ]
        degenerate = fs.summarize_records(degenerate_records, degenerate_specs)["summary"]["gates"][0]
        self.assertFalse(degenerate["short_chain_gate_pass"])
        self.assertIn("degenerate_solution", degenerate["reasons"])
        self.assertIn("low_interchain_ari", degenerate["reasons"])

        incomplete = fs.summarize_records(records[:-1], specs)["summary"]
        self.assertEqual(incomplete["status"], "conditional_exploratory_incomplete")
        self.assertFalse(incomplete["all_expected_chains_complete"])

    def test_summary_mode_fraction_and_cross_k(self) -> None:
        specs = [
            _spec("A", 5, seed, start)
            for seed in fs.DEFAULT_SEEDS
            for start in fs.START_MODES
        ]
        low_mode = [
            _record(
                "A",
                5,
                seed,
                start,
                labels=_labels_for_groups(3),
                representative_k=3,
                k_counts={3: 5, 4: 15},
            )
            for seed in fs.DEFAULT_SEEDS
            for start in fs.START_MODES
        ]
        gate = fs.summarize_records(low_mode, specs)["summary"]["gates"][0]
        self.assertFalse(gate["short_chain_gate_pass"])
        self.assertIn("low_mode_fraction", gate["reasons"])

        cross_specs = [
            _spec("A", 5, 4101, "kn"),
            _spec("A", 10, 4101, "kn"),
        ]
        cross_records = [
            _record("A", 5, 4101, "kn", labels=_labels_for_groups(3)),
            _record("A", 10, 4101, "kn", labels=_labels_for_groups(4)),
        ]
        result = fs.summarize_records(cross_records, cross_specs)
        pair_rows = result["tables"]["chain_pair_metrics"][1]
        self.assertEqual(len(pair_rows), 1)
        self.assertEqual(pair_rows[0][9], "cross_k")
        self.assertLess(pair_rows[0][10], 1.0)
        stability = result["tables"]["stability_by_k"][1]
        self.assertEqual(len(stability), 1)
        self.assertEqual(stability[0][3], "cross_k")
        self.assertEqual(stability[0][4], 1)
        self.assertIn(("A", 5), result["consensus"])
        self.assertIn(("A", 10), result["consensus"])
        self.assertEqual(len(result["tables"]["cross_k_consensus"][1]), 1)

    def test_summary_tables_have_matching_widths(self) -> None:
        specs = [
            _spec("A", 5, 4101, start)
            for start in fs.START_MODES
        ]
        records = [
            _record("A", 5, 4101, specs[0]["start"]),
        ]
        result = fs.summarize_records(records, specs)
        for name, (columns, rows) in result["tables"].items():
            with self.subTest(table=name):
                for row in rows:
                    self.assertEqual(len(row), len(columns), name)

    def test_write_metrics_is_exclusive(self) -> None:
        specs = [
            _spec("A", 5, seed, start)
            for seed in fs.DEFAULT_SEEDS
            for start in fs.START_MODES
        ]
        records = [
            _record("A", 5, 4101, start)
            for start in fs.START_MODES
        ]
        result = fs.summarize_records(records, specs)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "lr24_fs_v1"
            fs._mkdir_exclusive(output)
            summary = fs.write_metrics(output, result, source_provenance_sha256="0" * 64)
            self.assertTrue((output / "metrics" / "summary.json").is_file())
            self.assertTrue((output / "metrics" / "gate_summary.tsv").is_file())
            self.assertFalse((output / "metrics" / "consensus_A_k5.csv").is_file())
            self.assertEqual(summary["status"], "conditional_exploratory_incomplete")
            with self.assertRaises(FileExistsError):
                fs.write_metrics(output, result, source_provenance_sha256="0" * 64)


class FakeExecutionTests(unittest.TestCase):
    def test_run_requires_explicit_execute(self) -> None:
        with self.assertRaises(fs.Refusal):
            fs._run(SimpleNamespace(execute=False))

    def test_run_stage_timeout_preserves_logs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            fake = directory / "sleepy.py"
            fake.write_text("#!/usr/bin/env python3\nimport time\ntime.sleep(10)\n")
            os.chmod(fake, 0o700)
            stdout_path = directory / "sleepy.stdout"
            stderr_path = directory / "sleepy.stderr"
            status = fs._run_stage(
                [str(fake)],
                cwd=directory,
                stdout_path=stdout_path,
                stderr_path=stderr_path,
                timeout=0.2,
            )
            self.assertTrue(status["timed_out"])
            self.assertNotEqual(status["exit"], 0)
            self.assertLess(status["elapsed_wall_seconds"], 5.0)
            self.assertTrue(stdout_path.is_file())
            self.assertTrue(stderr_path.is_file())

    def test_execute_chain_with_fake_fs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            root = _make_source_root(directory)
            matrix_set = _load_fixed(root)
            output = directory / "lr24_fs_v1"
            specs = fs.build_chain_specs(
                matrix_set["entries"],
                output_root=output,
                burnin=10,
                samples=20,
                thin=5,
            )
            fake = directory / "fake_fs.py"
            fake.write_text(FAKE_FS_TEMPLATE)
            os.chmod(fake, 0o700)
            spec = specs[0]
            for key in ("chain_argv", "mean_argv", "maxstate_argv"):
                spec[key] = [str(fake), *spec[key][1:]]
            output.mkdir()
            record, status = fs.execute_chain(spec, timeout=10.0)
            self.assertTrue(status["complete"], status.get("errors"))
            self.assertTrue(status["fs_invoked"])
            self.assertEqual(record.chain_id, "A_k5_s4101_kn")
            self.assertTrue(record.complete)
            self.assertEqual(record.iterations, 5)
            self.assertEqual(record.representative_k, 3)
            self.assertIsNotNone(record.coassign)
            self.assertTrue((Path(spec["chain_dir"]) / "status.json").is_file())
            self.assertFalse((Path(spec["chain_dir"]) / "start_state.txt").exists())
            with self.assertRaises(FileExistsError):
                fs.execute_chain(spec, timeout=10.0)
            self.assertTrue((Path(spec["chain_dir"]) / "status.json").is_file())

    def test_execute_chain_stderr_error_blocks_downstream(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            spec = _fake_chain_fixture(Path(temporary))
            fake = Path(spec["chain_argv"][0])
            script = fake.read_text()
            marker = 'print("FineStructure completed successfully.")'
            index = script.rfind(marker)
            self.assertGreaterEqual(index, 0)
            script = (
                script[:index]
                + 'print("ERROR: synthetic mcmc stderr", file=sys.stderr)\n'
                + script[index:]
            )
            fake.write_text(script)
            record, status = fs.execute_chain(spec, timeout=10.0)
            self.assertFalse(record.complete)
            self.assertFalse(status["complete"])
            self.assertIn("mcmc", status["stages"])
            self.assertTrue(status["stages"]["mcmc"]["stdout_success_marker"])
            self.assertTrue(status["stages"]["mcmc"]["stderr_has_error"])
            self.assertNotIn("meancoincidence", status["stages"])
            self.assertFalse(Path(spec["mean_stdout"]).exists())
            self.assertTrue(Path(spec["mcmc_xml"]).is_file())
            self.assertTrue(
                any(
                    error.startswith("mcmc_failed:")
                    and "stderr_has_error" in error
                    for error in status["errors"]
                ),
                status["errors"],
            )

    def test_execute_chain_invalid_mean_blocks_maxstate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            spec = _fake_chain_fixture(Path(temporary))
            fake = Path(spec["mean_argv"][0])
            script = fake.read_text()
            old = 'out.write_text("\\n".join(lines) + "\\n")'
            if old not in script:
                raise AssertionError("fake mean write expression not found")
            script = script.replace(old, 'out.write_text("broken\\n")', 1)
            fake.write_text(script)
            record, status = fs.execute_chain(spec, timeout=10.0)
            self.assertFalse(record.complete)
            self.assertFalse(status["complete"])
            self.assertIn("mcmc", status["stages"])
            self.assertIn("meancoincidence", status["stages"])
            self.assertNotIn("maxstate", status["stages"])
            self.assertFalse(Path(spec["maxstate"]).exists())
            self.assertTrue(Path(spec["mean_csv"]).is_file())
            self.assertTrue(
                any(
                    error.startswith("meancoincidence_output_invalid:")
                    for error in status["errors"]
                ),
                status["errors"],
            )

    def test_execute_chain_revalidates_before_and_after_each_fs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            spec = _fake_chain_fixture(Path(temporary))
            calls: list[int] = []

            def validate() -> None:
                calls.append(1)

            record, status = fs.execute_chain(
                spec,
                timeout=10.0,
                validate_inputs=validate,
            )
            self.assertTrue(status["complete"], status.get("errors"))
            self.assertTrue(record.complete)
            self.assertEqual(len(calls), 6)
            self.assertTrue(status["input_revalidation"]["before_and_after_each_fs"])

    def test_execute_chain_pre_revalidation_failure_preserves_state(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            spec = _fake_chain_fixture(Path(temporary))
            calls: list[int] = []

            def validate() -> None:
                calls.append(1)
                raise fs.Refusal("synthetic binary change before fs")

            record, status = fs.execute_chain(
                spec,
                timeout=10.0,
                validate_inputs=validate,
            )
            self.assertFalse(record.complete)
            self.assertFalse(status["complete"])
            self.assertFalse(status["fs_invoked"])
            self.assertEqual(len(calls), 1)
            self.assertNotIn("mcmc", status["stages"])
            self.assertFalse(Path(spec["mcmc_stdout"]).exists())
            self.assertNotIn("start_path", spec)
            self.assertFalse((Path(spec["chain_dir"]) / "start_state.txt").exists())
            self.assertTrue(Path(spec["status_path"]).is_file())
            self.assertTrue(
                any(
                    error.startswith(
                        "pre_fs_input_revalidation_failed: mcmc:"
                    )
                    for error in status["errors"]
                ),
                status["errors"],
            )

    def test_execute_chain_post_revalidation_failure_preserves_raw_mcmc(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            spec = _fake_chain_fixture(Path(temporary))
            calls: list[int] = []

            def validate() -> None:
                calls.append(1)
                if len(calls) == 2:
                    raise fs.Refusal("synthetic matrix change after fs")

            record, status = fs.execute_chain(
                spec,
                timeout=10.0,
                validate_inputs=validate,
            )
            self.assertFalse(record.complete)
            self.assertFalse(status["complete"])
            self.assertTrue(status["fs_invoked"])
            self.assertEqual(len(calls), 2)
            self.assertIn("mcmc", status["stages"])
            self.assertNotIn("meancoincidence", status["stages"])
            self.assertTrue(Path(spec["mcmc_xml"]).is_file())
            self.assertTrue(Path(spec["mcmc_stdout"]).is_file())
            self.assertTrue(Path(spec["status_path"]).is_file())
            self.assertTrue(
                any(
                    error.startswith(
                        "post_fs_input_revalidation_failed: mcmc:"
                    )
                    for error in status["errors"]
                ),
                status["errors"],
            )


if __name__ == "__main__":
    unittest.main()
