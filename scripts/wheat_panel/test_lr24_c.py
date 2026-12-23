#!/usr/bin/env python3
"""Tests for the R100 LR24 MAC2 c-factor calibration harness.

Real read-only cases use the R92 panel and the final immutable baseline.
Synthetic cases use a fake fs executable written by the test and never invoke
the official binary.  No real CP/combine, scoring, chr6/chr7, protected sample,
deletion, or repository write is performed.
"""
from __future__ import annotations

import hashlib
import json
import os
import shlex
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import lr24_c as c

FAKE_CP_TEMPLATE = r'''
import os
import re
import sys
from pathlib import Path

args = sys.argv[1:]
mode = os.environ.get("FAKE_CP_MODE", "ok")
donors = __DONORS__

def write(prefix, suffix, text):
    if mode == "missing" and suffix == ".regionsquaredchunkcounts.out":
        return
    Path(str(prefix) + suffix).write_text(text)

if args[0] == "cp":
    prefix = Path(args[args.index("-o") + 1])
    k = int(args[args.index("-k") + 1])
    ne = float(args[args.index("-n") + 1])
    mu = float(args[args.index("-M") + 1])
    print("Running in cp mode")
    for item in args:
        print(item)
    if mode == "fail":
        print("fake CP failure", flush=True)
        sys.exit(3)
    print("num donor pops = 24")
    print("Using individuals [1 - 24] as recipients")
    print("Number of EM-runs = 0")
    print("N_e value = %.6f" % ne)
    print("Global mutation value = %.6f" % mu)
    print("Region size = %.6f" % k)
    print("ChromoPainter completed successfully.")
    em = []
    for donor in donors:
        em.append("EMPAR for " + donor)
        em.append("0 -100.0000000000 %.10f %.10f" % (ne, mu))
    write(prefix, ".EMprobs.out", "\n".join(em) + "\n")
    rows = ["Recipient " + " ".join(donors)]
    for index, donor in enumerate(donors):
        values = []
        for column in range(24):
            if index == column:
                values.append("1.000000" if mode == "bad_diag" else "0.000000")
            else:
                values.append("5.000000")
        rows.append(" ".join([donor, *values]))
    write(prefix, ".chunkcounts.out", "\n".join(rows) + "\n")
    blocks = {5: 20, 10: 10, 20: 5}[k]
    rows = ["Recipient num.regions " + " ".join(donors)]
    for index, donor in enumerate(donors):
        values = []
        for column in range(24):
            values.append("0" if index == column else "1.000000")
        denominator = "1.5" if mode == "bad_block" else str(blocks)
        rows.append(" ".join([donor, denominator, *values]))
    write(prefix, ".regionchunkcounts.out", "\n".join(rows) + "\n")
    write(prefix, ".chunklengths.out", "x\n")
    write(prefix, ".mutationprobs.out", "x\n")
    write(prefix, ".prop.out", "x\n")
    write(prefix, ".regionsquaredchunkcounts.out", "x\n")
    write(prefix, ".samples.out.gz", "x\n")
elif args[0] == "combine":
    prefix = Path(args[args.index("-o") + 1])
    inputs = [Path(item) for item in args[args.index("-o") + 2:]]
    print("Running in combine mode")
    if mode == "combine_fail":
        print("fake combine failure", flush=True)
        sys.exit(4)
    def read_chunk(path):
        lines = Path(path).read_text().splitlines()
        header = lines[0].split()
        matrix = {}
        for line in lines[1:]:
            row = line.split()
            matrix[row[0]] = [float(value) for value in row[1:]]
        return header, matrix
    def read_regions(path):
        lines = Path(path).read_text().splitlines()
        header = lines[0].split()
        blocks = {}
        values = {}
        for line in lines[1:]:
            row = line.split()
            blocks[row[0]] = int(row[1])
            values[row[0]] = [float(value) for value in row[2:]]
        return header, blocks, values
    header = None
    summed = None
    summed_blocks = None
    summed_regions = None
    for item in inputs:
        print("testing file " + str(item) + ".chunkcounts.out")
        current_header, matrix = read_chunk(str(item) + ".chunkcounts.out")
        header = current_header
        if summed is None:
            summed = {recipient: [0.0] * 24 for recipient in donors}
        for recipient in donors:
            for column, value in enumerate(matrix[recipient]):
                summed[recipient][column] += value
        _, blocks, values = read_regions(str(item) + ".regionchunkcounts.out")
        if summed_blocks is None:
            summed_blocks = {recipient: 0 for recipient in donors}
            summed_regions = {recipient: [0.0] * 24 for recipient in donors}
        for recipient in donors:
            summed_blocks[recipient] += blocks[recipient]
            for column, value in enumerate(values[recipient]):
                summed_regions[recipient][column] += value
    print("Successfully summed 5 file root(s) containing 24 individuals, to new file root " + str(prefix))
    print("Successfully written chunkcounts file " + str(prefix) + ".chunkcounts.out with c value 0.600000")
    if mode == "warning":
        print('"c" has not been correctly estimated')
    print('When using these files with fineSTRUCTURE there is now no need to specify "c".')
    print("ChromoCombine completed successfully.")
    chunk_lines = ["#Cfactor 0.600000000", "Recipient " + " ".join(donors)]
    for recipient in donors:
        chunk_lines.append(
            " ".join([recipient, *["%.6f" % value for value in summed[recipient]]])
        )
    write(prefix, ".chunkcounts.out", "\n".join(chunk_lines) + "\n")
    region_lines = ["Recipient num.regions " + " ".join(donors)]
    for recipient in donors:
        region_lines.append(
            " ".join(
                [
                    recipient,
                    str(summed_blocks[recipient]),
                    *["%.6f" % value for value in summed_regions[recipient]],
                ]
            )
        )
    write(prefix, ".regionchunkcounts.out", "\n".join(region_lines) + "\n")
    for suffix in (
        ".chunklengths.out",
        ".mutationprobs.out",
        ".regionsquaredchunkcounts.out",
    ):
        if not (mode == "combine_missing" and suffix == ".chunklengths.out"):
            write(prefix, suffix, "x\n")
'''


def _fake_cp(root: Path) -> tuple[Path, str]:
    fake_python = root / "fake_cp.py"
    fake_python.write_text(
        FAKE_CP_TEMPLATE.replace("__DONORS__", repr(list(c.EXPECTED_DONORS)))
    )
    fake_cp = root / "fake_cp"
    fake_cp.write_text(
        "#!/bin/sh\nexec "
        + shlex.quote(sys.executable)
        + " -B "
        + shlex.quote(str(fake_python))
        + ' "$@"\n'
    )
    fake_cp.chmod(0o700)
    return fake_cp, hashlib.sha256(fake_cp.read_bytes()).hexdigest()


class RealBaselineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.baseline = c._baseline()
        cls.parameters = c._resolve_parameters(
            fine_report=None, conditional_exploratory=True
        )
        cls.script_entry = c.sp._source_entry(c.SCRIPT, None, "R100 test runner")
        cls.plan = c._build_plan(
            cls.parameters,
            cls.baseline,
            cls.script_entry,
            c.C_ROOT,
        )

    def test_baseline_and_r92_inputs(self):
        self.assertEqual(len(self.baseline["files"]), 21)
        self.assertEqual(
            self.baseline["panel"]["manifest_sha256"], c.grid.INPUT_MANIFEST_SHA
        )
        self.assertEqual(
            self.baseline["files_sha256"],
            c._digest(self.baseline["files"]),
        )

    def test_plan_has_45_cp_and_9_combines(self):
        self.assertEqual(len(self.plan["cells"]), 45)
        self.assertEqual(len(self.plan["combines"]), 9)
        self.assertEqual(self.plan["grid"]["cp_calls"], 45)
        self.assertEqual(self.plan["grid"]["combine_calls"], 9)
        self.assertEqual(self.plan["grid"]["k"], [5, 10, 20])
        self.assertEqual(
            self.plan["grid"]["window_order"], list(c.EXPECTED_WINDOWS)
        )
        self.assertEqual(
            len({cell["cell_id"] for cell in self.plan["cells"]}), 45
        )
        self.assertEqual(
            len({item["combine_id"] for item in self.plan["combines"]}), 9
        )
        for sg in c.SG_NAMES:
            windows = sorted(
                {
                    cell["window"]
                    for cell in self.plan["cells"]
                    if cell["subgenome"] == sg
                }
            )
            self.assertEqual(windows, sorted(c._sg_windows(sg)))
        for cell in self.plan["cells"]:
            self.assertEqual(cell["parameter_mode"], "conditional_exploratory")
            self.assertEqual(cell["primary_k"], 5)
        for combine in self.plan["combines"]:
            self.assertEqual(combine["parameter_mode"], "conditional_exploratory")
            self.assertEqual(combine["primary_k"], 5)

    def test_cp_and_combine_argv_shape(self):
        for cell in self.plan["cells"]:
            argv = cell["argv"]
            self.assertEqual(len(argv), 26)
            self.assertEqual(
                argv[1:10],
                ["cp", "-j", "-a", "0", "0", "-i", "0", "-k", str(cell["k"])],
            )
            self.assertEqual(argv[15:18], ["0", "-S", "20261219"])
            self.assertEqual(argv[11], c.official._param_text(100.0))
            self.assertEqual(argv[13], c.official._param_text(0.01))
            self.assertTrue(all(Path(token).is_absolute() for token in (argv[0], argv[19], argv[21], argv[23], argv[25])))
            self.assertNotIn("-f", argv)
            self.assertNotIn("-u", argv)
            self.assertNotIn("-c", argv)
        for combine in self.plan["combines"]:
            argv = combine["argv"]
            self.assertEqual(len(argv), 9)
            self.assertEqual(argv[1:3], ["combine", "-o"])
            self.assertEqual(len(combine["input_prefixes"]), 5)
            self.assertTrue(
                all(
                    Path(token).is_absolute()
                    for token in (argv[0], argv[3], *argv[4:])
                )
            )

    def test_dry_run_writes_nothing_and_marks_exploratory(self):
        payload = c._dry_run_payload(
            fine_report=None, conditional_exploratory=True
        )
        self.assertEqual(payload["status"], "PASSED")
        self.assertFalse(payload["cp_invoked"])
        self.assertFalse(payload["combine_invoked"])
        self.assertFalse(payload["files_written"])
        self.assertFalse(payload["parameters"]["formal_all"])
        self.assertTrue(payload["parameters"]["conditional_exploratory"])
        self.assertTrue(payload["checks"]["exploratory_primary_k_fixed_5"])
        self.assertEqual(payload["grid"]["cp_calls"], 45)
        self.assertEqual(payload["grid"]["combine_calls"], 9)
        self.assertEqual(
            set(payload["combine_prefixes"]), set(c.SG_NAMES)
        )
        for sg in c.SG_NAMES:
            self.assertEqual(
                set(payload["combine_prefixes"][sg]), {"5", "10", "20"}
            )

    def test_run_requires_explicit_execute(self):
        with self.assertRaises(c.Refusal):
            c._run_stage(execute=False, conditional_exploratory=True)


class ParameterResolutionTests(unittest.TestCase):
    def _report(self, accepted):
        winner = {"ne": 100.0, "mu": 0.01, "accepted": True}
        results = {}
        for sg in c.SG_NAMES:
            results[sg] = {
                "accepted": bool(accepted[sg]),
                "winner": winner if accepted[sg] else {"accepted": False},
            }
        return {
            "format": c.FINE_REPORT_FORMAT,
            "table": {
                "data_rows": 9000,
                "sg_count": 3,
                "windows_per_sg": 5,
                "fine_cells_per_window": 25,
                "recipients_per_cell": 24,
            },
            "sg_order": ["A", "B", "D"],
            "sg_results": results,
            "accepted_by_sg": {sg: bool(accepted[sg]) for sg in c.SG_NAMES},
        }

    def test_all_accepted_is_formal(self):
        resolved = c._fine_report_parameters(
            self._report({"A": True, "B": True, "D": True})
        )
        self.assertTrue(all(item["mode"] == "formal" for item in resolved.values()))
        self.assertTrue(all(item["primary_k"] is None for item in resolved.values()))

    def test_failed_sg_uses_only_pre_fixed_fallback(self):
        resolved = c._fine_report_parameters(
            self._report({"A": True, "B": False, "D": True})
        )
        self.assertEqual(resolved["A"]["mode"], "formal")
        self.assertEqual(resolved["B"]["mode"], "conditional_exploratory")
        self.assertEqual(resolved["B"]["ne"], 100.0)
        self.assertEqual(resolved["B"]["mu"], 0.01)
        self.assertEqual(resolved["B"]["primary_k"], 5)
        self.assertIsNone(resolved["D"]["primary_k"])

    def test_bad_report_and_mixed_sources_refused(self):
        with self.assertRaises(c.Refusal):
            c._fine_report_parameters({"format": "wrong"})
        with self.assertRaises(c.Refusal):
            c._resolve_parameters(
                fine_report=Path("/tmp/does-not-matter"),
                conditional_exploratory=True,
            )

    def test_resolve_from_fine_report_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fine.json"
            path.write_text(json.dumps(self._report({"A": True, "B": True, "D": True})))
            resolved = c._resolve_parameters(
                fine_report=path, conditional_exploratory=False
            )
            self.assertTrue(resolved["formal_all"])
            self.assertEqual(resolved["fine_report"]["sha256"], c.si.sha256_file(path))
            self.assertFalse(
                c._resolve_parameters(
                    fine_report=None, conditional_exploratory=True
                )["formal_all"]
            )


class ParsingAndGateTests(unittest.TestCase):
    def _region_text(self, count="20", donor_override=None, self_value="0"):
        donors = list(donor_override or c.EXPECTED_DONORS)
        lines = ["Recipient num.regions " + " ".join(donors)]
        for index, donor in enumerate(c.EXPECTED_DONORS):
            values = []
            for column in range(24):
                values.append(self_value if index == column else "1.000000")
            lines.append(" ".join([donor, count, *values]))
        return "\n".join(lines) + "\n"

    def test_region_blocks_and_denominator(self):
        blocks, values, row_sums = c._parse_regionchunkcounts(
            self._region_text(), "test"
        )
        self.assertEqual(blocks, {donor: 20 for donor in c.EXPECTED_DONORS})
        self.assertEqual(len(values), 24)
        self.assertTrue(all(value == 20 for value in blocks.values()))
        with self.assertRaises(c.Refusal):
            c._parse_regionchunkcounts(self._region_text(count="20.0"), "test")
        with self.assertRaises(c.Refusal):
            c._parse_regionchunkcounts(self._region_text(count="-1"), "test")
        with self.assertRaises(c.Refusal):
            c._parse_regionchunkcounts(self._region_text(self_value="1"), "test")
        with self.assertRaises(c.Refusal):
            c._parse_regionchunkcounts(
                self._region_text(donor_override=list(reversed(c.EXPECTED_DONORS))),
                "test",
            )

    def test_cfactor_and_combine_stdout(self):
        cfactor, stripped = c._split_cfactor(
            "#Cfactor 0.600000000\nRecipient A\nA 1\n"
        )
        self.assertEqual(cfactor, 0.600000000)
        self.assertTrue(stripped.startswith("Recipient A"))
        record = {"argv": [str(c.CP_PATH), "combine", "-o", "prefix", "a", "b", "c", "d", "e"]}
        text = "\n".join(
            [
                "Running in combine mode",
                'Command being timed: "' + " ".join(record["argv"]) + '"',
                "Successfully summed 5 file root(s) containing 24 individuals, to new file root prefix",
                "Successfully written chunkcounts file prefix.chunkcounts.out with c value 0.600000",
                "ChromoCombine completed successfully.",
            ]
        )
        parsed = c._parse_combine_stdout(text, record)
        self.assertAlmostEqual(parsed["c_log"], 0.6)
        self.assertEqual(parsed["warnings"], [])
        with_warning = text.replace(
            "ChromoCombine completed successfully.",
            '"c" has not been correctly estimated\nChromoCombine completed successfully.',
        )
        parsed_warning = c._parse_combine_stdout(with_warning, record)
        self.assertTrue(parsed_warning["warnings"])
        with self.assertRaises(c.Refusal):
            c._parse_combine_stdout("Running in combine mode\n", record)

    def _plan_and_parsed(self, mode="conditional_exploratory", primary_k=5, c_values=(0.6, 0.65, 0.7), blocks=None):
        windows = list(c.EXPECTED_WINDOWS)
        plan = {
            "parameters": {
                "per_sg": {
                    sg: {
                        "ne": 100.0,
                        "mu": 0.01,
                        "mode": mode,
                        "primary_k": primary_k,
                    }
                    for sg in c.SG_NAMES
                }
            }
        }
        parsed_cells = {}
        parsed_combines = {}
        for window in windows:
            for k in c.KS:
                parsed_cells[f"{window}_k{k}"] = {
                    "chunkcount_row_sums": {
                        donor: 115.0 for donor in c.EXPECTED_DONORS
                    },
                    "region_blocks": {
                        donor: (blocks or {5: 20, 10: 10, 20: 5})[k]
                        for donor in c.EXPECTED_DONORS
                    },
                }
        for sg in c.SG_NAMES:
            for index, k in enumerate(c.KS):
                parsed_combines[f"sg{sg}_k{k}"] = {
                    "c_log": c_values[index],
                    "c_factor": c_values[index],
                    "warnings": [],
                    "c_positive_finite": True,
                    "c_valid": True,
                    "combine_prefix": f"p_{sg}_{k}",
                    "combine_chunkcounts_path": f"p_{sg}_{k}.chunkcounts.out",
                    "combine_status_sha256": "0" * 64,
                }
        return plan, parsed_cells, parsed_combines

    def test_diagnostics_accumulate_five_windows_and_gate(self):
        plan, cells, combines = self._plan_and_parsed()
        rows, block_rows, gates = c._diagnostics(plan, cells, combines)
        self.assertEqual(len(rows), 9)
        self.assertEqual(len(block_rows), 216)
        self.assertTrue(gates["old_gate_pass"])
        self.assertTrue(gates["formal_all"] is False)
        self.assertTrue(all(row["primary_k"] == 5 for row in rows))
        self.assertTrue(all(row["windows_complete"] == 5 for row in rows))
        k5 = next(row for row in rows if row["sg"] == "A" and row["k"] == 5)
        self.assertEqual(k5["blocks_min"], 100)
        self.assertEqual(k5["blocks_max"], 100)
        self.assertEqual(k5["recipients_ge20"], 24)
        self.assertTrue(k5["old_gate_pass"])
        row = next(
            item for item in block_rows if item["sg"] == "A" and item["k"] == 5
        )
        self.assertEqual(row["num_regions"], 100)
        self.assertTrue(row["meets_20_blocks"])

    def test_old_gate_fails_below_twenty_blocks_and_high_cv(self):
        blocks = {5: 20, 10: 10, 20: 3}
        plan, cells, combines = self._plan_and_parsed(blocks=blocks)
        rows, _, gates = c._diagnostics(plan, cells, combines)
        self.assertFalse(gates["old_gate_pass"])
        k20 = next(row for row in rows if row["sg"] == "A" and row["k"] == 20)
        self.assertEqual(k20["recipients_ge20"], 0)
        self.assertFalse(k20["old_gate_pass"])
        plan, cells, combines = self._plan_and_parsed(c_values=(0.4, 0.8, 1.6))
        _, _, gates = c._diagnostics(plan, cells, combines)
        self.assertFalse(gates["old_gate_pass"])
        self.assertGreater(gates["sg_gates"]["A"]["cross_k_cv"], 0.25)

    def test_formal_mode_does_not_select_a_primary_k(self):
        plan, cells, combines = self._plan_and_parsed(mode="formal", primary_k=None)
        rows, _, gates = c._diagnostics(plan, cells, combines)
        self.assertTrue(all(row["primary_k"] is None for row in rows))
        self.assertTrue(gates["formal_all"])


class FakeExecutionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.context = c.grid._load_context(include_legacy=False)
        cls.script_sha = hashlib.sha256(c.SCRIPT.read_bytes()).hexdigest()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.fake_cp, self.fake_sha = _fake_cp(self.root)
        self.stage_root = self.root / "stage"
        self.parameter = {
            "ne": 100.0,
            "mu": 0.01,
            "ne_text": "100",
            "mu_text": "0.01",
            "mode": "conditional_exploratory",
            "primary_k": 5,
        }

    def _cell_record(self):
        window = self.context["panel"]["windows"]["chr1A"]
        with mock.patch.object(c, "CP_PATH", self.fake_cp), mock.patch.object(
            c, "CP_SHA", self.fake_sha
        ):
            return c._cp_cell_record(
                1, window, 5, self.parameter, self.stage_root, self.script_sha
            )

    def _run_cell(self, mode="ok"):
        record = self._cell_record()
        with mock.patch.object(c, "CP_PATH", self.fake_cp), mock.patch.object(
            c, "CP_SHA", self.fake_sha
        ), mock.patch.object(
            c.grid, "_check_space", return_value={"ok": True}
        ), mock.patch.dict(os.environ, {"FAKE_CP_MODE": mode}):
            row = c._run_record(record, c._validate_cp_outputs)
            status = c._verify_record(record, c._validate_cp_outputs)
        return record, row, status

    def test_fake_cp_cell_validates_and_reads_back(self):
        record, row, status = self._run_cell()
        self.assertTrue(row["validated"])
        self.assertEqual(row["status"], "VALIDATED")
        self.assertEqual(row["cell_id"], "chr1A_k5")
        self.assertEqual(row["exit"], 0)
        self.assertTrue(row["cp_invoked"])
        self.assertEqual(len(row["output_files"]), 9)
        self.assertEqual(status["chunkcounts_shape"], [24, 24])
        self.assertEqual(status["region_blocks"], {d: 20 for d in c.EXPECTED_DONORS})

    def test_cp_failure_missing_output_bad_diag_and_bad_block_retain_status(self):
        for mode in ("fail", "missing", "bad_diag", "bad_block"):
            with self.subTest(mode=mode):
                with tempfile.TemporaryDirectory() as tmp:
                    self.stage_root = Path(tmp) / "stage"
                    with self.assertRaises(c.Refusal):
                        self._run_cell(mode)
                    status_path = Path(self._cell_record()["status_path"])
                    status = json.loads(status_path.read_text())
                    self.assertFalse(status["validated"])
                    self.assertEqual(status["status"], "FAILED")

    def test_cp_hash_change_refuses_before_workdir_creation(self):
        record = self._cell_record()
        record["cp_binary_sha256"] = "0" * 64
        with mock.patch.object(
            c.grid, "_check_space", return_value={"ok": True}
        ), mock.patch.dict(os.environ, {"FAKE_CP_MODE": "ok"}):
            with self.assertRaises(c.Refusal):
                c._run_record(record, c._validate_cp_outputs)
        self.assertFalse(Path(record["work_dir"]).exists())

    def test_full_fake_stage_is_completed_and_gates_are_reported(self):
        with mock.patch.object(c, "CP_PATH", self.fake_cp), mock.patch.object(
            c, "CP_SHA", self.fake_sha
        ), mock.patch.object(
            c.grid, "_check_space", return_value={"ok": True}
        ), mock.patch.object(
            c, "_validate_fresh_root", return_value={"path": str(self.stage_root)}
        ), mock.patch.dict(os.environ, {"FAKE_CP_MODE": "ok"}):
            summary = c._run_stage(
                execute=True,
                conditional_exploratory=True,
                root=self.stage_root,
            )
        self.assertEqual(summary["status"], "COMPLETED")
        self.assertEqual(summary["completed_cp_cells"], 45)
        self.assertEqual(summary["validated_cp_cells"], 45)
        self.assertEqual(summary["completed_combines"], 9)
        self.assertEqual(summary["validated_combines"], 9)
        self.assertEqual(summary["diagnostics"]["rows"], 9)
        self.assertEqual(summary["blocks"]["rows"], 216)
        self.assertTrue(summary["old_gate_pass"])
        self.assertFalse(summary["formal_all"])
        self.assertEqual(summary["exploratory_primary_k"], 5)
        self.assertTrue((self.stage_root / "plan.json").is_file())
        self.assertTrue((self.stage_root / "diagnostics.tsv").is_file())
        self.assertTrue((self.stage_root / "blocks.tsv").is_file())
        self.assertTrue((self.stage_root / "summary.json").is_file())
        self.assertEqual(len(list((self.stage_root / "cells").iterdir())), 45)
        self.assertEqual(len(list((self.stage_root / "combine").iterdir())), 9)


if __name__ == "__main__":
    unittest.main()
