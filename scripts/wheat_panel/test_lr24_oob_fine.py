#!/usr/bin/env python3
"""Tests for the R98 frozen 5x5 LR24 OOB fine-grid harness.

Real read-only cases use the accepted R92/R96 baseline.  Synthetic cases use a
fake CP executable written by the test and never invoke the official binary.
No scoring, k/c, c calibration, or write outside a temporary test directory is
performed.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import shlex
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import lr24_oob_fine as fine
import lr24_oob_grid as grid

FAKE_CP_TEMPLATE = r'''
import sys

args = sys.argv[1:]
mode = __import__("os").environ.get("FAKE_CP_MODE", "ok")
donors = __DONORS__
prefix = args[args.index("-o") + 1]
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
print("ChromoPainter completed successfully.")

def write(suffix, content):
    if mode == "missing" and suffix == ".samples.out.gz":
        return
    with open(prefix + suffix, "wb") as handle:
        handle.write(content)

em_lines = []
for donor in donors:
    em_lines.append("EMPAR for %s" % donor)
    em_lines.append("0 -100.0000000000 %.10f %.10f" % (ne, mu))
write(".EMprobs.out", ("\n".join(em_lines) + "\n").encode())

chunk_lines = ["Recipient " + " ".join(donors)]
for i, donor in enumerate(donors):
    row = [donor]
    for j in range(len(donors)):
        if i == j:
            row.append("1.000000" if mode == "bad_diag" else "0.000000")
        else:
            row.append("1.000000")
    chunk_lines.append(" ".join(row))
write(".chunkcounts.out", ("\n".join(chunk_lines) + "\n").encode())
for suffix in (
    ".chunklengths.out",
    ".mutationprobs.out",
    ".prop.out",
    ".regionchunkcounts.out",
    ".regionsquaredchunkcounts.out",
):
    write(suffix, b"fake\n")
write(".samples.out.gz", b"\x1f\x8bfake")
'''


def _synthetic_new_data(plan):
    data = {}
    for cell in plan["cells"]:
        if cell["format"] != fine.FINE_CELL_FORMAT:
            continue
        empar = {}
        raw = {}
        for index, recipient in enumerate(grid.EXPECTED_DONORS):
            value = -100.0 - index / 10.0
            empar[recipient] = value
            raw[recipient] = {"log_likelihood": f"{value:.10f}"}
        data[cell["cell_id"]] = {
            "empar": empar,
            "empar_raw": raw,
            "observed_markers": int(cell["marker_count"]),
        }
    return data


class RealFineBaselineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.context = grid._load_context(include_legacy=False)
        cls.baseline = fine._baseline(cls.context)
        cls.references, cls.center_data = fine._verify_centers(
            cls.context, cls.baseline
        )
        cls.script_entry = fine._source(fine.SCRIPT, None, "R98 fine runner")
        cls.plan_entry = fine._source(
            fine.OOB_FINE_PLAN, None, "R98 fine plan"
        )
        cls.plan = fine._build_plan(
            cls.context,
            cls.baseline,
            cls.references,
            fine.FINE_ROOT,
            cls.script_entry,
            cls.plan_entry,
        )

    def test_final_old_sha_and_r96_interior_winners(self):
        self.assertEqual(len(self.baseline["files"]), 19)
        self.assertEqual(
            self.baseline["r94b_context_fingerprint"],
            self.context["fingerprint"],
        )
        self.assertEqual(
            self.context["panel"]["manifest_sha256"], fine.INPUT_MANIFEST_SHA
        )
        self.assertEqual(
            self.context["freeze"]["fine_grid"], fine.FROZEN_FINE_RULE
        )
        winners = self.baseline["r96"]["score"]["winners"]
        self.assertEqual(set(winners), {"A", "B", "D"})
        for sg in grid.SG_NAMES:
            self.assertTrue(winners[sg]["accepted"])
            self.assertTrue(winners[sg]["unique"])
            self.assertFalse(winners[sg]["boundary"])
            self.assertEqual(winners[sg]["ne"], 100.0)
            self.assertEqual(winners[sg]["mu"], 0.01)
        self.assertTrue(self.baseline["r96"]["score"]["complete_300_cells"])

    def test_centers_are_verified_read_only_reuse(self):
        self.assertEqual(len(self.references), 15)
        self.assertEqual(len(self.center_data), 15)
        self.assertEqual(
            [ref["cell_id"] for ref in self.references],
            [fine._center_expected_cell_id(window) for window in grid.EXPECTED_WINDOWS],
        )
        for reference in self.references:
            self.assertTrue(reference["read_only_reuse"])
            self.assertEqual(reference["source_stage"], "remaining")
            self.assertEqual(
                reference["source_plan_sha256"], fine.R96_REMAINING_PLAN_SHA
            )
            self.assertEqual(
                reference["source_runner_sha256"], fine.OLD_R94B_RUNNER_SHA
            )
            self.assertEqual(reference["source_status_sha256"] != "", True)
            self.assertEqual(len(reference["source_output_files"]), 9)
            self.assertEqual(reference["marker_count"] > 0, True)
            self.assertEqual(
                set(self.center_data[reference["cell_id"]]["empar"]),
                set(grid.EXPECTED_DONORS),
            )

    def test_plan_has_exact_375_fine_cells_and_360_fresh(self):
        plan = self.plan
        self.assertEqual(plan["cell_count"], 375)
        self.assertEqual(plan["new_cell_count"], 360)
        self.assertEqual(plan["reused_center_count"], 15)
        self.assertEqual(len(plan["cells"]), 375)
        self.assertEqual(
            plan["sg_cell_counts"], {"A": 125, "B": 125, "D": 125}
        )
        new = [cell for cell in plan["cells"] if cell["format"] == fine.FINE_CELL_FORMAT]
        reused = [
            cell for cell in plan["cells"] if cell["format"] == fine.FINE_REUSE_FORMAT
        ]
        self.assertEqual(len(new), 360)
        self.assertEqual(len(reused), 15)
        self.assertEqual(
            [cell["window"] for cell in reused],
            list(grid.EXPECTED_WINDOWS),
        )
        for cell in reused:
            self.assertEqual(cell["Ne"], 100.0)
            self.assertEqual(cell["mu"], 0.01)
            self.assertEqual(cell["fine_grid"]["center"], True)
            self.assertIn(cell["reuse_sha256"], {
                grid._digest(reference) for reference in self.references
            })
        for window in grid.EXPECTED_WINDOWS:
            window_cells = [
                cell for cell in plan["cells"] if cell["window"] == window
            ]
            self.assertEqual(len(window_cells), 25)
            params = {
                (cell["fine_grid"]["ne_index"], cell["fine_grid"]["mu_index"])
                for cell in window_cells
            }
            self.assertEqual(len(params), 25)
            self.assertEqual(
                {pair for pair in itertools.product(range(5), repeat=2)},
                params,
            )
        self.assertEqual(
            plan["fine_grid"]["log10_offsets"], [-0.5, -0.25, 0.0, 0.25, 0.5]
        )
        for cell in new:
            self.assertEqual(cell["stage"], "fine")
            self.assertTrue(cell["prefix"].startswith(str(fine.FINE_ROOT) + "/cells/"))
            self.assertEqual(len(cell["argv"]), 24)
            self.assertEqual(cell["argv"][12:16], ["-s", "0", "-S", "20261219"])
            for flag in ("-k", "-c", "-f", "-u"):
                self.assertNotIn(flag, cell["argv"])

    def test_real_dry_run_is_no_cp_no_write(self):
        payload = fine._dry_run_payload(self.context)
        self.assertTrue(payload["status"] == "PASSED")
        self.assertFalse(payload["cp_invoked"])
        self.assertFalse(payload["files_written"])
        self.assertFalse(payload["scoring_performed"])
        self.assertEqual(payload["center_reuse"]["verified_count"], 15)
        self.assertEqual(payload["center_reuse"]["read_only"], True)
        self.assertEqual(payload["fine_grid"]["new_cell_count"], 360)
        self.assertEqual(payload["fine_grid"]["reused_center_count"], 15)
        self.assertEqual(payload["long_table"]["row_count"], 9000)
        self.assertEqual(payload["checks"]["final_old_sha_verified"], True)
        self.assertEqual(payload["checks"]["center_read_only_reused"], True)
        self.assertFalse(fine.FINE_ROOT.exists())
        self.assertFalse(fine.FINE_ROOT.is_symlink())

    def test_long_table_header_order_and_9000_recipient_rows(self):
        new_data = _synthetic_new_data(self.plan)
        rows = fine._long_rows(self.plan, self.center_data, new_data)
        self.assertEqual(len(rows), 9000)
        self.assertEqual(
            list(rows[0]),
            list(fine.LONG_HEADER),
        )
        self.assertEqual(
            list(fine.LONG_HEADER),
            ["window", "sg", "ne", "mu", "recipient", "observed_snps", "logL"],
        )
        self.assertEqual(rows[0]["window"], "chr1A")
        self.assertEqual(rows[0]["sg"], "A")
        self.assertEqual(rows[0]["ne"], "31.622776601683793")
        self.assertEqual(rows[0]["recipient"], grid.EXPECTED_DONORS[0])
        self.assertEqual(rows[0]["observed_snps"], 7276)
        text = fine._long_table_text(rows)
        self.assertEqual(len(text.splitlines()), 9001)
        self.assertTrue(text.startswith("window\tsg\tne\tmu\trecipient\tobserved_snps\tlogL\n"))
        self.assertTrue(text.endswith("\n"))

    def test_old_sha_mismatch_is_refused(self):
        with mock.patch.object(fine, "R96_REMAINING_PLAN_SHA", "0" * 64):
            with self.assertRaises(fine.Refusal):
                fine._baseline(self.context)

    def test_execute_is_explicit(self):
        with self.assertRaises(fine.Refusal):
            fine._run_fine_stage(execute=False)


class SyntheticReadbackTests(unittest.TestCase):
    """Exercise readback/long-table verification without 360 CP processes."""

    @classmethod
    def setUpClass(cls):
        cls.context = grid._load_context(include_legacy=False)
        cls.baseline = fine._baseline(cls.context)
        cls.references, cls.center_data = fine._verify_centers(
            cls.context, cls.baseline
        )
        cls.script_entry = fine._source(fine.SCRIPT, None, "R98 fine runner")
        cls.plan_entry = fine._source(
            fine.OOB_FINE_PLAN, None, "R98 fine plan"
        )

    def test_synthetic_complete_readback(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "oob_fine_v1"
            root.mkdir(mode=0o700)
            plan = fine._build_plan(
                self.context,
                self.baseline,
                self.references,
                root,
                self.script_entry,
                self.plan_entry,
            )
            plan_path = root / "plan.json"
            grid._write_json_exclusive(plan_path, plan)
            new_data = _synthetic_new_data(plan)
            dummy_status = root / "dummy_status.json"
            dummy_status.write_text('{"status":"VALIDATED"}\n')
            rows = []
            statuses = {}
            for cell in plan["cells"]:
                if cell["format"] != fine.FINE_CELL_FORMAT:
                    continue
                status = {
                    "format": fine.FINE_CELL_FORMAT,
                    "stage": "fine",
                    "cell_id": cell["cell_id"],
                    "window": cell["window"],
                    "subgenome": cell["subgenome"],
                    "Ne": cell["Ne"],
                    "mu": cell["mu"],
                    "status": "VALIDATED",
                    "validated": True,
                    "cp_invoked": True,
                    "exit": 0,
                    "argv_sha256": cell["argv_sha256"],
                    "status_path": str(dummy_status),
                    "stdout_sha256": "0" * 64,
                    "runner_sha256": self.script_entry["sha256"],
                    "resources": {
                        "user_seconds": 0.1,
                        "system_seconds": 0.01,
                        "cpu_seconds": 0.11,
                        "elapsed_seconds": 0.2,
                        "max_rss_kbytes": 1000,
                        "percent_cpu": 50.0,
                    },
                }
                rows.append(status)
                statuses[cell["cell_id"]] = status
            long_rows = fine._long_rows(plan, self.center_data, new_data)
            long_path = root / "long.tsv"
            long_path.write_text(fine._long_table_text(long_rows))
            long_table = {
                "path": str(long_path),
                "sha256": hashlib.sha256(long_path.read_bytes()).hexdigest(),
                "bytes": long_path.stat().st_size,
                "header": list(fine.LONG_HEADER),
                "cell_count": 375,
                "recipient_count": 24,
                "row_count": len(long_rows),
            }
            summary = fine._summary_payload(
                root,
                plan,
                plan_path,
                rows,
                status="PASSED",
                error=None,
                failed_cell=None,
                long_table=long_table,
                started_utc=grid._utc(),
            )
            grid._write_json_exclusive(root / "summary.json", summary)
            with mock.patch.object(
                grid, "_validate_existing_stage_root", return_value=root
            ), mock.patch.object(
                grid, "_load_context", return_value=self.context
            ), mock.patch.object(
                fine, "_baseline", return_value=self.baseline
            ), mock.patch.object(
                fine,
                "_verify_centers",
                return_value=(self.references, self.center_data),
            ), mock.patch.object(
                fine,
                "_verify_new_cell",
                side_effect=lambda cell, expected: (
                    statuses[cell["cell_id"]],
                    new_data[cell["cell_id"]],
                ),
            ):
                result = fine._readback(root=root)
        self.assertEqual(result["status"], "PASSED")
        self.assertEqual(result["unique_window_cells"], 375)
        self.assertEqual(result["reused_centers"], 15)
        self.assertEqual(result["fresh_cells"], 360)
        self.assertEqual(result["long_rows"], 9000)
        self.assertFalse(result["scoring_performed"])
        self.assertFalse(result["cp_invoked_by_readback"])


class FakeFineCellTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.context = grid._load_context(include_legacy=False)
        cls.script_sha = hashlib.sha256(fine.SCRIPT.read_bytes()).hexdigest()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.fake_python = self.root / "fake_cp.py"
        self.fake_python.write_text(
            FAKE_CP_TEMPLATE.replace(
                "__DONORS__", repr(list(grid.EXPECTED_DONORS))
            )
        )
        self.fake_cp = self.root / "fake_cp"
        self.fake_cp.write_text(
            "#!/bin/sh\nexec "
            + shlex.quote(sys.executable)
            + " -B "
            + shlex.quote(str(self.fake_python))
            + ' "$@"\n'
        )
        self.fake_cp.chmod(0o700)
        self.fake_sha = hashlib.sha256(self.fake_cp.read_bytes()).hexdigest()
        self.stage_root = self.root / "stage"
        self.stage_root.mkdir(mode=0o700)

    def _record(self):
        window = dict(self.context["panel"]["windows"]["chr1A"])
        with mock.patch.object(grid, "CP_PATH", self.fake_cp), mock.patch.object(
            grid, "CP_SHA", self.fake_sha
        ):
            return fine._new_cell_record(
                1,
                "chr1A",
                fine.FINE_NE[0],
                fine.FINE_MU[0],
                0,
                0,
                window,
                self.stage_root,
                self.script_sha,
            )

    def _run(self, mode):
        record = self._record()
        with mock.patch.object(grid, "CP_PATH", self.fake_cp), mock.patch.object(
            grid, "CP_SHA", self.fake_sha
        ), mock.patch.object(
            grid, "_check_space", return_value={"ok": True}
        ), mock.patch.dict(os.environ, {"FAKE_CP_MODE": mode}):
            row = fine._run_fine_cell(record)
            status, parsed = fine._verify_new_cell(record, self.script_sha)
        return record, row, status, parsed

    def test_successful_fake_cell_is_validated_and_read_back(self):
        record, row, status, parsed = self._run("ok")
        self.assertTrue(row["validated"])
        self.assertEqual(row["status"], "VALIDATED")
        self.assertTrue(row["cp_invoked"])
        self.assertEqual(row["exit"], 0)
        self.assertEqual(len(row["output_files"]), 9)
        self.assertEqual(status["status"], "VALIDATED")
        self.assertEqual(len(parsed["empar"]), 24)
        self.assertEqual(parsed["chunkcounts"]["shape"], [24, 24])
        self.assertTrue(Path(record["status_path"]).is_file())
        self.assertEqual(Path(record["cell_dir"]).is_dir(), True)

    def test_missing_output_fails_and_retains_partial_cell(self):
        with self.assertRaises(fine.Refusal):
            self._run("missing")
        status = fine._read_json(
            Path(self.root / "stage" / "cells" / "chr1A_n31.622776601683793_m0p0031622776601683794" / "status.json"),
            "failed fine cell",
        )
        self.assertFalse(status["validated"])
        self.assertEqual(status["status"], "FAILED")
        cell = Path(status["cell_dir"])
        self.assertTrue(cell.is_dir())
        self.assertFalse((cell / "run.samples.out.gz").exists())
        self.assertTrue((cell / "run.EMprobs.out").exists())

    def test_bad_diagonal_fails_and_is_retained(self):
        with self.assertRaises(fine.Refusal):
            self._run("bad_diag")
        status = fine._read_json(
            Path(self.root / "stage" / "cells" / "chr1A_n31.622776601683793_m0p0031622776601683794" / "status.json"),
            "bad diagonal fine cell",
        )
        self.assertFalse(status["validated"])
        self.assertEqual(status["status"], "FAILED")

    def test_cp_hash_change_refuses_before_cell_creation(self):
        record = self._record()
        record["cp_binary_sha256"] = "0" * 64
        with mock.patch.object(grid, "CP_PATH", self.fake_cp), mock.patch.object(
            grid, "CP_SHA", self.fake_sha
        ), mock.patch.object(
            grid, "_check_space", return_value={"ok": True}
        ):
            with self.assertRaises(fine.Refusal):
                fine._run_fine_cell(record)
        self.assertFalse(Path(record["cell_dir"]).exists())

    def test_existing_cell_directory_is_refused(self):
        record = self._record()
        Path(record["cell_dir"]).mkdir(parents=True, mode=0o700)
        with mock.patch.object(grid, "CP_PATH", self.fake_cp), mock.patch.object(
            grid, "CP_SHA", self.fake_sha
        ), mock.patch.object(
            grid, "_check_space", return_value={"ok": True}
        ):
            with self.assertRaises(FileExistsError):
                fine._run_fine_cell(record)


if __name__ == "__main__":
    unittest.main()
