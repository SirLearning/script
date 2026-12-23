#!/usr/bin/env python3
"""Tests for the R94 LR24-only OOB grid harness.  No real CP is invoked."""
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

import lr24_oob_grid as grid

FAKE_CP_TEMPLATE = r'''
import os
import sys
import time

args = sys.argv[1:]
mode = os.environ.get("FAKE_CP_MODE", "ok")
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
if mode == "sleep":
    print("fake CP sleeping", flush=True)
    time.sleep(30.0)
    sys.exit(0)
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


def _empar_text(recipients, ne, mu, *, swap=False, bad_param=False, missing=False):
    rows = []
    ids = list(recipients)
    if swap:
        ids[0], ids[1] = ids[1], ids[0]
    for index, recipient in enumerate(ids):
        if missing and index == len(ids) - 1:
            continue
        rows.append(f"EMPAR for {recipient}")
        p_ne = ne + 0.001 if bad_param else ne
        rows.append(f"0 -100.0000000000 {p_ne:.10f} {mu:.10f}")
    return "\n".join(rows) + "\n"


def _chunk_text(recipients, *, diagonal="0.000000", swap_header=False, swap_rows=False):
    ids = list(recipients)
    header = list(ids)
    rows = []
    for row_index, row_id in enumerate(ids):
        entries = [row_id]
        for column in range(len(ids)):
            entries.append(diagonal if row_index == column else "1.000000")
        rows.append(entries)
    if swap_header:
        header[0], header[1] = header[1], header[0]
    if swap_rows:
        rows[0], rows[1] = rows[1], rows[0]
    lines = ["Recipient " + " ".join(header)]
    for row in rows:
        lines.append(" ".join(row))
    return "\n".join(lines) + "\n"


class RealFixtureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.context = grid._load_context(include_legacy=True)
        cls.pilot_plan = grid._stage_plan("pilot", grid.PILOT_ROOT, cls.context)

    def test_real_context_and_legacy_control(self):
        self.assertEqual(len(self.context["panel"]["windows"]), 15)
        self.assertEqual(len(self.context["panel"]["input_files"]), 60)
        self.assertEqual(self.context["panel"]["manifest_sha256"], grid.INPUT_MANIFEST_SHA)
        reference = self.context["legacy_reference"]
        self.assertTrue(reference["all_pass"])
        self.assertEqual(reference["tasks"], 12)
        self.assertLessEqual(reference["max_abs_difference"], grid.FORWARD_ABS_TOL)
        self.assertLessEqual(reference["max_per_call_difference"], grid.FORWARD_CALL_TOL)

    def test_real_authoritative_scorer_and_component_05_binding(self):
        sources = self.context["sources"]
        scorer = [
            entry for entry in sources["modules"]
            if entry["role"] == "authoritative_oob_scoring"
        ]
        self.assertEqual(len(scorer), 1)
        self.assertEqual(scorer[0]["path"], str(grid.SCORE_SCRIPT))
        self.assertEqual(scorer[0]["sha256"], grid.SCORE_SHA)
        self.assertEqual(sources["component_ledger"]["sha256"],
                         grid.COMPONENT_LEDGER_SHA)
        components = self.context["components"]
        self.assertEqual(components["entry"]["sha256"], grid.COMPONENT_LEDGER_SHA)
        self.assertEqual(components["count"], 24)
        self.assertEqual(components["distinct_count"], 24)
        self.assertEqual(
            components["component_05"],
            {recipient: recipient for recipient in grid.EXPECTED_DONORS},
        )
        self.assertEqual(
            components["binding_sha256"],
            grid._digest([[rid, rid] for rid in grid.EXPECTED_DONORS]),
        )

    def test_stage_plans_have_300_unique_cells_and_24_token_argv(self):
        pilot = self.pilot_plan
        remaining = grid._stage_plan("remaining", grid.REMAINING_ROOT, self.context)
        self.assertEqual(pilot["cell_count"], 12)
        self.assertEqual(remaining["cell_count"], 288)
        pilot_ids = {cell["cell_id"] for cell in pilot["cells"]}
        remaining_ids = {cell["cell_id"] for cell in remaining["cells"]}
        all_ids = pilot_ids | remaining_ids
        self.assertEqual(len(all_ids), 300)
        self.assertFalse(pilot_ids & remaining_ids)
        self.assertEqual(
            {cell["window"] for cell in pilot["cells"]},
            set(grid.PILOT_WINDOWS),
        )
        corners = {
            (cell["Ne"], cell["mu"]) for cell in pilot["cells"]
        }
        self.assertEqual(
            corners,
            {(ne, mu) for ne in grid.CORNER_NE for mu in grid.CORNER_MU},
        )
        for cell in pilot["cells"] + remaining["cells"]:
            argv = cell["argv"]
            self.assertEqual(len(argv), 24)
            self.assertEqual(argv[0], str(grid.CP_PATH))
            self.assertEqual(argv[1], "cp")
            self.assertEqual(argv[3:8], ["-a", "0", "0", "-i", "0"])
            self.assertEqual(argv[8], "-n")
            self.assertEqual(argv[10], "-M")
            self.assertEqual(argv[12], "-s")
            self.assertEqual(argv[13], "0")
            self.assertEqual(argv[14], "-S")
            self.assertEqual(argv[15], str(grid.SEED))
            for flag in ("-g", "-t", "-r", "-o"):
                self.assertIn(flag, argv)
            for forbidden in ("-f", "-k", "-u", "-c"):
                self.assertNotIn(forbidden, argv)
            for name, path in cell["input_paths"].items():
                self.assertTrue(Path(path).is_file(), f"{name}: {path}")
            self.assertEqual(cell["effective_donor_count"], 23)
            self.assertEqual(cell["recipient_count"], 24)

    def test_real_dry_run_no_cp_or_writes(self):
        payload = grid._dry_run_payload(self.context)
        self.assertFalse(payload["cp_invoked"])
        self.assertFalse(payload["files_written"])
        self.assertFalse(payload["scoring_performed"])
        self.assertTrue(payload["scoring_evaluator_implemented"])
        self.assertEqual(payload["grid"]["all_cell_count"], 300)
        self.assertEqual(payload["stage_plans"]["pilot"]["cell_count"], 12)
        self.assertEqual(payload["stage_plans"]["remaining"]["cell_count"], 288)
        self.assertTrue(payload["stage_roots"]["both_fresh_and_not_symlinks"])
        self.assertFalse(grid.PILOT_ROOT.exists())
        self.assertFalse(grid.REMAINING_ROOT.exists())
        self.assertFalse(grid.SCORE_ROOT.exists())
        self.assertTrue(payload["score_root"]["fresh_and_not_symlink"])
        self.assertEqual(payload["score_root"]["root"], str(grid.SCORE_ROOT))
        self.assertTrue(payload["checks"]["score_root_fresh"])
        self.assertTrue(payload["checks"]["authoritative_scoring_engine"])
        self.assertTrue(payload["checks"]["component_05_bound"])
        self.assertTrue(payload["checks"]["no_cross_sg_consensus_required"])
        self.assertIn("score", payload["commands"])
        scoring = payload["scoring"]
        self.assertEqual(scoring["engine_sha256"], grid.SCORE_SHA)
        self.assertEqual(scoring["component_05_source"]["sha256"],
                         grid.COMPONENT_LEDGER_SHA)
        self.assertTrue(scoring["sg_independent"])
        self.assertFalse(scoring["cross_sg_consensus_required"])
        self.assertEqual(scoring["margin_rule"],
                         "strict top-second gap > 0.001; equality is near_tie")
        self.assertFalse(scoring["secondary_embedded_algorithm"])
        self.assertTrue(scoring["reads_complete_300_real_outputs"])
        self.assertIsNone(scoring["automatic_next_step"])
        self.assertFalse(scoring["fine_grid_started"])
        self.assertFalse(scoring["c_calibration_started"])

    def test_fresh_stage_root_refuses_existing_and_symlink(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_root = Path(tmp) / "run"
            run_root.mkdir(mode=0o700)
            (run_root / "audit_v3").mkdir(mode=0o700)
            stage = run_root / "oob_pilot_v1"
            self.assertEqual(
                grid._validate_fresh_stage_root(stage, run_root, "oob_pilot_v1"),
                stage,
            )
            stage.mkdir(mode=0o700)
            with self.assertRaises(FileExistsError):
                grid._validate_fresh_stage_root(stage, run_root, "oob_pilot_v1")
        with tempfile.TemporaryDirectory() as tmp:
            run_root = Path(tmp) / "run"
            run_root.mkdir(mode=0o700)
            (run_root / "audit_v3").mkdir(mode=0o700)
            real = run_root / "real"
            real.mkdir(mode=0o700)
            link = run_root / "oob_pilot_v1"
            link.symlink_to(real)
            with self.assertRaises((FileExistsError, grid.Refusal, OSError)):
                grid._validate_fresh_stage_root(link, run_root, "oob_pilot_v1")

    def test_invalid_input_manifest_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "bad_inputs"
            root.mkdir(mode=0o700)
            (root / "manifest.json").write_text("{}")
            with self.assertRaises(grid.Refusal):
                grid._load_panel(root)

    def test_explicit_execute_is_required(self):
        with self.assertRaises(grid.Refusal):
            grid._run_stage("pilot", execute=False)
        commands = grid._future_commands()
        self.assertIn("--execute", commands["pilot"])
        self.assertIn("--execute", commands["remaining"])
        self.assertTrue(commands["score"].endswith("lr24_oob_grid.py score"))

    def test_empar_parser_order_and_parameters(self):
        recipients = list(grid.EXPECTED_DONORS)
        text = _empar_text(recipients, 10, 0.0001)
        values, raw = grid._parse_ordered_empar(text, recipients, 10, 0.0001)
        self.assertEqual(set(values), set(recipients))
        self.assertEqual(raw[recipients[0]]["Ne"], "10.0000000000")
        with self.assertRaises(grid.Refusal):
            grid._parse_ordered_empar(
                _empar_text(recipients, 10, 0.0001, swap=True),
                recipients, 10, 0.0001,
            )
        with self.assertRaises(grid.Refusal):
            grid._parse_ordered_empar(
                _empar_text(recipients, 10, 0.0001, bad_param=True),
                recipients, 10, 0.0001,
            )
        with self.assertRaises(grid.Refusal):
            grid._parse_ordered_empar(
                _empar_text(recipients, 10, 0.0001, missing=True),
                recipients, 10, 0.0001,
            )

    def test_chunkcounts_strict_order_diagonal_and_positive_sums(self):
        recipients = list(grid.EXPECTED_DONORS)
        parsed = grid._parse_chunkcounts(
            _chunk_text(recipients), recipients, recipients
        )
        self.assertEqual(parsed["shape"], [24, 24])
        self.assertTrue(all(value > 0 for value in parsed["row_sums"]))
        with self.assertRaises(grid.Refusal):
            grid._parse_chunkcounts(
                _chunk_text(recipients, diagonal="1.000000"),
                recipients, recipients,
            )
        with self.assertRaises(grid.Refusal):
            grid._parse_chunkcounts(
                _chunk_text(recipients, swap_header=True),
                recipients, recipients,
            )
        with self.assertRaises(grid.Refusal):
            grid._parse_chunkcounts(
                _chunk_text(recipients, swap_rows=True),
                recipients, recipients,
            )

    def test_stdout_and_resources_parsers(self):
        argv = self.pilot_plan["cells"][0]["argv"]
        text = "\n".join([
            "Running in cp mode",
            *argv[1:],
            "num donor pops = 24",
            "Using individuals [1 - 24] as recipients",
            "Number of EM-runs = 0",
            "N_e value = 10.000000",
            "Global mutation value = 0.000100",
            "ChromoPainter completed successfully.",
            f'Command being timed: "{" ".join(argv)}"',
            "Exit status: 0",
        ]) + "\n"
        parsed = grid.official._parse_stdout(text, argv, 24, 24, 10, 0.0001)
        self.assertEqual(parsed["em_runs"], 0)
        bad = text.replace(f"\n{argv[2]}\n", "\nWRONG\n", 1)
        with self.assertRaises(grid.Refusal):
            grid.official._parse_stdout(bad, argv, 24, 24, 10, 0.0001)
        resources = grid.sp._parse_resources(
            "User time (seconds): 0.12\n"
            "System time (seconds): 0.03\n"
            "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:01.23\n"
            "Percent of CPU this job got: 100%\n"
            "Maximum resident set size (kbytes): 1234\n"
            "Exit status: 0\n"
        )
        self.assertEqual(resources["max_rss_kbytes"], 1234)
        self.assertEqual(resources["exit_status"], 0)


class EvaluationTests(unittest.TestCase):
    def _components(self):
        return {recipient: recipient for recipient in grid.EXPECTED_DONORS}

    def _observations(self, override=None, *, lead_step=0.01, missing=None):
        data = {}
        for window in grid.EXPECTED_WINDOWS:
            for i, ne in enumerate(grid.EXPECTED_NE):
                for j, mu in enumerate(grid.EXPECTED_MU):
                    if missing == (window, ne, mu):
                        continue
                    cell = {}
                    for recipient in grid.EXPECTED_DONORS:
                        score = -1.0 - lead_step * (abs(i - 2) + abs(j - 1))
                        if override is not None:
                            score = override(
                                window[-1], window, i, j, recipient, score
                            )
                        cell[recipient] = {
                            "log_likelihood": score * 100.0,
                            "observed_markers": 100,
                        }
                    data[(window, int(ne), float(mu))] = cell
        return data

    def test_authoritative_score_oob_is_called_for_each_sg(self):
        components = self._components()
        with mock.patch.object(grid.lrs, "score_oob", wraps=grid.lrs.score_oob) as spy:
            result = grid.evaluate_frozen_selection(
                self._observations(), components
            )
            self.assertEqual(spy.call_count, 3)
        self.assertEqual(result["scoring_engine"]["module"], "lr24_oob_score")
        self.assertEqual(result["scoring_engine"]["function"], "score_oob")
        self.assertEqual(result["scoring_engine"]["sha256"], grid.SCORE_SHA)
        self.assertTrue(result["sg_independent"])
        self.assertFalse(result["cross_sg_consensus_required"])
        self.assertTrue(result["no_shared_parameter_required_across_sg"])
        self.assertNotIn("accepted", result)
        for sg in grid.SG_NAMES:
            report = result["sg_results"][sg]
            self.assertTrue(report["accepted"])
            self.assertTrue(result["accepted_by_sg"][sg])
            self.assertEqual(report["leave_one_window"]["same_unique_winner"], 5)
            self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 24)
            self.assertEqual(report["leave_one_component"]["gate_applied"], False)
            self.assertEqual(report["leave_one_component"]["same_unique_winner"], 24)
            self.assertFalse(report["automatic_next_step"])
            self.assertEqual(
                (result["winners_by_sg"][sg]["Ne"],
                 result["winners_by_sg"][sg]["mu"]),
                (1000.0, 0.001),
            )
        self.assertTrue(result["any_sg_accepted"])

    def test_boundary_winner_is_rejected(self):
        def override(sg, window, i, j, recipient, default):
            return -1.0 if (i, j) == (0, 1) else -2.0

        result = grid.evaluate_frozen_selection(
            self._observations(override), self._components()
        )
        for sg in grid.SG_NAMES:
            self.assertFalse(result["accepted_by_sg"][sg])
            self.assertTrue(result["sg_results"][sg]["winner"]["boundary"])
        self.assertFalse(result["any_sg_accepted"])

    def test_exact_001_margin_is_near_tie(self):
        result = grid.evaluate_frozen_selection(
            self._observations(lead_step=0.001), self._components()
        )
        report = result["sg_results"]["A"]
        self.assertAlmostEqual(report["winner"]["gap_to_second"], 0.001, places=12)
        self.assertIn("near_tie", report["winner"]["failure_reasons"])
        self.assertFalse(report["winner"]["accepted"])
        self.assertFalse(report["accepted"])
        self.assertFalse(result["accepted_by_sg"]["A"])

    def test_leave_one_window_exact_001_is_not_retained(self):
        # Two windows favor the full winner by 0.0025; the other three by
        # 0.0005.  Full gap is 0.0013, but removing either strong window leaves
        # exactly 0.001, which a strict near-tie rule must not accept.
        strong = {"chr4A", "chr5A"}

        def override(sg, window, i, j, recipient, default):
            if sg != "A":
                return default
            if (i, j) == (2, 1):
                return -1.0
            if (i, j) == (1, 1):
                return -1.0 - (0.0025 if window in strong else 0.0005)
            return -10.0

        result = grid.evaluate_frozen_selection(
            self._observations(override), self._components()
        )
        report = result["sg_results"]["A"]
        self.assertTrue(report["winner"]["accepted"])
        self.assertAlmostEqual(report["winner"]["gap_to_second"], 0.0013, places=12)
        self.assertEqual(report["leave_one_window"]["same_unique_winner"], 3)
        self.assertFalse(report["leave_one_window"]["pass"])
        self.assertIn("leave_window_below_4_of_5", report["failure_reasons"])
        near_ties = [
            control for control in report["leave_one_window"]["controls"]
            if control["gap"] is not None
            and abs(control["gap"] - 0.001) < 1e-12
        ]
        self.assertEqual(len(near_ties), 2)
        for control in near_ties:
            self.assertFalse(control["winner_accepted"])
            self.assertIn("near_tie", control["failure_reasons"])
            self.assertFalse(control["same_unique_winner"])
        self.assertFalse(result["accepted_by_sg"]["A"])
        self.assertTrue(result["accepted_by_sg"]["B"])
        self.assertTrue(result["accepted_by_sg"]["D"])

    def test_leave_one_recipient_instability_is_rejected(self):
        critical = set(grid.EXPECTED_DONORS[:5])

        def override(sg, window, i, j, recipient, default):
            if sg != "A":
                return default
            if (i, j) == (2, 1):
                return -6.0 if recipient in critical else -10.0
            if (i, j) == (1, 1):
                return -10.0 if recipient in critical else -9.0
            return -20.0

        result = grid.evaluate_frozen_selection(
            self._observations(override), self._components()
        )
        report = result["sg_results"]["A"]
        self.assertTrue(report["winner"]["accepted"])
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 19)
        self.assertFalse(report["leave_one_recipient"]["pass"])
        self.assertIn("leave_recipient_below_80_percent", report["failure_reasons"])
        self.assertFalse(result["accepted_by_sg"]["A"])
        self.assertTrue(result["accepted_by_sg"]["B"])
        self.assertTrue(result["accepted_by_sg"]["D"])

    def test_leave_one_recipient_exact_001_is_not_retained(self):
        critical = set(grid.EXPECTED_DONORS[:5])
        high = 0.003375
        low = 0.0005

        def override(sg, window, i, j, recipient, default):
            if sg != "A":
                return default
            if (i, j) == (2, 1):
                return -1.0
            if (i, j) == (1, 1):
                return -1.0 - (high if recipient in critical else low)
            return -10.0

        result = grid.evaluate_frozen_selection(
            self._observations(override), self._components()
        )
        report = result["sg_results"]["A"]
        self.assertTrue(report["winner"]["accepted"])
        self.assertAlmostEqual(report["winner"]["gap_to_second"], 0.0010989583333333333, places=12)
        self.assertEqual(report["leave_one_recipient"]["same_unique_winner"], 19)
        near_ties = [
            control for control in report["leave_one_recipient"]["controls"]
            if control["omitted_recipient"] in critical
        ]
        self.assertEqual(len(near_ties), 5)
        for control in near_ties:
            self.assertAlmostEqual(control["gap"], 0.001, places=12)
            self.assertFalse(control["winner_accepted"])
            self.assertIn("near_tie", control["failure_reasons"])
            self.assertFalse(control["same_unique_winner"])
        self.assertFalse(result["accepted_by_sg"]["A"])
        self.assertTrue(result["accepted_by_sg"]["B"])
        self.assertTrue(result["accepted_by_sg"]["D"])

    def test_component_floor_blocks_acceptance_but_reports_component_deletions(self):
        components = {
            recipient: f"C{index % 4}"
            for index, recipient in enumerate(grid.EXPECTED_DONORS)
        }
        result = grid.evaluate_frozen_selection(
            self._observations(), components
        )
        for sg in grid.SG_NAMES:
            report = result["sg_results"][sg]
            self.assertEqual(report["component_count"], 4)
            self.assertFalse(report["component_floor_pass"])
            self.assertIn("fewer_than_five_components", report["failure_reasons"])
            self.assertFalse(report["accepted"])
            self.assertFalse(report["leave_one_component"]["gate_applied"])
            self.assertEqual(report["leave_one_component"]["total"], 4)

    def test_component_mapping_must_cover_exact_24_ids(self):
        components = self._components()
        components.pop(grid.EXPECTED_DONORS[0])
        with self.assertRaises(grid.Refusal):
            grid.evaluate_frozen_selection(self._observations(), components)

    def test_different_subgenomes_can_be_accepted_independently(self):
        def override(sg, window, i, j, recipient, default):
            if sg != "B":
                return default
            if (i, j) == (2, 1):
                return -5.0
            if (i, j) == (1, 1):
                return -1.0
            return -10.0

        result = grid.evaluate_frozen_selection(
            self._observations(override), self._components()
        )
        self.assertTrue(result["accepted_by_sg"]["A"])
        self.assertTrue(result["accepted_by_sg"]["B"])
        self.assertTrue(result["accepted_by_sg"]["D"])
        self.assertEqual(result["winners_by_sg"]["A"]["Ne"], 1000.0)
        self.assertEqual(result["winners_by_sg"]["B"]["Ne"], 100.0)
        self.assertNotEqual(
            (result["winners_by_sg"]["A"]["Ne"], result["winners_by_sg"]["A"]["mu"]),
            (result["winners_by_sg"]["B"]["Ne"], result["winners_by_sg"]["B"]["mu"]),
        )
        self.assertNotIn("errors", result)

    def test_missing_cell_is_rejected(self):
        with self.assertRaises(grid.Refusal):
            grid.evaluate_frozen_selection(
                self._observations(missing=("chr1A", 1000, 0.01)),
                self._components(),
            )

    def test_collect_score_observations_requires_complete_300(self):
        rows = []
        for window in grid.EXPECTED_WINDOWS:
            for ne in grid.EXPECTED_NE:
                for mu in grid.EXPECTED_MU:
                    rows.append({
                        "cell": {"window": window, "Ne": ne, "mu": mu},
                        "empar": {rid: -100.0 for rid in grid.EXPECTED_DONORS},
                        "marker_count": 100,
                    })

        def reference(stage, part):
            return {
                "stage": stage,
                "root": f"/synthetic/{stage}",
                "plan_path": f"/synthetic/{stage}/plan.json",
                "summary_path": f"/synthetic/{stage}/summary.json",
                "plan_sha256": "p" * 64,
                "summary_sha256": "s" * 64,
                "plan": {"fingerprint": "f" * 64},
                "summary": {"fingerprint": "f" * 64},
                "rows": part,
            }

        with mock.patch.object(grid, "_load_stage_for_score",
                               side_effect=[reference("pilot", rows[:12]),
                                            reference("remaining", rows[12:])]):
            observations, refs = grid._collect_score_observations({})
        self.assertEqual(len(observations), 300)
        self.assertEqual([ref["cell_count"] for ref in refs], [12, 288])
        with mock.patch.object(grid, "_load_stage_for_score",
                               side_effect=[reference("pilot", rows[:12]),
                                            reference("remaining", rows[12:-1])]):
            with self.assertRaises(grid.Refusal):
                grid._collect_score_observations({})

    def test_score_bundle_writes_each_sg_and_controls_exclusively(self):
        context = grid._load_context(include_legacy=False)
        evaluation = grid.evaluate_frozen_selection(
            self._observations(), context["components"]["component_05"]
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "oob_score_v1"
            with mock.patch.object(grid, "_check_space", return_value={"ok": True}):
                summary = grid._write_score_bundle(
                    root,
                    context,
                    [{"stage": "pilot", "cell_count": 12},
                     {"stage": "remaining", "cell_count": 288}],
                    evaluation,
                )
            self.assertEqual(summary["status"], "PASSED")
            self.assertEqual(summary["accepted_by_sg"], evaluation["accepted_by_sg"])
            self.assertFalse(summary["cross_sg_consensus_required"])
            self.assertTrue(summary["sg_independent"])
            self.assertFalse(summary["fine_grid_started"])
            self.assertFalse(summary["c_calibration_started"])
            self.assertIsNone(summary["automatic_next_step"])
            plan = json.loads((root / "plan.json").read_text())
            self.assertEqual(plan["scoring_engine"]["sha256"], grid.SCORE_SHA)
            self.assertEqual(plan["component_05_binding_sha256"],
                             context["components"]["binding_sha256"])
            for sg in grid.SG_NAMES:
                path = root / f"{sg}.json"
                payload = json.loads(path.read_text())
                self.assertEqual(payload["sg"], sg)
                self.assertEqual(payload["scoring_engine"]["sha256"], grid.SCORE_SHA)
                score = payload["score"]
                self.assertEqual(len(score["ranking"]), 20)
                self.assertEqual(len(score["leave_one_window"]["controls"]), 5)
                self.assertEqual(len(score["leave_one_recipient"]["controls"]), 24)
                self.assertEqual(len(score["leave_one_component"]["controls"]), 24)
                self.assertFalse(score["leave_one_component"]["gate_applied"])


class FakeCPTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.context = grid._load_context(include_legacy=True)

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
        return grid._make_cell_record(
            "pilot",
            1,
            "chr1A",
            10,
            0.0001,
            window,
            self.stage_root,
            cp_path=self.fake_cp,
            cp_sha=self.fake_sha,
            time_path=grid.TIME_PATH,
            time_sha=grid.TIME_SHA,
            runner_sha=None,
        )

    def _run(self, mode, **kwargs):
        with mock.patch.dict(os.environ, {"FAKE_CP_MODE": mode}):
            return grid._run_cell(
                self._record(),
                expected_time_sha=grid.TIME_SHA,
                storage_check=lambda stage_root, reserve: {"ok": True},
                **kwargs,
            )

    def test_successful_fake_cell_is_validated_and_retained(self):
        row = self._run("ok")
        self.assertTrue(row["validated"])
        self.assertEqual(row["status"], "VALIDATED")
        self.assertTrue(row["cp_invoked"])
        self.assertEqual(row["exit"], 0)
        self.assertEqual(len(row["output_files"]), 9)
        self.assertIn("stdout.log", {entry["name"] for entry in row["output_files"]})
        self.assertIn("resources", row)
        record = self._record()
        status = grid._verify_cell_evidence(record)
        self.assertEqual(status["status"], "VALIDATED")
        outputs = grid._load_new_outputs(record)
        self.assertEqual(len(outputs["empar"]), 24)
        self.assertEqual(outputs["chunkcounts"]["shape"], [24, 24])

    def test_cp_hash_change_refuses_before_cell_creation(self):
        record = self._record()
        with self.assertRaises(grid.Refusal):
            grid._run_cell(
                record,
                expected_cp_sha="0" * 64,
                storage_check=lambda stage_root, reserve: {"ok": True},
            )
        self.assertFalse(Path(record["cell_dir"]).exists())

    def test_missing_output_fails_but_retains_partial_raw_files(self):
        with self.assertRaises(grid.Refusal):
            self._run("missing")
        record = self._record()
        status = grid._read_json_file(record["status_path"], "failed cell")
        self.assertEqual(status["status"], "FAILED")
        self.assertFalse(status["validated"])
        self.assertTrue(Path(record["stdout_path"]).exists())
        self.assertTrue(Path(str(record["prefix"]) + ".EMprobs.out").exists())
        self.assertFalse(Path(str(record["prefix"]) + ".samples.out.gz").exists())

    def test_nonzero_exit_is_recorded(self):
        with self.assertRaises(grid.Refusal):
            self._run("fail")
        record = self._record()
        status = grid._read_json_file(record["status_path"], "failed cell")
        self.assertEqual(status["status"], "FAILED")
        self.assertEqual(status["exit"], 3)
        self.assertEqual(status["resources"]["exit_status"], 3)
        self.assertTrue(status["cp_invoked"])

    def test_bad_diagonal_is_rejected(self):
        with self.assertRaises(grid.Refusal):
            self._run("bad_diag")
        record = self._record()
        status = grid._read_json_file(record["status_path"], "failed cell")
        self.assertFalse(status["validated"])

    def test_timeout_stops_process_group_and_records_status(self):
        with self.assertRaises(grid.Refusal):
            self._run("sleep", timeout_seconds=0.2)
        record = self._record()
        status = grid._read_json_file(record["status_path"], "failed cell")
        self.assertTrue(status["timed_out"])
        self.assertFalse(status["validated"])
        self.assertTrue(status["cp_invoked"])

    def test_existing_cell_directory_is_refused(self):
        record = self._record()
        Path(record["cell_dir"]).mkdir(parents=True, mode=0o700)
        with self.assertRaises(FileExistsError):
            self._run("ok")


if __name__ == "__main__":
    unittest.main()
