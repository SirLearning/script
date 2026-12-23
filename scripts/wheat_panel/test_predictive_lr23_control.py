#!/usr/bin/env python3
"""Synthetic tests for the training-only lr23 four-corner control plan."""

import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import predictive_grid_run as grid
import predictive_lr23_control as control
from inventory import sha256


class _Fixture:
    def __init__(self, root):
        self.root = Path(root)
        self.manifest = {
            "freeze": "1" * 64,
            "export": "2" * 64,
            "keep": "3" * 64,
            "map_plan": "4" * 64,
            "v4_plan": "5" * 64,
        }
        self.donors = tuple(f"D{index}" for index in range(23))
        self.tune = tuple(f"R{index}" for index in range(11))
        self.roots = grid.MaskRoots(
            frozen=self.root / "frozen", extension=self.root / "extension"
        )
        self.contract = grid.Contract(
            cohorts={
                control.COHORT: grid.CohortSpec(
                    control.COHORT, self.donors, self.tune
                )
            },
            subgenomes={
                "A": ("chr1A",),
                "B": ("chr1B",),
                "D": ("chr1D",),
            },
            training_ids=frozenset(self.donors + self.tune),
            manifest_sha256=self.manifest,
        )
        self.paths = {}
        for chromosome in control.CHROMS:
            self.paths[chromosome] = self._make_mask(chromosome)

    def _sequences(self, sites, chromosome_index):
        sequences = []
        for index in range(len(self.donors)):
            sequences.append(
                "".join(
                    "0" if (index + position + chromosome_index) % 2 else "1"
                    for position in range(sites)
                )
            )
        for index in range(len(self.tune)):
            if index == 0:
                sequences.append(
                    "91"
                    + "".join(
                        "0" if (index + position + chromosome_index) % 2 else "1"
                        for position in range(2, sites)
                    )
                )
            else:
                sequences.append(
                    "".join(
                        "0"
                        if (index + position + chromosome_index) % 2
                        else "1"
                        for position in range(sites)
                    )
                )
        return sequences

    def _make_mask(self, chromosome):
        directory = self.roots.frozen / f"training_{chromosome}"
        directory.mkdir(parents=True)
        index = control.CHROMS.index(chromosome)
        sites = 100
        positions = tuple(1000 + 10000 * row for row in range(sites))
        sequences = self._sequences(sites, index)
        ids = directory / f"{control.COHORT}.ids"
        donors = directory / f"{control.COHORT}.donors"
        callability = directory / f"{control.COHORT}.callability.tsv"
        phase = directory / f"{control.COHORT}.phase"
        rec = directory / f"{control.COHORT}.rec"
        markers = directory / f"{control.COHORT}.markers.tsv"
        ids.write_text(
            "".join(f"{iid}\t{iid}\t1\n" for iid in self.donors + self.tune)
        )
        donors.write_text(
            "".join(f"{iid}\tD\n" for iid in self.donors)
            + "".join(f"{iid}\tR\n" for iid in self.tune)
        )
        observed = [sum(base in "01" for base in sequence) for sequence in sequences[23:]]
        callability.write_text(
            "sample\tobserved\ttotal\teligible\n"
            + "".join(
                f"{iid}\t{count}\t{sites}\ttrue\n"
                for iid, count in zip(self.tune, observed)
            )
        )
        phase.write_text(
            f"{len(sequences)}\n{sites}\nP "
            + " ".join(map(str, positions))
            + "\n"
            + "".join(sequence + "\n" for sequence in sequences)
        )
        rec.write_text(
            "start.pos recom.rate.perbp\n"
            + "".join(f"{position}\t1e-05\n" for position in positions)
        )
        markers.write_text(
            "chrom\tpos\tid\tref\talt\n"
            + "".join(
                f"{chromosome}\t{position}\tm{row}\tA\tG\n"
                for row, position in enumerate(positions)
            )
        )
        artifacts = {
            path.name: path for path in (ids, donors, callability, phase, rec, markers)
        }
        summary = {
            "chromosome": chromosome,
            "freeze_sha256": self.manifest["freeze"],
            "export_sha256": self.manifest["export"],
            "input_sha256": {
                str(self.root / "map_window_plan_v2.json"): self.manifest["map_plan"]
            },
            "cohorts": {
                control.COHORT: {
                    "gate_pass": True,
                    "tune_total": len(self.tune),
                    "tune_eligible": sum(count >= 50 for count in observed),
                    "counts": {"retained": sites},
                    "output_sha256": {
                        str(path): sha256(path) for path in artifacts.values()
                    },
                }
            },
        }
        (directory / "summary.json").write_text(
            json.dumps(summary, indent=2) + "\n"
        )
        return {"directory": directory, "summary": summary, "phase": phase}


class Lr23ControlTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.fixture = _Fixture(self.temp.name)
        self.output = Path(self.temp.name) / "lr23_control_v1"

    def test_plan_is_72_fixed_lr23_non_oob_tasks(self):
        plan = control.build_plan(
            self.fixture.contract, self.fixture.roots, self.output
        )
        self.assertEqual(plan["task_count"], 72)
        self.assertEqual(
            plan["task_count"], len(plan["chromosomes"]) * 4 * 2 * 3
        )
        self.assertEqual(plan["donor_count"], 23)
        self.assertEqual(plan["recipients"], ["R0", "R1"])
        self.assertTrue(plan["non_oob"])
        self.assertEqual(plan["masked"]["chr1A"]["first_nonmissing_index"], 1)
        self.assertEqual(plan["masked"]["chr1A"]["observed_calls"], 99)
        self.assertEqual(plan["masked"]["chr1A"]["masked_calls"], 98)
        self.assertFalse(self.output.exists())
        self.assertFalse(plan["output_root_exists"])
        payload = control.dry_payload(plan)
        self.assertNotIn("masks", payload)
        json.dumps(payload)

    def test_masked_phase_changes_only_first_nonmissing_base(self):
        plan = control.build_plan(
            self.fixture.contract, self.fixture.roots, self.output
        )
        mask = plan["masks"]["chr1A"]
        meta = plan["masked"]["chr1A"]
        destination = self.output / "masked.phase"
        destination.parent.mkdir(parents=True)
        control.write_masked_phase(
            mask,
            meta["recipient_sequence_index"],
            meta["first_nonmissing_index"],
            destination,
        )
        original = (mask.directory / f"{control.COHORT}.phase").read_text().splitlines()
        masked = destination.read_text().splitlines()
        self.assertEqual(original[:3], masked[:3])
        self.assertEqual(len(original), len(masked))
        changed = [
            index
            for index, (left, right) in enumerate(zip(original, masked))
            if left != right
        ]
        self.assertEqual(changed, [3 + meta["row_index"]])
        self.assertEqual(original[3 + meta["row_index"]][:2], "91")
        self.assertEqual(masked[3 + meta["row_index"]][:2], "99")
        self.assertEqual(
            sum(base in "01" for base in original[3 + meta["row_index"]]),
            99,
        )
        self.assertEqual(
            sum(base in "01" for base in masked[3 + meta["row_index"]]),
            98,
        )

    def test_threshold_rejects_absolute_and_per_call_failures(self):
        control.check_similarity(1.0, 1.0 + 1e-7, 100, "safe")
        with self.assertRaises(grid.Refusal):
            control.check_similarity(1.0, 1.0 + 2e-6, 1000000, "absolute")
        with self.assertRaises(grid.Refusal):
            control.check_similarity(1.0, 1.0 + 1.5e-7, 10, "per-call")
        with self.assertRaises(grid.Refusal):
            control.check_similarity(1.0, 1.0 + 1e-7, 0, "no-calls")
        with self.assertRaises(grid.Refusal):
            control.check_similarity(float("nan"), 1.0, 100, "nonfinite")

    def test_nontraining_id_is_refused_without_protected_access(self):
        contract = replace(
            self.fixture.contract,
            training_ids=self.fixture.contract.training_ids - {"R1"},
        )
        with self.assertRaises(grid.Refusal):
            control.build_plan(contract, self.fixture.roots, self.output)


if __name__ == "__main__":
    unittest.main()
