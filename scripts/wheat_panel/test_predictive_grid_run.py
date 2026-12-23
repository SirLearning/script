#!/usr/bin/env python3
"""Tests for the training-only 20-cell grid and five-window pooling entry."""

import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

import predictive_grid_run as grid
from inventory import sha256
from predictive_grid_math import CELLS, forward_grid


def _contract():
    donors = tuple(f"D{index}" for index in range(4))
    tune = tuple(f"R{index}" for index in range(5))
    allowed = frozenset(donors + tune)
    manifest = {
        "freeze": "1" * 64,
        "export": "2" * 64,
        "keep": "3" * 64,
        "map_plan": "4" * 64,
        "v4_plan": "5" * 64,
    }
    return grid.Contract(
        cohorts={"lr24": grid.CohortSpec("lr24", donors, tune)},
        subgenomes={
            "A": tuple(f"chr{number}A" for number in range(1, 6)),
            "B": tuple(f"chr{number}B" for number in range(1, 6)),
            "D": tuple(f"chr{number}D" for number in range(1, 6)),
        },
        training_ids=allowed,
        manifest_sha256=manifest,
    )


class _MaskFixture:
    def __init__(
        self,
        root,
        contract,
        *,
        chromosome="chr1A",
        ids_order=None,
        gate=True,
        ineligible=(),
        tamper=False,
    ):
        self.root = Path(root)
        self.contract = contract
        self.roots = grid.MaskRoots(
            frozen=self.root / "frozen", extension=self.root / "extension"
        )
        self.chromosome = chromosome
        self.directory = grid.mask_directory(chromosome, contract, self.roots)
        self.directory.mkdir(parents=True)
        self.spec = contract.cohorts["lr24"]
        self.sites = 100
        self.positions = tuple(1000 + index * 10000 for index in range(self.sites))
        self.eligible = [iid for iid in self.spec.tune if iid not in set(ineligible)]
        self.expected_names = list(self.spec.donors) + self.eligible
        self.names = (
            list(self.expected_names) if ids_order is None else list(ids_order)
        )
        self.ids_order = ids_order
        self.ineligible = tuple(ineligible)
        self.gate = gate
        self.tamper = tamper
        self.make()

    def _markers(self):
        text = ["chrom\tpos\tid\tref\talt\n"]
        for index, position in enumerate(self.positions):
            text.append(f"{self.chromosome}\t{position}\tm{index}\tA\tG\n")
        return "".join(text)

    def _callability(self):
        rows = ["sample\tobserved\ttotal\teligible\n"]
        for iid in self.spec.tune:
            observed = self.sites if iid in self.eligible else 0
            eligible = "true" if iid in self.eligible else "false"
            rows.append(f"{iid}\t{observed}\t{self.sites}\t{eligible}\n")
        return "".join(rows)

    @staticmethod
    def _sequence(prefix, length, missing=False):
        if missing:
            return "9" * length
        return "".join("0" if (index + prefix) % 2 else "1" for index in range(length))

    def _phase(self):
        names = self.names
        rows = [f"{len(names)}\n", f"{self.sites}\n", "P " + " ".join(map(str, self.positions)) + "\n"]
        for index, iid in enumerate(names):
            missing = iid in self.ineligible or iid not in self.eligible and iid not in self.spec.donors
            rows.append(self._sequence(index, self.sites, missing=missing) + "\n")
        return "".join(rows)

    def _callability_after_order(self):
        # Keep callability in the frozen tune order; ids/donors/phase carry the
        # requested order so an order violation is not hidden by the fixture.
        return self._callability()

    def _write(self, name, text):
        (self.directory / name).write_text(text)

    def make(self):
        ids = "".join(f"{iid}\t{iid}\t1\n" for iid in self.names)
        donors = "".join(
            f"{iid}\t{'D' if iid in self.spec.donors else 'R'}\n"
            for iid in self.names
        )
        rec = ["start.pos recom.rate.perbp\n"]
        for index, position in enumerate(self.positions):
            rate = 0.0 if index + 1 == self.sites else 1e-6
            rec.append(f"{position}\t{rate:.17g}\n")
        artifacts = {
            f"lr24.markers.tsv": self._markers(),
            f"lr24.callability.tsv": self._callability_after_order(),
            f"lr24.phase": self._phase(),
            f"lr24.ids": ids,
            f"lr24.donors": donors,
            f"lr24.rec": "".join(rec),
        }
        for name, text in artifacts.items():
            self._write(name, text)
        outputs = {
            str(self.directory / name): sha256(self.directory / name)
            for name in artifacts
        }
        inputs = {
            "/frozen/map_window_plan_v2.json": self.contract.manifest_sha256["map_plan"],
            "/frozen/cp45_execution_plan_v4.json": self.contract.manifest_sha256["v4_plan"],
            "/frozen/training45.keep": self.contract.manifest_sha256["keep"],
        }
        summary = {
            "chromosome": self.chromosome,
            "freeze_sha256": self.contract.manifest_sha256["freeze"],
            "export_sha256": self.contract.manifest_sha256["export"],
            "input_sha256": inputs,
            "cohorts": {
                "lr24": {
                    "counts": {"retained": self.sites},
                    "gate_pass": self.gate,
                    "span_cm": 10.0,
                    "max_gap_bp": 10000,
                    "max_step_cm": 1.0,
                    "tune_total": len(self.spec.tune),
                    "tune_eligible": len(self.eligible),
                    "output_sha256": outputs,
                }
            },
            "limits": "synthetic fixture",
        }
        (self.directory / "summary.json").write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n"
        )
        if self.tamper:
            with (self.directory / "lr24.markers.tsv").open("a") as handle:
                handle.write("# tampered\n")
        return self


class GridRunTest(unittest.TestCase):
    def test_real_chr1_in_memory_small_arrays_match_forward_grid(self):
        contract = grid.load_contract()
        mask = grid.load_window_mask("lr24", "chr1A", contract)
        self.assertGreaterEqual(mask.markers, 100)
        limit = 128
        donors = [sequence[:limit] for sequence in mask.donor_sequences[:4]]
        recipients = [sequence[:limit] for sequence in mask.recipient_sequences[:2]]
        positions = mask.positions[:limit]
        rates = mask.rates[:limit]
        log_likelihood, normalized, calls = grid.score_arrays(
            donors, recipients, positions, rates
        )
        expected, expected_calls = forward_grid(
            donors, recipients, positions, rates, CELLS
        )
        np.testing.assert_allclose(log_likelihood, expected, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(
            normalized, expected / expected_calls[:, None], rtol=0.0, atol=1e-12
        )
        self.assertEqual(list(map(int, calls)), list(map(int, expected_calls)))
        self.assertTrue(mask.recipients)
        self.assertTrue(set(mask.donors + mask.recipients) <= set(contract.training_ids))

    def test_real_chr1_existing_masks_all_cohorts_and_subgenomes(self):
        contract = grid.load_contract()
        counts = {"lr24": 11, "cl8": 2, "joint16": 4, "lr23_transfer": 11}
        for sg in ("A", "B", "D"):
            for cohort, expected_count in counts.items():
                mask = grid.load_window_mask(cohort, f"chr1{sg}", contract)
                self.assertEqual(len(mask.recipients), expected_count)
                self.assertTrue(
                    set(mask.donors + mask.recipients) <= set(contract.training_ids)
                )
                self.assertFalse(set(mask.donors) & set(mask.recipients))
                if cohort == "joint16":
                    self.assertEqual(set(contract.cohorts[cohort].classes.values()), {"LR", "CL"})

    def test_wrong_sample_order_is_refused(self):
        with tempfile.TemporaryDirectory() as temp:
            contract = _contract()
            spec = contract.cohorts["lr24"]
            wrong = list(reversed(list(spec.donors) + list(spec.tune)))
            fixture = _MaskFixture(temp, contract, ids_order=wrong)
            with self.assertRaises(grid.Refusal) as raised:
                grid.load_window_mask("lr24", "chr1A", contract, fixture.roots)
            self.assertIn("order", str(raised.exception))

    def test_hash_gate_and_nontraining_refusals(self):
        with tempfile.TemporaryDirectory() as temp:
            contract = _contract()
            fixture = _MaskFixture(temp, contract, tamper=True)
            with self.assertRaises(grid.Refusal) as raised:
                grid.load_window_mask("lr24", "chr1A", contract, fixture.roots)
            self.assertIn("hash", str(raised.exception).lower())

            bad_contract = replace(
                contract, training_ids=frozenset(contract.training_ids - {"D0"})
            )
            with self.assertRaises(grid.Refusal) as raised:
                grid.load_window_mask("lr24", "chr1A", bad_contract, fixture.roots)
            self.assertIn("nontraining", str(raised.exception))

        with tempfile.TemporaryDirectory() as temp:
            contract = _contract()
            fixture = _MaskFixture(temp, contract, gate=False)
            with self.assertRaises(grid.Refusal) as raised:
                grid.load_window_mask("lr24", "chr1A", contract, fixture.roots)
            self.assertIn("gate", str(raised.exception).lower())

    def test_chr6_is_never_a_tuning_window(self):
        contract = _contract()
        with self.assertRaises(grid.Refusal):
            grid.mask_directory("chr6A", contract)
        with self.assertRaises(grid.Refusal):
            grid.mask_directory("chr7D", contract)

    def test_missing_window_refuses_and_writes_nothing(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            contract = _contract()
            for number in range(1, 5):
                _MaskFixture(root, contract, chromosome=f"chr{number}A")
            output_root = root / "grid"
            with self.assertRaises(grid.MissingWindows) as raised:
                grid.run_cohort_subgenome(
                    "lr24",
                    "A",
                    contract=contract,
                    roots=grid.MaskRoots(
                        frozen=root / "frozen", extension=root / "extension"
                    ),
                    output_root=output_root,
                )
            self.assertEqual(raised.exception.missing, ("chr5A",))
            self.assertFalse((output_root / "lr24" / "A").exists())

    def test_five_windows_are_scored_and_pooled(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            contract = _contract()
            for number in range(1, 6):
                _MaskFixture(root, contract, chromosome=f"chr{number}A")
            output_root = root / "grid"
            summary = grid.run_cohort_subgenome(
                "lr24",
                "A",
                contract=contract,
                roots=grid.MaskRoots(
                    frozen=root / "frozen", extension=root / "extension"
                ),
                output_root=output_root,
            )
            self.assertEqual(summary["windows"], [f"chr{number}A" for number in range(1, 6)])
            self.assertEqual(summary["common_recipients"], list(contract.cohorts["lr24"].tune))
            self.assertEqual(len(summary["pooled"]["surface"]), 20)
            self.assertTrue(summary["pooled"]["eligible"])
            out_dir = output_root / "lr24" / "A"
            self.assertEqual(len(summary["window_files"]), 5)
            for item in summary["window_files"]:
                path = out_dir / item["name"]
                self.assertTrue(path.is_file())
                self.assertEqual(sha256(path), item["sha256"])
            saved = json.loads((out_dir / "summary.json").read_text())
            self.assertEqual(saved["mask_summary_sha256"].keys(), set(summary["windows"]))

    def test_recipient_not_eligible_in_one_window_is_excluded_from_pool(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            contract = _contract()
            for number in range(1, 6):
                _MaskFixture(
                    root,
                    contract,
                    chromosome=f"chr{number}A",
                    ineligible=("R4",) if number == 3 else (),
                )
            summary = grid.run_cohort_subgenome(
                "lr24",
                "A",
                contract=contract,
                roots=grid.MaskRoots(
                    frozen=root / "frozen", extension=root / "extension"
                ),
                output_root=root / "grid",
            )
            self.assertEqual(
                summary["common_recipients"],
                ["R0", "R1", "R2", "R3"],
            )
            self.assertEqual(summary["excluded_from_pool"][0]["sample"], "R4")
            self.assertEqual(
                summary["excluded_from_pool"][0]["missing_windows"], ["chr3A"]
            )
            self.assertFalse(summary["pooled"]["eligible"])


if __name__ == "__main__":
    unittest.main()
