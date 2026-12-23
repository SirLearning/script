#!/usr/bin/env python3
"""Tests for the LR24 all-vs-all OOB verifier.

The real checks use only the exposed 53run chr1A/B/D OOB bases and the
established 3-window x 4-corner single-recipient outputs.  Synthetic cases
exercise order, 24x24 shape, self-zero, non-negativity, row sums, fixed
parameters, and independent-forward failures.  No CP or write occurs.
"""
from __future__ import annotations

import json
import unittest
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from unittest.mock import patch

from predictive_oob_corners import forward
import lr24_oob_verify as v

RUN53 = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "53run_wheat_ibd_calibration"
)
OOB = RUN53 / "cp/predictive_v1"
PLAN = OOB / "oob_corner_plan.json"
OUT = OOB / "oob_corners_v1"


def _prefix(window, ne, mu):
    return OUT / f"{window}_n{ne}_m{str(mu).replace('.', 'p')}"


def _em_text(samples, values, ne, mu):
    return "".join(
        f"EMPAR for {sample}\n"
        f"0 {value:.10f} {ne:.10f} {mu:.10f}\n"
        for sample, value in zip(samples, values)
    )


def _chunk_row(sample, values):
    return sample + " " + " ".join(f"{value:.6f}" for value in values)


def _chunk_text(samples, rows):
    return "Recipient " + " ".join(samples) + "\n" + "\n".join(rows) + "\n"


def _fixture(ne=10.0, mu=0.01):
    samples = [f"S{i:02d}" for i in range(24)]
    sequences = [format(i, "06b") for i in range(24)]
    positions = [100 + 100 * i for i in range(6)]
    rates = [1e-4] * 6
    vectors = [
        forward([s for j, s in enumerate(sequences) if j != i],
                sequences[i], positions, rates, ne, mu)
        for i in range(24)
    ]
    phase = "24\n6\nP " + " ".join(map(str, positions)) + "\n" + "\n".join(sequences) + "\n"
    ids = "".join(f"{sample}\t{sample}\t1\n" for sample in samples)
    rec = "start.pos recom.rate.perbp\n" + "".join(
        f"{pos}\t{rate}\n" for pos, rate in zip(positions, rates)
    )
    rows = []
    for i, sample in enumerate(samples):
        values = [0.0 if i == j else 1.0 for j in range(24)]
        rows.append(_chunk_row(sample, values))
    return {
        "phase": phase,
        "ids": ids,
        "rec": rec,
        "em": _em_text(samples, vectors, ne, mu),
        "chunk": _chunk_text(samples, rows),
        "samples": samples,
        "ne": ne,
        "mu": mu,
    }


class LegacyEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = json.loads(PLAN.read_text())
        cls.inputs = {}
        for window in cls.plan["windows"]:
            root = OOB / f"oob_{window}"
            cls.inputs[window] = v.load_inputs(
                root / "donors.phase", root / "donors.ids", root / "donors.rec"
            )

    def test_three_windows_twelve_corners_single_recipient(self):
        tasks = 0
        for window in self.plan["windows"]:
            samples, sequences, positions, rates = self.inputs[window]
            idx = samples.index(self.plan["recipient"])
            target = sequences[idx]
            donors = [s for j, s in enumerate(sequences) if j != idx]
            self.assertEqual(len(donors), 23)
            for corner in self.plan["corners"]:
                ne, mu = corner["Ne"], corner["mu"]
                prefix = _prefix(window, ne, mu)
                em = v._em_rows(Path(str(prefix) + ".EMprobs.out").read_text())
                self.assertEqual(len(em), 1)
                self.assertEqual(em[0]["id"], self.plan["recipient"])
                vector = forward(donors, target, positions, rates, ne, mu)
                diff = abs(vector - em[0]["logL"])
                called = sum(base in "01" for base in target)
                self.assertEqual(called, len(positions))
                self.assertLessEqual(diff, v.FORWARD_ABS_TOL)
                self.assertLessEqual(diff / called, v.FORWARD_CALL_TOL)
                header, old_chunk = v._chunk_rows(
                    Path(str(prefix) + ".chunkcounts.out").read_text()
                )
                self.assertEqual(header, ["Recipient"] + samples)
                self.assertEqual(len(old_chunk), 1)
                self.assertEqual(len(old_chunk[0]["values"]), 24)
                self.assertEqual(old_chunk[0]["values"][idx], 0.0)
                tasks += 1
        self.assertEqual(tasks, 12)


def _old_all24(window, ne, mu):
    root = OOB / f"oob_{window}"
    samples, sequences, positions, rates = v.load_inputs(
        root / "donors.phase", root / "donors.ids", root / "donors.rec"
    )
    prefix = _prefix(window, ne, mu)
    old_em_text = Path(str(prefix) + ".EMprobs.out").read_text()
    old_chunk_text = Path(str(prefix) + ".chunkcounts.out").read_text()
    old_em = v._em_rows(old_em_text)
    _, old_chunk = v._chunk_rows(old_chunk_text)
    idx = samples.index(old_em[0]["id"])
    self_values = old_chunk[0]["values"]
    logs = [
        forward([s for j, s in enumerate(sequences) if j != i],
                sequences[i], positions, rates, ne, mu)
        for i in range(24)
    ]
    logs[idx] = old_em[0]["logL"]
    rows = []
    for i, sample in enumerate(samples):
        values = self_values if i == idx else [0.0 if i == j else 1.0 for j in range(24)]
        rows.append(_chunk_row(sample, values))
    return {
        "phase": (root / "donors.phase").read_text(),
        "ids": (root / "donors.ids").read_text(),
        "rec": (root / "donors.rec").read_text(),
        "em": _em_text(samples, logs, ne, mu),
        "chunk": _chunk_text(samples, rows),
        "old_em": old_em_text,
        "old_chunk": old_chunk_text,
        "samples": samples,
        "idx": idx,
    }


class All24Legacy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        plan = json.loads(PLAN.read_text())
        cls.window = "chr1A"
        cls.plan = plan
        cls.fixtures = [
            _old_all24(cls.window, corner["Ne"], corner["mu"])
            for corner in plan["corners"]
        ]

    def test_abd0339_matches_original_four_corners(self):
        for fixture, corner in zip(self.fixtures, self.plan["corners"]):
            result = v.verify_text(
                fixture["phase"], fixture["ids"], fixture["rec"],
                fixture["em"], fixture["chunk"],
                corner["Ne"], corner["mu"],
                legacy_em_text=fixture["old_em"],
                legacy_chunk_text=fixture["old_chunk"],
            )
            self.assertTrue(result["valid"])
            self.assertEqual(result["legacy"]["recipient"], "ABD_0339")
            self.assertEqual(
                result["legacy"]["chunkcounts_max_absolute_difference"], 0.0
            )
            self.assertLessEqual(
                result["legacy"]["logL_absolute_difference"], v.FORWARD_ABS_TOL
            )
            self.assertEqual(result["recipient_count"], 24)
            self.assertFalse(result["ne_scaled_by_donors"])

    def test_legacy_chunk_mismatch_fails(self):
        fixture = self.fixtures[0]
        corner = self.plan["corners"][0]
        lines = fixture["old_chunk"].splitlines()
        fields = lines[1].split()
        fields[2] = f"{float(fields[2]) + 1e-3:.6f}"
        lines[1] = " ".join(fields)
        with self.assertRaisesRegex(ValueError, "Legacy/current chunkcounts"):
            v.verify_text(
                fixture["phase"], fixture["ids"], fixture["rec"],
                fixture["em"], fixture["chunk"],
                corner["Ne"], corner["mu"],
                legacy_em_text=fixture["old_em"],
                legacy_chunk_text="\n".join(lines) + "\n",
            )


class SyntheticChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = _fixture()

    def _verify(self, **overrides):
        data = self.data | overrides
        return v.verify_text(
            data["phase"], data["ids"], data["rec"], data["em"], data["chunk"],
            data["ne"], data["mu"],
        )

    def test_valid_and_report(self):
        result = self._verify()
        self.assertTrue(result["valid"])
        self.assertTrue(result["order_match"])
        self.assertTrue(result["self_zero"])
        self.assertTrue(result["nonnegative"])
        self.assertLessEqual(result["max_forward_absolute_difference"], v.FORWARD_ABS_TOL)
        self.assertLessEqual(result["max_forward_per_call_difference"], v.FORWARD_CALL_TOL)
        self.assertEqual(result["min_row_sum"], 23.0)

    def test_emprobs_order(self):
        lines = self.data["em"].splitlines()
        changed = lines[2:4] + lines[0:2] + lines[4:]
        with self.assertRaisesRegex(ValueError, "recipient order"):
            self._verify(em="\n".join(changed) + "\n")

    def test_chunk_donor_order(self):
        lines = self.data["chunk"].splitlines()
        header = lines[0].split()
        header[1], header[2] = header[2], header[1]
        lines[0] = " ".join(header)
        with self.assertRaisesRegex(ValueError, "donor order"):
            self._verify(chunk="\n".join(lines) + "\n")

    def test_chunk_recipient_order(self):
        lines = self.data["chunk"].splitlines()
        lines[1], lines[2] = lines[2], lines[1]
        with self.assertRaisesRegex(ValueError, "recipient order"):
            self._verify(chunk="\n".join(lines) + "\n")

    def test_matrix_shape_self_negative_and_row_sum(self):
        rows = self.data["samples"]
        original = self.data["chunk"].splitlines()
        cases = {
            "self": [0.1] + [1.0] * 23,
            "negative": [0.0, -0.1] + [1.0] * 22,
            "zero row": [0.0] * 24,
            "width": [1.0] * 23,
        }
        for name, values in cases.items():
            with self.subTest(name=name):
                changed = original[:]
                changed[1] = _chunk_row(rows[0], values)
                pattern = {
                    "self": "Self chunk count",
                    "negative": "Negative or non-finite",
                    "zero row": "Non-positive row sum",
                    "width": "24 donor columns",
                }[name]
                with self.assertRaisesRegex(ValueError, pattern):
                    self._verify(chunk="\n".join(changed) + "\n")

    def test_rec_position_order(self):
        lines = self.data["rec"].splitlines()
        fields = lines[1].split()
        fields[0] = str(int(fields[0]) + 1)
        lines[1] = "\t".join(fields)
        with self.assertRaisesRegex(ValueError, "Rate position order"):
            self._verify(rec="\n".join(lines) + "\n")

    def test_fixed_parameters(self):
        lines = self.data["em"].splitlines()
        fields = lines[1].split()
        fields[2] = f"{self.data['ne'] + 1:.10f}"
        lines[1] = " ".join(fields)
        with self.assertRaisesRegex(ValueError, "fixed Ne"):
            self._verify(em="\n".join(lines) + "\n")

    def test_missing_recipient_row(self):
        lines = self.data["chunk"].splitlines()[:-1]
        with self.assertRaisesRegex(ValueError, "recipient order"):
            self._verify(chunk="\n".join(lines) + "\n")

    def test_forward_mismatch(self):
        lines = self.data["em"].splitlines()
        fields = lines[1].split()
        fields[1] = f"{float(fields[1]) + 1e-4:.10f}"
        lines[1] = " ".join(fields)
        with self.assertRaisesRegex(ValueError, "Official/vector mismatch"):
            self._verify(em="\n".join(lines) + "\n")


class CliOutput(unittest.TestCase):
    def test_valid_json_stdout(self):
        result = {"valid": True, "legacy": None}
        out = StringIO()
        with patch.object(v, "verify", return_value=result), redirect_stdout(out):
            code = v.main([
                "phase", "ids", "rec", "emprobs", "chunkcounts",
                "--ne", "10", "--mu", "0.01",
            ])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out.getvalue()), result)

    def test_invalid_json_stdout(self):
        out = StringIO()
        with patch.object(v, "verify", side_effect=ValueError("bad")), redirect_stdout(out):
            code = v.main([
                "phase", "ids", "rec", "emprobs", "chunkcounts",
                "--ne", "10", "--mu", "0.01",
            ])
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(out.getvalue()), {"valid": False, "error": "bad"})


if __name__ == "__main__":
    unittest.main(verbosity=2)
