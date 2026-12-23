#!/usr/bin/env python3
"""Synthetic tests for the R103 lr24_fs_report program.

No genotype, protected material, fineSTRUCTURE, ChromoPainter, or real R101
result is read or executed.  Test directories are deliberately left in place;
the tests never delete or clean files.
"""

from __future__ import annotations

import copy
import csv
import json
import os
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path
from typing import Any, Sequence

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")

try:
    from . import lr24_fs as fs
    from . import lr24_fs_report as report
except ImportError:
    import lr24_fs as fs
    import lr24_fs_report as report


DONORS = list(fs.EXPECTED_DONORS)
DEGENERATE_CHAIN = "A_k5_s4104_kn"
AREAS = (
    "Europe",
    "WestAsia",
    "Africa",
    "Americas",
    "South&CentralAsia",
    "Oceania",
    "East Asia",
    "Unassigned",
)


def _write_tsv(
    path: Path, columns: Sequence[str], rows: Sequence[Sequence[Any]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _write_matrix(
    path: Path,
    matrix: np.ndarray,
    order: Sequence[str],
) -> None:
    """Write a synthetic mean-coincidence matrix in the chosen sample order."""

    path.parent.mkdir(parents=True, exist_ok=True)
    index = {sample: position for position, sample in enumerate(DONORS)}
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter=",", lineterminator="\n")
        writer.writerow(["coincidence", *order])
        for row_name in order:
            row_i = index[row_name]
            writer.writerow(
                [
                    row_name,
                    *[
                        f"{matrix[row_i, index[column_name]]:.12g}"
                        for column_name in order
                    ],
                ]
            )


def _write_maxstate(path: Path, labels: Sequence[int]) -> None:
    groups: dict[int, list[str]] = defaultdict(list)
    for sample, label in zip(DONORS, labels):
        groups[label].append(sample)
    body = "".join(
        f"({', '.join(groups[label])})" for label in sorted(groups)
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as handle:
        handle.write(f"<Pop>{body}</Pop>\n")


def _coassign(labels: Sequence[int]) -> np.ndarray:
    n = len(labels)
    matrix = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            matrix[i, j] = 1.0 if labels[i] == labels[j] else 0.0
    return matrix


def _base_labels(k: int, donor_count: int) -> list[int]:
    return [(index % k) + 1 for index in range(donor_count)]


def _coverage_by_sg() -> dict[str, list[str]]:
    return {
        "A": [f"C{(index % 10) + 1}" for index in range(len(DONORS))],
        "B": [f"C{((index + 3) % 10) + 1}" for index in range(len(DONORS))],
        "D": [f"C{((index + 7) % 10) + 1}" for index in range(len(DONORS))],
    }


def build_fixture(
    base: Path,
    *,
    permute: bool = False,
    label_shift: int = 0,
    degenerate_chain: str | None = DEGENERATE_CHAIN,
    coverage_duplicate: bool = False,
    label_extra_id: bool = False,
    summary_incomplete: bool = False,
) -> dict[str, Any]:
    """Create a synthetic complete 36-chain R101 result and coverage table."""

    input_root = base / "lr24_fs_v1"
    metrics = input_root / "metrics"
    coverage_path = base / "coverage_v1" / "v4_panel_coverage.tsv"
    output_root = base / "lr24_fs_report_v1"

    coverage_by_sg = _coverage_by_sg()
    area_by_donor = {
        sample: AREAS[index % len(AREAS)] for index, sample in enumerate(DONORS)
    }
    base_labels_by_k = {
        k: _base_labels(k, len(DONORS)) for k in fs.K_VALUES
    }

    chain_records: list[dict[str, Any]] = []
    matrices_by_chain: dict[str, np.ndarray] = {}
    chain_dir = input_root / "chains"

    for k in fs.K_VALUES:
        for sg in fs.SG_ORDER:
            for seed in report.R101C_SEEDS:
                start = report.R101C_START_TYPE
                chain_id = f"{sg}_k{k}_s{seed}_{start}"
                raw_labels = list(base_labels_by_k[k])
                if chain_id == degenerate_chain:
                    raw_labels = [1] * len(DONORS)
                labels = [value + label_shift for value in raw_labels]
                matrix = _coassign(raw_labels)
                matrices_by_chain[chain_id] = matrix
                representative_k = len(set(raw_labels))
                mode_k = representative_k
                degenerate = representative_k in fs.DEGENERATE_K_VALUES or (
                    mode_k in fs.DEGENERATE_K_VALUES
                )
                chain_records.append(
                    {
                        "chain_id": chain_id,
                        "sg": sg,
                        "k": k,
                        "seed": seed,
                        "start": start,
                        "raw_labels": raw_labels,
                        "labels": labels,
                        "representative_k": representative_k,
                        "mode_k": mode_k,
                        "degenerate": degenerate,
                    }
                )

    rows_chain_summary: list[list[Any]] = []
    rows_labels: list[list[Any]] = []
    manifest_chains: list[dict[str, Any]] = []
    primary_group_matrices: dict[tuple[str, int], list[np.ndarray]] = defaultdict(list)
    group_by_sg_k: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)

    for chain in chain_records:
        cid = chain["chain_id"]
        sg = chain["sg"]
        k = chain["k"]
        seed = chain["seed"]
        start = chain["start"]
        chain_directory = chain_dir / cid
        mean_path = chain_directory / "meancoincidence.csv"
        max_path = chain_directory / "maxstate.txt"
        order = list(reversed(DONORS)) if permute else list(DONORS)
        _write_matrix(mean_path, matrices_by_chain[cid], order)
        _write_maxstate(max_path, chain["labels"])

        mode = 1 if chain["degenerate"] else chain["mode_k"]
        rows_chain_summary.append(
            [
                sg,
                k,
                "primary" if k == fs.PRIMARY_MATRIX_K else "sensitivity",
                seed,
                start,
                cid,
                "complete",
                51,
                mode,
                "1" if chain["degenerate"] else "0.9",
                mode,
                mode,
                1,
                chain["representative_k"],
                "True" if chain["degenerate"] else "False",
                "True",
                "",
            ]
        )
        for index, sample in enumerate(DONORS):
            rows_labels.append(
                [
                    sg,
                    k,
                    seed,
                    start,
                    cid,
                    index + 1,
                    sample,
                    chain["labels"][index],
                    chain["representative_k"],
                ]
            )
        manifest_chains.append(
            {
                "chain_id": cid,
                "sg": sg,
                "k": k,
                "seed": seed,
                "start": start,
                "start_type": report.R101C_START_TYPE,
                "chain_design": report.R101C_CHAIN_DESIGN,
                "single_start_type": True,
                "cross_initialization_test": False,
                "independent_seeds_claim": True,
                "independent_random_streams_claim": True,
                "meancoincidence_csv": str(mean_path),
                "maxstate": str(max_path),
            }
        )
        (group_by_sg_k[(sg, k)]).append(chain)
        if k == fs.PRIMARY_MATRIX_K:
            (primary_group_matrices[(sg, k)]).append(matrices_by_chain[cid])

    _write_tsv(metrics / "chain_summary.tsv", report.CHAIN_SUMMARY_COLUMNS, rows_chain_summary)
    if permute:
        rows_labels = list(reversed(rows_labels))
    if label_extra_id:
        first = rows_labels[0]
        rows_labels.append(
            [
                first[0],
                first[1],
                first[2],
                first[3],
                first[4],
                99,
                "UNKNOWN_DONOR",
                1,
                first[8],
            ]
        )
    _write_tsv(metrics / "individual_labels.tsv", report.LABEL_COLUMNS, rows_labels)

    expected_means: dict[str, np.ndarray] = {}
    for sg in fs.SG_ORDER:
        for k in fs.K_VALUES:
            group = group_by_sg_k[(sg, k)]
            matrices = [matrices_by_chain[chain["chain_id"]] for chain in group]
            mean = np.mean(np.stack(matrices, axis=0), axis=0)
            order = list(reversed(DONORS)) if permute else list(DONORS)
            _write_matrix(metrics / f"consensus_{sg}_k{k}.csv", mean, order)
            if k == fs.PRIMARY_MATRIX_K:
                expected_means[sg] = mean
    if not np.allclose(
        expected_means["A"], np.mean(np.stack(primary_group_matrices[("A", 5)]), axis=0)
    ):
        raise AssertionError("Synthetic primary mean fixture is inconsistent")

    rows_pairs: list[list[Any]] = []
    for sg in fs.SG_ORDER:
        for k in fs.K_VALUES:
            group = group_by_sg_k[(sg, k)]
            for i in range(len(group)):
                for j in range(i + 1, len(group)):
                    first = group[i]
                    second = group[j]
                    ari = fs.adjusted_rand(first["labels"], second["labels"])
                    stats = fs.coassign_pair_stats(
                        matrices_by_chain[first["chain_id"]],
                        matrices_by_chain[second["chain_id"]],
                    )
                    rows_pairs.append(
                        [
                            sg,
                            k,
                            k,
                            first["seed"],
                            second["seed"],
                            first["start"],
                            second["start"],
                            first["chain_id"],
                            second["chain_id"],
                            "within_k",
                            f"{ari:.12g}",
                            f"{stats['mean_abs_diff']:.12g}",
                            f"{stats['max_abs_diff']:.12g}",
                            f"{stats['agreement_at_half']:.12g}",
                            (
                                f"{stats['pearson_r']:.12g}"
                                if stats["pearson_r"] is not None
                                else ""
                            ),
                        ]
                    )
    _write_tsv(metrics / "chain_pair_metrics.tsv", report.PAIR_COLUMNS, rows_pairs)

    complete = 35 if summary_incomplete else len(chain_records)
    summary = {
        "schema": fs.SUMMARY_SCHEMA,
        "status": (
            "conditional_exploratory_incomplete"
            if summary_incomplete
            else "conditional_exploratory_gate_failed"
        ),
        "design": {
            "chain_design": report.R101C_CHAIN_DESIGN,
            "start_type": report.R101C_START_TYPE,
            "start_flag": list(report.R101C_START_FLAG),
            "single_start_type": True,
            "cross_initialization_test": False,
            "independent_seeds_claim": True,
            "independent_random_streams_claim": True,
            "seeds": list(report.R101C_SEEDS),
            "start_modes": [report.R101C_START_TYPE],
        },
        "conditional_exploratory": True,
        "all_expected_chains_complete": not summary_incomplete,
        "primary_k5_gate_pass": False,
        "all_short_chain_gates_pass": False,
        "formal_convergence_supported": False,
        "claim_limit": (
            "Fine-grid thresholds did not pass; all analyses are conditional "
            "exploratory. Short-chain engineering diagnostics only. No formal "
            "convergence, biological cluster, ancestry, or production inference "
            "is established."
        ),
        "counts": {
            "expected_chains": len(chain_records),
            "complete_chains": complete,
            "failed_or_missing_chains": len(chain_records) - complete,
        },
        "thresholds": {
            "mode_fraction_min": fs.MODE_FRACTION_MIN,
            "min_interchain_ari": fs.MIN_INTERCHAIN_ARI,
            "max_coassign_mean_abs_diff": fs.MAX_COASSIGN_MEAN_ABS_DIFF,
            "min_extracted_iterations": fs.MIN_EXTRACTED_ITERATIONS,
            "degenerate_k_values": sorted(fs.DEGENERATE_K_VALUES),
        },
        "gates": [],
    }
    _write_json(metrics / "summary.json", summary)

    manifest = {
        "schema": fs.MANIFEST_SCHEMA,
        "status": "prepared",
        "output_root": str(input_root),
        "r92_identity": {"donor_order": list(DONORS)},
        "parameters": {
            "subgenomes": list(fs.SG_ORDER),
            "k_values": list(fs.K_VALUES),
            "main_k": fs.PRIMARY_MATRIX_K,
            "sensitivity_k": list(fs.SENSITIVITY_MATRIX_KS),
            "chain_design": report.R101C_CHAIN_DESIGN,
            "start_type": report.R101C_START_TYPE,
            "start_flag": list(report.R101C_START_FLAG),
            "single_start_type": True,
            "cross_initialization_test": False,
            "independent_seeds_claim": True,
            "independent_random_streams_claim": True,
            "seeds": list(report.R101C_SEEDS),
            "start_modes": [report.R101C_START_TYPE],
        },
        "chains": manifest_chains,
    }
    _write_json(input_root / "manifest.json", manifest)

    coverage_header = [
        "sample",
        "in_A",
        "area_coarse",
        "K10_A",
        "K10_B",
        "K10_D",
    ]
    coverage_rows: list[list[Any]] = []
    for index, sample in enumerate(DONORS):
        coverage_rows.append(
            [
                sample,
                1,
                area_by_donor[sample],
                coverage_by_sg["A"][index],
                coverage_by_sg["B"][index],
                coverage_by_sg["D"][index],
            ]
        )
    if permute:
        coverage_rows = list(reversed(coverage_rows))
    if coverage_duplicate:
        coverage_rows.append(list(coverage_rows[0]))
    _write_tsv(coverage_path, coverage_header, coverage_rows)

    expected_k10_ari: dict[str, float] = {}
    for chain in chain_records:
        if chain["k"] != fs.PRIMARY_MATRIX_K:
            continue
        k10_values = coverage_by_sg[chain["sg"]]
        expected_k10_ari[chain["chain_id"]] = fs.adjusted_rand(
            chain["raw_labels"], k10_values
        )

    return {
        "input_root": input_root,
        "coverage_path": coverage_path,
        "output_root": output_root,
        "manifest": manifest,
        "chain_records": chain_records,
        "expected_means": expected_means,
        "expected_k10_ari": expected_k10_ari,
        "coverage_by_sg": coverage_by_sg,
        "area_by_donor": area_by_donor,
    }


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


class Lr24FsReportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.base = Path(tempfile.mkdtemp(prefix="lr24_fs_report_test_complete_"))
        cls.fixture = build_fixture(
            cls.base, permute=True, label_shift=100
        )
        cls.result = report.run_report(
            cls.fixture["input_root"],
            cls.fixture["coverage_path"],
            cls.fixture["output_root"],
        )

    def test_output_files_and_summary(self) -> None:
        output = self.fixture["output_root"]
        expected = {
            "summary.md",
            "sample_metadata.tsv",
            "sensitivity.tsv",
            "sensitivity_pairs.tsv",
            "k10_comparison.tsv",
            "primary_k5_A.png",
            "primary_k5_A.pdf",
            "primary_k5_B.png",
            "primary_k5_B.pdf",
            "primary_k5_D.png",
            "primary_k5_D.pdf",
        }
        self.assertEqual(expected, {path.name for path in output.iterdir()})
        summary_text = (output / "summary.md").read_text(encoding="utf-8")
        self.assertIn("36/36 expected chains complete", summary_text)
        self.assertIn("n=24", summary_text)
        self.assertIn("Degenerate chains:", summary_text)
        self.assertIn("No formal convergence", summary_text)
        self.assertIn("does not force the chain partition to have 10 groups", summary_text)
        self.assertIn("not merged across subgenomes", summary_text)
        self.assertIn(
            "four seeds (4101, 4102, 4103, 4104) at the single `-I n` start",
            summary_text,
        )

    def test_permuted_rows_are_reindexed(self) -> None:
        self.assertEqual(list(self.result["mean_coassign"]), list(fs.SG_ORDER))
        for sg in fs.SG_ORDER:
            np.testing.assert_allclose(
                self.result["mean_coassign"][sg],
                self.fixture["expected_means"][sg],
                atol=1e-12,
                rtol=0.0,
            )
        _, rows = _read_tsv(self.fixture["output_root"] / "sample_metadata.tsv")
        self.assertEqual(len(rows), len(DONORS))
        self.assertEqual([row["sample"] for row in rows], DONORS)
        self.assertEqual(
            [row["area_coarse"] for row in rows],
            [self.fixture["area_by_donor"][sample] for sample in DONORS],
        )
        for row, index in zip(rows, range(len(DONORS))):
            self.assertEqual(row["donor_index"], str(index + 1))
            self.assertEqual(
                row["K10_A"], self.fixture["coverage_by_sg"]["A"][index]
            )
            self.assertEqual(
                row["K10_B"], self.fixture["coverage_by_sg"]["B"][index]
            )
            self.assertEqual(
                row["K10_D"], self.fixture["coverage_by_sg"]["D"][index]
            )

    def test_sensitivity_tables_and_degeneracy(self) -> None:
        _, chains = _read_tsv(self.fixture["output_root"] / "sensitivity.tsv")
        self.assertEqual(len(chains), 36)
        by_id = {row["chain_id"]: row for row in chains}
        self.assertEqual(by_id[DEGENERATE_CHAIN]["representative_K"], "1")
        self.assertEqual(by_id[DEGENERATE_CHAIN]["sampled_K_mode"], "1")
        self.assertEqual(by_id[DEGENERATE_CHAIN]["degenerate"], "True")
        self.assertEqual(by_id[DEGENERATE_CHAIN]["n_donors"], "24")
        self.assertEqual(
            by_id["A_k5_s4101_kn"]["representative_K"], "5"
        )
        self.assertEqual(by_id["A_k5_s4101_kn"]["degenerate"], "False")
        self.assertEqual({row["start"] for row in chains}, {"kn"})
        self.assertEqual(
            {int(row["seed"]) for row in chains}, set(report.R101C_SEEDS)
        )
        self.assertEqual(
            {int(row["k"]) for row in chains}, {5, 10, 20}
        )
        self.assertEqual(len({row["chain_id"] for row in chains}), 36)
        self.assertEqual(
            {(row["sg"], int(row["k"])) for row in chains},
            {(sg, k) for sg in fs.SG_ORDER for k in fs.K_VALUES},
        )
        _, pairs = _read_tsv(self.fixture["output_root"] / "sensitivity_pairs.tsv")
        self.assertEqual(len(pairs), 54)
        self.assertEqual({row["relation"] for row in pairs}, {"within_k"})
        self.assertTrue(all(float(row["ari"]) >= -1.0 for row in pairs))
        self.assertTrue(all(float(row["ari"]) <= 1.0 for row in pairs))
        self.assertTrue(all(row["n_donors"] == "24" for row in pairs))

    def test_k10_comparison_uses_per_sg_columns_and_ari(self) -> None:
        _, rows = _read_tsv(self.fixture["output_root"] / "k10_comparison.tsv")
        self.assertEqual(len(rows), 12)
        by_id = {row["chain_id"]: row for row in rows}
        self.assertEqual(
            {row["sg"] for row in rows}, set(fs.SG_ORDER)
        )
        for chain_id, expected_ari in self.fixture["expected_k10_ari"].items():
            row = by_id[chain_id]
            self.assertAlmostEqual(
                float(row["ari_chain_vs_k10"]), expected_ari, places=11
            )
            self.assertEqual(
                row["k10_column"], report.K10_COLUMNS[row["sg"]]
            )
            self.assertEqual(row["k10_n_categories"], "10")
            self.assertEqual(row["n_donors"], "24")
            self.assertEqual(
                row["degenerate"],
                "True" if chain_id == DEGENERATE_CHAIN else "False",
            )

    def test_png_pdf_and_exclusive_output(self) -> None:
        output = self.fixture["output_root"]
        for sg in fs.SG_ORDER:
            png = (output / f"primary_k5_{sg}.png").read_bytes()
            pdf = (output / f"primary_k5_{sg}.pdf").read_bytes()
            self.assertTrue(png.startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertTrue(pdf.startswith(b"%PDF"))
        with self.assertRaises(report.ReportError):
            report.run_report(
                self.fixture["input_root"],
                self.fixture["coverage_path"],
                self.fixture["output_root"],
            )

    def test_unknown_label_donor_refused(self) -> None:
        base = Path(tempfile.mkdtemp(prefix="lr24_fs_report_test_bad_label_"))
        fixture = build_fixture(base, label_extra_id=True)
        with self.assertRaises(report.ReportError):
            report.run_report(
                fixture["input_root"],
                fixture["coverage_path"],
                fixture["output_root"],
            )
        self.assertFalse(fixture["output_root"].exists())

    def test_duplicate_coverage_donor_refused(self) -> None:
        base = Path(tempfile.mkdtemp(prefix="lr24_fs_report_test_bad_cov_"))
        fixture = build_fixture(base, coverage_duplicate=True)
        with self.assertRaises(report.ReportError):
            report.run_report(
                fixture["input_root"],
                fixture["coverage_path"],
                fixture["output_root"],
            )
        self.assertFalse(fixture["output_root"].exists())

    def test_mixed_matrix_id_refused(self) -> None:
        base = Path(tempfile.mkdtemp(prefix="lr24_fs_report_test_bad_matrix_"))
        labels = _base_labels(5, len(DONORS))
        matrix = _coassign(labels)
        path = base / "mixed.csv"
        _write_matrix(path, matrix, DONORS)
        text = path.read_text(encoding="utf-8")
        path.write_text(
            text.replace(f",{DONORS[-1]}", ",UNKNOWN_DONOR", 1),
            encoding="utf-8",
        )
        with self.assertRaises(report.ReportError):
            report._read_coassign_matrix(path, DONORS)

    def test_r101c_design_fields_are_required(self) -> None:
        summary = json.loads(
            (self.fixture["input_root"] / "metrics" / "summary.json").read_text(
                encoding="utf-8"
            )
        )
        bad_summary = copy.deepcopy(summary)
        bad_summary["design"]["start_flag"] = ["-I", "1"]
        with self.assertRaises(report.ReportError):
            report._validate_completion(bad_summary, self.fixture["chain_records"])
        bad_summary = copy.deepcopy(summary)
        bad_summary["design"]["start_modes"] = ["k1", "kn"]
        with self.assertRaises(report.ReportError):
            report._validate_completion(bad_summary, self.fixture["chain_records"])

        bad_manifest = copy.deepcopy(self.fixture["manifest"])
        bad_manifest["parameters"]["start_flag"] = ["-I", "1"]
        with self.assertRaises(report.ReportError):
            report._validate_manifest(bad_manifest)
        bad_manifest = copy.deepcopy(self.fixture["manifest"])
        bad_manifest["chains"][0]["start_type"] = "k1"
        with self.assertRaises(report.ReportError):
            report._validate_manifest(bad_manifest)
        bad_manifest = copy.deepcopy(self.fixture["manifest"])
        bad_manifest["chains"][0]["cross_initialization_test"] = True
        with self.assertRaises(report.ReportError):
            report._validate_manifest(bad_manifest)

    def test_incomplete_summary_refused(self) -> None:
        base = Path(tempfile.mkdtemp(prefix="lr24_fs_report_test_incomplete_"))
        fixture = build_fixture(base, summary_incomplete=True)
        with self.assertRaises(report.ReportError):
            report.run_report(
                fixture["input_root"],
                fixture["coverage_path"],
                fixture["output_root"],
            )
        self.assertFalse(fixture["output_root"].exists())


if __name__ == "__main__":
    unittest.main()
