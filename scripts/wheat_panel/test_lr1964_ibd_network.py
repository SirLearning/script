#!/usr/bin/env python3
"""Synthetic, single-core checks for the LR1964 SG network layer.

The default tests use in-memory corruption fixtures and read the retained
``ibd_net_smoke_v1`` outputs read-only.  They do not read real LR1964 data and
do not create temporary files, so the no-cleanup production rule is preserved.
Two gated real-Rscript smoke tests write retained artifacts only under the
shared run root's new ``ibd_net_smoke_v1`` and ``ibd_net_smoke_v2`` directories.
"""

from __future__ import annotations

import contextlib
import copy
import csv
import gzip
import io
import json
import math
import os
import re
import subprocess
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import lr1964_ibd_network as network


class TargetCardinalityTests(unittest.TestCase):
    def test_1964_nodes_and_unordered_pairs(self) -> None:
        self.assertEqual(network.EXPECTED_SAMPLES, 1964)
        self.assertEqual(network.EXPECTED_PAIRS, 1927666)
        self.assertEqual(network.EXPECTED_PAIRS, 1964 * 1963 // 2)
        self.assertEqual(7 * network.EXPECTED_PAIRS, 13493662)

    def test_each_subgenome_has_exactly_seven_verified_chromosomes(self) -> None:
        self.assertEqual(network.SGS, ("A", "B", "D"))
        for sg in network.SGS:
            chroms = network.chromosomes_for_sg(sg)
            self.assertEqual(len(chroms), 7)
            self.assertEqual(len(set(chroms)), 7)
            self.assertEqual(chroms[0], f"chr1{sg}")
            self.assertEqual(chroms[-1], f"chr7{sg}")
            self.assertEqual({c[-1] for c in chroms}, {sg})
        self.assertEqual(len(set(network.SG_CHROMS["A"]) | set(network.SG_CHROMS["B"]) | set(network.SG_CHROMS["D"])), 21)

    def test_network_pair_schema_has_no_fabricated_per_edge_length_fields(self) -> None:
        self.assertNotIn("min_length_cm", network.NETWORK_PAIR_FIELDS)
        self.assertNotIn("threshold_cm", network.NETWORK_PAIR_FIELDS)
        self.assertFalse(any("length" in field or "threshold" in field for field in network.NETWORK_PAIR_FIELDS))
        self.assertEqual(
            network.NETWORK_PAIR_FIELDS,
            (
                "pair_index",
                "sample1",
                "sample2",
                "raw_cm",
                "strict_cm",
                "raw_sharing_fraction",
                "strict_sharing_fraction",
            ),
        )

    def test_source_interface_schemas(self) -> None:
        self.assertEqual(
            network.SOURCE_PAIR_FIELDS,
            (
                "chrom",
                "pair1",
                "pair2",
                "hap_combos",
                "raw_segments",
                "whole_total_cm",
                "whole_union_intervals",
                "whole_max_segment_cm",
                "strict_segments",
                "strict_total_cm",
                "strict_union_intervals",
                "strict_removed_segments",
                "strict_removed_cm",
                "min_segment_markers",
                "low_marker_segments_lt100",
            ),
        )
        self.assertEqual(network.SOURCE_THRESHOLD_FIELDS[-2:], ("isolated_nodes", "nodes_with_edge"))
        self.assertEqual(network.EXPECTED_LENGTHS, (2.0, 4.0, 6.0, 8.0, 10.0))


class PairAccumulatorTests(unittest.TestCase):
    def test_zero_fill_sum_across_chromosomes_and_preserve_isolate(self) -> None:
        ids = ("s1", "s2", "s3", "s4")
        accumulator = network.PairAccumulator(ids)
        self.assertEqual(accumulator.n_pairs, 6)
        self.assertEqual(list(accumulator.raw), [0.0] * 6)
        self.assertEqual(list(accumulator.strict), [0.0] * 6)

        accumulator.begin_chromosome()
        accumulator.add("s1", "s2", 1.5, 1.0)
        accumulator.add("s2", "s3", 2.0, 2.0)
        # Same pair on another chromosome is explicitly summed, not interval-
        # merged and not rejected as a duplicate.
        accumulator.begin_chromosome()
        accumulator.add("s2", "s1", 0.5, 0.3)

        self.assertEqual(accumulator.raw[0], 2.0)
        self.assertEqual(accumulator.strict[0], 1.3)
        self.assertEqual(accumulator.raw[3], 2.0)
        self.assertEqual(sum(accumulator.raw), 4.0)
        self.assertAlmostEqual(sum(accumulator.strict), 3.3)
        self.assertEqual(accumulator.positive_counts(), (2, 2))

        raw_nodes, strict_nodes = accumulator.node_totals()
        self.assertEqual(raw_nodes, [2.0, 4.0, 2.0, 0.0])
        self.assertEqual(self._compare_list(strict_nodes, [1.3, 3.3, 2.0, 0.0]), True)
        raw_degrees, strict_degrees = accumulator.node_degrees()
        self.assertEqual(raw_degrees, [1, 2, 1, 0])
        self.assertEqual(strict_degrees, [1, 2, 1, 0])
        self.assertEqual(raw_degrees[3], 0)
        raw_pair_sum = sum(accumulator.raw)
        self.assertEqual(sum(raw_nodes), 2.0 * raw_pair_sum)
        self.assertEqual(sum(raw_degrees), 2 * accumulator.positive_counts()[0])
        network._undirected_strength_evidence(
            "synthetic raw",
            node_sum=sum(raw_nodes),
            pair_sum=raw_pair_sum,
            node_degree_sum=sum(raw_degrees),
            edge_count=accumulator.positive_counts()[0],
            max_node_degree=max(raw_degrees),
        )

        pairs = list(accumulator.iter_pairs())
        self.assertEqual(len(pairs), 6)
        self.assertEqual((pairs[0][1], pairs[0][2], pairs[0][3], pairs[0][4]), ("s1", "s2", 2.0, 1.3))
        self.assertEqual((pairs[1][1], pairs[1][2], pairs[1][3], pairs[1][4]), ("s1", "s3", 0.0, 0.0))
        self.assertEqual((pairs[1][3], pairs[1][4]), (0.0, 0.0))

    @staticmethod
    def _compare_list(actual, expected) -> bool:
        return len(actual) == len(expected) and all(
            abs(a - b) < 1e-12 for a, b in zip(actual, expected)
        )

    def test_duplicate_within_one_chromosome_is_refused_but_new_chromosome_allowed(self) -> None:
        accumulator = network.PairAccumulator(("s1", "s2", "s3"))
        accumulator.begin_chromosome()
        accumulator.add("s1", "s2", 1.0, 1.0)
        with self.assertRaises(network.Refusal):
            accumulator.add("s1", "s2", 1.0, 1.0)
        accumulator.begin_chromosome()
        accumulator.add("s1", "s2", 0.1, 0.0)
        self.assertEqual(accumulator.raw[0], 1.1)

    def test_pair_invariants_are_checked(self) -> None:
        accumulator = network.PairAccumulator(("s1", "s2"))
        accumulator.begin_chromosome()
        with self.assertRaises(network.Refusal):
            accumulator.add("s1", "s2", 1.0, 1.2)
        with self.assertRaises(network.Refusal):
            accumulator.add("s1", "s2", -0.1, 0.0)
        with self.assertRaises(network.Refusal):
            accumulator.add("s1", "outside", 1.0, 1.0)
        with self.assertRaises(network.Refusal):
            accumulator.add("s1", "s1", 1.0, 1.0)

    def test_sub_epsilon_residual_never_creates_an_edge_or_node_strength(self) -> None:
        accumulator = network.PairAccumulator(("s1", "s2"))
        accumulator.begin_chromosome()
        accumulator.add("s1", "s2", 0.5 * network.LENGTH_EPS, 0.5 * network.LENGTH_EPS)
        self.assertEqual(accumulator.positive_counts(), (0, 0))
        self.assertEqual(accumulator.total_cm(), (0.0, 0.0))
        raw_nodes, strict_nodes = accumulator.node_totals()
        self.assertEqual(raw_nodes, [0.0, 0.0])
        self.assertEqual(strict_nodes, [0.0, 0.0])
        self.assertEqual(accumulator.node_degrees(), ([0, 0], [0, 0]))

        accumulator.begin_chromosome()
        accumulator.add("s1", "s2", 0.75 * network.LENGTH_EPS, 0.75 * network.LENGTH_EPS)
        self.assertEqual(accumulator.positive_counts(), (1, 1))
        raw_total, strict_total = accumulator.total_cm()
        self.assertAlmostEqual(raw_total, 1.25 * network.LENGTH_EPS)
        self.assertAlmostEqual(strict_total, 1.25 * network.LENGTH_EPS)
        raw_nodes, strict_nodes = accumulator.node_totals()
        self.assertAlmostEqual(raw_nodes[0], 1.25 * network.LENGTH_EPS)
        self.assertAlmostEqual(strict_nodes[1], 1.25 * network.LENGTH_EPS)
        self.assertEqual(accumulator.node_degrees(), ([1, 1], [1, 1]))

    def test_undirected_strength_identity_rejects_single_count_and_tampering(self) -> None:
        valid = dict(
            node_sum=8.0,
            pair_sum=4.0,
            node_degree_sum=4,
            edge_count=2,
            max_node_degree=2,
        )
        evidence = network._undirected_strength_evidence("valid", **valid)
        self.assertEqual(evidence["expected_node_sum_cm"], 8.0)
        self.assertEqual(evidence["difference_cm"], 0.0)

        single_count = {**valid, "node_sum": 4.0}
        with self.assertRaisesRegex(network.Refusal, "double-count mismatch"):
            network._undirected_strength_evidence("single-count", **single_count)

        changed_total = {**valid, "pair_sum": 3.5}
        with self.assertRaisesRegex(network.Refusal, "double-count mismatch"):
            network._undirected_strength_evidence("changed-pair", **changed_total)

        bad_degrees = {**valid, "node_degree_sum": 3}
        with self.assertRaisesRegex(network.Refusal, "degree double-count mismatch"):
            network._undirected_strength_evidence("bad-degrees", **bad_degrees)

        isolated = network._undirected_strength_evidence(
            "isolated",
            node_sum=0.0,
            pair_sum=0.0,
            node_degree_sum=0,
            edge_count=0,
            max_node_degree=0,
        )
        self.assertEqual(isolated["allowed_difference_cm"], 0.0)
        self.assertEqual(isolated["difference_cm"], 0.0)

    def test_pair_index_matches_upper_triangle_iteration_order(self) -> None:
        ids = ("s1", "s2", "s3", "s4")
        accumulator = network.PairAccumulator(ids)
        expected = []
        for i in range(4 - 1):
            for j in range(i + 1, 4):
                expected.append(network._pair_index(i, j, 4))
        self.assertEqual(expected, [0, 1, 2, 3, 4, 5])
        self.assertEqual([pair[0] for pair in accumulator.iter_pairs()], expected)
        self.assertEqual(network._pair_index(3, 0, 4), 2)
        with self.assertRaises(network.Refusal):
            network._pair_index(0, 0, 4)


class SourceNodeTableTests(unittest.TestCase):
    CHROM = "chr1A"
    SAMPLES = tuple(f"s{index:04d}" for index in range(network.EXPECTED_SAMPLES))

    def _rows(self) -> list[dict[str, object]]:
        rows: list[dict[str, object]] = []
        for sample in self.SAMPLES:
            linked = sample in ("s0001", "s0002")
            rows.append(
                {
                    "chrom": self.CHROM,
                    "sample": sample,
                    "whole_degree": 1 if linked else 0,
                    "whole_total_cm": 5.0 if linked else 0.0,
                    "strict_degree": 1 if linked else 0,
                    "strict_total_cm": 3.0 if linked else 0.0,
                    "whole_isolated": 0 if linked else 1,
                    "strict_isolated": 0 if linked else 1,
                }
            )
        return rows

    def _tsv(self, rows: list[dict[str, object]]) -> bytes:
        header = "\t".join(network.SOURCE_NODE_FIELDS)
        body = [
            "\t".join(str(row[field]) for field in network.SOURCE_NODE_FIELDS)
            for row in rows
        ]
        return (header + "\n" + "\n".join(body) + "\n").encode("utf-8")

    def test_node_table_has_double_counted_strength_and_explicit_isolates(self) -> None:
        parsed = network._parse_node_table(
            self._tsv(self._rows()),
            Path("/synthetic/chr1A/node_table.tsv"),
            self.CHROM,
            self.SAMPLES,
        )
        self.assertEqual(parsed["whole_total_cm"], 10.0)
        self.assertEqual(parsed["strict_total_cm"], 6.0)
        self.assertEqual(parsed["whole_isolated"], network.EXPECTED_SAMPLES - 2)
        self.assertEqual(parsed["strict_isolated"], network.EXPECTED_SAMPLES - 2)
        self.assertEqual(parsed["whole_degree_sum"], 2)
        self.assertEqual(parsed["strict_degree_sum"], 2)
        self.assertEqual(parsed["whole_max_degree"], 1)
        self.assertEqual(parsed["strict_max_degree"], 1)

        network._undirected_strength_evidence(
            "parsed whole",
            node_sum=parsed["whole_total_cm"],
            pair_sum=5.0,
            node_degree_sum=parsed["whole_degree_sum"],
            edge_count=1,
            max_node_degree=parsed["whole_max_degree"],
        )
        network._undirected_strength_evidence(
            "parsed strict",
            node_sum=parsed["strict_total_cm"],
            pair_sum=3.0,
            node_degree_sum=parsed["strict_degree_sum"],
            edge_count=1,
            max_node_degree=parsed["strict_max_degree"],
        )
        with self.assertRaisesRegex(network.Refusal, "double-count mismatch"):
            network._undirected_strength_evidence(
                "single count",
                node_sum=parsed["whole_total_cm"] / 2.0,
                pair_sum=5.0,
                node_degree_sum=parsed["whole_degree_sum"],
                edge_count=1,
                max_node_degree=parsed["whole_max_degree"],
            )

    def test_isolated_node_with_strength_or_bad_flag_is_refused(self) -> None:
        rows = copy.deepcopy(self._rows())
        rows[3]["whole_total_cm"] = 0.1
        with self.assertRaisesRegex(network.Refusal, "isolated node has positive strength"):
            network._parse_node_table(
                self._tsv(rows),
                Path("/synthetic/chr1A/node_table.tsv"),
                self.CHROM,
                self.SAMPLES,
            )

        rows = copy.deepcopy(self._rows())
        rows[3]["whole_isolated"] = 0
        with self.assertRaisesRegex(network.Refusal, "contradicts degree"):
            network._parse_node_table(
                self._tsv(rows),
                Path("/synthetic/chr1A/node_table.tsv"),
                self.CHROM,
                self.SAMPLES,
            )

    def test_precision_tolerance_is_derived_from_binary64_accumulation(self) -> None:
        bound = network._naive_sum_relative_error_bound(1964)
        self.assertGreater(bound, 0.0)
        self.assertLess(bound, 1e-12)

        valid = dict(
            pair_sum=4.0,
            node_degree_sum=4,
            edge_count=2,
            max_node_degree=1963,
        )
        expected = 8.0
        allowed = expected * bound + 8.0 * math.ulp(expected)
        accepted = network._undirected_strength_evidence(
            "within-bound", node_sum=expected + allowed * 0.25, **valid
        )
        self.assertGreater(accepted["allowed_difference_cm"], 0.0)
        with self.assertRaisesRegex(network.Refusal, "double-count mismatch"):
            network._undirected_strength_evidence(
                "beyond-bound", node_sum=expected + allowed * 2.0, **valid
            )


class SourceScopeTests(unittest.TestCase):
    def test_single_chromosome_requires_explicit_read_only_audit_scope(self) -> None:
        self.assertEqual(network._source_chromosome_scope("D"), network.SG_CHROMS["D"])
        self.assertEqual(
            network._source_chromosome_scope(
                "D", ("chr6D",), allow_partial=True
            ),
            ("chr6D",),
        )
        with self.assertRaisesRegex(network.Refusal, "only allowed for read-only"):
            network._source_chromosome_scope("D", ("chr6D",))
        with self.assertRaisesRegex(network.Refusal, "exactly one SG chromosome"):
            network._source_chromosome_scope(
                "D", ("chr6D", "chr1D"), allow_partial=True
            )
        with self.assertRaisesRegex(network.Refusal, "exactly one SG chromosome"):
            network._source_chromosome_scope(
                "D", ("chr6A",), allow_partial=True
            )
        with self.assertRaisesRegex(network.Refusal, "must name one chromosome"):
            network._source_chromosome_scope("D", allow_partial=True)


class ThresholdSummaryTests(unittest.TestCase):
    @staticmethod
    def _valid_rows():
        rows = []
        for scheme in ("whole", "strict"):
            for length in network.EXPECTED_LENGTHS:
                rows.append(
                    {
                        "chrom": "chr1A",
                        "scheme": scheme,
                        "min_length_cm": length,
                        "edges": 0,
                        "total_cm": 0.0,
                        "zero_edge_pairs": network.EXPECTED_PAIRS,
                        "isolated_nodes": 1964,
                        "nodes_with_edge": 0,
                    }
                )
        return rows

    def test_exact_two_by_five_grid_is_required(self) -> None:
        rows = self._valid_rows()
        verified = network._validate_threshold_rows(rows, "chr1A")
        self.assertEqual(len(verified), 10)
        self.assertEqual(verified[0]["scheme"], "whole")
        self.assertEqual(verified[0]["min_length_cm"], 2.0)

        missing = rows[:-1]
        with self.assertRaises(network.Refusal):
            network._validate_threshold_rows(missing, "chr1A")

        changed = self._valid_rows()
        changed[0]["min_length_cm"] = 12.0
        with self.assertRaises(network.Refusal):
            network._validate_threshold_rows(changed, "chr1A")

    def test_global_threshold_statistics_must_be_internally_consistent(self) -> None:
        rows = self._valid_rows()
        rows[0]["edges"] = 1
        rows[0]["zero_edge_pairs"] = network.EXPECTED_PAIRS - 1
        rows[0]["isolated_nodes"] = 1962
        rows[0]["nodes_with_edge"] = 2
        network._validate_threshold_rows(rows, "chr1A")

        bad_isolates = self._valid_rows()
        bad_isolates[0]["isolated_nodes"] = 1963
        bad_isolates[0]["nodes_with_edge"] = 0
        with self.assertRaises(network.Refusal):
            network._validate_threshold_rows(bad_isolates, "chr1A")

        bad_chrom = self._valid_rows()
        bad_chrom[0]["chrom"] = "chr1B"
        with self.assertRaises(network.Refusal):
            network._validate_threshold_rows(bad_chrom, "chr1A")

    def test_length_summary_schema_is_explicitly_per_chromosome(self) -> None:
        self.assertEqual(network.SEGMENT_CHROM_FIELDS[0], "sg")
        self.assertEqual(network.SEGMENT_CHROM_FIELDS[-1], "scope")
        self.assertIn("sum_chromosome_edges_NOT_DEDUPLICATED", network.SEGMENT_TOTAL_FIELDS)
        self.assertIn("sum_chromosome_total_cm", network.SEGMENT_TOTAL_FIELDS)


class LeidenConfigTests(unittest.TestCase):
    def test_full_grid_and_extended_primary_seeds(self) -> None:
        result_dir = network.ROOT / "network_v2" / "A"
        rows = network.build_leiden_config(result_dir)
        self.assertEqual(len(rows), 52)
        for mode in ("raw", "strict"):
            selected = [row for row in rows if row["mode"] == mode]
            self.assertEqual(len(selected), 26)
            primary = [row for row in selected if row["primary"] == 1]
            self.assertEqual([row["seed"] for row in primary], list(range(4101, 4111)))
            for row in primary:
                self.assertEqual(row["threshold"], 0.01)
                self.assertEqual(row["resolution"], 1.0)
            sensitive = [row for row in selected if row["primary"] == 0]
            self.assertEqual(len(sensitive), 16)
            self.assertEqual({row["seed"] for row in sensitive}, {4101, 4102})
            self.assertEqual({row["threshold"] for row in sensitive}, {0.01, 0.05, 0.10})
            self.assertEqual({row["resolution"] for row in sensitive}, {0.5, 1.0, 2.0})
            self.assertEqual(
                {row["seed"] for row in selected if row["threshold"] == 0.01 and row["resolution"] == 1.0},
                set(range(4101, 4111)),
            )
        self.assertEqual(len({row["run_id"] for row in rows}), 52)
        self.assertTrue(all(Path(row["edge_file"]).is_absolute() for row in rows))
        self.assertEqual(set(network.graph_edge_names()), {
            f"graph_edges_{mode}_{label}.tsv.gz"
            for mode in ("raw", "strict")
            for label in network.THRESHOLD_LABELS
        })


class SourceProvenanceTests(unittest.TestCase):
    CHROM = "chr1A"
    ROOT = Path("/data/home/tusr1/synthetic/lr1964_netB")
    PATHS = {
        "vcf": ROOT / "phase_v1" / CHROM / "lr.vcf.gz",
        "map": ROOT / "markers_v1" / CHROM / "lr.map",
        "ids": ROOT / "cohort_v1" / "lr.ids",
        "gaps": ROOT / "maps_v1" / f"{CHROM}.gaps.tsv",
    }
    INPUT_HASHES = {
        "vcf": "a" * 64,
        "map": "b" * 64,
        "ids": "c" * 64,
        "gaps": "d" * 64,
    }
    ACCEPTANCE_HASHES = {
        "vcf": "a" * 64,
        "map": "b" * 64,
        "ids": "c" * 64,
        "marker_manifest": "e" * 64,
    }

    def _acceptance(self):
        fields = {
            "status": "complete",
            "chrom": self.CHROM,
            "vcf_sha256": self.ACCEPTANCE_HASHES["vcf"],
            "map_sha256": self.ACCEPTANCE_HASHES["map"],
            "ids_sha256": self.ACCEPTANCE_HASHES["ids"],
            "marker_manifest_sha256": self.ACCEPTANCE_HASHES["marker_manifest"],
        }
        return {
            "path": str(network.phase_accepted_path(self.ROOT, self.CHROM)),
            "sha256": "f" * 64,
            "bytes": 512,
            "fields": fields,
            "actual_sha256": dict(self.ACCEPTANCE_HASHES),
            "actual_bytes": {
                "vcf": 100,
                "map": 20,
                "ids": 30,
                "marker_manifest": 40,
            },
            "marker_manifest_path": str(
                network.marker_manifest_path(self.ROOT, self.CHROM)
            ),
            "verified": True,
        }

    def _manifest(self, nested: bool):
        if nested:
            input_hashes = {
                role: {
                    "path": str(self.PATHS[role]),
                    "sha256": digest,
                    "bytes": 1,
                    "expected": [],
                    "verified_against_upstream": True,
                }
                for role, digest in self.INPUT_HASHES.items()
            }
        else:
            input_hashes = dict(self.INPUT_HASHES)
        return {
            "schema": "lr1964_hapibd_manifest_v1",
            "status": "complete",
            "chrom": self.CHROM,
            "accepted_sentinel": self._acceptance(),
            "input_hashes": input_hashes,
        }

    def test_manifest_accepts_exact_current_phase_and_both_hash_shapes(self) -> None:
        acceptance = self._acceptance()
        for nested, expected_style in ((True, "info"), (False, "sha256")):
            provenance = network._validate_source_provenance(
                self._manifest(nested),
                self.CHROM,
                acceptance,
                self.INPUT_HASHES,
                self.PATHS,
            )
            self.assertEqual(provenance["input_hash_style"], expected_style)
            self.assertEqual(provenance["input_hashes"], self.INPUT_HASHES)
            self.assertEqual(provenance["accepted_sentinel_sha256"], "f" * 64)

    def test_tampered_manifest_hashes_and_sentinel_are_refused(self) -> None:
        acceptance = self._acceptance()
        cases = []
        bad_hash = self._manifest(False)
        bad_hash["input_hashes"]["map"] = "0" * 64
        cases.append((bad_hash, self.INPUT_HASHES, acceptance))

        bad_sentinel = self._manifest(False)
        bad_sentinel["accepted_sentinel"]["fields"]["vcf_sha256"] = "0" * 64
        cases.append((bad_sentinel, self.INPUT_HASHES, acceptance))

        bad_actual = dict(self.INPUT_HASHES)
        bad_actual["gaps"] = "0" * 64
        cases.append((self._manifest(False), bad_actual, acceptance))

        changed_live = copy.deepcopy(acceptance)
        changed_live["actual_sha256"]["marker_manifest"] = "0" * 64
        cases.append((self._manifest(False), self.INPUT_HASHES, changed_live))

        bad_nested_path = self._manifest(True)
        bad_nested_path["input_hashes"]["vcf"]["path"] = "/wrong/lr.vcf.gz"
        cases.append((bad_nested_path, self.INPUT_HASHES, acceptance))

        for manifest, actual_hashes, live_acceptance in cases:
            with self.subTest(manifest=manifest):
                with self.assertRaises(network.Refusal):
                    network._validate_source_provenance(
                        manifest,
                        self.CHROM,
                        live_acceptance,
                        actual_hashes,
                        self.PATHS,
                    )

    def test_tampered_manifest_missing_input_role_is_refused(self) -> None:
        manifest = self._manifest(False)
        del manifest["input_hashes"]["ids"]
        with self.assertRaises(network.Refusal):
            network._validate_source_provenance(
                manifest,
                self.CHROM,
                self._acceptance(),
                self.INPUT_HASHES,
                self.PATHS,
            )

    def test_current_acceptance_declared_hash_must_match_actual_hash(self) -> None:
        obj = {
            "status": "complete",
            "chrom": self.CHROM,
            "vcf_sha256": self.ACCEPTANCE_HASHES["vcf"],
            "map_sha256": self.ACCEPTANCE_HASHES["map"],
            "ids_sha256": self.ACCEPTANCE_HASHES["ids"],
            "marker_manifest_sha256": self.ACCEPTANCE_HASHES["marker_manifest"],
        }
        fields = network._validate_accepted_fields(
            obj, self.CHROM, self.ACCEPTANCE_HASHES
        )
        self.assertEqual(fields["vcf_sha256"], self.ACCEPTANCE_HASHES["vcf"])

        changed_declared = dict(obj)
        changed_declared["marker_manifest_sha256"] = "0" * 64
        with self.assertRaises(network.Refusal):
            network._validate_accepted_fields(
                changed_declared, self.CHROM, self.ACCEPTANCE_HASHES
            )

        changed_actual = dict(self.ACCEPTANCE_HASHES)
        changed_actual["marker_manifest"] = "0" * 64
        with self.assertRaises(network.Refusal):
            network._validate_accepted_fields(obj, self.CHROM, changed_actual)

        missing = dict(obj)
        del missing["ids_sha256"]
        with self.assertRaises(network.Refusal):
            network._validate_accepted_fields(
                missing, self.CHROM, self.ACCEPTANCE_HASHES
            )

    def test_duplicate_json_keys_are_refused(self) -> None:
        with self.assertRaises(network.Refusal):
            network._parse_json_bytes_unique(
                b'{"status":"complete","status":"complete"}',
                Path("/synthetic/ACCEPTED.json"),
            )


class RuntimeSafetyTests(unittest.TestCase):
    def test_single_core_cpu_is_selected_from_affinity_and_prefers_nonzero(self) -> None:
        with mock.patch.object(
            network.os, "sched_getaffinity", return_value={0, 5, 9}
        ):
            self.assertEqual(network._single_core_cpu(), 5)
            self.assertEqual(network._single_core_prefix(), [str(network.TASKSET), "-c", "5"])
        with mock.patch.object(
            network.os, "sched_getaffinity", return_value={0, 3}
        ):
            self.assertEqual(network._single_core_cpu(), 3)
        with mock.patch.object(
            network.os, "sched_getaffinity", return_value={7}
        ):
            self.assertEqual(network._single_core_cpu(), 7)

    def test_free_space_preflight_uses_a_real_floor(self) -> None:
        passing = SimpleNamespace(total=1, used=1, free=network.SUMMARY_MIN_FREE_BYTES)
        with mock.patch.object(network.shutil, "disk_usage", return_value=passing):
            result = network._check_free_space(
                Path("/synthetic/result"), network.SUMMARY_MIN_FREE_BYTES, "summary"
            )
            self.assertTrue(result["passes"])

        failing = SimpleNamespace(
            total=1, used=1, free=network.SUMMARY_MIN_FREE_BYTES - 1
        )
        with mock.patch.object(network.shutil, "disk_usage", return_value=failing):
            with self.assertRaises(network.Refusal):
                network._check_free_space(
                    Path("/synthetic/result"), network.SUMMARY_MIN_FREE_BYTES, "summary"
                )

    def test_r_stage_timeout_is_converted_to_refusal_without_writes(self) -> None:
        result_dir = network.ROOT / "network_v2" / "__netB_timeout_probe__"
        with mock.patch.object(
            network.subprocess,
            "run",
            side_effect=subprocess.TimeoutExpired("Rscript", 5),
        ):
            with self.assertRaisesRegex(network.Refusal, "timed out after 5 seconds"):
                network._invoke_leiden(
                    network.ROOT,
                    result_dir,
                    result_dir / "leiden_config.tsv",
                    result_dir / "node_table.tsv",
                    timeout_seconds=5,
                )
        self.assertFalse(os.path.lexists(result_dir))

    def test_failure_status_is_short_and_never_overwritten(self) -> None:
        payload = network._failure_status_payload(
            "leiden",
            "A",
            Path("/synthetic/result"),
            RuntimeError("x" * 5000),
        )
        self.assertEqual(payload["status"], "failed")
        self.assertEqual(payload["stage"], "leiden")
        self.assertEqual(payload["schema"], "lr1964_ibd_network_failure_v1")
        self.assertLessEqual(
            len(payload["error"]),
            network.MAX_STATUS_ERROR_CHARS + len("...(truncated)"),
        )
        self.assertTrue(payload["no_cleanup"])

        with mock.patch.object(
            network.os.path, "lexists", side_effect=[True, False]
        ), mock.patch.object(network, "_write_json_exclusive") as writer:
            target = network._write_failure_status(
                Path("/synthetic/result"), "summary", "A", RuntimeError("boom")
            )
            self.assertEqual(target, Path("/synthetic/result/failure.json"))
            writer.assert_called_once()

        with mock.patch.object(
            network.os.path, "lexists", side_effect=[True, True]
        ), mock.patch.object(network, "_write_json_exclusive") as writer:
            network._write_failure_status(
                Path("/synthetic/result"), "summary", "A", RuntimeError("boom")
            )
            writer.assert_not_called()


class NetworkV2AllPathTests(unittest.TestCase):
    ROOT = Path("/synthetic/lr1964_network_v2_root")
    RESULT = ROOT / "network_v2" / "D"

    def _config_rows(self) -> list[dict[str, object]]:
        return network.build_leiden_config(self.RESULT)

    def _run_all(
        self,
        *,
        write_files_error: BaseException | None = None,
        validate_error: BaseException | None = None,
    ) -> SimpleNamespace:
        prepared = {"sg": "D"}
        summary = {"sg": "D", "denominator_cm": {"map_span_cm_sum": 12.0}}
        summary_manifest = {"sources": []}
        config_rows = self._config_rows()
        events: list[str] = []
        invocation = {
            "returncode": 0,
            "stdout": (
                "LEIDEN_OK runs=52 membership_rows=102128 "
                "community_rows=544 ari_rows=106\n"
            ),
        }

        def claim(*args, **kwargs):
            events.append("claim")
            return self.RESULT / network.LEIDEN_CLAIM_FILENAME

        def invoke(*args, **kwargs):
            events.append("invoke")
            return invocation

        with contextlib.ExitStack() as stack:
            mocks = SimpleNamespace(
                verify_root=stack.enter_context(
                    mock.patch.object(
                        network, "_verify_run_root", return_value=self.ROOT
                    )
                ),
                free_space=stack.enter_context(
                    mock.patch.object(network, "_check_free_space", return_value={})
                ),
                target=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_check_summary_target_absent",
                        return_value=self.RESULT,
                    )
                ),
                parent=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_ensure_network_parent",
                        return_value=self.ROOT / "network_v2",
                    )
                ),
                verify_real=stack.enter_context(
                    mock.patch.object(
                        network, "_verify_real_path", return_value=None
                    )
                ),
                mkdir=stack.enter_context(
                    mock.patch.object(network.os, "mkdir", return_value=None)
                ),
                lexists=stack.enter_context(
                    mock.patch.object(
                        network.os.path, "lexists", return_value=False
                    )
                ),
                write_files=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_write_summary_files",
                        return_value={
                            "raw_positive_isolated": 0,
                            "strict_positive_isolated": 0,
                            "config_rows": config_rows,
                        },
                    )
                ),
                write_json=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_write_summary_json_and_manifest",
                        return_value=(summary, summary_manifest),
                    )
                ),
                failure=stack.enter_context(
                    mock.patch.object(
                        network, "_write_failure_status", return_value=None
                    )
                ),
                read_config=stack.enter_context(
                    mock.patch.object(
                        network, "_read_config_rows", return_value=config_rows
                    )
                ),
                verify_file=stack.enter_context(
                    mock.patch.object(
                        network, "_verify_file_under", return_value=None
                    )
                ),
                claim=stack.enter_context(
                    mock.patch.object(
                        network, "_claim_leiden_stage", side_effect=claim
                    )
                ),
                invoke=stack.enter_context(
                    mock.patch.object(
                        network, "_invoke_leiden", side_effect=invoke
                    )
                ),
                validate=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_validate_r_outputs",
                        return_value=None,
                    )
                ),
                final_manifest=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_write_final_manifest",
                        return_value={"status": "complete"},
                    )
                ),
                prepare=stack.enter_context(
                    mock.patch.object(
                        network, "prepare_sources", return_value=prepared
                    )
                ),
            )
            if write_files_error is not None:
                mocks.write_files.side_effect = write_files_error
            if validate_error is not None:
                mocks.validate.side_effect = validate_error
            stdout = io.StringIO()
            stderr = io.StringIO()
            with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                mocks.rc = network.main(
                    [
                        "all",
                        "--sg",
                        "D",
                        "--run-root",
                        str(self.ROOT),
                        "--execute",
                    ]
                )
        mocks.stdout = stdout.getvalue()
        mocks.stderr = stderr.getvalue()
        mocks.prepared = prepared
        mocks.summary = summary
        mocks.summary_manifest = summary_manifest
        mocks.config_rows = config_rows
        mocks.invocation = invocation
        mocks.events = events
        return mocks

    def _assert_targets(self, mocks: SimpleNamespace) -> None:
        expected = {
            self.RESULT / name
            for name in (*network._summary_output_names(), "summary_manifest.json")
        }
        seen = {
            call.args[0] for call in mocks.lexists.call_args_list
        }
        self.assertEqual(seen, expected)
        self.assertEqual(len(mocks.lexists.call_args_list), len(expected))

    def test_all_runs_summary_leiden_call_validation_and_final_manifest(self) -> None:
        mocks = self._run_all()
        self.assertEqual(mocks.rc, 0, msg=mocks.stderr)
        report = json.loads(mocks.stdout)
        self.assertEqual(report["status"], "complete")
        self.assertEqual(report["result_root"], str(self.RESULT))
        self.assertEqual(mocks.target.call_count, 2)
        self.assertEqual(mocks.free_space.call_count, 2)
        mocks.mkdir.assert_called_once_with(self.RESULT, 0o700)
        mocks.prepare.assert_called_once_with("D", self.ROOT)
        mocks.claim.assert_called_once_with(self.RESULT, "all", "D")
        self.assertEqual(mocks.events, ["claim", "invoke"])
        mocks.write_files.assert_called_once_with(mocks.prepared, self.RESULT)
        mocks.write_json.assert_called_once()
        self._assert_targets(mocks)
        mocks.read_config.assert_called_once_with(
            self.RESULT / "leiden_config.tsv"
        )
        self.assertEqual(mocks.verify_file.call_count, 8)
        mocks.invoke.assert_called_once_with(
            self.ROOT,
            self.RESULT,
            self.RESULT / "leiden_config.tsv",
            self.RESULT / "node_table.tsv",
            timeout_seconds=network.DEFAULT_R_TIMEOUT_SECONDS,
        )
        mocks.validate.assert_called_once_with(
            self.RESULT,
            mocks.config_rows,
            invocation=mocks.invocation,
        )
        mocks.final_manifest.assert_called_once()
        final_args = mocks.final_manifest.call_args.args
        self.assertEqual(final_args[:5], (
            self.ROOT,
            self.RESULT,
            mocks.summary,
            mocks.summary_manifest,
            self.RESULT / "summary_manifest.json",
        ))
        self.assertEqual(final_args[5]["returncode"], 0)
        self.assertIn("disk_preflight", final_args[5])
        self.assertEqual(final_args[6], "all")
        mocks.failure.assert_not_called()

    def test_summary_failure_keeps_target_set_and_skips_r_stage(self) -> None:
        mocks = self._run_all(write_files_error=network.Refusal("boom"))
        self.assertEqual(mocks.rc, 1)
        self.assertIn("ERROR: Refusal: boom", mocks.stderr)
        mocks.failure.assert_called_once()
        failure_args = mocks.failure.call_args.args
        self.assertEqual(failure_args[0], self.RESULT)
        self.assertEqual(failure_args[1], "summary")
        self.assertEqual(failure_args[2], "D")
        self.assertIsInstance(failure_args[3], network.Refusal)
        self._assert_targets(mocks)
        mocks.mkdir.assert_called_once_with(self.RESULT, 0o700)
        mocks.claim.assert_called_once_with(self.RESULT, "all", "D")
        mocks.verify_file.assert_not_called()
        mocks.read_config.assert_not_called()
        mocks.invoke.assert_not_called()
        mocks.validate.assert_not_called()
        mocks.final_manifest.assert_not_called()

    def test_r_validation_failure_marks_all_stage_and_skips_final_manifest(self) -> None:
        mocks = self._run_all(
            validate_error=network.Refusal("Leiden summary run IDs do not match")
        )
        self.assertEqual(mocks.rc, 1)
        self.assertIn("Leiden summary run IDs do not match", mocks.stderr)
        mocks.failure.assert_called_once()
        failure_args = mocks.failure.call_args.args
        self.assertEqual(failure_args[0], self.RESULT)
        self.assertEqual(failure_args[1], "all")
        self.assertEqual(failure_args[2], "D")
        self.assertIsInstance(failure_args[3], network.Refusal)
        self._assert_targets(mocks)
        mocks.claim.assert_called_once_with(self.RESULT, "all", "D")
        mocks.invoke.assert_called_once()
        mocks.validate.assert_called_once_with(
            self.RESULT,
            mocks.config_rows,
            invocation=mocks.invocation,
        )
        mocks.final_manifest.assert_not_called()


class OutputNameContractTests(unittest.TestCase):
    def test_summary_and_r_output_names_are_unique_tuples(self) -> None:
        summary_names = network._summary_output_names()
        expected_summary = (
            "pair_table.tsv.gz",
            "node_table.tsv",
            "segment_length_summary.tsv",
            "segment_length_summary_totals.tsv",
            "map_spans.tsv",
            "graph_edges_raw_0.01.tsv.gz",
            "graph_edges_raw_0.05.tsv.gz",
            "graph_edges_raw_0.10.tsv.gz",
            "graph_edges_strict_0.01.tsv.gz",
            "graph_edges_strict_0.05.tsv.gz",
            "graph_edges_strict_0.10.tsv.gz",
            "leiden_config.tsv",
            "summary.json",
        )
        self.assertIsInstance(summary_names, tuple)
        self.assertEqual(summary_names, expected_summary)
        self.assertTrue(all(isinstance(name, str) for name in summary_names))
        self.assertEqual(len(summary_names), 13)
        self.assertEqual(len(set(summary_names)), len(summary_names))

        self.assertIsInstance(network.graph_edge_names(), tuple)
        self.assertIsInstance(network.R_OUTPUTS, tuple)
        expected_r = (
            "leiden_membership.tsv.gz",
            "leiden_summary.tsv",
            "leiden_community_sizes.tsv",
            "leiden_ari.tsv",
            "leiden_representative.tsv",
            "leiden_node_metrics.tsv",
            "leiden_metadata.tsv",
        )
        self.assertEqual(network.R_OUTPUTS, expected_r)
        self.assertEqual(
            set(summary_names) & set(network.R_OUTPUTS),
            set(),
        )
        self.assertNotIn("summary_manifest.json", summary_names)
        self.assertNotIn(network.FAILURE_FILENAME, summary_names)
        final_names = set(summary_names) | set(network.R_OUTPUTS) | {
            "summary_manifest.json"
        }
        self.assertEqual(len(final_names), 21)


class LeidenInterfaceContractTests(unittest.TestCase):
    def test_r_command_passes_run_mode_config_node_and_result(self) -> None:
        config_path = Path("/synthetic/network_v2/D/leiden_config.tsv")
        node_path = Path("/synthetic/network_v2/D/node_table.tsv")
        result_dir = Path("/synthetic/network_v2/D")
        with mock.patch.object(
            network, "_single_core_prefix", return_value=["taskset", "-c", "5"]
        ):
            command = network._r_command(config_path, node_path, result_dir)
        self.assertEqual(
            command,
            [
                "taskset",
                "-c",
                "5",
                str(network.ENV),
                "OMP_NUM_THREADS=1",
                "OPENBLAS_NUM_THREADS=1",
                "MKL_NUM_THREADS=1",
                "NUMEXPR_NUM_THREADS=1",
                "NUMBA_NUM_THREADS=1",
                str(network.RSCRIPT),
                "--vanilla",
                str(network.LEIDEN_SCRIPT),
                "run",
                str(config_path),
                str(node_path),
                str(result_dir),
            ],
        )
        self.assertEqual(
            network.CONFIG_FIELDS,
            (
                "run_id",
                "mode",
                "threshold",
                "resolution",
                "seed",
                "primary",
                "edge_file",
            ),
        )
        self.assertEqual(
            network.EDGE_FIELDS,
            ("sample1", "sample2", "weight_cm", "sharing_fraction"),
        )
        self.assertEqual(
            network.R_OUTPUTS,
            (
                "leiden_membership.tsv.gz",
                "leiden_summary.tsv",
                "leiden_community_sizes.tsv",
                "leiden_ari.tsv",
                "leiden_representative.tsv",
                "leiden_node_metrics.tsv",
                "leiden_metadata.tsv",
            ),
        )

    @staticmethod
    def _r_vector(r_text: str, object_name: str) -> list[str]:
        match = re.search(
            rf"{re.escape(object_name)} <- c\((.*?)\)", r_text, re.S
        )
        if match is None:
            raise AssertionError(f"R vector {object_name} not found")
        return re.findall(r'"([^"]+)"', match.group(1))

    def test_r_schema_matches_driver_node_config_edge_and_output_contracts(self) -> None:
        r_text = network.LEIDEN_SCRIPT.read_text(encoding="utf-8")
        node_fields = tuple(self._r_vector(r_text, "REQUIRED_NODES"))
        self.assertEqual(node_fields, network.NETWORK_NODE_FIELDS)
        self.assertNotIn("chrom", node_fields)
        self.assertEqual(
            tuple(self._r_vector(r_text, "REQUIRED_CONFIG")),
            network.CONFIG_FIELDS,
        )
        self.assertEqual(
            tuple(self._r_vector(r_text, "REQUIRED_EDGES")),
            network.EDGE_FIELDS,
        )
        self.assertEqual(
            tuple(self._r_vector(r_text, "expected_outputs")),
            network.R_OUTPUTS,
        )


class RealRSmokeTests(unittest.TestCase):
    """One-time, retained real-Rscript handoff smoke, isolated from production."""

    SMOKE_ROOT = network.ROOT / "ibd_net_smoke_v1"
    RESULT_DIR = SMOKE_ROOT / "synthetic_SG_1964_sparse"
    ENABLE_ENV = "LR1964_RUN_REAL_R_SMOKE"

    @unittest.skipUnless(
        os.environ.get("LR1964_RUN_REAL_R_SMOKE") == "1",
        "set LR1964_RUN_REAL_R_SMOKE=1 for the retained real-Rscript smoke",
    )
    def test_real_rscript_reads_synthetic_sg_network_and_round_trips_outputs(self) -> None:
        self.assertTrue(network.ROOT.is_absolute())
        self.assertFalse(network.ROOT.is_symlink())
        network._verify_run_root(network.ROOT)
        if os.path.lexists(self.SMOKE_ROOT):
            self.assertTrue(self.SMOKE_ROOT.is_dir())
            self.assertFalse(self.SMOKE_ROOT.is_symlink())
            root_entries = list(self.SMOKE_ROOT.iterdir())
            self.assertTrue(
                all(
                    entry.name == self.RESULT_DIR.name and entry.is_dir()
                    for entry in root_entries
                ),
                "retained smoke root contains a file or an unexpected entry",
            )
        else:
            os.mkdir(self.SMOKE_ROOT, 0o700)
        if os.path.lexists(self.RESULT_DIR):
            self.assertTrue(self.RESULT_DIR.is_dir())
            self.assertFalse(self.RESULT_DIR.is_symlink())
            self.assertEqual(
                list(self.RESULT_DIR.iterdir()),
                [],
                "retained smoke result contains files; refusing to overwrite",
            )
        else:
            os.mkdir(self.RESULT_DIR, 0o700)
        network._verify_real_path(
            network.ROOT, self.RESULT_DIR, "smoke result directory"
        )

        ids = [
            f"SYNTH_SG_{index:04d}" for index in range(network.EXPECTED_SAMPLES)
        ]
        accumulator = network.PairAccumulator(ids)
        accumulator.begin_chromosome()
        synthetic_edges: list[tuple[str, str, float]] = []
        for index in range(100):
            sample1 = ids[index]
            sample2 = ids[index + 1]
            weight_cm = 400.0
            accumulator.add(sample1, sample2, weight_cm, weight_cm)
            synthetic_edges.append((sample1, sample2, weight_cm))
        raw_totals, strict_totals = accumulator.node_totals()
        raw_degrees, strict_degrees = accumulator.node_degrees()
        self.assertEqual(len(ids), network.EXPECTED_SAMPLES)
        self.assertEqual(len(synthetic_edges), 100)
        self.assertEqual(sum(raw_degrees), 2 * len(synthetic_edges))
        self.assertEqual(sum(strict_degrees), 2 * len(synthetic_edges))
        self.assertEqual(raw_degrees, strict_degrees)
        self.assertEqual(raw_totals, strict_totals)

        node_rows = []
        for index, sample in enumerate(ids):
            raw_isolated = 1 if raw_degrees[index] <= 0 else 0
            strict_isolated = 1 if strict_degrees[index] <= 0 else 0
            self.assertEqual(raw_isolated == 1, raw_totals[index] == 0.0)
            self.assertEqual(strict_isolated == 1, strict_totals[index] == 0.0)
            node_rows.append(
                {
                    "sample": sample,
                    "raw_total_cm": raw_totals[index],
                    "strict_total_cm": strict_totals[index],
                    "raw_positive_degree": raw_degrees[index],
                    "strict_positive_degree": strict_degrees[index],
                    "raw_positive_isolated": raw_isolated,
                    "strict_positive_isolated": strict_isolated,
                }
            )
        node_path = self.RESULT_DIR / "node_table.tsv"
        network._write_tsv_exclusive(
            node_path, network.NETWORK_NODE_FIELDS, node_rows
        )

        denominator_cm = 2000.0
        sharing_fraction = 400.0 / denominator_cm
        for mode in ("raw", "strict"):
            for threshold_label in network.THRESHOLD_LABELS:
                edge_path = self.RESULT_DIR / network._edge_filename(
                    mode, threshold_label
                )
                with network._open_gzip_exclusive(edge_path) as handle:
                    handle.write("\t".join(network.EDGE_FIELDS) + "\n")
                    for sample1, sample2, weight_cm in synthetic_edges:
                        handle.write(
                            "\t".join(
                                (
                                    sample1,
                                    sample2,
                                    network._tsv_value(weight_cm),
                                    network._tsv_value(sharing_fraction),
                                )
                            )
                            + "\n"
                        )

        config_rows = network.build_leiden_config(self.RESULT_DIR)
        config_path = self.RESULT_DIR / "leiden_config.tsv"
        network._write_tsv_exclusive(
            config_path, network.CONFIG_FIELDS, config_rows
        )
        provenance_path = self.RESULT_DIR / "smoke_provenance.json"
        network._write_json_exclusive(
            provenance_path,
            {
                "schema": "lr1964_ibd_network_smoke_v1",
                "status": "synthetic_only",
                "real_data_used": False,
                "production_command_used": False,
                "no_cleanup": True,
                "expected_nodes": network.EXPECTED_SAMPLES,
                "synthetic_edges": len(synthetic_edges),
                "config_rows": len(config_rows),
                "sample_prefix": "SYNTH_SG_",
                "node_fields": list(network.NETWORK_NODE_FIELDS),
                "edge_fields": list(network.EDGE_FIELDS),
                "driver_sha256": network.sha256_file(network.SELF_SCRIPT),
                "r_script_sha256": network.sha256_file(network.LEIDEN_SCRIPT),
                "test_sha256": network.sha256_file(Path(__file__)),
            },
        )

        for path, kind in (
            (node_path, "smoke node table"),
            (config_path, "smoke Leiden config"),
            (provenance_path, "smoke provenance"),
        ):
            network._verify_file_under(network.ROOT, path, kind)
        for mode in ("raw", "strict"):
            for threshold_label in network.THRESHOLD_LABELS:
                edge_path = self.RESULT_DIR / network._edge_filename(
                    mode, threshold_label
                )
                network._verify_file_under(network.ROOT, edge_path, "smoke edge file")

        invocation = network._invoke_leiden(
            network.ROOT,
            self.RESULT_DIR,
            config_path,
            node_path,
            timeout_seconds=1800,
        )
        self.assertEqual(invocation["returncode"], 0)
        self.assertIn("LEIDEN_OK", invocation["stdout"])
        network._validate_r_outputs(
            self.RESULT_DIR, config_rows, invocation=invocation
        )

        for name in network.R_OUTPUTS:
            output_path = self.RESULT_DIR / name
            self.assertTrue(output_path.is_file(), msg=output_path)
            self.assertGreater(output_path.stat().st_size, 0, msg=output_path)

        with (self.RESULT_DIR / "leiden_metadata.tsv").open(
            encoding="utf-8", newline=""
        ) as handle:
            metadata = {
                row["key"]: row["value"]
                for row in csv.DictReader(handle, delimiter="\t")
            }
        self.assertEqual(metadata.get("community_algorithm"), "igraph::cluster_leiden")
        self.assertEqual(metadata.get("node_count"), str(network.EXPECTED_SAMPLES))
        self.assertEqual(metadata.get("config_run_count"), str(len(config_rows)))
        self.assertTrue(metadata.get("igraph_version"))
        self.assertTrue(metadata.get("r_version"))

        with (self.RESULT_DIR / "leiden_summary.tsv").open(
            encoding="utf-8", newline=""
        ) as handle:
            summary_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(summary_rows), len(config_rows))
        self.assertEqual(
            {row["run_id"] for row in summary_rows},
            {row["run_id"] for row in config_rows},
        )
        self.assertTrue(all(row["n_nodes"] == str(network.EXPECTED_SAMPLES) for row in summary_rows))
        self.assertTrue(all(row["edge_count"] == "100" for row in summary_rows))
        self.assertTrue(all(row["nonisolated_nodes"] == "101" for row in summary_rows))

        with gzip.open(
            self.RESULT_DIR / "leiden_membership.tsv.gz",
            "rt",
            encoding="utf-8",
            newline="",
        ) as handle:
            membership_reader = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(
                membership_reader.fieldnames, ["run_id", "sample", "community"]
            )
            first_membership = next(membership_reader)
        self.assertIn(first_membership["sample"], ids)

        print(
            "REAL_R_SMOKE_OK "
            f"root={self.SMOKE_ROOT} result={self.RESULT_DIR} "
            f"returncode={invocation['returncode']}"
        )


class RealRSmokeV2Tests(unittest.TestCase):
    """Gated varied-graph handoff smoke; writes only the new smoke_v2 tree."""

    SMOKE_ROOT = network.ROOT / "ibd_net_smoke_v2"
    RESULT_DIR = SMOKE_ROOT / "synthetic_SG_1964_varied"
    ENABLE_ENV = "LR1964_RUN_REAL_R_SMOKE_V2"

    @unittest.skipUnless(
        os.environ.get("LR1964_RUN_REAL_R_SMOKE_V2") == "1",
        "set LR1964_RUN_REAL_R_SMOKE_V2=1 for the new varied synthetic smoke",
    )
    def test_real_rscript_reads_varied_raw_strict_thresholds_and_isolates(self) -> None:
        network._verify_run_root(network.ROOT)
        self.assertFalse(
            os.path.lexists(self.SMOKE_ROOT),
            "smoke_v2 must be a new tree; existing outputs must not be reused",
        )
        os.mkdir(self.SMOKE_ROOT, 0o700)
        os.mkdir(self.RESULT_DIR, 0o700)
        network._verify_real_path(
            network.ROOT, self.SMOKE_ROOT, "smoke_v2 root directory"
        )
        network._verify_real_path(
            network.ROOT, self.RESULT_DIR, "smoke_v2 result directory"
        )

        ids = [
            f"SYNTHV2_SG_{index:04d}"
            for index in range(network.EXPECTED_SAMPLES)
        ]
        accumulator = network.PairAccumulator(ids)
        accumulator.begin_chromosome()
        denominator_cm = 2000.0
        synthetic_edges: list[tuple[str, str, float, float]] = []
        for start, count, raw_cm, strict_cm in (
            (0, 200, 400.0, 200.0),
            (400, 200, 120.0, 60.0),
            (800, 200, 80.0, 20.0),
            (1200, 100, 30.0, 0.0),
            (1400, 100, 10.0, 0.0),
        ):
            for offset in range(count - 1):
                sample1 = ids[start + offset]
                sample2 = ids[start + offset + 1]
                accumulator.add(sample1, sample2, raw_cm, strict_cm)
                synthetic_edges.append(
                    (sample1, sample2, raw_cm, strict_cm)
                )
        raw_totals, strict_totals = accumulator.node_totals()
        raw_degrees, strict_degrees = accumulator.node_degrees()
        self.assertEqual(len(synthetic_edges), 795)
        self.assertEqual(sum(raw_degrees), 1590)
        self.assertEqual(sum(strict_degrees), 1194)
        self.assertNotEqual(raw_degrees, strict_degrees)
        self.assertNotEqual(raw_totals, strict_totals)

        expected_graphs: dict[tuple[str, str], dict[str, int]] = {}
        for mode, column in (("raw", 2), ("strict", 3)):
            for threshold, threshold_label in zip(
                network.THRESHOLDS, network.THRESHOLD_LABELS
            ):
                selected = [
                    edge
                    for edge in synthetic_edges
                    if edge[column] / denominator_cm >= threshold - 1e-12
                ]
                nodes = set()
                for sample1, sample2, _, _ in selected:
                    nodes.add(sample1)
                    nodes.add(sample2)
                expected_graphs[(mode, threshold_label)] = {
                    "edge_count": len(selected),
                    "nonisolated_nodes": len(nodes),
                    "isolated_nodes": network.EXPECTED_SAMPLES - len(nodes),
                }
        self.assertEqual(
            expected_graphs,
            {
                ("raw", "0.01"): {
                    "edge_count": 696,
                    "nonisolated_nodes": 700,
                    "isolated_nodes": 1264,
                },
                ("raw", "0.05"): {
                    "edge_count": 398,
                    "nonisolated_nodes": 400,
                    "isolated_nodes": 1564,
                },
                ("raw", "0.10"): {
                    "edge_count": 199,
                    "nonisolated_nodes": 200,
                    "isolated_nodes": 1764,
                },
                ("strict", "0.01"): {
                    "edge_count": 597,
                    "nonisolated_nodes": 600,
                    "isolated_nodes": 1364,
                },
                ("strict", "0.05"): {
                    "edge_count": 199,
                    "nonisolated_nodes": 200,
                    "isolated_nodes": 1764,
                },
                ("strict", "0.10"): {
                    "edge_count": 199,
                    "nonisolated_nodes": 200,
                    "isolated_nodes": 1764,
                },
            },
        )

        node_rows = []
        for index, sample in enumerate(ids):
            raw_isolated = 1 if raw_degrees[index] <= 0 else 0
            strict_isolated = 1 if strict_degrees[index] <= 0 else 0
            self.assertEqual(raw_isolated == 1, raw_totals[index] == 0.0)
            self.assertEqual(strict_isolated == 1, strict_totals[index] == 0.0)
            node_rows.append(
                {
                    "sample": sample,
                    "raw_total_cm": raw_totals[index],
                    "strict_total_cm": strict_totals[index],
                    "raw_positive_degree": raw_degrees[index],
                    "strict_positive_degree": strict_degrees[index],
                    "raw_positive_isolated": raw_isolated,
                    "strict_positive_isolated": strict_isolated,
                }
            )
        node_path = self.RESULT_DIR / "node_table.tsv"
        network._write_tsv_exclusive(
            node_path, network.NETWORK_NODE_FIELDS, node_rows
        )

        for mode, column in (("raw", 2), ("strict", 3)):
            for threshold, threshold_label in zip(
                network.THRESHOLDS, network.THRESHOLD_LABELS
            ):
                edge_path = self.RESULT_DIR / network._edge_filename(
                    mode, threshold_label
                )
                with network._open_gzip_exclusive(edge_path) as handle:
                    handle.write("\t".join(network.EDGE_FIELDS) + "\n")
                    for sample1, sample2, raw_cm, strict_cm in synthetic_edges:
                        weight_cm = raw_cm if mode == "raw" else strict_cm
                        if weight_cm / denominator_cm < threshold - 1e-12:
                            continue
                        handle.write(
                            "\t".join(
                                (
                                    sample1,
                                    sample2,
                                    network._tsv_value(weight_cm),
                                    network._tsv_value(
                                        weight_cm / denominator_cm
                                    ),
                                )
                            )
                            + "\n"
                        )

        config_rows = network.build_leiden_config(self.RESULT_DIR)
        config_path = self.RESULT_DIR / "leiden_config.tsv"
        network._write_tsv_exclusive(
            config_path, network.CONFIG_FIELDS, config_rows
        )
        provenance_path = self.RESULT_DIR / "smoke_provenance.json"
        network._write_json_exclusive(
            provenance_path,
            {
                "schema": "lr1964_ibd_network_smoke_v2",
                "status": "synthetic_only",
                "real_data_used": False,
                "production_command_used": False,
                "no_cleanup": True,
                "expected_nodes": network.EXPECTED_SAMPLES,
                "synthetic_edges": len(synthetic_edges),
                "config_rows": len(config_rows),
                "sample_prefix": "SYNTHV2_SG_",
                "denominator_cm": denominator_cm,
                "node_fields": list(network.NETWORK_NODE_FIELDS),
                "edge_fields": list(network.EDGE_FIELDS),
                "expected_graph_settings": [
                    {
                        "mode": mode,
                        "threshold": threshold_label,
                        **counts,
                    }
                    for (mode, threshold_label), counts in sorted(
                        expected_graphs.items()
                    )
                ],
                "raw_positive_nodes": sum(
                    1 for degree in raw_degrees if degree > 0
                ),
                "strict_positive_nodes": sum(
                    1 for degree in strict_degrees if degree > 0
                ),
                "driver_sha256": network.sha256_file(network.SELF_SCRIPT),
                "r_script_sha256": network.sha256_file(network.LEIDEN_SCRIPT),
                "test_sha256": network.sha256_file(Path(__file__)),
            },
        )

        for path, kind in (
            (node_path, "smoke_v2 node table"),
            (config_path, "smoke_v2 Leiden config"),
            (provenance_path, "smoke_v2 provenance"),
        ):
            network._verify_file_under(network.ROOT, path, kind)
        for mode in ("raw", "strict"):
            for threshold_label in network.THRESHOLD_LABELS:
                edge_path = self.RESULT_DIR / network._edge_filename(
                    mode, threshold_label
                )
                network._verify_file_under(
                    network.ROOT, edge_path, "smoke_v2 edge file"
                )

        invocation = network._invoke_leiden(
            network.ROOT,
            self.RESULT_DIR,
            config_path,
            node_path,
            timeout_seconds=1800,
        )
        invocation_path = self.RESULT_DIR / "smoke_r_invocation.json"
        network._write_json_exclusive(
            invocation_path,
            {
                "schema": "lr1964_ibd_network_smoke_v2_invocation",
                "status": "synthetic_only",
                "real_data_used": False,
                "production_command_used": False,
                "no_cleanup": True,
                "invocation": invocation,
            },
        )
        network._verify_file_under(
            network.ROOT, invocation_path, "smoke_v2 invocation"
        )
        self.assertEqual(invocation["returncode"], 0)
        self.assertIn("LEIDEN_OK", invocation["stdout"])
        network._validate_r_outputs(
            self.RESULT_DIR, config_rows, invocation=invocation
        )

        for name in network.R_OUTPUTS:
            output_path = self.RESULT_DIR / name
            network._verify_file_under(
                network.ROOT, output_path, f"smoke_v2 output {name}"
            )
            self.assertGreater(output_path.stat().st_size, 0, msg=output_path)

        with (self.RESULT_DIR / "leiden_summary.tsv").open(
            encoding="utf-8", newline=""
        ) as handle:
            summary_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(summary_rows), len(config_rows))
        self.assertEqual(
            {row["run_id"] for row in summary_rows},
            {row["run_id"] for row in config_rows},
        )
        for row in summary_rows:
            threshold_label = network._threshold_label(float(row["threshold"]))
            expected = expected_graphs[(row["mode"], threshold_label)]
            self.assertEqual(row["edge_count"], str(expected["edge_count"]))
            self.assertEqual(
                row["nonisolated_nodes"], str(expected["nonisolated_nodes"])
            )
            self.assertEqual(
                row["isolated_nodes"], str(expected["isolated_nodes"])
            )
            self.assertEqual(row["n_nodes"], str(network.EXPECTED_SAMPLES))
        selected_by_mode: dict[str, int] = {}
        with (self.RESULT_DIR / "leiden_representative.tsv").open(
            encoding="utf-8", newline=""
        ) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["selected"] == "1":
                    selected_by_mode[row["mode"]] = (
                        selected_by_mode.get(row["mode"], 0) + 1
                    )
        self.assertEqual(selected_by_mode, {"raw": 1, "strict": 1})
        with gzip.open(
            self.RESULT_DIR / "leiden_membership.tsv.gz",
            "rt",
            encoding="utf-8",
            newline="",
        ) as handle:
            membership_reader = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(
                membership_reader.fieldnames,
                list(network.R_OUTPUT_FIELDS["leiden_membership.tsv.gz"]),
            )
            first_membership = next(membership_reader)
        self.assertIn(first_membership["sample"], ids)

        print(
            "REAL_R_SMOKE_V2_OK "
            f"root={self.SMOKE_ROOT} result={self.RESULT_DIR} "
            f"returncode={invocation['returncode']}"
        )


class SavedSmokeReadbackTests(unittest.TestCase):
    SMOKE_ROOT = network.ROOT / "ibd_net_smoke_v1"
    RESULT_DIR = SMOKE_ROOT / "synthetic_SG_1964_sparse"

    def test_saved_real_smoke_outputs_validate_read_only(self) -> None:
        network._verify_run_root(network.ROOT)
        network._verify_real_path(
            network.ROOT, self.SMOKE_ROOT, "saved smoke root directory"
        )
        network._verify_real_path(
            network.ROOT, self.RESULT_DIR, "saved smoke result directory"
        )
        for name in network.R_OUTPUTS:
            network._verify_file_under(
                network.ROOT, self.RESULT_DIR / name, f"saved smoke {name}"
            )
        before = {
            entry.name: (
                entry.stat().st_size,
                entry.stat().st_mtime_ns,
                entry.stat().st_ino,
            )
            for entry in self.RESULT_DIR.iterdir()
        }
        config_rows = network._read_config_rows(
            self.RESULT_DIR / "leiden_config.tsv"
        )
        network._validate_r_outputs(self.RESULT_DIR, config_rows)
        after = {
            entry.name: (
                entry.stat().st_size,
                entry.stat().st_mtime_ns,
                entry.stat().st_ino,
            )
            for entry in self.RESULT_DIR.iterdir()
        }
        self.assertEqual(before, after)


class InMemoryValidationCorruptionTests(unittest.TestCase):
    SMOKE_ROOT = network.ROOT / "ibd_net_smoke_v1"
    RESULT_DIR = SMOKE_ROOT / "synthetic_SG_1964_sparse"

    @classmethod
    def setUpClass(cls) -> None:
        cls.config_rows = network._read_config_rows(
            cls.RESULT_DIR / "leiden_config.tsv"
        )
        cls.context = network._build_r_validation_context(
            cls.RESULT_DIR, cls.config_rows
        )

    def _base(self) -> dict:
        return dict(self.context)

    def _with_table(
        self,
        table: str,
        transform,
    ) -> dict:
        context = self._base()
        payload = dict(context["payload"])
        payload[table] = transform(list(context["payload"][table]))
        context["payload"] = payload
        return context

    def _assert_refusal(self, context: dict, pattern: str, *, invocation=None) -> None:
        with self.assertRaisesRegex(network.Refusal, pattern):
            network._validate_r_payload(context, invocation=invocation)

    def test_all_seven_r_outputs_enforce_exact_row_fields(self) -> None:
        for name in network.R_OUTPUTS:
            with self.subTest(name=name):
                def remove_field(rows, name=name):
                    updated = list(rows)
                    first = dict(updated[0])
                    del first[network.R_OUTPUT_FIELDS[name][0]]
                    updated[0] = first
                    return updated

                context = self._with_table(name, remove_field)
                self._assert_refusal(context, "row fields differ from exact schema")

    def test_all_seven_r_outputs_and_node_table_enforce_row_counts(self) -> None:
        expected = {
            "leiden_membership.tsv.gz": "membership must contain",
            "leiden_summary.tsv": "summary must contain",
            "leiden_community_sizes.tsv": "community_sizes must contain",
            "leiden_ari.tsv": "ARI must contain",
            "leiden_representative.tsv": "representative must contain",
            "leiden_node_metrics.tsv": "node_metrics must contain",
            "leiden_metadata.tsv": "metadata keys/order",
        }
        for name, pattern in expected.items():
            with self.subTest(name=name):
                context = self._with_table(name, lambda rows: list(rows)[:-1])
                self._assert_refusal(context, pattern)

        context = self._base()
        context["node_rows"] = list(context["node_rows"])[:-1]
        self._assert_refusal(context, "network node table must contain")

    def test_fixed_52_config_and_node_ids_are_enforced(self) -> None:
        context = self._base()
        context["config_rows"] = list(context["config_rows"])[:-1]
        self._assert_refusal(context, "exactly 52 rows")

        context = self._base()
        context["config_rows"] = [dict(row) for row in context["config_rows"]]
        context["config_rows"][0]["primary"] = 1
        self._assert_refusal(context, "disagrees with fixed grid")

        context = self._base()
        context["node_rows"] = [dict(row) for row in context["node_rows"]]
        context["node_rows"][1]["sample"] = context["node_rows"][0]["sample"]
        self._assert_refusal(context, "empty or duplicate sample ID")

    def test_summary_run_set_rows_and_edge_counts_are_enforced(self) -> None:
        context = self._with_table(
            "leiden_summary.tsv",
            lambda rows: [
                {
                    **dict(rows[0]),
                    "run_id": "not_a_configured_run",
                },
                *[dict(row) for row in rows[1:]],
            ],
        )
        self._assert_refusal(context, "unknown run_id")

        def bump_edge_count(rows):
            updated = [dict(row) for row in rows]
            updated[0]["edge_count"] = str(int(updated[0]["edge_count"]) + 1)
            return updated

        self._assert_refusal(
            self._with_table("leiden_summary.tsv", bump_edge_count),
            "summary edge_count disagrees",
        )

    def test_membership_node_and_run_ids_are_enforced(self) -> None:
        def bad_sample(rows):
            updated = [dict(row) for row in rows]
            updated[0]["sample"] = "NOT_A_NODE"
            return updated

        self._assert_refusal(
            self._with_table("leiden_membership.tsv.gz", bad_sample),
            "membership has an unknown sample",
        )

        def bad_run(rows):
            updated = [dict(row) for row in rows]
            updated[0]["run_id"] = "not_a_configured_run"
            return updated

        self._assert_refusal(
            self._with_table("leiden_membership.tsv.gz", bad_run),
            "membership has an unknown run_id",
        )

    def test_membership_isolates_and_community_sizes_are_enforced(self) -> None:
        rows = self.context["payload"]["leiden_membership.tsv.gz"]
        first_nonisolated = next(row for row in rows if row["community"] != "NA")

        def clear_isolate_community(table_rows):
            updated = [dict(row) for row in table_rows]
            for row in updated:
                if (
                    row["run_id"] == first_nonisolated["run_id"]
                    and row["sample"] == first_nonisolated["sample"]
                ):
                    row["community"] = "NA"
                    break
            return updated

        self._assert_refusal(
            self._with_table(
                "leiden_membership.tsv.gz", clear_isolate_community
            ),
            "leaves nonisolated node",
        )

        def bump_size(table_rows):
            updated = [dict(row) for row in table_rows]
            updated[0]["size"] = str(int(updated[0]["size"]) + 1)
            return updated

        self._assert_refusal(
            self._with_table("leiden_community_sizes.tsv", bump_size),
            "community_sizes disagrees with membership",
        )

    def test_node_metrics_edges_components_and_isolates_are_enforced(self) -> None:
        rows = self.context["payload"]["leiden_node_metrics.tsv"]
        first_nonisolated = next(row for row in rows if row["isolated"] == "0")

        def flip_isolated(table_rows):
            updated = [dict(row) for row in table_rows]
            for row in updated:
                if (
                    row["mode"] == first_nonisolated["mode"]
                    and row["threshold"] == first_nonisolated["threshold"]
                    and row["sample"] == first_nonisolated["sample"]
                ):
                    row["isolated"] = "1"
                    break
            return updated

        self._assert_refusal(
            self._with_table("leiden_node_metrics.tsv", flip_isolated),
            "isolated flag disagrees with degree",
        )

        def bump_component_size(table_rows):
            updated = [dict(row) for row in table_rows]
            updated[0]["component_size"] = str(
                int(updated[0]["component_size"]) + 1
            )
            return updated

        self._assert_refusal(
            self._with_table("leiden_node_metrics.tsv", bump_component_size),
            "component_size disagrees",
        )

    def test_ari_pairing_common_counts_and_range_are_enforced(self) -> None:
        def range_outside(rows):
            updated = [dict(row) for row in rows]
            updated[0]["ari"] = "2.0"
            return updated

        self._assert_refusal(
            self._with_table("leiden_ari.tsv", range_outside),
            "outside",
        )

        def bad_common(rows):
            updated = [dict(row) for row in rows]
            updated[0]["common_nonisolated"] = str(
                int(updated[0]["common_nonisolated"]) + 1
            )
            return updated

        self._assert_refusal(
            self._with_table("leiden_ari.tsv", bad_common),
            "common_nonisolated disagrees",
        )

        def duplicate_pair(rows):
            updated = [dict(row) for row in rows]
            updated[1] = dict(updated[0])
            return updated

        self._assert_refusal(
            self._with_table("leiden_ari.tsv", duplicate_pair),
            "repeats pair",
        )

    def test_representative_selection_ties_and_flags_are_enforced(self) -> None:
        rows = self.context["payload"]["leiden_representative.tsv"]
        selected = next(row for row in rows if row["selected"] == "1")

        def clear_selected(table_rows):
            updated = [dict(row) for row in table_rows]
            for row in updated:
                if (
                    row["mode"] == selected["mode"]
                    and row["threshold"] == selected["threshold"]
                    and row["resolution"] == selected["resolution"]
                    and row["seed"] == selected["seed"]
                ):
                    row["selected"] = "0"
                    break
            return updated

        self._assert_refusal(
            self._with_table("leiden_representative.tsv", clear_selected),
            "selection disagrees with ARI rule",
        )

        def bad_ties(table_rows):
            updated = [dict(row) for row in table_rows]
            updated[0]["tie_count"] = str(int(updated[0]["tie_count"]) + 1)
            return updated

        self._assert_refusal(
            self._with_table("leiden_representative.tsv", bad_ties),
            "tie_count mismatch",
        )

    def test_metadata_schema_and_completion_log_are_enforced(self) -> None:
        def bad_algorithm(rows):
            updated = [dict(row) for row in rows]
            for row in updated:
                if row["key"] == "community_algorithm":
                    row["value"] = "not_igraph"
                    break
            return updated

        self._assert_refusal(
            self._with_table("leiden_metadata.tsv", bad_algorithm),
            "metadata community_algorithm mismatch",
        )

        payload = self.context["payload"]
        counts = (
            len(payload["leiden_summary.tsv"]),
            len(payload["leiden_membership.tsv.gz"]),
            len(payload["leiden_community_sizes.tsv"]),
            len(payload["leiden_ari.tsv"]),
        )
        good_log = (
            "LEIDEN_OK runs={} membership_rows={} community_rows={} ari_rows={}\n".format(
                *counts
            )
        )
        network._validate_r_payload(
            self._base(),
            invocation={"returncode": 0, "stdout": good_log},
        )
        self._assert_refusal(
            self._base(),
            "completion log is missing or ambiguous",
            invocation={"returncode": 0, "stdout": "no completion line\n"},
        )
        self._assert_refusal(
            self._base(),
            "completion log counts disagree",
            invocation={
                "returncode": 0,
                "stdout": good_log.replace("ari_rows=106", "ari_rows=107"),
            },
        )
        self._assert_refusal(
            self._base(),
            "returncode is not zero",
            invocation={"returncode": 1, "stdout": good_log},
        )


class NetworkV2RootTests(unittest.TestCase):
    def test_summary_target_and_parent_are_network_v2(self) -> None:
        root = Path("/synthetic/lr1964_root")
        with mock.patch.object(network.os.path, "lexists", return_value=False):
            target = network._check_summary_target_absent(root, "D")
        self.assertEqual(target, root / "network_v2" / "D")

        with contextlib.ExitStack() as stack:
            stack.enter_context(
                mock.patch.object(network.os.path, "lexists", return_value=False)
            )
            mkdir = stack.enter_context(
                mock.patch.object(network.os, "mkdir", return_value=None)
            )
            stack.enter_context(
                mock.patch.object(network, "_verify_real_path", return_value=None)
            )
            parent = network._ensure_network_parent(root)
        self.assertEqual(parent, root / "network_v2")
        mkdir.assert_called_once_with(root / "network_v2", 0o700)

    def test_explicit_numbered_attempt_uses_new_sibling_directory(self) -> None:
        root = Path("/synthetic/lr1964_root")
        with mock.patch.object(network.os.path, "lexists", return_value=False):
            target = network._check_summary_target_absent(root, "D", 2)
        self.assertEqual(target, root / "network_v2_attempt_02" / "D")

        with contextlib.ExitStack() as stack:
            stack.enter_context(
                mock.patch.object(network.os.path, "lexists", return_value=False)
            )
            mkdir = stack.enter_context(
                mock.patch.object(network.os, "mkdir", return_value=None)
            )
            stack.enter_context(
                mock.patch.object(network, "_verify_real_path", return_value=None)
            )
            parent = network._ensure_network_parent(root, 2)
        self.assertEqual(parent, root / "network_v2_attempt_02")
        mkdir.assert_called_once_with(root / "network_v2_attempt_02", 0o700)
        with self.assertRaises(network.Refusal):
            network._network_base_name(0)

    def test_plan_read_only_reports_network_v2_target(self) -> None:
        root = Path("/synthetic/lr1964_root")
        prepared = {
            "sg": "D",
            "chroms": network.chromosomes_for_sg("D"),
            "source_summaries": [],
            "denominator_cm": 1274.5,
            "raw_edges": 0,
            "strict_edges": 0,
            "raw_total_cm": 0.0,
            "strict_total_cm": 0.0,
        }
        with mock.patch.object(
            network.os.path, "lexists", return_value=False
        ), mock.patch.object(
            network.shutil, "disk_usage",
            return_value=SimpleNamespace(free=10 * 1024**3),
        ):
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                network._print_plan(prepared, root)
        plan = json.loads(stdout.getvalue())
        self.assertEqual(
            plan["result_root"], str(root / "network_v2" / "D")
        )
        self.assertEqual(plan["network_output_base"], "network_v2")
        self.assertIsNone(plan["attempt"])
        self.assertFalse(plan["result_root_exists"])
        self.assertFalse(plan["writes_performed"])

    def test_plan_reports_explicit_attempt_without_writing(self) -> None:
        root = Path("/synthetic/lr1964_root")
        prepared = {
            "sg": "D",
            "chroms": network.chromosomes_for_sg("D"),
            "source_summaries": [],
            "denominator_cm": 1274.5,
            "raw_edges": 0,
            "strict_edges": 0,
            "raw_total_cm": 0.0,
            "strict_total_cm": 0.0,
        }
        with mock.patch.object(
            network.os.path, "lexists", return_value=False
        ), mock.patch.object(
            network.shutil, "disk_usage",
            return_value=SimpleNamespace(free=10 * 1024**3),
        ):
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                network._print_plan(prepared, root, 7)
        plan = json.loads(stdout.getvalue())
        self.assertEqual(
            plan["result_root"], str(root / "network_v2_attempt_07" / "D")
        )
        self.assertEqual(plan["network_output_base"], "network_v2_attempt_07")
        self.assertEqual(plan["attempt"], 7)
        self.assertFalse(plan["writes_performed"])


class TerminalAttemptTests(unittest.TestCase):
    ROOT = Path("/synthetic/lr1964_terminal_root")
    RESULT = ROOT / "network_v2" / "D"

    def test_claim_is_exclusive_json_and_never_overwritten(self) -> None:
        target = self.RESULT / network.LEIDEN_CLAIM_FILENAME
        with mock.patch.object(
            network.os.path, "lexists", side_effect=[False, False, False]
        ), mock.patch.object(network, "_write_json_exclusive") as writer:
            self.assertEqual(
                network._claim_leiden_stage(self.RESULT, "leiden", "D"), target
            )
        payload = writer.call_args.args[1]
        self.assertEqual(payload["schema"], network.LEIDEN_CLAIM_SCHEMA)
        self.assertEqual(payload["status"], "claimed")
        self.assertEqual(payload["stage"], "leiden")
        self.assertEqual(payload["sg"], "D")
        self.assertTrue(payload["no_cleanup"])

        for side_effect, marker in (
            ([True], "failure.json"),
            ([False, True], "manifest.json"),
            ([False, False, True], "leiden_claim.json"),
        ):
            with self.subTest(marker=marker):
                with mock.patch.object(
                    network.os.path, "lexists", side_effect=side_effect
                ), mock.patch.object(network, "_write_json_exclusive") as writer:
                    with self.assertRaises(FileExistsError):
                        network._claim_leiden_stage(self.RESULT, "leiden", "D")
                    writer.assert_not_called()

    def test_failure_manifest_and_claim_block_reentry(self) -> None:
        for marker, index in (
            (network.FAILURE_FILENAME, 1),
            ("manifest.json", 2),
            (network.LEIDEN_CLAIM_FILENAME, 3),
        ):
            with self.subTest(marker=marker):
                base_exists = True
                target_exists = True
                # _check_summary_target_absent checks base, target, then markers
                # only after _refuse_terminal_reentry verifies the result dir.
                marker_calls = [False, False, False]
                marker_calls[index - 1] = True
                with mock.patch.object(
                    network.os.path,
                    "lexists",
                    side_effect=[base_exists, target_exists, *marker_calls],
                ), mock.patch.object(
                    network, "_verify_real_path", return_value=None
                ), mock.patch.object(
                    network, "_verify_file_under", return_value=None
                ):
                    with self.assertRaisesRegex(FileExistsError, "terminal"):
                        network._check_summary_target_absent(self.ROOT, "D")

    def test_terminal_checks_cover_failure_final_manifest_and_claim(self) -> None:
        for marker, side_effect in (
            (network.FAILURE_FILENAME, [True]),
            ("manifest.json", [False, True]),
            (network.LEIDEN_CLAIM_FILENAME, [False, False, True]),
        ):
            with self.subTest(marker=marker):
                with mock.patch.object(
                    network.os.path, "lexists", side_effect=side_effect
                ), mock.patch.object(
                    network, "_verify_real_path", return_value=None
                ), mock.patch.object(
                    network, "_verify_file_under", return_value=None
                ):
                    with self.assertRaisesRegex(FileExistsError, marker):
                        network._refuse_terminal_reentry(self.ROOT, self.RESULT)

    def _run_command(
        self, *, claim_error: BaseException | None = None
    ) -> SimpleNamespace:
        summary_manifest = {"sources": []}
        summary = {"sg": "D", "created_utc": "2026-01-01T00:00:00Z"}
        config_rows = network.build_leiden_config(self.RESULT)
        invocation = {"returncode": 0, "stdout": "LEIDEN_OK"}
        events: list[str] = []

        def claim(*args, **kwargs):
            events.append("claim")
            if claim_error is not None:
                raise claim_error
            return self.RESULT / network.LEIDEN_CLAIM_FILENAME

        def invoke(*args, **kwargs):
            events.append("invoke")
            return invocation

        with contextlib.ExitStack() as stack:
            mocks = SimpleNamespace(
                verify_root=stack.enter_context(
                    mock.patch.object(
                        network, "_verify_run_root", return_value=self.ROOT
                    )
                ),
                lexists=stack.enter_context(
                    mock.patch.object(
                        network.os.path, "lexists", return_value=False
                    )
                ),
                load_summary=stack.enter_context(
                    mock.patch.object(
                        network,
                        "_load_summary_stage",
                        return_value=(self.RESULT, summary_manifest, summary),
                    )
                ),
                claim=stack.enter_context(
                    mock.patch.object(
                        network, "_claim_leiden_stage", side_effect=claim
                    )
                ),
                free_space=stack.enter_context(
                    mock.patch.object(network, "_check_free_space", return_value={})
                ),
                verify_file=stack.enter_context(
                    mock.patch.object(network, "_verify_file_under", return_value=None)
                ),
                read_config=stack.enter_context(
                    mock.patch.object(
                        network, "_read_config_rows", return_value=config_rows
                    )
                ),
                invoke=stack.enter_context(
                    mock.patch.object(network, "_invoke_leiden", side_effect=invoke)
                ),
                validate=stack.enter_context(
                    mock.patch.object(network, "_validate_r_outputs", return_value=None)
                ),
                failure=stack.enter_context(
                    mock.patch.object(
                        network, "_write_failure_status", return_value=None
                    )
                ),
                final_manifest=stack.enter_context(
                    mock.patch.object(
                        network, "_write_final_manifest", return_value={"status": "complete"}
                    )
                ),
            )
            stdout = io.StringIO()
            stderr = io.StringIO()
            with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                mocks.rc = None
                try:
                    network.command_leiden("D", self.ROOT)
                    mocks.rc = 0
                except BaseException as exc:
                    mocks.rc = 1
                    mocks.error = exc
            mocks.stdout = stdout.getvalue()
            mocks.stderr = stderr.getvalue()
            mocks.summary_manifest = summary_manifest
            mocks.summary = summary
            mocks.config_rows = config_rows
            mocks.invocation = invocation
            mocks.events = events
            return mocks

    def test_leiden_claims_before_r_and_passes_completion_log(self) -> None:
        mocks = self._run_command()
        self.assertEqual(mocks.rc, 0, msg=repr(getattr(mocks, "error", None)))
        self.assertEqual(mocks.events, ["claim", "invoke"])
        mocks.claim.assert_called_once_with(self.RESULT, "leiden", "D")
        mocks.validate.assert_called_once_with(
            self.RESULT, mocks.config_rows, invocation=mocks.invocation
        )
        self.assertEqual(mocks.verify_file.call_count, 8)
        mocks.failure.assert_not_called()
        mocks.final_manifest.assert_called_once()
        final_args = mocks.final_manifest.call_args.args
        self.assertEqual(final_args[0], self.ROOT)
        self.assertEqual(final_args[1], self.RESULT)
        self.assertEqual(final_args[3], mocks.summary_manifest)
        self.assertEqual(final_args[4], self.RESULT / "summary_manifest.json")
        self.assertEqual(final_args[5]["disk_preflight"], {})
        self.assertEqual(final_args[6], "leiden")

    def test_claim_race_does_not_write_failure_or_start_r(self) -> None:
        mocks = self._run_command(
            claim_error=FileExistsError("Leiden stage is already claimed")
        )
        self.assertEqual(mocks.rc, 1)
        self.assertIsInstance(mocks.error, FileExistsError)
        self.assertEqual(mocks.events, ["claim"])
        mocks.claim.assert_called_once_with(self.RESULT, "leiden", "D")
        mocks.invoke.assert_not_called()
        mocks.validate.assert_not_called()
        mocks.failure.assert_not_called()
        mocks.final_manifest.assert_not_called()


class CliSafetyTests(unittest.TestCase):
    @staticmethod
    def _run_cli(arguments: list[str]):
        environment = {
            **os.environ,
            "PYTHONDONTWRITEBYTECODE": "1",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
        }
        return subprocess.run(
            [
                *network._single_core_prefix(),
                str(network.PYTHON),
                "-B",
                str(network.SELF_SCRIPT),
                *arguments,
            ],
            check=False,
            text=True,
            capture_output=True,
            env=environment,
        )

    def test_side_effect_commands_refuse_without_explicit_execute(self) -> None:
        for command in ("summary", "leiden", "all"):
            with self.subTest(command=command):
                completed = self._run_cli([command, "--sg", "A"])
                self.assertEqual(completed.returncode, 2, msg=completed.stderr)
                self.assertIn("--execute is required", completed.stderr)

    def test_execute_still_fails_closed_on_missing_run_root(self) -> None:
        missing_root = network.ROOT / "__netB_no_such_run_root__"
        self.assertFalse(os.path.lexists(missing_root))
        completed = self._run_cli(
            [
                "summary",
                "--execute",
                "--sg",
                "A",
                "--run-root",
                str(missing_root),
            ]
        )
        self.assertEqual(completed.returncode, 1, msg=completed.stderr)
        self.assertIn("missing run root", completed.stderr)
        self.assertFalse(os.path.lexists(missing_root))

    def test_r_timeout_flag_rejects_nonpositive_values(self) -> None:
        completed = self._run_cli(
            [
                "all",
                "--execute",
                "--sg",
                "A",
                "--r-timeout-seconds",
                "0",
            ]
        )
        self.assertEqual(completed.returncode, 2, msg=completed.stderr)
        self.assertIn("must be positive", completed.stderr)

    def test_read_only_single_chromosome_audit_needs_no_execute_and_writes_nothing(self) -> None:
        missing_root = network.ROOT / "__netC_no_such_run_root__"
        self.assertFalse(os.path.lexists(missing_root))
        completed = self._run_cli(
            [
                "verify-source",
                "--sg",
                "D",
                "--chrom",
                "chr6D",
                "--run-root",
                str(missing_root),
            ]
        )
        self.assertEqual(completed.returncode, 1, msg=completed.stderr)
        self.assertIn("missing run root", completed.stderr)
        self.assertNotIn("--execute is required", completed.stderr)
        self.assertFalse(os.path.lexists(missing_root))


class RLeidenSelftest(unittest.TestCase):
    def test_igraph_leiden_selftest(self) -> None:
        command = [
            *network._single_core_prefix(),
            str(network.ENV),
            "OMP_NUM_THREADS=1",
            "OPENBLAS_NUM_THREADS=1",
            "MKL_NUM_THREADS=1",
            "NUMEXPR_NUM_THREADS=1",
            "NUMBA_NUM_THREADS=1",
            str(network.RSCRIPT),
            "--vanilla",
            str(network.LEIDEN_SCRIPT),
            "selftest",
        ]
        environment = {
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "NUMBA_NUM_THREADS": "1",
        }
        completed = subprocess.run(
            command,
            check=False,
            text=True,
            capture_output=True,
            env=environment,
        )
        self.assertEqual(completed.returncode, 0, msg=completed.stderr)
        self.assertIn("SELFTEST_OK", completed.stdout)
        # The selftest itself exercises primary-seed ties, empty graphs,
        # isolates, and actual cluster_leiden reproducibility.
        self.assertNotIn("Error in", completed.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
